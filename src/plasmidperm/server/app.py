"""The HTTP API behind PlasmidPerm's desktop interface.

The interface is a local web application rather than a native widget toolkit:
it runs exactly the same code as the command line, it needs no platform
toolkit inside the macOS app bundle, and the same build works on Linux and
Windows. :mod:`plasmidperm.gui` wraps it in a native window, so the user never
sees a URL or a browser.

It binds to 127.0.0.1, keeps nothing between requests except the loaded models,
and writes uploads to a private temporary directory that is removed when the
request finishes.
"""

from __future__ import annotations

import io
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Optional

from fastapi import FastAPI, File, Form, HTTPException, UploadFile
from fastapi.responses import FileResponse, HTMLResponse, PlainTextResponse
from fastapi.staticfiles import StaticFiles

from plasmidperm import __version__
from plasmidperm.features import kmer_matrix
from plasmidperm.models import PLASMIDS, RANKS, data_dir, load_bundle
from plasmidperm.phylogeny import MAX_TREE_SEQUENCES, build_tree
from plasmidperm.predict import predict_records
from plasmidperm.qc import check_records
from plasmidperm.report import write_html_report
from plasmidperm.sequences import deduplicate_labels, parse_fasta

STATIC_DIR = Path(__file__).resolve().parent / "static"

#: Largest upload accepted per file. A multi-FASTA of 16S amplicons is tiny;
#: 64 MB is generous and still fails fast on a file chosen by mistake.
MAX_UPLOAD_BYTES = 64 * 1024 * 1024

#: The interface is meant for batches a person can look at. Larger runs belong
#: on the command line, which streams instead of holding everything in memory.
MAX_SEQUENCES = 5000


def _records_from(text: Optional[str], uploads: Optional[List[UploadFile]]):
    """Build the record list from pasted text and/or uploaded files."""
    records = []
    for upload in uploads or []:
        raw = upload.file.read(MAX_UPLOAD_BYTES + 1)
        if len(raw) > MAX_UPLOAD_BYTES:
            raise HTTPException(
                status_code=413,
                detail=f"{upload.filename} is larger than {MAX_UPLOAD_BYTES // 1048576} MB",
            )
        if (upload.filename or "").endswith(".gz"):
            import gzip

            try:
                raw = gzip.decompress(raw)
            except OSError as exc:
                raise HTTPException(
                    status_code=400, detail=f"{upload.filename} is not valid gzip"
                ) from exc
        batch = list(parse_fasta(io.StringIO(raw.decode("utf-8", errors="replace"))))
        for record in batch:
            record.description = (
                f"{record.description} [{upload.filename}]".strip()
            )
        records.extend(batch)

    if text and text.strip():
        body = text if text.lstrip().startswith(">") else _wrap_bare(text)
        records.extend(parse_fasta(io.StringIO(body)))

    records = deduplicate_labels(records)
    if not records:
        raise HTTPException(
            status_code=400, detail="No sequences were found in the input."
        )
    truncated = False
    if len(records) > MAX_SEQUENCES:
        records, truncated = records[:MAX_SEQUENCES], True
    return records, truncated


def _wrap_bare(text: str) -> str:
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    return "\n".join(f">pasted_{i + 1}\n{line}" for i, line in enumerate(lines))


def _plasmid_list(value: Optional[str]) -> List[str]:
    chosen = [p for p in (value or "pKJK5").split(",") if p.strip()]
    if "all" in chosen:
        return list(PLASMIDS)
    unknown = [p for p in chosen if p not in PLASMIDS]
    if unknown:
        raise HTTPException(status_code=400, detail=f"Unknown plasmid: {unknown[0]}")
    return chosen or ["pKJK5"]


def create_app(data_root: Optional[str] = None) -> FastAPI:
    app = FastAPI(title="PlasmidPerm", version=__version__, docs_url=None, redoc_url=None)

    @app.get("/api/status")
    def status() -> Dict[str, Any]:
        """What the interface needs to render itself, and whether models load."""
        info: Dict[str, Any] = {
            "version": __version__,
            "plasmids": list(PLASMIDS),
            "ranks": list(RANKS),
            "max_sequences": MAX_SEQUENCES,
            "max_tree_sequences": MAX_TREE_SEQUENCES,
        }
        try:
            root = Path(data_root) if data_root else data_dir()
            info["data_dir"] = str(root)
            info["models_ready"] = all(
                (root / f"{p}_model.pkl").exists() for p in PLASMIDS
            )
        except FileNotFoundError as exc:
            info["data_dir"] = None
            info["models_ready"] = False
            info["error"] = str(exc)
        return info

    @app.post("/api/qc")
    def run_qc(
        text: Optional[str] = Form(default=None),
        plasmid: Optional[str] = Form(default=None),
        files: Optional[List[UploadFile]] = File(default=None),
    ) -> Dict[str, Any]:
        """Check the input without predicting anything."""
        records, truncated = _records_from(text, files)
        bundle = load_bundle(_plasmid_list(plasmid)[0], data_root)
        report = check_records(list(records), bundle)
        return _qc_payload(report, truncated)

    @app.post("/api/predict")
    def run_predict(
        text: Optional[str] = Form(default=None),
        plasmid: str = Form(default="pKJK5"),
        rank: str = Form(default="Order"),
        interval: float = Form(default=0.95),
        run_qc: bool = Form(default=True),
        auto_orient: bool = Form(default=False),
        strict: bool = Form(default=False),
        tree: bool = Form(default=False),
        files: Optional[List[UploadFile]] = File(default=None),
    ) -> Dict[str, Any]:
        records, truncated = _records_from(text, files)
        plasmids = _plasmid_list(plasmid)
        if rank not in RANKS:
            raise HTTPException(status_code=400, detail=f"Unknown rank: {rank}")
        if not 0.0 < interval < 1.0:
            raise HTTPException(
                status_code=400, detail="The interval must be between 0 and 1."
            )

        try:
            table = predict_records(
                records,
                plasmids=plasmids,
                rank=rank,
                interval=interval,
                data_root=data_root,
                run_qc=run_qc,
                auto_orient=auto_orient,
                strict=strict,
            )
        except FileNotFoundError as exc:
            raise HTTPException(status_code=503, detail=str(exc)) from exc

        if not table.rows:
            raise HTTPException(
                status_code=400,
                detail="No sequences were left to predict from after the checks.",
            )

        scored = list(dict.fromkeys(row["tag"] for row in table.rows))
        newick = None
        tree_message = None
        if tree and len(scored) > 1:
            bundle = load_bundle(plasmids[0], data_root)
            kept = [r for r in records if r.label in set(scored)]
            matrix = kmer_matrix([r.sequence for r in kept], bundle.vocabulary)
            try:
                newick = build_tree(matrix, [r.label for r in kept])
            except ValueError as exc:
                tree_message = str(exc)

        per_tree = {
            plasmid_name: {
                tag: [round(float(v), 6) for v in values[i]]
                for i, tag in enumerate(scored)
            }
            for plasmid_name, values in table.per_tree.items()
        }

        return {
            "rows": table.rows,
            "rank": rank,
            "plasmids": plasmids,
            "interval": interval,
            "per_tree": per_tree,
            "newick": newick,
            "tree_message": tree_message,
            "truncated": truncated,
            "qc": _qc_payload(table.qc, truncated) if table.qc else None,
        }

    @app.post("/api/report")
    def html_report(payload: Dict[str, Any]) -> FileResponse:
        """Render the standalone HTML report for a finished run."""
        rows = payload.get("rows") or []
        if not rows:
            raise HTTPException(status_code=400, detail="Nothing to report on.")

        from plasmidperm.predict import PredictionTable

        table = PredictionTable(rows=rows, per_tree={}, warnings={})
        directory = Path(tempfile.mkdtemp(prefix="plasmidperm-report-"))
        path = directory / "plasmidperm_report.html"
        write_html_report(table, path, newick=payload.get("newick"))
        return FileResponse(
            path, media_type="text/html", filename="plasmidperm_report.html"
        )

    @app.get("/api/example", response_class=PlainTextResponse)
    def example() -> str:
        """The bundled example input, so the interface can demonstrate itself."""
        for candidate in (
            Path(__file__).resolve().parents[1] / "assets" / "example_input.fasta",
            Path(__file__).resolve().parents[4] / "examples" / "example_input.fasta",
        ):
            if candidate.exists():
                return candidate.read_text()
        raise HTTPException(status_code=404, detail="The example input is not bundled.")

    if STATIC_DIR.is_dir():
        app.mount("/static", StaticFiles(directory=STATIC_DIR), name="static")

        @app.get("/", response_class=HTMLResponse)
        def index() -> FileResponse:
            return FileResponse(STATIC_DIR / "index.html")

    return app


def _qc_payload(report, truncated: bool) -> Dict[str, Any]:
    low, high = report.expected_length
    return {
        "rows": report.to_rows(),
        "ok": report.n_ok,
        "warning": report.n_warning,
        "error": report.n_error,
        "passed": report.passed,
        "expected_length": [low, high],
        "global": [
            {"level": issue.level, "message": issue.message}
            for issue in report.global_issues
        ],
        "truncated": truncated,
    }
