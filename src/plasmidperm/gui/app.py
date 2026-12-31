"""PlasmidPerm v2 graphical interface (Streamlit).

What changed relative to the v1 app:

* **batch input** -- upload several multi-FASTA files at once (gzip accepted),
  or paste sequences straight into the page, or load the bundled example; v1
  accepted exactly one file and scored it sequence by sequence;
* **all three plasmids** in one run instead of pKJK5 only, which was hard-coded
  in the v1 app even though the page advertised three;
* **an input quality check** that runs before anything is predicted and says
  whether the sequences really are partial 16S rRNA amplicons of the right
  length, on the right strand, and free of protein letters or ambiguous runs;
* **uncertainty** shown next to every prediction, with an interval plot, and
  low-confidence rows flagged rather than silently mixed in;
* **real progress reporting**, and the model loaded once for the whole batch;
* downloads as CSV, Excel, a self-contained HTML report and a Newick tree.
"""

from __future__ import annotations

import io
from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

from plasmidperm import __version__
from plasmidperm.features import kmer_matrix
from plasmidperm.models import PLASMIDS, RANKS, load_bundle
from plasmidperm.phylogeny import build_tree
from plasmidperm.predict import predict_records
from plasmidperm.qc import check_records
from plasmidperm.report import write_html_report
from plasmidperm.sequences import Record, deduplicate_labels, parse_fasta, read_fasta

_HERE = Path(__file__).resolve().parent
_ASSETS = _HERE.parent / "assets"
_REPO = _HERE.parents[3]

MAX_SEQUENCES = 5000


# ----------------------------------------------------------------------
# input handling
# ----------------------------------------------------------------------
def _records_from_uploads(uploads) -> list[Record]:
    records: list[Record] = []
    for upload in uploads or []:
        raw = upload.getvalue()
        if upload.name.endswith(".gz"):
            import gzip

            raw = gzip.decompress(raw)
        text = raw.decode("utf-8", errors="replace")
        batch = list(parse_fasta(io.StringIO(text)))
        for rec in batch:
            rec.description = (rec.description + f" [{upload.name}]").strip()
        records.extend(batch)
    return records


def _records_from_text(text: str) -> list[Record]:
    if not text.strip():
        return []
    if not text.lstrip().startswith(">"):
        # Bare sequences, one per line, are a common way to paste a handful.
        lines = [l.strip() for l in text.splitlines() if l.strip()]
        text = "\n".join(f">pasted_{i + 1}\n{l}" for i, l in enumerate(lines))
    return list(parse_fasta(io.StringIO(text)))


def _example_records() -> list[Record]:
    for candidate in (
        _ASSETS / "example_input.fasta",
        _REPO / "examples" / "example_input.fasta",
        _REPO / "example_input.fasta",
    ):
        if candidate.exists():
            return read_fasta(candidate)
    return []


# ----------------------------------------------------------------------
# page
# ----------------------------------------------------------------------
def main() -> None:
    icon = _ASSETS / "icon.png"
    st.set_page_config(
        page_title="PlasmidPerm v2",
        page_icon=str(icon) if icon.exists() else "🧬",
        layout="wide",
    )

    with st.sidebar:
        if icon.exists():
            st.image(str(icon), width=96)
        st.title("PlasmidPerm v2")
        st.caption(f"version {__version__}")

        st.subheader("1. Input")
        source = st.radio(
            "Where are the sequences?",
            ["Upload files", "Paste sequences", "Bundled example"],
            label_visibility="collapsed",
        )
        uploads = None
        pasted = ""
        if source == "Upload files":
            uploads = st.file_uploader(
                "16S rRNA multi-FASTA (several files allowed, .gz accepted)",
                accept_multiple_files=True,
                type=["fasta", "fa", "fna", "txt", "gz"],
            )
        elif source == "Paste sequences":
            pasted = st.text_area(
                "FASTA, or one bare sequence per line",
                height=180,
                placeholder=">seq1\nTGGGGAATATTGGACAATGGGCGAAAGCCTGATCCAGCCATG...",
            )

        st.subheader("2. Plasmids")
        plasmids = st.multiselect(
            "Predict for", list(PLASMIDS), default=["pKJK5"],
        )

        st.subheader("3. Input checks")
        run_qc = st.checkbox(
            "Check the input before predicting", value=True,
            help=(
                "Verifies length, alphabet, strand and complexity against what "
                "the model was trained on."
            ),
        )
        auto_orient = st.checkbox(
            "Reverse-complement reads that are on the wrong strand",
            value=False, disabled=not run_qc,
        )
        strict = st.checkbox(
            "Skip sequences that fail the checks", value=False, disabled=not run_qc,
        )

        st.subheader("4. Options")
        rank = st.selectbox("Closest taxonomic rank", list(RANKS), index=3)
        interval = st.slider(
            "Interval over trees", 0.50, 0.99, 0.95, 0.01,
            help=(
                "Width of the reported interval across the forest's individual "
                "regression trees."
            ),
        )
        min_conf = st.slider(
            "Flag predictions below confidence", 0.0, 1.0, 0.3, 0.05,
        )
        want_tree = st.checkbox("Build a UPGMA tree of k-mer patterns")
        run = st.button("Predict", type="primary", use_container_width=True)

    banner = _ASSETS / "workflow.png"
    if banner.exists():
        st.image(str(banner), use_container_width=True)
    st.title("Plasmid permissiveness from 16S rRNA")
    st.markdown(
        """
Predicts how permissive an organism is to the broad-host-range plasmids
**pB10**, **pKJK5** and **RP4** from a partial `16S rRNA` sequence, and reports
how certain each prediction is.

The prediction is *relative*: the percentile is the share of the training
population with a lower predicted permissiveness. Method:
[Moradigaravand *et al.*, Bioinformatics 2023](https://doi.org/10.1093/bioinformatics/btad400).
        """
    )

    _credit()
    if not run:
        st.info("Choose an input on the left, pick your plasmids and press **Predict**.")
        return

    if source == "Upload files":
        records = _records_from_uploads(uploads)
    elif source == "Paste sequences":
        records = _records_from_text(pasted)
    else:
        records = _example_records()
    records = deduplicate_labels(records)

    if not records:
        st.error("No sequences found. Check that the input is FASTA.")
        return
    if not plasmids:
        st.error("Select at least one plasmid.")
        return
    if len(records) > MAX_SEQUENCES:
        st.warning(
            f"{len(records)} sequences given; scoring the first {MAX_SEQUENCES}. "
            "Use the command line for larger batches."
        )
        records = records[:MAX_SEQUENCES]

    if run_qc:
        reference = load_bundle(plasmids[0])
        preview = check_records(list(records), reference)
        _render_qc(preview)
        if not preview.passed:
            st.error(
                "None of the sequences can be used. Fix the input and try again."
            )
            return
        if strict and preview.n_error:
            st.info(
                f"{preview.n_error} sequence(s) will be skipped because they "
                "failed the checks."
            )

    status = st.status(f"Scoring {len(records)} sequence(s)…", expanded=True)
    bar = st.progress(0.0)

    def progress(done: int, total: int, message: str) -> None:
        bar.progress(min(done / max(total, 1), 1.0))
        status.write(message)

    try:
        table = predict_records(
            records,
            plasmids=plasmids,
            rank=rank,
            interval=interval,
            progress=progress,
            run_qc=run_qc,
            auto_orient=auto_orient,
            strict=strict,
        )
    except Exception as exc:  # surfaced in the UI rather than the terminal
        status.update(label="Prediction failed", state="error")
        st.exception(exc)
        return
    bar.progress(1.0)
    status.update(label=f"Scored {len(records)} sequence(s)", state="complete")

    if not table.rows:
        st.error("No sequences were left to predict from after the checks.")
        return
    df = table.to_dataframe()
    _render_results(df, table, records, plasmids, rank, min_conf, want_tree)


#: One series, so no legend and no categorical palette: a single brand hue,
#: a thin rule for the interval and a point for the estimate, on a recessive
#: grid. Sorted by the estimate so the reader can scan the ordering directly.
_MARK_COLOUR = "#0E7490"
_INK = "#0F172A"
_MUTED = "#64748B"


def _credit() -> None:
    st.caption(
        "Built by the Moradigaravand lab — Infectious Disease Epidemiology, "
        "Biomedical Sciences (BioMed) Division, King Abdullah University of "
        "Science and Technology (KAUST). "
        "[Lab website](https://ide.kaust.edu.sa/) · "
        "[Source and manual](https://github.com/DaneshMoradigaravand/PlasmidPerm)"
    )


def _interval_chart() -> dict:
    encoding = {
        "y": {
            "field": "tag",
            "type": "nominal",
            "sort": {"field": "permissiveness", "order": "descending"},
            "title": None,
            "axis": {"labelColor": _INK, "labelFontSize": 12, "domain": False,
                     "ticks": False},
        },
        "tooltip": [
            {"field": "tag", "type": "nominal", "title": "sequence"},
            {"field": "permissiveness", "type": "quantitative", "format": ".3f"},
            {"field": "ci_low", "type": "quantitative", "title": "lower", "format": ".3f"},
            {"field": "ci_high", "type": "quantitative", "title": "upper", "format": ".3f"},
            {"field": "confidence", "type": "quantitative", "format": ".2f"},
        ],
    }
    return {
        "height": {"step": 26},
        "config": {
            "view": {"stroke": None},
            "axis": {"grid": True, "gridColor": "#E2E8F0", "gridOpacity": 0.9,
                     "labelColor": _MUTED, "titleColor": _MUTED, "titleFontWeight": "normal"},
        },
        "layer": [
            {
                "mark": {"type": "rule", "strokeWidth": 2, "color": _MARK_COLOUR,
                         "opacity": 0.35, "strokeCap": "round"},
                "encoding": {
                    **encoding,
                    "x": {"field": "ci_low", "type": "quantitative",
                          "title": "predicted permissiveness (relative)"},
                    "x2": {"field": "ci_high"},
                },
            },
            {
                "mark": {"type": "point", "filled": True, "size": 90,
                         "color": _MARK_COLOUR, "stroke": "#FFFFFF", "strokeWidth": 2},
                "encoding": {
                    **encoding,
                    "x": {"field": "permissiveness", "type": "quantitative"},
                },
            },
        ],
    }


def _render_qc(report) -> None:
    """Show the pre-flight input check before any prediction is made."""
    st.subheader("Input quality check")
    cols = st.columns(4)
    cols[0].metric("Sequences", len(report.sequences))
    cols[1].metric("Usable", report.n_ok)
    cols[2].metric("With warnings", report.n_warning)
    cols[3].metric("Unusable", report.n_error)

    low, high = report.expected_length
    st.caption(
        f"The models were trained on partial 16S rRNA amplicons of about "
        f"{low}-{high} bp. Sequences are checked for length, alphabet, strand "
        "orientation, complexity and duplication."
    )
    for issue in report.global_issues:
        (st.error if issue.level == "error" else st.warning)(issue.message)

    rows = report.to_rows()
    flagged = [r for r in rows if r["status"] in ("warning", "error")]
    if flagged:
        st.dataframe(
            pd.DataFrame(flagged), use_container_width=True, hide_index=True
        )
        st.caption(
            "Flagged sequences are still predicted unless you ask for them to "
            "be skipped, but their confidence score is reduced."
        )
    else:
        st.success("All sequences look like the data the model expects.")
    with st.expander("Full quality table"):
        st.dataframe(pd.DataFrame(rows), use_container_width=True, hide_index=True)


def _render_results(df, table, records, plasmids, rank, min_conf, want_tree) -> None:
    # ``strict`` may have dropped sequences, so the per-tree matrix has one row
    # per *scored* sequence, not per input record.
    scored_labels = list(dict.fromkeys(row["tag"] for row in table.rows))
    scored = [r for r in records if r.label in set(scored_labels)]

    low = df[df["confidence"] < min_conf]
    novel = df[df["novelty_percentile"] > 95]

    cols = st.columns(4)
    cols[0].metric("Sequences", df["tag"].nunique())
    cols[1].metric("Predictions", len(df))
    cols[2].metric("Median confidence", f"{df['confidence'].median():.2f}")
    cols[3].metric("Flagged", f"{len(low)} low / {len(novel)} novel")

    if len(novel):
        st.warning(
            f"{len(novel)} prediction(s) are outside the training distribution "
            "(novelty percentile above 95): the nearest reference 16S profile is "
            "further away than almost every training profile's own nearest "
            "neighbour, so treat those values as unreliable."
        )

    display = [
        "tag", "plasmid", "qc_status", f"closest_{rank}", "permissiveness", "sd",
        "ci_low", "ci_high", "percentile", "percentile_low", "percentile_high",
        "confidence", "novelty_percentile", "taxonomic_agreement", "length", "qc",
    ]
    display = [c for c in display if c in df.columns]
    st.subheader("Predictions")
    st.dataframe(
        df[display],
        use_container_width=True,
        hide_index=True,
        column_config={
            "confidence": st.column_config.ProgressColumn(
                "confidence", min_value=0.0, max_value=1.0, format="%.2f"
            ),
            "percentile": st.column_config.NumberColumn(
                "percentile", help="share of the training population scoring lower"
            ),
        },
    )

    st.subheader("Prediction with uncertainty")
    for plasmid in plasmids:
        sub = df[df["plasmid"] == plasmid]
        if sub.empty:
            continue
        st.caption(
            f"{plasmid}: point estimate with the interval across the forest's "
            "individual trees, ordered by the estimate"
        )
        st.vega_lite_chart(
            sub[["tag", "permissiveness", "ci_low", "ci_high", "confidence"]],
            _interval_chart(),
            use_container_width=True,
        )

    with st.expander("Per-tree distribution for one sequence"):
        tag = st.selectbox("Sequence", sorted(df["tag"].unique()))
        plasmid = st.selectbox("Plasmid", plasmids, key="pt_plasmid")
        trees = table.per_tree.get(plasmid)
        if trees is not None:
            index = [r.label for r in scored].index(tag)
            values = trees[index]
            st.caption(
                f"{len(values)} individual regression trees; their spread is what "
                "the reported interval summarises."
            )
            counts, edges = np.histogram(values, bins=20)
            st.bar_chart(
                pd.DataFrame(
                    {"trees": counts},
                    index=[f"{edges[i]:.2f}" for i in range(len(counts))],
                ),
                height=220,
            )

    newick = None
    if want_tree and len(scored) > 1:
        bundle = load_bundle(plasmids[0])
        X = kmer_matrix([r.sequence for r in scored], bundle.vocabulary)
        try:
            newick = build_tree(X, [r.label for r in scored])
        except ValueError as exc:
            st.warning(str(exc))
        else:
            with st.expander("UPGMA tree (Newick)"):
                st.code(newick, language="text")

    if table.warnings and any(table.warnings.values()):
        with st.expander("Input warnings"):
            for label, messages in table.warnings.items():
                for message in messages:
                    st.write(f"`{label}`: {message}")

    st.subheader("Download")
    cols = st.columns(4)
    cols[0].download_button(
        "CSV", df.to_csv(index=False).encode(), "plasmidperm_predictions.csv",
        "text/csv", use_container_width=True,
    )
    buffer = io.BytesIO()
    try:
        with pd.ExcelWriter(buffer) as writer:
            df.to_excel(writer, index=False, sheet_name="predictions")
        cols[1].download_button(
            "Excel", buffer.getvalue(), "plasmidperm_predictions.xlsx",
            use_container_width=True,
        )
    except Exception:
        cols[1].caption("Excel export needs `openpyxl`")

    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "report.html"
        write_html_report(table, path, newick=newick)
        cols[2].download_button(
            "HTML report", path.read_bytes(), "plasmidperm_report.html",
            "text/html", use_container_width=True,
        )
    if newick:
        cols[3].download_button(
            "Newick tree", newick.encode(), "plasmidperm_tree.tre",
            use_container_width=True,
        )


# Streamlit executes the script top to bottom on every interaction.
main()
