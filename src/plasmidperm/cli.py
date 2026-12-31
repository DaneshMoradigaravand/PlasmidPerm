"""Command-line interface for PlasmidPerm v2."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import __version__
from .models import PLASMIDS, RANKS
from .predict import DEFAULT_INTERVAL, predict_records
from .report import FORMATS, write_html_report, write_table
from .sequences import deduplicate_labels, read_fasta

__all__ = ["main", "build_parser"]

_EPILOG = """\
examples:
  plasmidperm -i examples/example_input.fasta -o results
  plasmidperm -i reads.fasta.gz -p all -r Genus --format tsv --html report.html
  cat reads.fasta | plasmidperm -i - -o - | column -s, -t

Prediction is relative: the reported percentile is the share of the training
population with a lower predicted permissiveness. See docs/MANUAL.md.
"""


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="plasmidperm",
        description=(
            "Predict plasmid permissiveness from 16S rRNA sequences, with "
            "per-sequence uncertainty."
        ),
        epilog=_EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    required = parser.add_argument_group("required arguments")
    required.add_argument(
        "-i",
        "--input",
        required=True,
        action="append",
        metavar="FASTA",
        help=(
            "input 16S rRNA multi-FASTA; may be gzipped, may be '-' for stdin, "
            "and may be given more than once to score several files as one batch"
        ),
    )
    parser.add_argument(
        "-o",
        "--output",
        default="-",
        help="output prefix, or '-' for stdout (default: stdout)",
    )
    parser.add_argument(
        "-p",
        "--plasmid",
        default=["pKJK5"],
        action="append",
        choices=list(PLASMIDS) + ["all"],
        help=(
            "plasmid to predict for; repeat the flag or pass 'all' to score "
            "every plasmid in one run (default: pKJK5)"
        ),
    )
    parser.add_argument(
        "-r",
        "--rank",
        default="Order",
        choices=list(RANKS),
        help="taxonomic rank for the closest-match column (default: Order)",
    )
    parser.add_argument(
        "-f",
        "--format",
        default="csv",
        choices=list(FORMATS),
        help="tabular output format (default: csv)",
    )
    parser.add_argument(
        "--html",
        metavar="FILE",
        nargs="?",
        const="",
        help=(
            "also write a self-contained HTML report; with no value it is "
            "written next to the output prefix"
        ),
    )
    parser.add_argument(
        "-t",
        "--tree",
        action="store_true",
        help=(
            "write a UPGMA tree of the k-mer presence/absence patterns in "
            "Newick format (v1 produced this by default and could not be "
            "switched off)"
        ),
    )
    parser.add_argument(
        "--interval",
        type=float,
        default=DEFAULT_INTERVAL,
        metavar="P",
        help="width of the reported interval over trees, 0-1 (default: 0.95)",
    )
    qc = parser.add_argument_group("input quality control")
    qc.add_argument(
        "--qc-only",
        action="store_true",
        help="check the input and report on it without predicting anything",
    )
    qc.add_argument(
        "--no-qc",
        action="store_true",
        help="skip the input checks entirely",
    )
    qc.add_argument(
        "--strict",
        action="store_true",
        help="drop sequences that fail the input checks instead of flagging them",
    )
    qc.add_argument(
        "--auto-orient",
        action="store_true",
        help=(
            "reverse-complement reads whose conserved 16S motifs are only "
            "found on the opposite strand"
        ),
    )
    parser.add_argument(
        "--min-confidence",
        type=float,
        default=None,
        metavar="C",
        help="only report predictions whose confidence score is at least C",
    )
    parser.add_argument(
        "--data",
        metavar="DIR",
        default=None,
        help="directory holding the model files (default: $PLASMIDPERM_DATA)",
    )
    parser.add_argument("-q", "--quiet", action="store_true", help="suppress progress")
    parser.add_argument("--version", action="version", version=f"PlasmidPerm {__version__}")
    return parser


def _resolve_plasmids(values: list[str]) -> list[str]:
    # argparse's "append" keeps the default in front of anything the user
    # passed, so drop it as soon as there is a real choice.
    chosen = values[1:] if len(values) > 1 else values
    if "all" in chosen:
        return list(PLASMIDS)
    seen: list[str] = []
    for value in chosen:
        if value not in seen:
            seen.append(value)
    return seen


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if not 0.0 < args.interval < 1.0:
        build_parser().error("--interval must be between 0 and 1")

    plasmids = _resolve_plasmids(args.plasmid)
    records = []
    for source in args.input:
        try:
            records.extend(read_fasta(source))
        except FileNotFoundError:
            print(f"error: input file not found: {source}", file=sys.stderr)
            return 2
    records = deduplicate_labels(records)
    if not records:
        print("error: no sequences found in the input", file=sys.stderr)
        return 2

    if args.qc_only:
        from .models import load_bundle
        from .qc import check_records

        report = check_records(records, load_bundle(plasmids[0], args.data),
                               auto_orient=args.auto_orient)
        print(report.to_text(), file=sys.stderr)
        if args.output != "-":
            path = Path(args.output).with_suffix(".qc.csv")
            path.parent.mkdir(parents=True, exist_ok=True)
            _write_qc(report, path)
            print(f"wrote {path}", file=sys.stderr)
        else:
            _write_qc(report, None)
        return 0 if report.passed else 1

    def progress(done: int, total: int, message: str) -> None:
        if not args.quiet:
            print(f"[{done}/{total}] {message}", file=sys.stderr, flush=True)

    if not args.quiet:
        print(
            f"read {len(records)} sequence(s); scoring {', '.join(plasmids)}",
            file=sys.stderr,
        )

    try:
        table = predict_records(
            records,
            plasmids=plasmids,
            rank=args.rank,
            interval=args.interval,
            data_root=args.data,
            progress=progress,
            run_qc=not args.no_qc,
            auto_orient=args.auto_orient,
            strict=args.strict,
        )
    except FileNotFoundError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if table.qc is not None and not args.quiet:
        print(table.qc.to_text(), file=sys.stderr)
    if not table.rows:
        print(
            "error: no sequences left to predict from after --strict",
            file=sys.stderr,
        )
        return 1
    if args.min_confidence is not None:
        kept = [r for r in table.rows if r["confidence"] >= args.min_confidence]
        dropped = len(table.rows) - len(kept)
        table.rows = kept
        if dropped and not args.quiet:
            print(
                f"filtered out {dropped} prediction(s) below confidence "
                f"{args.min_confidence}",
                file=sys.stderr,
            )
        if not kept:
            print("error: no predictions passed --min-confidence", file=sys.stderr)
            return 1

    newick = None
    if args.tree:
        from .features import kmer_matrix
        from .models import load_bundle
        from .phylogeny import build_tree

        bundle = load_bundle(plasmids[0], args.data)
        X = kmer_matrix([r.sequence for r in records], bundle.vocabulary)
        if len(records) > 1:
            try:
                newick = build_tree(X, [r.label for r in records])
            except ValueError as exc:
                print(f"warning: {exc}", file=sys.stderr)
        elif not args.quiet:
            print("skipping the tree: it needs at least two sequences", file=sys.stderr)

    if args.output == "-":
        import io

        buffer = io.StringIO()
        table.to_dataframe().drop(columns=["sequence"]).to_csv(buffer, index=False)
        sys.stdout.write(buffer.getvalue())
    else:
        prefix = Path(args.output)
        prefix.parent.mkdir(parents=True, exist_ok=True)
        out = write_table(table, prefix.with_suffix("." + args.format), args.format)
        written = [out]
        if newick:
            tree_path = prefix.with_suffix(".tre")
            tree_path.write_text(newick + "\n")
            written.append(tree_path)
        if table.qc is not None:
            qc_path = prefix.with_suffix(".qc.csv")
            _write_qc(table.qc, qc_path)
            written.append(qc_path)
        if args.html is not None:
            html_path = Path(args.html) if args.html else prefix.with_suffix(".html")
            write_html_report(table, html_path, newick=newick)
            written.append(html_path)
        if not args.quiet:
            for path in written:
                print(f"wrote {path}", file=sys.stderr)

    flagged = [r for r in table.rows if r["novelty_percentile"] > 95]
    if flagged and not args.quiet:
        tags = ", ".join(sorted({r["tag"] for r in flagged}))
        print(
            f"warning: {len(flagged)} prediction(s) are outside the training "
            f"distribution (novelty_percentile > 95): {tags}",
            file=sys.stderr,
        )
    return 0


def _write_qc(report, path: Path | None) -> None:
    """Write the quality-control table, or print it when there is no prefix."""
    import csv

    rows = report.to_rows()
    fields = list(rows[0]) if rows else ["tag", "length", "status", "issues"]
    handle = open(path, "w", newline="") if path else sys.stdout
    try:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    finally:
        if path:
            handle.close()


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
