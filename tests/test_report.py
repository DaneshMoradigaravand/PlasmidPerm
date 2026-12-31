"""Output writers."""

from __future__ import annotations

from pathlib import Path

import pytest

from plasmidperm.predict import predict_records
from plasmidperm.report import write_html_report, write_table
from plasmidperm.sequences import read_fasta

EXAMPLE = Path(__file__).parents[1] / "examples" / "example_input.fasta"


@pytest.fixture(scope="module")
def table():
    return predict_records(read_fasta(EXAMPLE)[:2], plasmids=["RP4"])


@pytest.mark.parametrize("fmt", ["csv", "tsv", "json"])
def test_tabular_formats(table, tmp_path: Path, fmt: str) -> None:
    path = write_table(table, tmp_path / f"out.{fmt}", fmt)
    assert path.exists() and path.stat().st_size > 0


def test_column_order_puts_the_summary_first(table, tmp_path: Path) -> None:
    path = write_table(table, tmp_path / "out.csv", "csv")
    header = path.read_text().splitlines()[0].split(",")
    assert header[:3] == ["tag", "plasmid", "closest_Order"]
    assert header[-1] == "sequence"


def test_unknown_format_is_rejected(table, tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="unknown format"):
        write_table(table, tmp_path / "out.xyz", "xyz")


def test_html_report_is_self_contained(table, tmp_path: Path) -> None:
    path = write_html_report(table, tmp_path / "r.html", newick="(a:0.1,b:0.1);")
    text = path.read_text()
    assert "<table>" in text and "(a:0.1,b:0.1);" in text
    # No external requests: the report must open offline.
    assert "http://" not in text
    assert "<script" not in text


def test_html_escapes_input_labels(tmp_path: Path) -> None:
    import io

    table = predict_records(
        read_fasta(io.StringIO(">a<script>x</script>\n" + "ACGT" * 60 + "\n")),
        plasmids=["RP4"],
    )
    text = write_html_report(table, tmp_path / "r.html").read_text()
    assert "<script>" not in text and "&lt;script&gt;" in text
