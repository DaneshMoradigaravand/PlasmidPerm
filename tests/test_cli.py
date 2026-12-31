"""Command-line behaviour, including the v1 flags that silently misbehaved."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from plasmidperm.cli import _resolve_plasmids, build_parser, main

ROOT = Path(__file__).parents[1]
EXAMPLE = ROOT / "examples" / "example_input.fasta"


def test_writes_csv_and_reports_uncertainty(tmp_path: Path, capsys) -> None:
    out = tmp_path / "result"
    assert main(["-i", str(EXAMPLE), "-p", "pB10", "-r", "Family", "-o", str(out), "-q"]) == 0
    with open(out.with_suffix(".csv")) as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 7
    assert {"permissiveness", "ci_low", "ci_high", "confidence"} <= set(rows[0])
    assert rows[0]["closest_Family"] == "Burkholderiaceae"


def test_stdout_output(capsys) -> None:
    assert main(["-i", str(EXAMPLE), "-p", "RP4", "-o", "-", "-q"]) == 0
    out = capsys.readouterr().out
    assert out.splitlines()[0].startswith("tag,plasmid")
    assert len(out.splitlines()) == 8


def test_all_plasmids(tmp_path: Path) -> None:
    out = tmp_path / "all"
    assert main(["-i", str(EXAMPLE), "-p", "all", "-o", str(out), "-q"]) == 0
    with open(out.with_suffix(".csv")) as fh:
        rows = list(csv.DictReader(fh))
    assert {row["plasmid"] for row in rows} == {"pB10", "pKJK5", "RP4"}


def test_several_input_files_make_one_batch(tmp_path: Path) -> None:
    out = tmp_path / "two"
    assert (
        main(
            [
                "-i", str(EXAMPLE),
                "-i", str(ROOT / "examples" / "example_wrapped.fasta"),
                "-p", "RP4", "-o", str(out), "-q",
            ]
        )
        == 0
    )
    with open(out.with_suffix(".csv")) as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 14
    # The second file's labels collide with the first and must be made unique.
    assert len({row["tag"] for row in rows}) == 14


def test_tree_and_html(tmp_path: Path) -> None:
    out = tmp_path / "res"
    assert main(["-i", str(EXAMPLE), "-p", "RP4", "-o", str(out), "-t", "--html", "-q"]) == 0
    newick = out.with_suffix(".tre").read_text()
    assert newick.strip().endswith(";")
    html = out.with_suffix(".html").read_text()
    assert "PlasmidPerm" in html and "seq1" in html


def test_json_format(tmp_path: Path) -> None:
    out = tmp_path / "res"
    assert main(["-i", str(EXAMPLE), "-p", "RP4", "-o", str(out), "-f", "json", "-q"]) == 0
    rows = json.loads(out.with_suffix(".json").read_text())
    assert len(rows) == 7 and "confidence" in rows[0]


def test_tree_flag_defaults_to_off() -> None:
    """v1 built a tree on every run and ``-t False`` did not turn it off,
    because argparse handed the string ``"False"`` to a truth test."""
    args = build_parser().parse_args(["-i", "x.fasta"])
    assert args.tree is False


def test_plasmid_default_and_override() -> None:
    assert _resolve_plasmids(["pKJK5"]) == ["pKJK5"]
    assert _resolve_plasmids(["pKJK5", "RP4"]) == ["RP4"]
    assert _resolve_plasmids(["pKJK5", "RP4", "pB10"]) == ["RP4", "pB10"]
    assert _resolve_plasmids(["pKJK5", "all"]) == ["pB10", "pKJK5", "RP4"]


def test_missing_input_is_an_error(capsys) -> None:
    assert main(["-i", "does-not-exist.fasta", "-q"]) == 2
    assert "not found" in capsys.readouterr().err


def test_min_confidence_filters(tmp_path: Path) -> None:
    out = tmp_path / "filtered"
    code = main(
        ["-i", str(EXAMPLE), "-p", "pB10", "-o", str(out), "--min-confidence", "1.1", "-q"]
    )
    assert code == 1  # nothing can score above 1


def test_bad_interval_is_rejected() -> None:
    with pytest.raises(SystemExit):
        main(["-i", str(EXAMPLE), "--interval", "1.5"])
