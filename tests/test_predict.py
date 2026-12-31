"""End-to-end predictions, uncertainty columns and v1 compatibility."""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pytest

from plasmidperm.predict import predict_records, predict_sequences
from plasmidperm.sequences import read_fasta

ROOT = Path(__file__).parents[1]
EXAMPLE = ROOT / "examples" / "example_input.fasta"
V1_OUTPUT = ROOT / "legacy" / "v1" / "output.csv"


@pytest.fixture(scope="module")
def table():
    return predict_records(read_fasta(EXAMPLE), plasmids=["pB10"], rank="Family")


def test_reproduces_v1_published_output(table) -> None:
    """v1's committed ``output.csv`` was produced for pB10 at Family rank.

    It reports the closest family and the percentile as a truncated integer, so
    v2 must agree on the family exactly and on the percentile after flooring.
    """
    if not V1_OUTPUT.exists():  # pragma: no cover - file kept with the legacy code
        pytest.skip("v1 reference output not present")
    with open(V1_OUTPUT) as fh:
        expected = {row["Tag"]: row for row in csv.DictReader(fh)}

    for row in table.rows:
        reference = expected[row["tag"]]
        assert row["closest_Family"] == reference["Closest Family"]
        assert int(row["percentile"]) == int(
            reference["Greater Than % Baseline Population"]
        )


def test_uncertainty_columns_are_consistent(table) -> None:
    for row in table.rows:
        assert row["ci_low"] <= row["permissiveness"] <= row["ci_high"]
        assert row["percentile_low"] <= row["percentile"] <= row["percentile_high"]
        assert row["sd"] >= row["se"] >= 0
        assert 0.0 <= row["confidence"] <= 1.0
        assert 0.0 <= row["novelty_percentile"] <= 100.0
        assert 0.0 <= row["taxonomic_agreement"] <= 1.0
        assert row["n_trees"] == 100


def test_se_is_sd_over_sqrt_n(table) -> None:
    for row in table.rows:
        assert row["se"] == pytest.approx(row["sd"] / np.sqrt(row["n_trees"]), abs=1e-6)


def test_several_plasmids_in_one_batch() -> None:
    records = read_fasta(EXAMPLE)
    table = predict_records(records, plasmids=["pB10", "RP4"], rank="Genus")
    assert {row["plasmid"] for row in table.rows} == {"pB10", "RP4"}
    assert len(table.rows) == 2 * len(records)
    assert set(table.per_tree) == {"pB10", "RP4"}
    assert "closest_Genus" in table.rows[0]


def test_batch_matches_one_at_a_time() -> None:
    """Batching must not change any individual answer."""
    records = read_fasta(EXAMPLE)
    batch = predict_records(records, plasmids=["RP4"])
    singles = [predict_records([rec], plasmids=["RP4"]).rows[0] for rec in records]
    for row, single in zip(batch.rows, singles):
        assert row["permissiveness"] == single["permissiveness"]
        assert row["ci_high"] == single["ci_high"]
        assert row["closest_Order"] == single["closest_Order"]


def test_wrapped_input_gives_identical_predictions() -> None:
    flat = predict_records(read_fasta(EXAMPLE), plasmids=["pB10"])
    wrapped = predict_records(
        read_fasta(ROOT / "examples" / "example_wrapped.fasta"), plasmids=["pB10"]
    )
    assert [r["permissiveness"] for r in flat.rows] == [
        r["permissiveness"] for r in wrapped.rows
    ]


def test_rna_input_is_handled() -> None:
    dna = read_fasta(EXAMPLE)[0].sequence
    rna = dna.replace("T", "U")
    table = predict_sequences([dna, rna], plasmids=["RP4"])
    assert table.rows[0]["permissiveness"] == table.rows[1]["permissiveness"]


def test_empty_input_returns_empty_table() -> None:
    table = predict_records([], plasmids=["RP4"])
    assert table.rows == []


def test_unknown_plasmid_is_rejected() -> None:
    with pytest.raises(ValueError, match="unknown plasmid"):
        predict_records(read_fasta(EXAMPLE), plasmids=["pXYZ"])


def test_unknown_rank_is_rejected() -> None:
    with pytest.raises(ValueError, match="unknown rank"):
        predict_records(read_fasta(EXAMPLE), rank="Tribe")
