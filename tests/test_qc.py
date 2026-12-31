"""Pre-flight input checks."""

from __future__ import annotations

from pathlib import Path

import pytest

from plasmidperm.models import load_bundle
from plasmidperm.qc import check_records, expected_length_range, reverse_complement
from plasmidperm.sequences import Record, read_fasta

EXAMPLE = Path(__file__).parents[1] / "examples" / "example_input.fasta"


@pytest.fixture(scope="module")
def bundle():
    return load_bundle("pKJK5")


@pytest.fixture(scope="module")
def good(bundle) -> Record:
    """A sequence the model was actually trained on."""
    return read_fasta(EXAMPLE)[0]


def codes(report, index: int = 0) -> set[str]:
    return {issue.code for issue in report.sequences[index].issues}


def test_expected_length_comes_from_the_training_profiles(bundle) -> None:
    low, high = expected_length_range(bundle)
    assert 100 < low < high < 1000
    # The published amplicons are a few hundred bases.
    assert low < 430 < high


def test_a_training_sequence_passes(bundle, good) -> None:
    report = check_records([good], bundle)
    assert report.sequences[0].level == "ok"
    assert report.passed


def test_protein_sequence_is_rejected(bundle) -> None:
    report = check_records([Record("p", "MKVLEAILQPFEQFILQ" * 20)], bundle)
    assert "not_nucleotide" in codes(report)
    assert report.sequences[0].level == "error"


def test_far_too_short_is_an_error(bundle) -> None:
    report = check_records([Record("s", "ACGTACGTAC")], bundle)
    assert "too_short" in codes(report)
    assert report.sequences[0].level == "error"


def test_full_length_gene_is_a_warning(bundle, good) -> None:
    report = check_records([Record("long", good.sequence * 4)], bundle)
    assert "too_long" in codes(report)
    assert report.sequences[0].level == "warning"


def test_reverse_complement_is_detected(bundle, good) -> None:
    report = check_records([Record("rc", reverse_complement(good.sequence))], bundle)
    assert "wrong_strand" in codes(report)


def test_auto_orient_flips_the_sequence(bundle, good) -> None:
    record = Record("rc", reverse_complement(good.sequence))
    report = check_records([record], bundle, auto_orient=True)
    assert record.sequence == good.sequence
    assert report.sequences[0].reverse_complemented
    assert "oriented" in codes(report)


def test_homopolymer_is_rejected(bundle) -> None:
    report = check_records([Record("poly", "A" * 400)], bundle)
    assert "low_complexity" in codes(report)


def test_ambiguous_bases(bundle, good) -> None:
    half = len(good.sequence) // 2
    mixed = good.sequence[:half] + "N" * (len(good.sequence) - half)
    assert "too_ambiguous" in codes(check_records([Record("n", mixed)], bundle))

    few = good.sequence[:-12] + "N" * 12  # just under 3%
    assert "ambiguous" in codes(check_records([Record("n", few)], bundle))


def test_duplicates_are_noted(bundle, good) -> None:
    report = check_records(
        [Record("a", good.sequence), Record("b", good.sequence)], bundle
    )
    assert "duplicate" in codes(report, 1)
    assert report.sequences[1].level == "note"


def test_batch_level_warning_when_everything_is_flipped(bundle) -> None:
    records = [
        Record(r.label, reverse_complement(r.sequence)) for r in read_fasta(EXAMPLE)[:4]
    ]
    report = check_records(records, bundle)
    assert any(i.code == "batch_strand" for i in report.global_issues)


def test_empty_input(bundle) -> None:
    report = check_records([], bundle)
    assert not report.passed
    assert any(i.code == "no_input" for i in report.global_issues)


def test_strict_drops_failing_sequences() -> None:
    from plasmidperm.predict import predict_records

    records = read_fasta(EXAMPLE)
    loose = predict_records(records, plasmids=["pB10"])
    strict = predict_records(records, plasmids=["pB10"], strict=True)
    assert len(strict.rows) < len(loose.rows)
    assert all(row["qc_status"] != "error" for row in strict.rows)


def test_flagged_sequences_lose_confidence() -> None:
    from plasmidperm.predict import predict_records

    rows = {r["tag"]: r for r in predict_records(read_fasta(EXAMPLE), plasmids=["pB10"]).rows}
    assert rows["seq6"]["qc_status"] == "error"
    assert rows["seq6"]["confidence"] < rows["seq1"]["confidence"]


def test_qc_can_be_turned_off() -> None:
    from plasmidperm.predict import predict_records

    table = predict_records(read_fasta(EXAMPLE), plasmids=["pB10"], run_qc=False)
    assert table.qc is None
    assert all(row["qc_status"] == "unchecked" for row in table.rows)
