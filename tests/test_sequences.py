"""FASTA parsing, normalisation and QC."""

from __future__ import annotations

import gzip
import io
from pathlib import Path

from plasmidperm.sequences import normalise, parse_fasta, qc_flags, read_fasta

EXAMPLES = Path(__file__).parents[1] / "examples"


def test_wrapped_records_are_one_sequence() -> None:
    """The regression that motivated rewriting the reader.

    v1 treated every non-header line as a whole sequence, so a record wrapped
    at 60 columns became several sequences with mismatched labels.
    """
    flat = read_fasta(EXAMPLES / "example_input.fasta")
    wrapped = read_fasta(EXAMPLES / "example_wrapped.fasta")
    assert len(wrapped) == len(flat) == 7
    assert [r.sequence for r in wrapped] == [r.sequence for r in flat]


def test_rna_is_converted() -> None:
    seq, warnings = normalise("auggcU")
    assert seq == "ATGGCT"
    assert any("U to T" in w for w in warnings)


def test_whitespace_and_gaps_are_stripped() -> None:
    seq, _ = normalise("ACG T\n-AC--G")
    assert seq == "ACGTACG"


def test_unknown_characters_are_dropped_with_a_warning() -> None:
    seq, warnings = normalise("ACGT123XZ")
    assert seq == "ACGT"
    assert any("non-nucleotide" in w for w in warnings)


def test_description_is_kept_and_label_split() -> None:
    (record,) = list(parse_fasta(io.StringIO(">seq1 Escherichia coli\nACGT\n")))
    assert record.label == "seq1"
    assert record.description == "Escherichia coli"


def test_duplicate_labels_are_made_unique() -> None:
    records = list(
        parse_fasta(io.StringIO(">s\nACGT\n>s\nTTTT\n"))
    )
    from plasmidperm.sequences import deduplicate_labels

    labels = [r.label for r in deduplicate_labels(records)]
    assert labels == ["s", "s_2"]


def test_empty_records_are_dropped() -> None:
    records = read_fasta(io.StringIO(">empty\n>real\nACGTACGT\n"))
    assert [r.label for r in records] == ["real"]


def test_gzip_input(tmp_path: Path) -> None:
    path = tmp_path / "in.fasta.gz"
    path.write_bytes(gzip.compress(b">s1\nACGTACGT\n"))
    (record,) = read_fasta(path)
    assert record.sequence == "ACGTACGT"


def test_bare_sequence_without_header() -> None:
    (record,) = read_fasta(io.StringIO("ACGTACGTAA\n"))
    assert record.label == "seq1"


def test_qc_flags_short_and_ambiguous() -> None:
    from plasmidperm.sequences import Record

    assert qc_flags(Record("s", "ACGT" * 10))  # 40 bp is far too short
    long_ambiguous = Record("s", "ACGT" * 50 + "N" * 20)
    assert any("ambiguous" in flag for flag in qc_flags(long_ambiguous))
    assert not qc_flags(Record("s", "ACGT" * 100))
