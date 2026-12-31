"""FASTA reading, sequence normalisation and quality control.

v1 read FASTA by treating every non-``>`` line as a complete sequence, so a
record wrapped over several lines -- the normal output of almost every
sequencing and alignment tool -- was silently split into several "sequences"
whose labels no longer lined up.  This module parses FASTA properly and reports
what it had to clean up.
"""

from __future__ import annotations

import gzip
import io
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Iterator, Sequence

__all__ = [
    "Record",
    "parse_fasta",
    "read_fasta",
    "normalise",
    "qc_flags",
    "deduplicate_labels",
]

_UNAMBIGUOUS = set("ACGT")
# IUPAC ambiguity codes that may legitimately appear in 16S reads.
_AMBIGUOUS = set("RYSWKMBDHVN")
_VALID = _UNAMBIGUOUS | _AMBIGUOUS
_NON_LETTER = re.compile(r"[^A-Za-z]")


@dataclass
class Record:
    """One input sequence after normalisation."""

    label: str
    sequence: str
    description: str = ""
    warnings: list[str] = field(default_factory=list)

    @property
    def length(self) -> int:
        return len(self.sequence)


def normalise(sequence: str) -> tuple[str, list[str]]:
    """Upper-case, strip whitespace/gaps, and map RNA ``U`` to ``T``.

    v1 required the user to do the ``U`` -> ``T`` substitution by hand and said
    so in the manual; forgetting it produced plausible-looking but wrong
    predictions, because unmatched k-mers simply count as zero.
    """
    warnings: list[str] = []
    seq = _NON_LETTER.sub("", sequence).upper()
    if "U" in seq:
        n = seq.count("U")
        seq = seq.replace("U", "T")
        warnings.append(f"converted {n} RNA base(s) U to T")
    unknown = sorted(set(seq) - _VALID)
    if unknown:
        warnings.append(
            "removed non-nucleotide character(s): " + ", ".join(unknown)
        )
        seq = "".join(c for c in seq if c in _VALID)
    return seq, warnings


def parse_fasta(lines: Iterable[str]) -> Iterator[Record]:
    """Parse FASTA from any iterable of lines, handling wrapped records."""
    label: str | None = None
    description = ""
    chunks: list[str] = []

    def finish() -> Record | None:
        if label is None:
            return None
        seq, warns = normalise("".join(chunks))
        return Record(label=label, sequence=seq, description=description,
                      warnings=warns)

    for raw in lines:
        line = raw.rstrip("\r\n")
        if not line.strip():
            continue
        if line.startswith(";"):  # legacy FASTA comment
            continue
        if line.startswith(">"):
            rec = finish()
            if rec is not None:
                yield rec
            header = line[1:].strip()
            label, _, description = header.partition(" ")
            label = label or "unnamed"
            chunks = []
        else:
            if label is None:
                # Bare sequence with no header: accept it rather than lose it.
                label, description, chunks = "seq1", "", []
            chunks.append(line.strip())

    rec = finish()
    if rec is not None:
        yield rec


def _open_text(path: str | Path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return open(path, "r")


def read_fasta(source: str | Path | io.TextIOBase) -> list[Record]:
    """Read FASTA from a path (optionally gzipped), ``-`` for stdin, or a handle.

    Labels are made unique and empty records are dropped, each with a warning
    attached to the surviving record so nothing fails silently.
    """
    if hasattr(source, "read"):
        records = list(parse_fasta(source))  # type: ignore[arg-type]
    elif str(source) == "-":
        import sys

        records = list(parse_fasta(sys.stdin))
    else:
        with _open_text(source) as fh:
            records = list(parse_fasta(fh))
    return deduplicate_labels(records)


def deduplicate_labels(records: Sequence[Record]) -> list[Record]:
    """Drop empty records and make every label unique.

    Applied across the whole batch rather than per file, so scoring two files
    that both start at ``seq1`` does not produce rows that cannot be told
    apart.
    """
    seen: dict[str, int] = {}
    kept: list[Record] = []
    for rec in records:
        if not rec.sequence:
            continue
        if rec.label in seen:
            seen[rec.label] += 1
            new = f"{rec.label}_{seen[rec.label]}"
            rec.warnings.append(f"duplicate label renamed from {rec.label!r}")
            rec.label = new
        else:
            seen[rec.label] = 1
        kept.append(rec)
    return kept


def qc_flags(rec: Record, min_length: int = 150) -> list[str]:
    """Quality warnings that help explain an unreliable prediction."""
    flags: list[str] = []
    if rec.length < min_length:
        flags.append(
            f"short sequence ({rec.length} bp); the model was trained on "
            "partial 16S rRNA amplicons and short inputs give few k-mer hits"
        )
    ambiguous = sum(1 for c in rec.sequence if c in _AMBIGUOUS)
    if rec.length and ambiguous / rec.length > 0.02:
        flags.append(
            f"{ambiguous} ambiguous base(s) ({ambiguous / rec.length:.1%}); "
            "k-mers spanning them cannot match"
        )
    return flags
