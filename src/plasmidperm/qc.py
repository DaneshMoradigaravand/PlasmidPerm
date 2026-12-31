"""Pre-flight quality control on the input sequences.

The model will happily return a confident-looking number for a protein
sequence, a reverse-complemented read or a full-length 16S gene -- none of
which it was trained on.  These checks run *before* prediction and say plainly
whether the input is the kind of data the model expects.

Each check produces an :class:`Issue` at one of three levels:

``error``
    the sequence should not be predicted from at all;
``warning``
    it can be predicted from, but the answer is likely to be unreliable;
``note``
    something was cleaned up or is worth knowing.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .models import ModelBundle
from .sequences import Record

__all__ = ["Issue", "SequenceReport", "QCReport", "check_records", "reverse_complement"]

#: Conserved regions of the bacterial 16S rRNA gene that fall inside the
#: V3-V4 window the models were trained on.  Finding at least one is good
#: evidence that the input really is a 16S amplicon; finding them only on the
#: opposite strand means the read is reverse-complemented.
_16S_MOTIFS = (
    "GTGCCAGCAGCCGCGGTAA",  # 515F region, start of V4
    "GGATTAGATACCC",  # 806R region
    "AAACTCAAAGGAATTGACGG",  # 926F region
    "CCTACGGGAGGCAGCAG",  # 341F region, start of V3
    "ATTAGATACCCTGGTAGTCC",
)

#: Letters that occur in proteins but never in nucleotide IUPAC codes.
_PROTEIN_ONLY = set("EFILPQXZJO")

_COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


@dataclass
class Issue:
    level: str  # "error", "warning" or "note"
    code: str
    message: str


@dataclass
class SequenceReport:
    label: str
    length: int
    issues: list[Issue] = field(default_factory=list)
    reverse_complemented: bool = False

    @property
    def level(self) -> str:
        for level in ("error", "warning", "note"):
            if any(issue.level == level for issue in self.issues):
                return level
        return "ok"

    @property
    def summary(self) -> str:
        return "; ".join(issue.message for issue in self.issues) or "looks fine"


@dataclass
class QCReport:
    sequences: list[SequenceReport]
    global_issues: list[Issue] = field(default_factory=list)
    expected_length: tuple[int, int] = (0, 0)

    @property
    def n_error(self) -> int:
        return sum(1 for s in self.sequences if s.level == "error")

    @property
    def n_warning(self) -> int:
        return sum(1 for s in self.sequences if s.level == "warning")

    @property
    def n_ok(self) -> int:
        return sum(1 for s in self.sequences if s.level in ("ok", "note"))

    @property
    def passed(self) -> bool:
        """True when at least one sequence is worth predicting from."""
        return self.n_ok + self.n_warning > 0

    def to_rows(self) -> list[dict]:
        return [
            {
                "tag": s.label,
                "length": s.length,
                "status": s.level,
                "reverse_complemented": s.reverse_complemented,
                "issues": s.summary,
            }
            for s in self.sequences
        ]

    def to_text(self) -> str:
        lines = [
            f"input quality: {self.n_ok} ok, {self.n_warning} with warnings, "
            f"{self.n_error} unusable"
        ]
        for issue in self.global_issues:
            lines.append(f"  [{issue.level}] {issue.message}")
        for s in self.sequences:
            if s.level not in ("ok", "note"):
                lines.append(f"  [{s.level}] {s.label}: {s.summary}")
        return "\n".join(lines)


def expected_length_range(bundle: ModelBundle) -> tuple[int, int]:
    """Length range the model was trained on, derived from its own profiles.

    The k-mer vocabulary covers every 5-mer, so a profile's counts sum to
    roughly the sequence length; the training profiles therefore carry the
    length distribution of the training data with them.
    """
    totals = bundle.profiles.sum(axis=1)
    low = float(np.percentile(totals, 1))
    high = float(totals.max())
    return int(round(low * 0.8)), int(round(high * 1.2))


def check_records(
    records: list[Record],
    bundle: ModelBundle | None = None,
    auto_orient: bool = False,
) -> QCReport:
    """Check a batch of parsed records before any prediction is attempted.

    With ``auto_orient`` the records whose 16S motifs are only found on the
    opposite strand are reverse-complemented in place and marked, rather than
    merely flagged.
    """
    bounds = expected_length_range(bundle) if bundle is not None else (150, 600)
    reports: list[SequenceReport] = []
    global_issues: list[Issue] = []
    seen: dict[str, str] = {}

    for record in records:
        issues: list[Issue] = []
        seq = record.sequence
        flipped = False

        for message in record.warnings:
            issues.append(Issue("note", "cleaned", message))

        if not seq:
            issues.append(Issue("error", "empty", "the record has no sequence"))
            reports.append(SequenceReport(record.label, 0, issues))
            continue

        # 1. alphabet -- is this nucleotide data at all?
        protein_like = sum(1 for c in seq if c in _PROTEIN_ONLY)
        if protein_like / len(seq) > 0.05:
            issues.append(
                Issue(
                    "error",
                    "not_nucleotide",
                    "the sequence contains amino-acid letters: this does not "
                    "look like DNA",
                )
            )

        acgt = sum(1 for c in seq if c in "ACGT")
        ambiguous_fraction = 1.0 - acgt / len(seq)
        if ambiguous_fraction > 0.2:
            issues.append(
                Issue(
                    "error",
                    "too_ambiguous",
                    f"{ambiguous_fraction:.0%} of the bases are ambiguous",
                )
            )
        elif ambiguous_fraction > 0.02:
            issues.append(
                Issue(
                    "warning",
                    "ambiguous",
                    f"{ambiguous_fraction:.1%} ambiguous bases; k-mers spanning "
                    "them cannot match",
                )
            )

        # 2. length -- is it in the range the model was fitted on?
        low, high = bounds
        if len(seq) < low:
            issues.append(
                Issue(
                    "error" if len(seq) < low / 2 else "warning",
                    "too_short",
                    f"{len(seq)} bp is shorter than the training data "
                    f"({low}-{high} bp)",
                )
            )
        elif len(seq) > high:
            issues.append(
                Issue(
                    "warning",
                    "too_long",
                    f"{len(seq)} bp is longer than any training sequence "
                    f"({low}-{high} bp); the model expects a partial 16S "
                    "amplicon, not a full-length gene or an assembly",
                )
            )

        # 3. orientation and identity -- does it look like 16S?
        forward = any(motif in seq for motif in _16S_MOTIFS)
        reverse = any(motif in reverse_complement(seq) for motif in _16S_MOTIFS)
        if reverse and not forward:
            if auto_orient:
                record.sequence = reverse_complement(seq)
                seq = record.sequence
                flipped = True
                issues.append(
                    Issue(
                        "note",
                        "oriented",
                        "reverse-complemented: its conserved 16S motifs were on "
                        "the opposite strand",
                    )
                )
            else:
                issues.append(
                    Issue(
                        "warning",
                        "wrong_strand",
                        "conserved 16S motifs are only found on the opposite "
                        "strand: the read looks reverse-complemented, and the "
                        "model has no notion of strand",
                    )
                )
        elif not forward and not reverse:
            issues.append(
                Issue(
                    "warning",
                    "not_16s",
                    "no conserved 16S rRNA motif found; check that this is a "
                    "16S amplicon covering V3-V4",
                )
            )

        # 4. low complexity -- homopolymers and adapters score as nothing useful
        if len(set(seq)) < 3:
            issues.append(
                Issue("error", "low_complexity", "fewer than three distinct bases")
            )
        else:
            most_common = max(seq.count(base) for base in "ACGT") / len(seq)
            if most_common > 0.6:
                issues.append(
                    Issue(
                        "warning",
                        "low_complexity",
                        f"{most_common:.0%} of the sequence is a single base",
                    )
                )

        # 5. duplicates
        if seq in seen:
            issues.append(
                Issue(
                    "note",
                    "duplicate",
                    f"identical to {seen[seq]}; both will get the same prediction",
                )
            )
        else:
            seen[seq] = record.label

        reports.append(
            SequenceReport(record.label, len(seq), issues, reverse_complemented=flipped)
        )

    if not records:
        global_issues.append(
            Issue("error", "no_input", "no sequences were found in the input")
        )
    else:
        off_strand = sum(
            1 for r in reports if any(i.code in ("wrong_strand", "oriented") for i in r.issues)
        )
        if off_strand > len(records) / 2:
            global_issues.append(
                Issue(
                    "warning",
                    "batch_strand",
                    f"{off_strand} of {len(records)} sequences look "
                    "reverse-complemented; consider orienting the whole file",
                )
            )
        not_16s = sum(1 for r in reports if any(i.code == "not_16s" for i in r.issues))
        if not_16s == len(records):
            global_issues.append(
                Issue(
                    "warning",
                    "batch_not_16s",
                    "no sequence carries a conserved 16S motif; this input may "
                    "not be 16S rRNA data at all",
                )
            )

    return QCReport(
        sequences=reports, global_issues=global_issues, expected_length=bounds
    )
