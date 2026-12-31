"""High-level batch prediction with uncertainty quantification.

What v2 adds over the single number v1 reported:

``permissiveness``
    the forest's point estimate -- identical to v1's prediction.
``sd`` / ``se`` / ``ci_low`` / ``ci_high``
    the spread of the individual trees' predictions.  A random forest is an
    ensemble of decorrelated trees fitted to bootstrap resamples, so the
    dispersion of their outputs measures how much the answer depends on which
    resample of the training data you happened to look at.  ``sd`` is that
    dispersion and ``ci_low``/``ci_high`` its central quantile interval -- read
    them as "how consistently do the trees agree about this sequence".  ``se``
    is ``sd / sqrt(n_trees)``, the much smaller uncertainty of the *averaged*
    estimate itself; quoting ``se`` where ``sd`` belongs is the usual way to
    make a forest look more certain than it is.
``percentile`` / ``percentile_low`` / ``percentile_high``
    v1's "greater than % of the baseline population" statistic, now with the
    same interval mapped through the baseline distribution -- which is the form
    a user can actually act on, because the point value alone hides that two
    sequences with the same percentile can have very different certainty.
``confidence``
    a single 0-1 summary combining tree agreement, taxonomic novelty and
    sequence quality, for sorting a large batch by trustworthiness.
``closest_<rank>`` / ``taxonomic_distance`` / ``taxonomic_agreement``
    the nearest reference profile's lineage, how far away it is, and how many
    of its ten nearest neighbours carry the same genus.
``novelty_percentile``
    where that distance falls within the training set's own
    nearest-neighbour distance distribution; above ~95 the sequence is unlike
    anything the model was trained on and the prediction should not be trusted.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

import numpy as np

from .features import kmer_matrix
from .models import PLASMIDS, RANKS, load_bundle
from .qc import QCReport, check_records
from .sequences import Record
from .taxonomy import assign_taxonomy

__all__ = ["PredictionTable", "predict_records", "predict_sequences"]

#: Width of the reported interval over trees.
DEFAULT_INTERVAL = 0.95


@dataclass
class PredictionTable:
    """Tidy predictions plus the per-tree matrix they were derived from."""

    rows: list[dict]
    per_tree: dict[str, np.ndarray]  # plasmid -> (n_sequences, n_trees)
    warnings: dict[str, list[str]]  # sequence label -> QC messages
    qc: QCReport | None = None  # the pre-flight input check

    def to_dataframe(self):
        import pandas as pd

        return pd.DataFrame(self.rows)


def _percentile_of(values: np.ndarray, baseline: np.ndarray) -> np.ndarray:
    """Share of the baseline population below each value, in percent.

    Matches v1's ``significance`` (a strict ``>`` comparison against the
    training-set values) but vectorised over the batch.
    """
    order = np.sort(baseline)
    return np.searchsorted(order, values, side="left") / len(order) * 100.0


def _confidence(
    rel_spread: np.ndarray,
    agreement: np.ndarray,
    novelty: np.ndarray,
    qc_penalty: np.ndarray,
) -> np.ndarray:
    """Combine the evidence into one 0-1 score.

    Each term is a soft penalty rather than a threshold, so the score degrades
    gradually and keeps its ordering useful across a large batch:

    * ``spread``  -- 1 when the trees agree, falling off as the relative
      interval width grows past a factor of one;
    * ``taxon``   -- the share of the ten nearest reference profiles that agree
      on the genus;
    * ``domain``  -- 1 inside the training distribution, falling to 0 as the
      novelty percentile approaches 100.
    """
    spread = 1.0 / (1.0 + np.clip(rel_spread, 0.0, None))
    taxon = 0.5 + 0.5 * np.clip(agreement, 0.0, 1.0)
    domain = np.clip((100.0 - novelty) / 5.0, 0.0, 1.0)
    return np.clip(spread * taxon * domain * (1.0 - qc_penalty), 0.0, 1.0)


def predict_records(
    records: Sequence[Record],
    plasmids: Iterable[str] = PLASMIDS,
    rank: str = "Order",
    interval: float = DEFAULT_INTERVAL,
    data_root: str | None = None,
    progress=None,
    run_qc: bool = True,
    auto_orient: bool = False,
    strict: bool = False,
) -> PredictionTable:
    """Score a batch of sequences against one or more plasmids.

    ``progress`` is an optional callable ``(done, total, message)`` used by the
    GUI and the CLI to report where they are; v1 instead displayed a fake
    progress bar that slept for one second per sequence.

    Unless ``run_qc`` is off, the input is checked first (see
    :mod:`plasmidperm.qc`): sequences that are not the kind of data the model
    was trained on are flagged in the ``qc_status`` and ``qc`` columns, their
    confidence is reduced, and with ``strict`` they are dropped before any
    prediction is made.  ``auto_orient`` reverse-complements reads whose
    conserved 16S motifs are only found on the opposite strand.
    """
    plasmids = [p for p in plasmids]
    for plasmid in plasmids:
        if plasmid not in PLASMIDS:
            raise ValueError(f"unknown plasmid {plasmid!r}")
    if rank not in RANKS:
        raise ValueError(f"unknown rank {rank!r}")
    if not records:
        return PredictionTable(rows=[], per_tree={}, warnings={})

    report: QCReport | None = None
    if run_qc:
        reference = load_bundle(plasmids[0], data_root)
        report = check_records(list(records), reference, auto_orient=auto_orient)
        status = {s.label: s for s in report.sequences}
        if strict:
            records = [r for r in records if status[r.label].level != "error"]
            if not records:
                return PredictionTable(rows=[], per_tree={}, warnings={}, qc=report)
            status = {r.label: status[r.label] for r in records}
    else:
        status = {}

    sequences = [rec.sequence for rec in records]
    qc = {
        rec.label: [i.message for i in status[rec.label].issues]
        if rec.label in status
        else list(rec.warnings)
        for rec in records
    }
    # A sequence the checks are unhappy about should not come back looking
    # confident, however tightly the trees happen to agree about it.
    qc_penalty = np.array(
        [
            {"error": 0.75, "warning": 0.35, "note": 0.0, "ok": 0.0}.get(
                status[rec.label].level if rec.label in status else "ok", 0.0
            )
            for rec in records
        ],
        dtype=np.float64,
    )

    lo_q, hi_q = (1.0 - interval) / 2.0 * 100.0, (1.0 + interval) / 2.0 * 100.0
    rows: list[dict] = []
    per_tree: dict[str, np.ndarray] = {}
    total = len(plasmids)

    for step, plasmid in enumerate(plasmids):
        if progress:
            progress(step, total, f"loading the {plasmid} model")
        bundle = load_bundle(plasmid, data_root)

        X = kmer_matrix(sequences, bundle.vocabulary)
        if progress:
            progress(step, total, f"predicting {len(records)} sequences for {plasmid}")
        trees = bundle.forest.predict_per_tree(X)
        per_tree[plasmid] = trees

        point = trees.mean(axis=1)
        sd = trees.std(axis=1, ddof=1)
        se = sd / np.sqrt(trees.shape[1])
        ci_low = np.percentile(trees, lo_q, axis=1)
        ci_high = np.percentile(trees, hi_q, axis=1)

        pct = _percentile_of(point, bundle.baseline)
        pct_low = _percentile_of(ci_low, bundle.baseline)
        pct_high = _percentile_of(ci_high, bundle.baseline)

        tax = assign_taxonomy(X, bundle)
        denom = np.where(np.abs(point) > 1e-12, np.abs(point), np.nan)
        rel_spread = np.nan_to_num((ci_high - ci_low) / denom, nan=1.0, posinf=1.0)
        confidence = _confidence(
            rel_spread, tax.agreement, tax.novelty_percentile, qc_penalty
        )

        for i, rec in enumerate(records):
            row = {
                "tag": rec.label,
                "plasmid": plasmid,
                "length": rec.length,
                "permissiveness": round(float(point[i]), 6),
                "sd": round(float(sd[i]), 6),
                "se": round(float(se[i]), 6),
                "ci_low": round(float(ci_low[i]), 6),
                "ci_high": round(float(ci_high[i]), 6),
                "percentile": round(float(pct[i]), 1),
                "percentile_low": round(float(pct_low[i]), 1),
                "percentile_high": round(float(pct_high[i]), 1),
                "confidence": round(float(confidence[i]), 3),
                f"closest_{rank}": tax.lineage[i][RANKS.index(rank)],
                "taxonomic_distance": round(float(tax.distance[i]), 3),
                "taxonomic_agreement": round(float(tax.agreement[i]), 2),
                "novelty_percentile": round(float(tax.novelty_percentile[i]), 1),
                "n_trees": bundle.forest.n_estimators,
                "qc_status": status[rec.label].level if rec.label in status else "unchecked",
                "qc": "; ".join(qc[rec.label]),
                "sequence": rec.sequence,
            }
            for j, name in enumerate(RANKS):
                row[f"lineage_{name}"] = tax.lineage[i][j]
            rows.append(row)
        if progress:
            progress(step + 1, total, f"finished {plasmid}")

    return PredictionTable(rows=rows, per_tree=per_tree, warnings=qc, qc=report)


def predict_sequences(
    sequences: Sequence[str],
    labels: Sequence[str] | None = None,
    **kwargs,
) -> PredictionTable:
    """Convenience wrapper for use from a notebook or another package."""
    from .sequences import normalise

    labels = labels or [f"seq{i + 1}" for i in range(len(sequences))]
    records = []
    for label, seq in zip(labels, sequences):
        clean, warns = normalise(seq)
        records.append(Record(label=label, sequence=clean, warnings=warns))
    return predict_records(records, **kwargs)
