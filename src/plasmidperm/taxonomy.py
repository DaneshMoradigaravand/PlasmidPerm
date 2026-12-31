"""Nearest-neighbour taxonomic assignment and novelty scoring."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .models import RANKS, ModelBundle, cache_dir

__all__ = ["TaxonomyResult", "assign_taxonomy", "rank_index"]

# Nearest-neighbour distance distribution of each training set, kept in memory
# for the life of the process and on disk between runs.
_NN_CACHE: dict[str, np.ndarray] = {}


def rank_index(rank: str) -> int:
    try:
        return RANKS.index(rank)
    except ValueError:  # pragma: no cover - guarded by the CLI choices
        raise ValueError(f"unknown rank {rank!r}; choose from {', '.join(RANKS)}")


@dataclass
class TaxonomyResult:
    """Per-sequence taxonomic assignment with a measure of how safe it is."""

    lineage: list[list[str]]  # [n_sequences][6] full lineage of the neighbour
    distance: np.ndarray  # Euclidean distance to the nearest profile
    agreement: np.ndarray  # share of the k nearest neighbours that agree
    novelty_percentile: np.ndarray  # where the distance falls in the training NN distribution


def _pairwise_sq_distances(X: np.ndarray, P: np.ndarray) -> np.ndarray:
    """Squared Euclidean distances between every row of ``X`` and of ``P``."""
    x2 = np.einsum("ij,ij->i", X, X)[:, None]
    p2 = np.einsum("ij,ij->i", P, P)[None, :]
    d2 = x2 + p2 - 2.0 * (X @ P.T)
    return np.maximum(d2, 0.0)


def _training_nn_distances(bundle: ModelBundle) -> np.ndarray:
    """Nearest-neighbour distance of each training profile to the others.

    This gives the yardstick for novelty: a query whose nearest training
    profile is further away than almost every training profile's own nearest
    neighbour is outside the region the model was fitted on.
    """
    cached = _NN_CACHE.get(bundle.plasmid)
    if cached is not None:
        return cached

    path = cache_dir() / f"nn_distances_{bundle.plasmid}.npy"
    if path.exists():
        try:
            nn = np.load(path)
            if len(nn) == len(bundle.profiles):
                _NN_CACHE[bundle.plasmid] = nn
                return nn
        except Exception:  # corrupt cache -- recompute below
            pass

    P = bundle.profiles.astype(np.float64)
    d2 = _pairwise_sq_distances(P, P)
    np.fill_diagonal(d2, np.inf)
    nn = np.sqrt(d2.min(axis=1))
    _NN_CACHE[bundle.plasmid] = nn
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        np.save(path, nn)
    except OSError:
        pass
    return nn


def assign_taxonomy(
    X: np.ndarray, bundle: ModelBundle, k: int = 10
) -> TaxonomyResult:
    """Assign taxonomy for a whole batch at once.

    v1 recomputed the distance to all ~2000 reference profiles in a Python loop,
    re-reading the 4 MB profile table from disk for every single sequence.  Here
    the distances are one matrix product.
    """
    X = np.asarray(X, dtype=np.float64)
    P = bundle.profiles.astype(np.float64)
    d2 = _pairwise_sq_distances(X, P)
    nearest = np.argmin(d2, axis=1)
    distance = np.sqrt(d2[np.arange(len(X)), nearest])

    k = int(min(k, P.shape[0]))
    knn = np.argpartition(d2, k - 1, axis=1)[:, :k]

    lineage: list[list[str]] = []
    agreement = np.zeros(len(X))
    genus_col = len(RANKS) - 1
    for i in range(len(X)):
        row = bundle.taxa[nearest[i]]
        lineage.append([_clean(v) for v in row])
        labels = [_clean(v) for v in bundle.taxa[knn[i], genus_col]]
        target = lineage[-1][genus_col]
        agreement[i] = (
            sum(1 for lab in labels if lab == target) / k if target != "NA" else 0.0
        )

    train_nn = _training_nn_distances(bundle)
    novelty = (
        np.searchsorted(np.sort(train_nn), distance, side="right")
        / len(train_nn)
        * 100.0
    )
    return TaxonomyResult(
        lineage=lineage,
        distance=distance,
        agreement=agreement,
        novelty_percentile=novelty,
    )


def _clean(value) -> str:
    if value is None:
        return "NA"
    text = str(value).strip()
    return text if text and text.lower() not in {"nan", "none"} else "NA"
