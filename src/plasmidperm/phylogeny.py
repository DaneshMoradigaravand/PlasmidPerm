"""Optional UPGMA tree over the binarised k-mer profiles.

Same idea as v1 -- encode each sequence's k-mer presence/absence pattern as a
two-letter alignment and build a UPGMA tree from the identity distances -- but
without Biopython: the distance matrix is a NumPy operation and the Newick
string is assembled directly, so the tree is available in the GUI and in the
frozen macOS app without an extra dependency.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np

__all__ = ["binary_profiles", "identity_matrix", "upgma_newick", "build_tree"]


def binary_profiles(X: np.ndarray) -> np.ndarray:
    """Presence/absence of each k-mer, as booleans."""
    return np.asarray(X) > 0


def identity_matrix(B: np.ndarray) -> np.ndarray:
    """Pairwise identity distance: the share of positions that differ.

    Computed as two matrix products rather than an ``n x n x m`` comparison,
    which would need gigabytes for a few thousand sequences.
    """
    B = np.asarray(B, dtype=bool)
    n, m = B.shape
    if m == 0:
        return np.zeros((n, n))
    present = B.astype(np.float32)
    absent = 1.0 - present
    diff = present @ absent.T + absent @ present.T
    np.fill_diagonal(diff, 0.0)
    return diff / m


def upgma_newick(D: np.ndarray, labels: Sequence[str]) -> str:
    """Build a UPGMA tree and return it in Newick format."""
    n = len(labels)
    if n == 0:
        raise ValueError("cannot build a tree from zero sequences")
    if n == 1:
        return f"({_escape(labels[0])}:0.0);"

    # Clusters are kept in dictionaries keyed by an ever-increasing id, so the
    # distance table only ever holds the active clusters.
    dist = {
        (i, j): float(D[i, j]) for i in range(n) for j in range(n) if i < j
    }
    name = {i: _escape(label) for i, label in enumerate(labels)}
    height = {i: 0.0 for i in range(n)}
    size = {i: 1 for i in range(n)}
    active = set(range(n))
    next_id = n

    def get(a: int, b: int) -> float:
        return dist[(a, b)] if a < b else dist[(b, a)]

    while len(active) > 1:
        a, b = min(
            ((x, y) for x in active for y in active if x < y),
            key=lambda pair: get(*pair),
        )
        h = get(a, b) / 2.0
        new = next_id
        next_id += 1
        name[new] = (
            f"({name[a]}:{max(h - height[a], 0.0):.6f},"
            f"{name[b]}:{max(h - height[b], 0.0):.6f})"
        )
        height[new] = h
        size[new] = size[a] + size[b]
        for c in active - {a, b}:
            # Weighted average of the merged rows: the UPGMA update rule.
            merged = (get(a, c) * size[a] + get(b, c) * size[b]) / size[new]
            dist[(min(c, new), max(c, new))] = merged
        active = (active - {a, b}) | {new}

    return name[active.pop()] + ";"


#: Building the tree is quadratic in the number of sequences and the Newick
#: string stops being readable long before that becomes the limit.
MAX_TREE_SEQUENCES = 500


def build_tree(X: np.ndarray, labels: Sequence[str]) -> str:
    """Convenience: design matrix and labels in, Newick string out."""
    if len(labels) > MAX_TREE_SEQUENCES:
        raise ValueError(
            f"refusing to build a tree for {len(labels)} sequences; the UPGMA "
            f"step is quadratic and the limit is {MAX_TREE_SEQUENCES}. Predict "
            "without the tree, or build one from an alignment instead."
        )
    return upgma_newick(identity_matrix(binary_profiles(X)), labels)


def _escape(label: str) -> str:
    bad = set(" ,:;()[]'")
    if any(c in bad for c in label):
        return "'" + label.replace("'", "''") + "'"
    return label
