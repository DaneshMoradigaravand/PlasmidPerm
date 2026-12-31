"""k-mer featurisation.

The published model counts, for each k-mer in a fixed vocabulary, its
*non-overlapping* occurrences in the sequence -- the behaviour of Python's
``str.count``.  The training code in ``SupplementalFiles/Training_Code.ipynb``
uses exactly the same call, so v2 keeps it: changing to a sliding-window count
would silently shift the features of every self-overlapping k-mer (``AAAAA`` and
friends) away from what the forest was trained on.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np

__all__ = ["kmer_matrix", "kmer_vector"]


def kmer_vector(sequence: str, vocabulary: Sequence[str]) -> np.ndarray:
    """Count every vocabulary k-mer in one sequence."""
    return np.fromiter(
        (sequence.count(kmer) for kmer in vocabulary),
        dtype=np.int32,
        count=len(vocabulary),
    )


def kmer_matrix(sequences: Sequence[str], vocabulary: Sequence[str]) -> np.ndarray:
    """Build the ``(n_sequences, n_kmers)`` design matrix for a batch.

    v1 rebuilt this one sequence at a time inside the prediction loop and
    reloaded the model for each row; here the whole batch is assembled once.
    """
    X = np.empty((len(sequences), len(vocabulary)), dtype=np.int32)
    for i, seq in enumerate(sequences):
        X[i] = kmer_vector(seq, vocabulary)
    return X
