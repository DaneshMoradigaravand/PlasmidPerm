"""UPGMA tree construction over binarised k-mer profiles."""

from __future__ import annotations

import re

import numpy as np

from plasmidperm.phylogeny import binary_profiles, build_tree, identity_matrix, upgma_newick


def test_identity_matrix_counts_differing_positions() -> None:
    B = np.array([[1, 1, 0, 0], [1, 1, 0, 1], [0, 0, 1, 1]], dtype=bool)
    D = identity_matrix(B)
    assert D[0, 0] == 0.0
    assert D[0, 1] == 0.25  # one of four positions differs
    assert D[0, 2] == 1.0
    np.testing.assert_allclose(D, D.T)


def test_binary_profiles_are_presence_absence() -> None:
    X = np.array([[0, 3, 0], [2, 0, 1]])
    np.testing.assert_array_equal(
        binary_profiles(X), np.array([[False, True, False], [True, False, True]])
    )


def test_upgma_joins_the_closest_pair_first() -> None:
    # a and b are close; c is far from both.
    D = np.array([[0.0, 0.1, 0.8], [0.1, 0.0, 0.8], [0.8, 0.8, 0.0]])
    newick = upgma_newick(D, ["a", "b", "c"])
    assert newick.endswith(";")
    # a and b must share the inner clade.
    inner = re.search(r"\(([^()]*)\)", newick).group(1)
    assert "a" in inner and "b" in inner and "c" not in inner


def test_single_and_pair() -> None:
    assert upgma_newick(np.zeros((1, 1)), ["only"]) == "(only:0.0);"
    pair = upgma_newick(np.array([[0.0, 0.4], [0.4, 0.0]]), ["a", "b"])
    assert pair.count(":") == 2


def test_labels_with_spaces_are_quoted() -> None:
    newick = upgma_newick(np.array([[0.0, 0.2], [0.2, 0.0]]), ["a b", "c:d"])
    assert "'a b'" in newick and "'c:d'" in newick


def test_build_tree_from_counts() -> None:
    X = np.array([[1, 0, 2, 0], [1, 0, 1, 0], [0, 3, 0, 1]])
    newick = build_tree(X, ["x", "y", "z"])
    assert newick.count(",") == 2 and newick.endswith(";")
