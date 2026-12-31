"""The portable forest reader must agree with the scikit-learn it replaced.

``tests/data/sklearn_0_23_1_reference.json`` was produced by loading the v1
pickles with scikit-learn 0.23.1 (the release that wrote them) on Python 3.8 and
recording both the forest's predictions and the per-tree standard deviations.
If this test fails, the portable reader has drifted away from the published
model and the v2 numbers can no longer be compared with the paper.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from plasmidperm.features import kmer_matrix
from plasmidperm.models import PLASMIDS, load_bundle
from plasmidperm.sequences import read_fasta

REFERENCE = Path(__file__).parent / "data" / "sklearn_0_23_1_reference.json"
EXAMPLE = Path(__file__).parents[1] / "examples" / "example_input.fasta"


@pytest.fixture(scope="module")
def reference() -> dict:
    return json.loads(REFERENCE.read_text())["plasmids"]


@pytest.mark.parametrize("plasmid", PLASMIDS)
def test_matches_original_sklearn(plasmid: str, reference: dict) -> None:
    records = read_fasta(EXAMPLE)
    bundle = load_bundle(plasmid)
    X = kmer_matrix([r.sequence for r in records], bundle.vocabulary)
    trees = bundle.forest.predict_per_tree(X)

    expected = reference[plasmid]
    assert [r.label for r in records] == expected["labels"]
    np.testing.assert_allclose(trees.mean(axis=1), expected["pred"], atol=1e-9)
    np.testing.assert_allclose(trees.std(axis=1), expected["tree_std"], atol=1e-9)


@pytest.mark.parametrize("plasmid", PLASMIDS)
def test_forest_shape(plasmid: str) -> None:
    bundle = load_bundle(plasmid)
    assert bundle.forest.n_estimators == 100
    assert bundle.forest.n_features == len(bundle.vocabulary)
    assert bundle.profiles.shape[1] == bundle.forest.n_features
    # Row i of the profile table must describe the same organism as row i of
    # the taxonomy table.
    assert len(bundle.profiles) == len(bundle.taxa)


def test_predict_matches_per_tree_mean() -> None:
    bundle = load_bundle("RP4")
    X = np.zeros((3, bundle.forest.n_features), dtype=np.int32)
    X[1, :10] = 2
    np.testing.assert_allclose(
        bundle.forest.predict(X), bundle.forest.predict_per_tree(X).mean(axis=1)
    )


def test_npz_roundtrip(tmp_path: Path) -> None:
    from plasmidperm.forest import Forest

    bundle = load_bundle("RP4")
    path = tmp_path / "rp4.npz"
    bundle.forest.save(path)
    restored = Forest.load_npz(path)

    X = np.random.default_rng(0).integers(0, 4, size=(5, bundle.forest.n_features))
    np.testing.assert_allclose(bundle.forest.predict(X), restored.predict(X))


def test_refuses_arbitrary_imports(tmp_path: Path) -> None:
    """A model file must not be able to import anything it likes."""
    import pickle

    from plasmidperm.forest import load_legacy_pickle

    path = tmp_path / "evil.pkl"
    path.write_bytes(pickle.dumps({"cmd": __import__("os").getcwd}))
    with pytest.raises(pickle.UnpicklingError):
        load_legacy_pickle(path)
