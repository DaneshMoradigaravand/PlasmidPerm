"""Version-independent random-forest reader and predictor.

PlasmidPerm v1 shipped its models as ``pickle`` dumps of ``scikit-learn``
estimators built with scikit-learn 0.23/0.24.  Those files cannot be loaded by
any modern scikit-learn release: the internal ``sklearn.tree._tree.Tree``
C-extension changed its constructor signature, so ``pickle.load`` raises
``TypeError: __cinit__() takes exactly 4 positional arguments``.

This module reads the *data* out of those pickles without importing
scikit-learn at all, using a restricted unpickler that replaces every
``sklearn.*`` class with an inert placeholder.  The decision-tree node tables
are plain NumPy structured arrays and load natively, so we end up with the full
forest as arrays and can evaluate it ourselves.

Consequences:

* no scikit-learn dependency at run time, and no version lock-in;
* every individual tree can be evaluated, which is what gives v2 its
  per-prediction uncertainty estimates;
* predictions are bit-for-bit identical to scikit-learn's (verified in
  ``tests/test_forest.py`` against values produced by scikit-learn 0.23.1).
"""

from __future__ import annotations

import pickle
from dataclasses import dataclass
from pathlib import Path

import numpy as np

__all__ = ["Forest", "load_forest"]

# scikit-learn marks leaves with TREE_LEAF == -1 in the child columns.
_TREE_LEAF = -1


class _Ghost:
    """Inert stand-in for an arbitrary scikit-learn object."""

    __slots__ = ("_args", "_kwargs", "_state")

    def __init__(self, *args, **kwargs):
        self._args = args
        self._kwargs = kwargs
        self._state: dict | None = None

    def __setstate__(self, state):
        self._state = state

    # ``Tree.__reduce__`` passes the constructor args positionally; some
    # estimators are restored through ``__dict__`` instead of ``__setstate__``.
    @property
    def state(self) -> dict:
        return self._state or {}


class _GhostUnpickler(pickle.Unpickler):
    """Unpickler that refuses to import anything but NumPy and builtins."""

    _ALLOWED_MODULES = ("numpy", "builtins", "collections", "copyreg", "_codecs")

    def find_class(self, module: str, name: str):
        if module.startswith("sklearn"):
            return type(name, (_Ghost,), {})
        if module.split(".")[0] in self._ALLOWED_MODULES:
            return super().find_class(module, name)
        raise pickle.UnpicklingError(
            f"refusing to load {module}.{name} from a model file"
        )


@dataclass(frozen=True)
class Forest:
    """A random-forest regressor stored as flat NumPy arrays.

    All trees are concatenated into single arrays and addressed through
    ``offsets``; this keeps traversal cache friendly and lets us evaluate every
    tree of every sample with plain NumPy.
    """

    left: np.ndarray  # int32, concatenated left children
    right: np.ndarray  # int32, concatenated right children
    feature: np.ndarray  # int32, split feature per node
    threshold: np.ndarray  # float32, split threshold per node
    value: np.ndarray  # float64, leaf value per node
    offsets: np.ndarray  # int64, offsets[i]:offsets[i+1] = tree i
    n_features: int
    sklearn_version: str = "unknown"

    @property
    def n_estimators(self) -> int:
        return len(self.offsets) - 1

    # ------------------------------------------------------------------
    # evaluation
    # ------------------------------------------------------------------
    def predict_per_tree(self, X: np.ndarray) -> np.ndarray:
        """Return an ``(n_samples, n_estimators)`` array of per-tree outputs.

        scikit-learn casts the design matrix to ``float32`` before traversing a
        tree, and the thresholds were learned in that same dtype, so we cast
        too: it makes the comparison ``x <= threshold`` identical.
        """
        X = np.asarray(X, dtype=np.float32)
        if X.ndim == 1:
            X = X[None, :]
        if X.shape[1] != self.n_features:
            raise ValueError(
                f"model expects {self.n_features} features, got {X.shape[1]}"
            )
        n_samples = X.shape[0]
        out = np.empty((n_samples, self.n_estimators), dtype=np.float64)
        for t in range(self.n_estimators):
            lo, hi = self.offsets[t], self.offsets[t + 1]
            left = self.left[lo:hi]
            right = self.right[lo:hi]
            feature = self.feature[lo:hi]
            threshold = self.threshold[lo:hi]
            value = self.value[lo:hi]

            node = np.zeros(n_samples, dtype=np.int64)
            active = np.ones(n_samples, dtype=bool)
            # A tree's depth bounds the number of iterations; every sample
            # descends one level per pass, so the loop is O(depth), not
            # O(n_samples).
            while active.any():
                idx = np.nonzero(active)[0]
                cur = node[idx]
                go_left = X[idx, feature[cur]] <= threshold[cur]
                nxt = np.where(go_left, left[cur], right[cur])
                node[idx] = nxt
                active[idx] = left[nxt] != _TREE_LEAF
            out[:, t] = value[node]
        return out

    def predict(self, X: np.ndarray) -> np.ndarray:
        """Mean over trees -- equivalent to ``RandomForestRegressor.predict``."""
        return self.predict_per_tree(X).mean(axis=1)

    # ------------------------------------------------------------------
    # serialisation
    # ------------------------------------------------------------------
    def save(self, path: str | Path) -> None:
        """Write a compact ``.npz`` cache of this forest."""
        np.savez_compressed(
            path,
            left=self.left,
            right=self.right,
            feature=self.feature,
            threshold=self.threshold,
            value=self.value,
            offsets=self.offsets,
            n_features=np.int64(self.n_features),
            sklearn_version=np.array(self.sklearn_version),
        )

    @classmethod
    def load_npz(cls, path: str | Path) -> "Forest":
        with np.load(path, allow_pickle=False) as z:
            return cls(
                left=z["left"],
                right=z["right"],
                feature=z["feature"],
                threshold=z["threshold"],
                value=z["value"],
                offsets=z["offsets"],
                n_features=int(z["n_features"]),
                sklearn_version=str(z["sklearn_version"]),
            )


def _unwrap(obj):
    """Descend through search wrappers (``GridSearchCV``) to the forest."""
    seen = 0
    while seen < 8:
        state = getattr(obj, "state", {})
        if "estimators_" in state:
            return obj, state
        for key in ("best_estimator_", "estimator", "base_estimator_"):
            if key in state:
                obj = state[key]
                break
        else:
            raise ValueError("model file does not contain a random forest")
        seen += 1
    raise ValueError("model file nests estimators too deeply")


def load_legacy_pickle(path: str | Path) -> Forest:
    """Read a v1 scikit-learn pickle without importing scikit-learn."""
    with open(path, "rb") as fh:
        obj = _GhostUnpickler(fh).load()
    _, state = _unwrap(obj)
    estimators = state["estimators_"]
    n_features = int(
        state.get("n_features_in_") or state.get("n_features_") or 0
    )

    lefts, rights, feats, thrs, vals = [], [], [], [], []
    offsets = [0]
    for est in estimators:
        tree = est.state["tree_"]
        nodes = tree.state["nodes"]
        value = tree.state["values"]
        lefts.append(nodes["left_child"].astype(np.int32))
        rights.append(nodes["right_child"].astype(np.int32))
        feats.append(np.maximum(nodes["feature"], 0).astype(np.int32))
        thrs.append(nodes["threshold"].astype(np.float32))
        vals.append(np.asarray(value).reshape(len(nodes), -1)[:, 0].astype(np.float64))
        offsets.append(offsets[-1] + len(nodes))
        if not n_features:
            n_features = int(tree._args[0])

    return Forest(
        left=np.concatenate(lefts),
        right=np.concatenate(rights),
        feature=np.concatenate(feats),
        threshold=np.concatenate(thrs),
        value=np.concatenate(vals),
        offsets=np.asarray(offsets, dtype=np.int64),
        n_features=n_features,
        sklearn_version=str(state.get("_sklearn_version", "unknown")),
    )


def load_forest(path: str | Path, cache_dir: str | Path | None = None) -> Forest:
    """Load a forest from ``.npz`` if available, else from a legacy pickle.

    When ``cache_dir`` is given, a legacy pickle is converted once and the
    ``.npz`` is reused afterwards.  This matters for pKJK5, whose pickle is
    ~100 MB and takes several seconds to read.
    """
    path = Path(path)
    if path.suffix == ".npz":
        return Forest.load_npz(path)

    cache = None
    if cache_dir is not None:
        cache = Path(cache_dir) / (path.stem + ".npz")
        if cache.exists() and cache.stat().st_mtime >= path.stat().st_mtime:
            try:
                return Forest.load_npz(cache)
            except Exception:  # corrupt cache -- fall back to the pickle
                pass

    forest = load_legacy_pickle(path)
    if cache is not None:
        try:
            cache.parent.mkdir(parents=True, exist_ok=True)
            tmp = cache.with_suffix(".npz.tmp")
            forest.save(tmp)
            tmp.replace(cache)
        except OSError:
            pass
    return forest
