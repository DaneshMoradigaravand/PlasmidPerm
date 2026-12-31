"""Locating and loading the per-plasmid model bundles."""

from __future__ import annotations

import os
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np

from .forest import Forest, load_forest

__all__ = ["PLASMIDS", "RANKS", "ModelBundle", "data_dir", "load_bundle"]

PLASMIDS = ("pB10", "pKJK5", "RP4")
RANKS = ("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")


def data_dir() -> Path:
    """Return the directory holding the model and reference files.

    Resolution order:

    1. ``$PLASMIDPERM_DATA`` -- set by the macOS app bundle and by Docker;
    2. ``Metadata`` shipped inside the installed package;
    3. ``Metadata`` beside the repository checkout.
    """
    env = os.environ.get("PLASMIDPERM_DATA")
    if env:
        path = Path(env).expanduser()
        if path.is_dir():
            return path
        raise FileNotFoundError(f"PLASMIDPERM_DATA={env} is not a directory")

    here = Path(__file__).resolve()
    candidates = [
        here.parent / "Metadata",
        here.parents[3] / "Metadata",  # src/plasmidperm/.. -> repo checkout
        Path.home() / ".plasmidperm" / "Metadata",
    ]
    # Also walk up from the working directory, so running anywhere inside a
    # checkout finds the models without an environment variable.
    candidates += [p / "Metadata" for p in [Path.cwd(), *Path.cwd().parents]]
    for path in candidates:
        if (path / "pKJK5_model.pkl").exists():
            return path
    raise FileNotFoundError(
        "could not locate the model files. Run from a PlasmidPerm checkout, or "
        "point PLASMIDPERM_DATA at the Metadata directory holding "
        "pKJK5_model.pkl and the reference tables:\n"
        "    export PLASMIDPERM_DATA=/path/to/PlasmidPerm/Metadata"
    )


def cache_dir() -> Path:
    base = os.environ.get("XDG_CACHE_HOME") or (Path.home() / ".cache")
    return Path(base) / "plasmidperm"


@dataclass
class ModelBundle:
    """Everything needed to score one plasmid."""

    plasmid: str
    forest: Forest
    vocabulary: np.ndarray  # the k-mer vocabulary, in model feature order
    profiles: np.ndarray  # (n_train, n_features) training k-mer profiles
    taxa: np.ndarray  # (n_train, 6) taxonomy per training profile
    baseline: np.ndarray  # training-set permissiveness values

    @property
    def n_features(self) -> int:
        return self.forest.n_features


def _read_single_column_csv(path: Path) -> np.ndarray:
    import pandas as pd

    return pd.read_csv(path).iloc[:, 1].to_numpy()


@lru_cache(maxsize=len(PLASMIDS))
def load_bundle(plasmid: str, root: str | None = None) -> ModelBundle:
    """Load (and memoise) the model bundle for one plasmid."""
    import pandas as pd

    if plasmid not in PLASMIDS:
        raise ValueError(
            f"unknown plasmid {plasmid!r}; choose from {', '.join(PLASMIDS)}"
        )
    base = Path(root) if root else data_dir()

    forest = load_forest(base / f"{plasmid}_model.pkl", cache_dir=cache_dir())
    vocabulary = _read_single_column_csv(base / f"unique_sequences_{plasmid}.csv")
    profiles = pd.read_csv(base / f"Profile_sequences_{plasmid}.csv").to_numpy(
        dtype=np.float32
    )
    taxa = pd.read_csv(base / f"Taxa_info_{plasmid}.csv").to_numpy(dtype=object)
    baseline = pd.read_csv(base / f"baseline_{plasmid}.csv")["Value"].to_numpy(
        dtype=np.float64
    )

    if len(vocabulary) != forest.n_features:
        raise ValueError(
            f"{plasmid}: vocabulary has {len(vocabulary)} k-mers but the model "
            f"expects {forest.n_features} features"
        )
    # The pB10 and RP4 reference tables ship with more k-mer profiles than
    # taxonomy rows (589/574 and 494/489).  Row i of one table is row i of the
    # other, so the surplus profiles simply have no taxonomy; truncating keeps
    # the assignment honest instead of indexing past the end of the table, which
    # is what v1 did.
    n = min(len(profiles), len(taxa))
    profiles, taxa = profiles[:n], taxa[:n]

    return ModelBundle(
        plasmid=plasmid,
        forest=forest,
        vocabulary=vocabulary,
        profiles=profiles,
        taxa=taxa,
        baseline=baseline,
    )
