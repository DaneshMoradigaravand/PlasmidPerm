"""PlasmidPerm -- machine-learning prediction of plasmid permissiveness.

Predicts, from a partial 16S rRNA sequence, how permissive the corresponding
organism is to the broad-host-range plasmids pB10, pKJK5 and RP4, following
Moradigaravand *et al.*, *Bioinformatics* 39(7), btad400 (2023).

Typical use::

    from plasmidperm import read_fasta, predict_records

    records = read_fasta("examples/example_input.fasta")
    table = predict_records(records, plasmids=["pKJK5"], rank="Family")
    print(table.to_dataframe())
"""

from __future__ import annotations

__version__ = "2.0.0"

from .models import PLASMIDS, RANKS  # noqa: E402
from .predict import PredictionTable, predict_records, predict_sequences  # noqa: E402
from .sequences import Record, read_fasta  # noqa: E402

__all__ = [
    "__version__",
    "PLASMIDS",
    "RANKS",
    "Record",
    "PredictionTable",
    "read_fasta",
    "predict_records",
    "predict_sequences",
]
