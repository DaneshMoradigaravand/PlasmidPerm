# PlasmidPerm v2 — user manual

PlasmidPerm predicts how permissive a bacterium is to broad-host-range
plasmids, using only a partial **16S rRNA** sequence. It is the software
accompanying

> Moradigaravand D, Li L, Dechesne A, Nesme J, de la Cruz R, Ahmad H, Banzhaf M,
> Sørensen SJ, Smets BF, Kreft J-U. *Plasmid permissiveness of wastewater
> microbiomes can be predicted from 16S rRNA sequences by machine learning.*
> **Bioinformatics** 39(7), btad400 (2023).
> <https://doi.org/10.1093/bioinformatics/btad400>

---

## Contents

1. [What the tool predicts](#1-what-the-tool-predicts)
2. [Installation](#2-installation)
3. [Quick start](#3-quick-start)
4. [Command-line reference](#4-command-line-reference)
5. [Output columns](#5-output-columns)
6. [Understanding the uncertainty](#6-understanding-the-uncertainty)
7. [Graphical interface](#7-graphical-interface)
8. [macOS application](#8-macos-application)
9. [Python API](#9-python-api)
10. [Docker](#10-docker)
11. [Troubleshooting](#11-troubleshooting)
12. [Moving from v1](#12-moving-from-v1)

---

## 1. What the tool predicts

Plasmid permissiveness is the ability of a recipient bacterium to take up
external DNA by conjugation. PlasmidPerm was trained on wastewater microbiome
data in which permissiveness was measured for three broad-host-range plasmids:

| Plasmid | Incompatibility group | Training profiles |
|---------|----------------------|-------------------|
| `pB10`  | IncP-1β              | 574 |
| `pKJK5` | IncP-1ε              | 2,093 |
| `RP4`   | IncP-1α              | 489 |

For each input sequence the model builds a profile of **5-mer counts** (1,024
features, 1,023 for RP4) and feeds it to a random forest of 100 regression
trees trained for that plasmid.

**The prediction is relative, not absolute.** The raw value has no physical
unit; what is interpretable is the **percentile**: the share of the training
population with a lower predicted permissiveness. A percentile of 95 means the
input looks more permissive than 95% of the organisms the model was trained on.

The tool also reports the **closest reference organism** at a taxonomic rank of
your choice, found as the nearest neighbour in the same k-mer space.

> The model works on partial 16S rRNA amplicons of the kind used in the paper
> (roughly 150–500 bp around V3–V4). Full-length 16S genes, other marker genes
> and genome assemblies are outside what it was fitted on; the novelty column
> will usually tell you so.

---

## 2. Installation

### From the repository

```bash
git clone https://github.com/DaneshMoradigaravand/PlasmidPerm.git
cd PlasmidPerm
pip install ".[gui]"          # drop [gui] for the command line only
```

The only required dependencies are **NumPy** and **pandas**. v2 deliberately
does **not** depend on scikit-learn — see
[Moving from v1](#12-moving-from-v1).

Check the installation:

```bash
plasmidperm --version
plasmidperm -i examples/example_input.fasta -p pB10 -r Family -o /tmp/check
```

### Where the model files live

The model and reference tables are the `Metadata/` directory of this
repository. They are found automatically when you run from a checkout. If you
move them, point the tool at them:

```bash
export PLASMIDPERM_DATA=/path/to/Metadata
```

---

## 3. Quick start

```bash
# one file, the default plasmid (pKJK5), results on stdout
plasmidperm -i examples/example_input.fasta -o -

# all three plasmids, Genus-level match, CSV plus an HTML report
plasmidperm -i examples/example_input.fasta -p all -r Genus \
            -o results --html

# a large batch spread over several gzipped files, filtered by confidence
plasmidperm -i run1.fasta.gz -i run2.fasta.gz -p pKJK5 \
            --min-confidence 0.3 -o results -f tsv

# straight from a pipeline
seqkit seq reads.fq -a | plasmidperm -i - -o - > predictions.csv
```

---

## 4. Command-line reference

```
plasmidperm -i FASTA [-i FASTA ...] [-o PREFIX] [-p PLASMID] [-r RANK]
            [-f {csv,tsv,json,xlsx}] [--html [FILE]] [-t]
            [--interval P] [--min-confidence C] [--data DIR] [-q]
```

| Option | Meaning |
|--------|---------|
| `-i`, `--input` | Input multi-FASTA. May be gzipped, may be `-` for standard input, and **may be repeated** to score several files as one batch. |
| `-o`, `--output` | Output prefix; the extension is added for you. `-` writes CSV to standard output (the default). |
| `-p`, `--plasmid` | `pB10`, `pKJK5`, `RP4`, or `all`. Repeat the flag for a subset. Default `pKJK5`. |
| `-r`, `--rank` | Rank of the closest-match column: `Kingdom`…`Genus`. Default `Order`. The full lineage is always written as well. |
| `-f`, `--format` | `csv` (default), `tsv`, `json` or `xlsx`. |
| `--html [FILE]` | Also write a self-contained HTML report. With no value it goes next to `-o`. |
| `-t`, `--tree` | Also write a UPGMA tree of the k-mer presence/absence patterns, in Newick format. Off by default. |
| `--interval P` | Width of the reported interval across trees, between 0 and 1. Default `0.95`. |
| `--min-confidence C` | Drop predictions whose confidence score is below `C`. |
| `--data DIR` | Directory holding the model files. Overrides `$PLASMIDPERM_DATA`. |
| `-q`, `--quiet` | No progress messages on standard error. |

Input sequences are cleaned before use: lower case is accepted, whitespace and
gap characters are removed, RNA `U` is converted to `T`, records wrapped over
several lines are joined, duplicate labels are made unique, and anything that
had to be changed is reported in the `qc` column.

---

## 5. Output columns

| Column | Meaning |
|--------|---------|
| `tag` | Sequence label from the FASTA header. |
| `plasmid` | Which plasmid this row is about. |
| `closest_<rank>` | Nearest reference organism at the rank you chose. |
| `permissiveness` | The forest's point estimate. Relative, unitless. |
| `sd` | Standard deviation of the 100 individual trees. |
| `se` | `sd / sqrt(100)`: uncertainty of the averaged estimate. |
| `ci_low`, `ci_high` | Central 95% interval across the trees. |
| `percentile` | Share of the training population predicted lower. This is v1's "Greater Than % Baseline Population". |
| `percentile_low`, `percentile_high` | The same interval expressed as percentiles. |
| `confidence` | 0–1 summary; see below. |
| `taxonomic_distance` | Euclidean distance in k-mer space to the nearest reference profile. |
| `taxonomic_agreement` | Share of the 10 nearest reference profiles that share the assigned genus. |
| `novelty_percentile` | Where `taxonomic_distance` falls in the training set's own nearest-neighbour distance distribution. |
| `length` | Sequence length after cleaning. |
| `qc` | What had to be cleaned up, and any quality warning. |
| `n_trees` | Number of trees in the forest (100). |
| `lineage_Kingdom` … `lineage_Genus` | Full lineage of the nearest reference profile. |
| `sequence` | The cleaned sequence, so a result file is self-describing. |

---

## 6. Understanding the uncertainty

This is the main scientific addition in v2. v1 reported a single number per
sequence and gave the reader no way to tell a solid prediction from a guess.

### Where the interval comes from

A random forest is an ensemble of regression trees, each fitted to a bootstrap
resample of the training data and a random subset of features. Their
predictions therefore disagree, and how much they disagree is a usable measure
of how strongly the answer depends on which particular sample of training data
happened to be drawn. v2 evaluates **every tree separately** and reports:

* `sd` — the spread of the trees;
* `ci_low` / `ci_high` — their central 95% interval;
* `se = sd / sqrt(n_trees)` — the much smaller uncertainty of the *average*.

Quote `sd` and the interval when you want to say how certain the prediction for
a sequence is. `se` answers a different and narrower question — how precisely
the ensemble mean itself is pinned down — and quoting it in place of `sd` is
the usual way to make a forest look more confident than it is.

**Expect wide intervals.** On the bundled example the trees routinely span
most of the range. That is a property of the published models, not of v2: the
ensemble really does disagree that much about individual sequences. It is one
reason to use the percentile rather than the raw value, and to treat
sequence-level predictions as indicative rather than definitive.

### Novelty: is the sequence in the model's domain?

`novelty_percentile` compares the distance from your sequence to the nearest
training profile with the distances between the training profiles themselves.
At 50 the sequence sits in a typical part of the training space; above 95 its
nearest reference neighbour is further away than almost every training
profile's own nearest neighbour, which means the forest is extrapolating.
Extrapolation in a tree ensemble is silent — it returns a confident-looking
average of the nearest leaves — so this column is how you catch it.

### The confidence score

`confidence` combines the three signals into one 0–1 number for sorting a
large batch:

```
confidence = spread_term x taxon_term x domain_term x qc_term
```

* `spread_term  = 1 / (1 + interval_width / |estimate|)` — trees that agree;
* `taxon_term   = 0.5 + 0.5 x taxonomic_agreement` — a stable neighbourhood;
* `domain_term  = clip((100 - novelty_percentile) / 5, 0, 1)` — inside the
  training distribution;
* `qc_term      = 0.75` when the sequence raised a quality flag, else 1.

It is a heuristic for triage, not a calibrated probability. Use it to decide
what to look at first; use the interval and the novelty percentile to decide
what to believe.

---

## 7. The desktop application

```bash
pip install ".[desktop]"
plasmidperm-gui
```

PlasmidPerm opens in **its own window**. There is no browser, no URL and no
account: the interface is served by a local process bound to `127.0.0.1` that
starts and stops with the window, and nothing ever leaves the machine.

From the panel on the left you can

* **drop several multi-FASTA files at once** (gzip accepted), paste sequences
  directly, or load the bundled example;
* choose any combination of the three plasmids for a single run;
* set the rank and the width of the interval over trees;
* check the input without predicting, reverse-complement reads that are on the
  wrong strand, skip sequences that fail the checks, and build the UPGMA tree.

Results appear as a quality-check panel, a table, an interval plot per plasmid
showing where the trees disagree, the tree, and buttons that save CSV, TSV,
JSON, the standalone HTML report and the Newick file.

The interface scores up to 5,000 sequences per run; use the command line for
anything larger.

### If you prefer a browser

`pip install ".[gui]"` installs the same interface without the window toolkit,
and `plasmidperm-gui` then opens it in your default browser instead. Setting
`PLASMIDPERM_HEADLESS=1` serves it without opening anything, which is how the
installer is tested.

| Variable | Effect |
|---|---|
| `PLASMIDPERM_PORT` | port to serve on (a free one is chosen if it is taken) |
| `PLASMIDPERM_HOST` | address to bind to; `127.0.0.1` unless you change it |
| `PLASMIDPERM_HEADLESS` | serve only; open no window and no browser |
| `PLASMIDPERM_LOG_FILE` | where the application writes its log |
| `PLASMIDPERM_DATA` | directory holding the model files |

### The local API

The window talks to a small HTTP API, which is also usable on its own:

| Endpoint | Purpose |
|---|---|
| `GET /api/status` | version, plasmids, ranks, whether the models loaded |
| `POST /api/qc` | check the input without predicting |
| `POST /api/predict` | predictions, intervals, per-tree values, optional tree |
| `POST /api/report` | render the standalone HTML report for a finished run |
| `GET /api/example` | the bundled example input |

```bash
PLASMIDPERM_HEADLESS=1 PLASMIDPERM_PORT=8731 plasmidperm-gui &
curl -s -X POST http://127.0.0.1:8731/api/predict \
     -F "files=@examples/example_input.fasta" -F "plasmid=all" -F "rank=Family"
```

---

## 8. macOS application

A signed-for-local-use `.dmg` is attached to each release. Open it, drag
**PlasmidPerm** to Applications and launch it; it opens in its own window.
Everything it needs — Python, the libraries, the window toolkit and the models
— is inside the bundle, so there is nothing else to install and no network
connection is required.

### If macOS says the file is damaged

Until the app is notarised by Apple, macOS quarantines it on download and
reports it as *"PlasmidPerm.dmg is damaged and can't be opened"*. The file is
not damaged; the message is Gatekeeper's. Clear the quarantine attribute and
open it:

```bash
xattr -cr ~/Downloads/PlasmidPerm-2.1.0-arm64.dmg
open  ~/Downloads/PlasmidPerm-2.1.0-arm64.dmg
```

Then drag the app to Applications, and on first launch right-click it and
choose **Open**.

### Notarising the app so nobody sees that

Notarisation needs an **Apple Developer Program** membership (99 USD a year,
or an organisation membership). The build already does the work; it only needs
the credentials, which are read from repository secrets and never leave the
runner:

| Secret | What it is |
|---|---|
| `MACOS_CERTIFICATE` | A *Developer ID Application* certificate exported from Keychain Access as a `.p12`, then base64-encoded (`base64 -i cert.p12 \| pbcopy`). |
| `MACOS_CERTIFICATE_PASSWORD` | The password you set when exporting the `.p12`. |
| `MACOS_SIGNING_IDENTITY` | Its full name, e.g. `Developer ID Application: Your Name (TEAMID)` — `security find-identity -v -p codesigning` prints it. |
| `APPLE_ID` | The Apple ID of the developer account. |
| `APPLE_TEAM_ID` | The ten-character team identifier from the membership page. |
| `APPLE_APP_PASSWORD` | An app-specific password from <https://account.apple.com> → Sign-In and Security. Not the account password. |

With those present, each release is signed with the hardened runtime, every
nested binary of the embedded Python included, submitted to Apple, and the
ticket is stapled to the disk image. Without them the build still produces a
working ad-hoc signed image and the `xattr` step above remains necessary.

The command-line tool is inside the bundle too:

```bash
/Applications/PlasmidPerm.app/Contents/Resources/python/bin/plasmidperm --help
```

To build the disk image yourself on a Mac:

```bash
./packaging/macos/build_dmg.sh
```

---

## 9. Python API

```python
from plasmidperm import read_fasta, predict_records

records = read_fasta("examples/example_input.fasta")
table = predict_records(records, plasmids=["pKJK5", "pB10"], rank="Family")

df = table.to_dataframe()
print(df[["tag", "plasmid", "permissiveness", "ci_low", "ci_high", "confidence"]])

# the raw per-tree predictions, for your own uncertainty analysis
trees = table.per_tree["pKJK5"]        # (n_sequences, 100)
```

Lower-level pieces are available as well:

```python
from plasmidperm.models import load_bundle
from plasmidperm.features import kmer_matrix
from plasmidperm.phylogeny import build_tree

bundle = load_bundle("RP4")
X = kmer_matrix([r.sequence for r in records], bundle.vocabulary)
newick = build_tree(X, [r.label for r in records])
```

---

## 10. Docker

```bash
docker build -t plasmidperm:2 .
docker run --rm -v "$PWD":/data plasmidperm:2 \
       -i /data/input.fasta -o /data/results -p all

# the same interface in a browser, from the container, on port 8731
docker run --rm -p 8731:8731 -e PLASMIDPERM_HEADLESS=1 \
       --entrypoint plasmidperm-gui plasmidperm:2
```

---

## 11. Troubleshooting

**`could not locate the Metadata directory`**
Set `PLASMIDPERM_DATA` to the folder holding `*_model.pkl`, or run from the
repository checkout.

**Everything comes back with a high novelty percentile**
The sequences are probably not partial 16S rRNA amplicons, or they are in the
wrong orientation. The models have no notion of strand: reverse-complemented
reads produce a different k-mer profile and therefore a meaningless answer.
Orient your reads before running.

**All predictions are identical**
Usually an input whose records were not parsed as you expected — check the
`length` column and the number of rows against the number of records you
expected.

**`writing .xlsx needs the optional dependency openpyxl`**
`pip install "plasmidperm[excel]"`.

**The window does not appear**
The window needs `pywebview`, which comes with the `desktop` extra
(`pip install "plasmidperm[desktop]"`); without it the interface falls back to
your browser. The application writes what happened to its log —
`~/Library/Logs/PlasmidPerm/plasmidperm.log` on macOS, and the path is in the
error dialog.

---

## 12. Moving from v1

### Why v2 exists

The v1 models were pickled with scikit-learn 0.23/0.24. That format cannot be
read by any current scikit-learn release — `pickle.load` fails with
`TypeError: __cinit__() takes exactly 4 positional arguments`. As shipped, v1
could no longer be installed and run on a current machine at all.

v2 reads those same model files without scikit-learn, using a restricted
unpickler that pulls out the decision-tree node tables and evaluates them with
NumPy. The predictions are identical to what the original scikit-learn
produced: `tests/test_forest.py` checks them against values recorded from
scikit-learn 0.23.1 for all three plasmids. The models themselves are
unchanged, so **v2 does not change the science, it makes it runnable again** —
and because every tree can now be evaluated individually, it is also what makes
the uncertainty reporting possible.

### Bugs fixed

| v1 behaviour | v2 |
|--------------|----|
| Multi-line FASTA records were split into separate "sequences", so labels and sequences no longer corresponded. | Records are parsed properly. |
| The permissiveness value was overwritten by the plasmid name before the CSV was written (`prediction_output.plasmid = plasmid`), so the predicted value never reached the output file. | The value is written. |
| `-t False` did not disable the tree: argparse produced the string `"False"`, which is true. | `-t` is an explicit opt-in flag. |
| Input paths were resolved relative to the install directory, so absolute paths and paths relative to the working directory failed. | Paths work as paths. |
| The model was unpickled once per sequence, `predict` was called twice per sequence, and the 4 MB reference table was re-read per sequence. | Loaded once per run. |
| A one-second animated progress bar per sequence, with no work behind it. | Real progress reporting. |
| `taxa_extractor` could index past the end of the taxonomy table for pB10 and RP4, where there are more k-mer profiles than taxonomy rows. | The tables are aligned explicitly. |
| The GUI predicted for pKJK5 only, although the page offered three plasmids. | All three. |
| `U` had to be replaced by `T` by hand or the prediction was silently wrong. | Done automatically, and reported. |

### Changed output format

v2 writes lower-case, machine-friendly column names and more of them. The two
columns v1 users relied on map as follows:

| v1 | v2 |
|----|----|
| `Closest <Rank>` | `closest_<rank>` |
| `Greater Than % Baseline Population` | `percentile` (now with one decimal and an interval, rather than truncated to an integer) |

The v1 command-line script, its modules and its Streamlit app are kept under
`legacy/v1/` for reference. They are not installed and they need an obsolete
scikit-learn to run.

---

## Citation

If you use this software, please cite the paper above. Questions and issues:
<https://github.com/DaneshMoradigaravand/PlasmidPerm/issues>.
