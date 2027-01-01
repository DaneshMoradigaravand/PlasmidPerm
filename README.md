<p align="center">
  <img src="assets/icon_256.png" width="128" alt="PlasmidPerm">
</p>

<h1 align="center">PlasmidPerm v2</h1>

<p align="center">
  Machine-learning prediction of <strong>plasmid permissiveness</strong> from 16S rRNA sequences —
  now in batch, with uncertainty, and with input quality control.
</p>

<p align="center">
  <a href="https://doi.org/10.1093/bioinformatics/btad400"><img alt="Paper" src="https://img.shields.io/badge/Bioinformatics-btad400-0E7490"></a>
  <img alt="Python" src="https://img.shields.io/badge/python-3.9%2B-1E3A8A">
  <img alt="License" src="https://img.shields.io/badge/license-MIT-444">
</p>

<p align="center">
  <img src="assets/workflow.png" alt="PlasmidPerm v2 workflow" width="100%">
</p>

---

## Table of contents

1. [What it does](#what-it-does)
2. [What is new in v2](#what-is-new-in-v2)
3. [Installation](#installation)
4. [Quick start](#quick-start)
5. [Graphical interface](#graphical-interface)
6. [macOS application](#macos-application)
7. [Output](#output)
8. [Manual and examples](#manual-and-examples)
9. [Citation](#citation)
10. [Contact](#contact)

---

## What it does

Plasmid permissiveness is the ability of a recipient bacterium to take up
external DNA by conjugation. PlasmidPerm predicts it from a partial **16S
rRNA** sequence alone, for the broad-host-range plasmids **pB10**, **pKJK5**
and **RP4**, using random-forest models trained on wastewater microbiome data.

The prediction is *relative*: the headline number is the share of the training
population with a lower predicted permissiveness. The tool also reports the
closest reference organism at the taxonomic rank of your choice.

## What is new in v2

| | v1 | v2 |
|---|---|---|
| **Runs at all** | The model pickles cannot be loaded by any current scikit-learn release. | Models are read directly, with NumPy only. Predictions verified **bit-for-bit** against the original scikit-learn 0.23.1 output. |
| **Batch** | One file, one sequence at a time, model reloaded per sequence. | Many files or pasted text in one run; 200 sequences scored in **under a second** end to end, where v1 needed about five minutes for the same input. |
| **Uncertainty** | A single number. | Per-tree spread: standard deviation, 95% interval, the same interval as a percentile band, and a 0–1 confidence score. |
| **Input quality control** | None. | Length, alphabet, strand orientation, complexity and duplication are checked against the training data *before* anything is predicted. |
| **Out-of-domain detection** | None. | A novelty percentile that says when the forest is extrapolating. |
| **Interface** | Single-file upload, pKJK5 only. | Multi-file and paste input, all three plasmids, QC panel, interval plots, per-tree histograms, CSV/Excel/HTML/Newick downloads. |
| **Packaging** | A Linux binary and a Docker image. | A real Python package, a macOS `.dmg`, Docker, a test suite and CI. |
| **Correctness** | Multi-line FASTA was silently mis-parsed; the predicted value never reached the output file; `-t False` did not disable the tree. | Fixed — see the [migration notes](docs/MANUAL.md#12-moving-from-v1). |

## Installation

On a Mac, the simplest route is the [application installer](#macos-application),
which needs no Python at all — note the one-time `xattr -cr` step there, because
macOS quarantines any download Apple has not notarised and calls it *damaged*.

From source:

```bash
git clone https://github.com/DaneshMoradigaravand/PlasmidPerm.git
cd PlasmidPerm
pip install ".[desktop]"    # drop [desktop] for the command line only
```

Requires Python 3.9+, NumPy and pandas. **No scikit-learn needed.**

## Quick start

```bash
# the bundled example, pB10, closest family
plasmidperm -i examples/example_input.fasta -p pB10 -r Family -o results

# every plasmid, with an HTML report and a tree
plasmidperm -i examples/example_input.fasta -p all --html -t -o results

# a real batch: several gzipped files, only confident predictions
plasmidperm -i run1.fasta.gz -i run2.fasta.gz --min-confidence 0.3 -o results

# just check whether the input is the right kind of data
plasmidperm -i reads.fasta --qc-only -o -
```

```
tag   plasmid  closest_Family       permissiveness  ci_low  ci_high  percentile  confidence  qc_status
seq1  pB10     Burkholderiaceae     0.403           0.003   1.000    98.9        0.158       ok
seq2  pB10     Aeromonadaceae       0.375           0.017   0.869    98.9        0.245       ok
seq3  pB10     Propionibacteriaceae 0.479           0.004   0.858    99.4        0.198       ok
```

## Desktop application

```bash
plasmidperm-gui
```

<p align="center">
  <img src="assets/gui.png" alt="The PlasmidPerm v2 desktop application" width="100%">
</p>

PlasmidPerm opens in **its own window** — no browser, no URL, no account, and
no internet connection. Drop in as many multi-FASTA files as you like (gzip
accepted) or paste sequences straight in; the input is checked first, every
prediction comes with its interval across the forest's trees, and results save
as CSV, TSV, JSON, a self-contained HTML report or a Newick tree.

<p align="center">
  <img src="assets/gui_uncertainty.png" alt="Predictions with their interval across the trees" width="100%">
</p>

Under the window is a small local API (`/api/status`, `/api/qc`,
`/api/predict`, `/api/report`) bound to `127.0.0.1`, which starts and stops
with the window and is documented in
[the manual](docs/MANUAL.md#7-the-desktop-application). It is the same code the
command line runs, so the two always agree.

## macOS application

No Python, no dependencies — everything is inside the app bundle.

**1. Download** the installer for your Mac from the
[releases page](https://github.com/DaneshMoradigaravand/PlasmidPerm/releases/latest):
`PlasmidPerm-2.1.0-arm64.dmg` for Apple silicon (M1 and later),
`PlasmidPerm-2.1.0-x86_64.dmg` for Intel.

**2. Clear the quarantine flag.** This step is required. macOS quarantines
anything downloaded that Apple has not notarised and reports it as *"damaged
and can't be opened"* — the file is fine, the message is Gatekeeper's. In
Terminal:

```bash
xattr -cr ~/Downloads/PlasmidPerm-2.1.0-arm64.dmg
```

(use the file name you actually downloaded)

**3. Open the disk image** and drag **PlasmidPerm** to Applications.

**4. First launch:** right-click the app and choose **Open**, then confirm.
macOS remembers the choice, and afterwards it opens by double-click like any
other app. PlasmidPerm opens **in its own window** — it is a desktop
application, not a web page, and it needs no internet connection.

The command-line tool is inside the bundle too:

```bash
/Applications/PlasmidPerm.app/Contents/Resources/python/bin/plasmidperm --help
```

Steps 2 and 4 disappear once the app is notarised with an Apple Developer ID;
the build already supports it and needs only the credentials, as described in
[the manual](docs/MANUAL.md#8-macos-application). To build the installer
yourself on a Mac: `./packaging/macos/build_dmg.sh`.

## Output

Each row is one sequence against one plasmid:

| Column | Meaning |
|---|---|
| `permissiveness` | the model's point estimate (relative, unitless) |
| `sd`, `ci_low`, `ci_high` | spread of the 100 individual trees and their 95% interval |
| `percentile` | share of the training population predicted lower — v1's "Greater Than % Baseline Population" |
| `percentile_low/high` | the same interval, as percentiles |
| `confidence` | 0–1 triage score from tree agreement, novelty and input quality |
| `closest_<rank>` | nearest reference organism; the full lineage is written too |
| `novelty_percentile` | above 95 the model is extrapolating — do not trust the value |
| `qc_status`, `qc` | what the input checks found |

Full description in the [manual](docs/MANUAL.md#5-output-columns).

> **A word on the intervals.** The published forests disagree with themselves
> a good deal about individual sequences, so the intervals are often wide.
> That is a property of the models, which v2 reports rather than hides. Use
> the percentile and treat single-sequence values as indicative.

## Manual and examples

* [**User manual**](docs/MANUAL.md) — installation, every option, how to read
  the uncertainty, the Python API, troubleshooting, and what changed from v1.
* [**Worked examples**](examples/README.md) — runnable commands with the
  expected output, including an input the quality checks reject.

```python
from plasmidperm import read_fasta, predict_records

table = predict_records(read_fasta("reads.fasta"), plasmids=["pKJK5"])
print(table.to_dataframe()[["tag", "permissiveness", "ci_low", "ci_high"]])
trees = table.per_tree["pKJK5"]          # (n_sequences, 100) raw per-tree output
```

## Citation

If you use the code or findings from this study, please cite:

```
Danesh Moradigaravand, Liguan Li, Arnaud Dechesne, Joseph Nesme, Roberto de la Cruz,
Huda Ahmad, Manuel Banzhaf, Søren J Sørensen, Barth F Smets, Jan-Ulrich Kreft
Plasmid Permissiveness of Wastewater Microbiomes can be Predicted from 16S rRNA
Sequences by Machine Learning, Bioinformatics, 2023, btad400
https://doi.org/10.1093/bioinformatics/btad400
```

## Contact

**Danesh Moradigaravand**
Infectious Disease Epidemiology
Biomedical Sciences (BioMed) Division
King Abdullah University of Science and Technology (KAUST)

* Lab website: <https://ide.kaust.edu.sa/>
* Twitter: [@DaneshMoradi](https://twitter.com/DaneshMoradi)
* Office: +966 12 808 0746 · Mobile: +966 56 850 8420 / +966 54 470 1551
* Building 2 (Ibn Al Haytham), Level 4, Office 4335
  Thuwal 23955, Saudi Arabia

For bugs and feature requests, please open an
[issue](https://github.com/DaneshMoradigaravand/PlasmidPerm/issues).

---

Released under the [MIT licence](LICENSE). The v1 command-line tool, modules
and its Streamlit app are kept under `legacy/v1/` for reference.
