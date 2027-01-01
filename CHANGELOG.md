# Changelog

## 2.1.0

PlasmidPerm is now a **standalone desktop application**, in the same shape as
[PanPred](https://github.com/DaneshMoradigaravand/PanPred): a window of its
own, not a web page in a browser.

### Changed

- **The interface no longer runs on Streamlit.** It is a single self-contained
  page served by a small FastAPI application bound to `127.0.0.1`, shown in a
  native window by `pywebview`. The window starts and stops the service with
  it, there is no URL to copy, no browser tab, no telemetry, and the whole
  interface works with no network connection at all.
- The macOS app bundles the window toolkit and opens straight into the window.
  Its log moved to `~/Library/Logs/PlasmidPerm/plasmidperm.log`, and a failure
  to start raises a dialog that names it.
- `pip install "plasmidperm[desktop]"` installs the application;
  `[gui]` installs the same interface without the window toolkit, which then
  falls back to the browser.
- The Docker image serves the interface on port 8731 instead of 8501.

### Added

- A documented local API — `/api/status`, `/api/qc`, `/api/predict`,
  `/api/report`, `/api/example` — so the interface, the command line and any
  script all drive the same code.
- `PLASMIDPERM_HOST`, `PLASMIDPERM_PORT`, `PLASMIDPERM_HEADLESS` and
  `PLASMIDPERM_LOG_FILE`.
- Drag-and-drop for several FASTA files at once, a light and a dark theme that
  follow the system, and an interval plot drawn in the page rather than by a
  charting library.
- 32 tests covering the API and the launcher, including the headless start the
  installer check uses. The installer check now also predicts through the
  running app, not just the bundled command line.

## 2.0.1

### Fixed

- **The macOS app would not start once it was moved to Applications.** `pip`
  writes the build-time absolute path of the interpreter into each console
  script's shebang, so `Contents/Resources/python/bin/plasmidperm-gui` pointed
  at an interpreter inside the build machine's workspace. Dragging the app out
  of the disk image broke that path, the launcher's `exec` failed instantly,
  and the browser opened on a port with nothing behind it
  (`ERR_CONNECTION_REFUSED`). The launcher now runs the bundled interpreter
  directly, and the console scripts are shell wrappers that resolve the
  interpreter next to themselves.
- The launcher waits for the server to answer before opening a browser, and
  reports where its log is instead of failing silently.
- CI exercised the bundle in the directory it was built in -- the one place the
  bug could not appear. It now mounts the disk image, copies the app to
  `/Applications` and runs it from there.

### Added

- Optional Developer ID signing and Apple notarisation of the app and disk
  image, driven entirely by repository secrets; without them the build is
  unchanged. See the
  [manual](docs/MANUAL.md#8-macos-application).
- The documented `xattr -cr` workaround for the Gatekeeper "damaged" message
  that an unnotarised download produces.

## 2.0.0 — PlasmidPerm v2

### It runs again

The v1 model files were pickled with scikit-learn 0.23/0.24 and cannot be
loaded by any current scikit-learn release (`TypeError: __cinit__() takes
exactly 4 positional arguments`). v2 reads the same files without scikit-learn
at all, through a restricted unpickler that extracts the decision-tree node
tables and evaluates them with NumPy.

The models are unchanged and the predictions are identical: `tests/test_forest.py`
checks them against values recorded from scikit-learn 0.23.1 for all three
plasmids, to 1e-9.

### Added

- **Batch input.** Several FASTA files (gzip accepted), standard input, or
  pasted text, scored as one batch. 200 sequences in well under a second,
  where v1 needed roughly five minutes for the same input.
- **Uncertainty.** Per-tree standard deviation, a 95% interval across the
  forest's trees, the same interval expressed as a percentile band, the
  standard error of the ensemble mean, and a 0–1 confidence score.
- **Out-of-domain detection.** `novelty_percentile` compares the distance to
  the nearest training profile with the training set's own nearest-neighbour
  distance distribution, so silent extrapolation becomes visible.
- **Input quality control.** Length against the training distribution,
  alphabet, strand orientation (with `--auto-orient` to fix it), sequence
  complexity, ambiguous bases and duplicates — all checked before anything is
  predicted. `--qc-only`, `--strict`, and a `qc_status` column.
- **Taxonomic confidence.** Distance to the nearest reference profile and the
  share of its ten nearest neighbours that agree on the genus; the full
  lineage is always written, not only the chosen rank.
- **A new interface.** Multi-file and paste input, all three plasmids at once,
  a quality-check panel, interval charts, per-tree histograms and downloads as
  CSV, Excel, a self-contained HTML report or a Newick tree.
- **Output formats.** CSV, TSV, JSON, XLSX and a standalone HTML report.
- **Packaging.** A proper Python package with `plasmidperm` and
  `plasmidperm-gui` entry points, a macOS `.dmg`, an updated Docker image,
  68 tests and GitHub Actions for both.
- **Documentation.** A full manual, worked examples with expected output, a
  workflow diagram and an application icon.

### Fixed

- Multi-line FASTA records were split into separate "sequences", so labels and
  sequences stopped corresponding.
- The predicted permissiveness value was overwritten by the plasmid name
  before the CSV was written, so it never reached the output file.
- `-t False` did not disable the phylogenetic tree: argparse produced the
  string `"False"`, which is true.
- Input paths were resolved relative to the install directory.
- The model was unpickled once per sequence, `predict` was called twice per
  sequence, and the reference table was re-read per sequence.
- A one-second animated progress bar per sequence with no work behind it.
- `taxa_extractor` could index past the end of the taxonomy table for pB10 and
  RP4, where there are more k-mer profiles than taxonomy rows.
- The graphical interface predicted for pKJK5 only, although it offered three
  plasmids.
- RNA input had to be converted by hand or the prediction was silently wrong.

### Changed

- Output columns are lower-case and machine-friendly: `Closest <Rank>` is now
  `closest_<rank>`, and `Greater Than % Baseline Population` is `percentile`
  (with one decimal, rather than truncated to an integer).
- The phylogenetic tree is opt-in (`-t`) and no longer needs Biopython.
- The v1 script, modules and Streamlit app are kept under `legacy/v1/` for
  reference; they are not installed.

## 1.0.0

Initial release accompanying Moradigaravand *et al.*, *Bioinformatics* 39(7),
btad400 (2023).
