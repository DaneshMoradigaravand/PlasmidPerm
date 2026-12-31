PlasmidPerm v2 — batch prediction, uncertainty, input quality control and a macOS app.

**The v1 tool no longer ran.** Its model files were pickled with scikit-learn 0.23/0.24 and cannot be loaded by any current scikit-learn release. v2 reads the same model files without scikit-learn at all and reproduces the original predictions exactly (checked against scikit-learn 0.23.1 for all three plasmids, to 1e-9).

### Highlights

- **Uncertainty on every prediction** — standard deviation across the 100 trees, a 95% interval, the same interval as a percentile band, and a novelty score that shows when the model is extrapolating.
- **Batch input** — many FASTA files at once (gzip, stdin, pasted text). 200 sequences in about 0.6 s, against roughly five minutes in v1.
- **Input quality control** — length against the training distribution, alphabet, strand orientation (with `--auto-orient`), complexity and duplicates, all checked before anything is predicted.
- **A rewritten interface** — multi-file input, all three plasmids at once, a quality panel, interval charts, and CSV/Excel/HTML/Newick downloads.
- **macOS application** — `PlasmidPerm-2.0.0-<arch>.dmg` below; everything is inside the bundle. The app is not notarised yet, so macOS may call the download *damaged*: run `xattr -cr ~/Downloads/PlasmidPerm-2.0.0-arm64.dmg`, open it, and on first launch right-click the app and choose **Open**.
- Six real bugs fixed, including one where the predicted value never reached the output file. See the [changelog](https://github.com/DaneshMoradigaravand/PlasmidPerm/blob/main/CHANGELOG.md) and the [manual](https://github.com/DaneshMoradigaravand/PlasmidPerm/blob/main/docs/MANUAL.md).

### Install

```bash
git clone https://github.com/DaneshMoradigaravand/PlasmidPerm.git
cd PlasmidPerm && pip install ".[gui]"
plasmidperm -i examples/example_input.fasta -p all --html -o results
```
