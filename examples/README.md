# Worked examples

Every command below is runnable from the repository root after
`pip install ".[gui]"`. The outputs committed in `expected/` were produced by
exactly these commands, so you can diff against them to check your
installation.

| File | What it is |
|------|------------|
| `example_input.fasta` | The seven 16S rRNA sequences shipped with v1, unchanged. |
| `example_wrapped.fasta` | The same seven sequences wrapped at 60 columns — the layout v1's reader mis-parsed. |
| `expected/example_all.csv` | Predictions for all three plasmids at Family rank. |
| `expected/example_all.qc.csv` | The input quality report for that run. |
| `expected/example_all.html` | The self-contained HTML report. |
| `expected/example_all.tre` | The UPGMA tree in Newick format. |

---

## 1. The smallest useful run

```bash
plasmidperm -i examples/example_input.fasta -p pB10 -r Family -o results
```

```
tag   plasmid  closest_Family        permissiveness  ci_low  ci_high  percentile  confidence
seq1  pB10     Burkholderiaceae      0.403           0.003   1.000    98.9        0.158
seq2  pB10     Aeromonadaceae        0.375           0.017   0.869    98.9        0.245
seq3  pB10     Propionibacteriaceae  0.479           0.004   0.858    99.4        0.198
seq4  pB10     Propionibacteriaceae  0.355           0.001   0.826    98.9        0.166
seq5  pB10     Pseudomonadaceae      0.269           0.000   0.858    98.3        0.092
seq6  pB10     Pseudomonadaceae      0.111           0.000   0.302    92.8        0.128
seq7  pB10     Pseudomonadaceae      0.114           0.000   0.302    92.8        0.126
```

The `closest_Family` column and the integer part of `percentile` reproduce v1's
committed `output.csv` exactly — that equivalence is asserted in
`tests/test_predict.py`.

Note how wide `ci_low`–`ci_high` is. The published forests genuinely disagree
with themselves about individual sequences; v2 reports that instead of hiding
it behind the mean.

## 2. Check the input before trusting anything

```bash
plasmidperm -i examples/example_input.fasta --qc-only -p pB10 -o -
```

```
input quality: 4 ok, 1 with warnings, 2 unusable
  [warning] seq5: 105 bp is shorter than the training data (197-510 bp); no conserved 16S rRNA motif found
  [error]   seq6: 43 bp is shorter than the training data (197-510 bp); no conserved 16S rRNA motif found
  [error]   seq7: 52 bp is shorter than the training data (197-510 bp); no conserved 16S rRNA motif found
```

Three of the seven sequences shipped as the v1 example are far shorter than
anything the model was trained on. v1 predicted for them without comment; v2
says so, lowers their confidence score, and will drop them if you ask:

```bash
plasmidperm -i examples/example_input.fasta -p pB10 --strict -o results
```

## 3. All three plasmids, with a report and a tree

```bash
plasmidperm -i examples/example_input.fasta -p all -r Family \
            -o results --html -t
```

Writes `results.csv`, `results.qc.csv`, `results.tre` and `results.html`.
Open the HTML file in any browser: it is self-contained, with the confidence
column colour-coded, so it travels well as a supplementary file.

## 4. A real batch

```bash
plasmidperm -i run1.fasta.gz -i run2.fasta.gz -i run3.fasta.gz \
            -p pKJK5 --min-confidence 0.3 -f tsv -o batch
```

Several files, gzipped, scored as one batch; labels that collide between files
are made unique; predictions below the confidence threshold are dropped. Two
hundred sequences take well under a second once the model is in memory.

## 5. Reads that are on the wrong strand

The model has no notion of strand: a reverse-complemented read produces a
different k-mer profile and therefore a meaningless answer. The checks catch
it, and `--auto-orient` fixes it:

```bash
plasmidperm -i reverse_reads.fasta -p pKJK5 --auto-orient -o results
```

The `qc` column records every sequence that was flipped.

## 6. From a pipeline, straight to standard output

```bash
seqkit seq reads.fq -a | plasmidperm -i - -p pKJK5 -o - > predictions.csv
```

## 7. From Python

```python
from plasmidperm import read_fasta, predict_records

records = read_fasta("examples/example_input.fasta")
table = predict_records(records, plasmids=["pKJK5"], rank="Genus")

df = table.to_dataframe()
reliable = df[(df.confidence > 0.3) & (df.novelty_percentile < 95)]
print(reliable[["tag", "permissiveness", "ci_low", "ci_high", "percentile"]])

# the raw per-tree predictions, if you want your own interval
trees = table.per_tree["pKJK5"]          # (n_sequences, 100)
print(trees.std(axis=1))
```

## 8. The graphical interface

```bash
plasmidperm-gui
```

Pick **Bundled example** in the sidebar and press **Predict** to see exactly
the run from section 1, with the quality check, the interval chart and the
download buttons.
