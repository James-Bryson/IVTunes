# IVTunes specification (version 1.0)

## 1. Purpose

IVTunes sets a confidence cutoff for each barcode of a WarpDemuX run so that the barcode reaches a chosen precision. It uses IVT
spike-ins sequenced in the same run (IVT normalisation; Bryson et al., in preparation). The precision of each barcode at every
cutoff is predicted from two quantities measured in the run:

- transfer rates, the rates at which the IVT reads of each barcode are called as each loaded barcode at every cutoff
- sample proportions, each sample's share of the calls, solved from the calls of the sample reads and the transfer rates

Sample reads are used only through their calls, so no ground truth is needed for them.

## 2. Scope (v1)

- WarpDemuX RNA004 models. WDX4 and WDX10 are validated, WDX4b, WDX4c and WDX6 run with a warning, and the rRNA and tRNA models
  are rejected.
- Any number of loaded barcodes (validated with four).
- Every loaded barcode needs an IVT spike-in, unless rates from another run are supplied (3.5).
- No SeqTagger support. In the paper's data its IVT reads held too few misassigned reads to estimate the rates at high targets.

## 3. Usage and inputs

```
ivtunes calibrate --warpdemux wdx_out/ --bam run.bam --design design.tsv --target 99.5 --out ivtunes_out/
```

### 3.1 WarpDemuX output (`--warpdemux`, required)

The folder as written by WarpDemuX. IVTunes reads every `predictions/barcode_predictions_*.csv.gz` in it and uses the columns
`read_id`, `predicted_barcode` (-1 below WarpDemuX's thresholds), `confidence_score`, the barcode probabilities (`p03`, `p04`, ...)
and `p-1`, the reject class.

### 3.2 Mapped reads (`--bam`, required)

All reads of the run mapped to the user's reference with the IVT sequences added. The IVT sequences must be part of the same
reference, otherwise sample reads with no better target can map to them with high MAPQ. The paper mapped with
`minimap2 -ax splice -uf -k14 --secondary=no`.

### 3.3 Design (`--design`, required) and model (`--model`)

Tab-separated, one line per loaded barcode. The `sample` column is optional and only labels the output.

```
barcode	ivt	sample
bc03	IVT_A	sample_1
bc04	IVT_B	sample_2
bc05	IVT_C	sample_3
bc07	IVT_D	sample_4
```

The model is read from the `command.json` WarpDemuX writes beside its predictions; `--model` is needed only where that file is
missing. The probability columns are checked against the model either way.

### 3.4 Target (`--target`, required)

Precision in percent. There is no default.

### 3.5 Options

| Option | Default | Effect |
|---|---|---|
| `--rates FILE` | | Use rates saved from another run instead of this run's IVT reads. Requires the same model and the same loaded barcodes. Proportions still come from this run. |
| `--save-rates FILE` | | Save this run's rates for use with `--rates`. |
| `--out DIR` | `ivtunes_out` | Output folder. |

The minimum number of calls (100) and the evidence prior (10) are fixed at the values used in the paper.

## 4. Method

4.1 Predictions. A read's prediction is its most probable class among the barcodes and the reject class. Reads whose most probable
class is reject have no prediction. The score is `confidence_score`, binned at 0.001. A cutoff `c` keeps predictions with
score >= `c`.

4.2 Read sets. Primary alignments with MAPQ >= 60 and an aligned query length of at least 80% of the read. IVT reads are those
aligned to a sequence named in the `ivt` column and carry the barcode paired with it. Sample reads are the other reads that pass.
Reads that fail are left out of the calibration but are still assigned in the output.

4.3 Counts. In-panel calls are predictions to a loaded barcode. `K[a, b, c]` is the number of IVT reads of barcode `a` called `b`
with score >= `c`, and `m[b, c]` the number of sample reads called `b` with score >= `c`.

4.4 Evidence prior (K = 10). For IVT barcode `a` at cutoff `c`, let `M` and `N` be its misassigned and in-panel IVT calls at or above `c`, and
`g` the misassignment rate over the stretch from `c` down to the last cutoff with at least `K` misassigned calls above it. The
misassigned count is estimated as `(M + K) / (N + K / g) * N` and split among destinations in that stretch's proportions, and the
correct count is `N` minus that. Counts with `M >= K` are unchanged.

4.5 Transfer rates. `r(a -> b, c)` is the count from 4.4 divided by `a`'s in-panel IVT calls at no cutoff.

4.6 Proportions. `pi` solves `m[b, 0] = sum_a pi[a] r(a -> b, 0)` over the loaded barcodes. If the solution has a negative
proportion (a sample absent or nearly so), the non-negative least-squares solution is used instead, which sets that sample to zero.

4.7 Predicted precision. `P[b](c) = pi[b] r(b -> b, c) / sum_a pi[a] r(a -> b, c)`.

4.8 Cutoff. The lowest `c` with `P[b](c) >= target` and `m[b, c] >= 100` (status `calibrated`). If there is none, the `c` with the
highest `P[b](c)` among those with `m[b, c] >= 100`, lowest `c` on ties (status `target not reached`); that highest value is the
barcode's reach. A barcode gets no cutoff (status `too few reads`) if no `c` has 100 calls, or if its sample's estimated reads,
`pi[b]` times the run's in-panel sample calls, are fewer than 100.

4.9 Predicted retention. `m[b, c] / m[b, 0]`.

4.10 Published thresholds. Read off WarpDemuX's own calls: for each barcode, one bin above the highest score among reads predicted
as that barcode but not assigned to it, and no higher than the lowest score among the reads assigned to it.

4.11 Range. The range of a predicted precision is the central 90% of its values over 1,000 resamples of the run's reads. Each
barcode's IVT reads are resampled over called barcode and score bin, the sample reads over barcode and score bin, and 4.4 to 4.7 are
repeated on each resample at the chosen cutoff. It covers counting noise only, and is not given where fewer than 10 misassigned IVT
reads are behind the cutoff, or with `--rates`.

## 5. Outputs

| File | Contents |
|---|---|
| `cutoffs.tsv` | Per barcode: status, cutoff, predicted precision and its range, predicted retention, misassigned IVT reads behind the cutoff, estimated proportion, published threshold and the predicted precision there. |
| `assignments.tsv.gz` | Every read in the WarpDemuX output: `read_id`, barcode or `unassigned`, score. |
| `report.pdf` | Predicted precision against cutoff for each barcode, marking the target, the chosen cutoff and the published threshold, and the cutoff table. |
| `rates.tsv` | With `--save-rates`: the rates on the grid, with the model and loaded barcodes. |
| `ivtunes.log` | Inputs, versions and the checks below. |

## 6. Checks

Errors

- rRNA or tRNA model, design barcodes missing from the WarpDemuX columns, or columns that do not match `--model`
- applying the thresholds of 4.10 to the predictions of 4.1 reproduces `predicted_barcode` for fewer than 99.9% of reads
- a loaded barcode with no IVT reads and no `--rates`
- an IVT whose reads are mostly called to another loaded barcode than the one the design table gives it
- `--rates` from a different model or set of loaded barcodes

Warnings

- WDX4b, WDX4c or WDX6
- a barcode of the model that is not in the design table but receives more than 5% of the calls
- fewer than 90% of WarpDemuX read IDs found in the BAM
- fewer than 2,000 IVT reads on a barcode
- fewer than 10 misassigned IVT reads behind a chosen cutoff (no range is given)
- a barcode with status `target not reached` or `too few reads`
- a sample estimated at less than 10% of the library (its predicted precision is then less reliable)

## 7. Example files

- `examples/design_template.tsv`
- `examples/ivt_sequences.fa`, the four IVT sequences used in the paper
- `examples/fc1_wdx4/`, part of run 1 of the paper (WDX4): all IVT reads and 5% of the other reads, without read sequences
- `examples/walkthrough/`, basecalled reads of the same run for the README's walkthrough: all IVT reads, and sample reads from one
  chromosome of each species, with WarpDemuX's output for them and the design table

## 8. Tests

- Unit tests on hand-worked cases, including the paper's worked example (bc05, WDX4 run 1: 96.84% at c = 0.23 and 99.02% at
  c = 0.621).
- Regression against the paper's cutoffs and predicted precisions for WDX4 and WDX10, both runs, targets 99, 99.5 and 99.9%.
- End to end on the example run: its cutoffs at a 99.5% target.
- The README's walkthrough, from basecalled reads through mapping to cutoffs, compared with the README's table within a margin
  (`checks/check_walkthrough.py`; run by the automatic tests on GitHub, which install minimap2 and samtools).
- Simulated libraries with known rates and proportions, including a rare sample.
- Simulated libraries: the 90% range holds the true precision at the cutoff in about 90% of cases.

## 9. Open questions

- packaging (PyPI, Bioconda)
- an `apply` command for saved cutoffs
