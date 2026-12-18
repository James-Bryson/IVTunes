# IVTunes

Sets a confidence cutoff for each barcode of a WarpDemuX run so that the barcode reaches a chosen precision, using IVT controls
sequenced in the same run (IVT normalisation; Bryson et al., in preparation).

The design is in [SPEC.md](SPEC.md).

## Installation

IVTunes needs Python 3.11 or later and runs on Linux and macOS (pysam, which reads the BAM, does not support Windows; use WSL
there).

```
git clone https://github.com/James-Bryson/IVTunes.git
cd IVTunes
pip install .
```

This installs the `ivtunes` command and its dependencies.

## Example

The repository includes part of run 1 of the paper (WDX4: all of its IVT reads and 5% of its other reads, without read sequences).
From the repository folder:

```
ivtunes calibrate --warpdemux examples/fc1_wdx4/warpdemux --bam examples/fc1_wdx4/reads.bam --design examples/fc1_wdx4/design.tsv --target 99.5 --out example_out
```

This takes about ten seconds and prints:

```
IVTunes: WDX4_rna004_v1_0, target 99.5%

  barcode               status                cutoff               predicted  retention
  bc03 (ATH)            calibrated             0.144    99.51% (+0.08/-0.07)      99.4%
  bc04 (HSAP)           calibrated             0.863    99.51% (+0.16/-0.18)      91.1%
  bc05 (MMUS)           calibrated             0.829    99.51% (+0.21/-0.21)      80.2%
  bc07 (SCER)           calibrated             0.712    99.50% (+0.15/-0.16)      90.8%
```

The cutoffs, predicted precisions and retentions should match exactly; the ranges in brackets can differ by about 0.01 points (see
[The range of a predicted precision](#the-range-of-a-predicted-precision)). The example is for trying IVTunes only; the rates used
on your runs must come from your own IVT controls.

## Usage

```
ivtunes calibrate --warpdemux wdx_out/ --bam run.bam --design design.tsv --target 99.5 --out ivtunes_out/
```

`--warpdemux` is the WarpDemuX output folder, `--bam` the reads mapped as below, `--design` the table naming the IVT control on each
loaded barcode, and `--target` the precision wanted, in percent. The output folder holds the cutoffs (`cutoffs.tsv`), each read's
barcode at those cutoffs (`assignments.tsv.gz`), a report (`report.pdf`) and a log (`ivtunes.log`); see [Outputs](#outputs).

### Runs without IVT controls

A run without IVT controls can use rates from one of your runs that had them, with the same model and loaded barcodes. Save them
with `--save-rates rates.tsv`, then run the other with `--rates rates.tsv` and the first run's design table, changing only the sample
names; its reads can be mapped to the genome alone. The rates are used as a whole, in place of any IVT reads in the run, and no range
is given.

## Outputs

| File | Contents |
|---|---|
| `cutoffs.tsv` | One row per loaded barcode: its cutoff and what is predicted there. |
| `assignments.tsv.gz` | One row per read in the WarpDemuX output: its barcode at the new cutoffs, or `unassigned`, and its confidence score. |
| `report.pdf` | For each barcode, predicted precision against the cutoff, marking the target, the chosen cutoff and WarpDemuX's own threshold; the table of cutoffs; any warnings. |
| `ivtunes.log` | The inputs and versions, the read counts for each barcode, and the checks made on the inputs. |

To apply the cutoffs, take each read's barcode from `assignments.tsv.gz` in place of WarpDemuX's own assignment.

Columns of `cutoffs.tsv`:

| Column | Meaning |
|---|---|
| `barcode`, `sample` | The loaded barcode and the sample named for it in the design table. |
| `status` | `calibrated`: the lowest cutoff predicted to reach the target. `target not reached`: no cutoff is predicted to reach it, and the one with the highest prediction is given. `too few reads`: no cutoff is set and the barcode's reads are unassigned. |
| `cutoff` | Calls to the barcode with a confidence at or above this are kept. |
| `predicted_precision`, `predicted_low`, `predicted_high` | The precision predicted at the cutoff, in percent, and its 90% range. |
| `predicted_retention` | Of the sample reads called to the barcode, the percentage kept at the cutoff. |
| `misassigned_ivt_behind` | IVT reads of the other barcodes called to this one at or above the cutoff. |
| `estimated_proportion` | The sample's estimated share of the reads called to a loaded barcode. |
| `published_threshold`, `predicted_precision_at_published` | WarpDemuX's own threshold for the barcode in this run, and the precision predicted there. |

## Preparing the reference

Every loaded barcode carries an IVT control, and the reads are mapped to the samples' genome and the IVT sequences together, so
that each IVT read is labelled by the control it aligns to:

```
awk 1 genome.fa ivt_controls.fa > reference.fa
samtools fastq basecalled.bam | minimap2 -ax splice -uf -k14 --secondary=no reference.fa - | samtools sort -o run.bam
```

`awk 1` joins the files like `cat` but ends each with a newline; with `cat`, a genome file without a final newline would swallow
the first IVT header. For a gzipped genome: `gzip -dc genome.fa.gz | awk 1 - ivt_controls.fa > reference.fa`.

These are the mapping settings used in the paper, against a genome. Mapping to a transcriptome changes how MAPQ behaves and has not
been tested.

The IVT controls must be sequences that do not occur in the samples (the paper used firefly and Renilla luciferase, AmpR and mRFP1;
`examples/ivt_controls.fa`). The design table gives the IVT on each loaded barcode by its name, the first word of its FASTA header
(`examples/design_template.tsv`). List every IVT control used in the run; any other sequence in the reference counts as sample.

## The range of a predicted precision

Each predicted precision comes with a 90% range from 1,000 resamples of the run's IVT and sample reads. It covers counting noise
only, and assumes a sample's reads are misassigned as its IVT's are. On the paper's runs (targets 99, 99.5 and 99.9%), the
precision measured on ground-truth reads fell inside the range in 27 of 30 cases for three of the four samples. For the fourth
(yeast, with the Renilla control) it was 0.14 to 0.24 points above the prediction in 9 of 10 cases, on both flow cells and with
both models, so a sample can sit outside its range, in either direction.

The resamples are drawn with a fixed seed, so a run gives the same range every time on one installation. Different versions of
numpy draw them differently, which moves the bounds by about 0.01 points; the cutoffs and predicted precisions do not change.

No range is given where fewer than 10 misassigned IVT reads are behind the cutoff; the prediction there usually rests mainly on IVT
misassignment rates at lower cutoffs (the evidence prior).

## Tests

```
python tests/run.py          # or: pip install ".[test]", then pytest
```

Seven further tests compare IVTunes with the analysis of the paper: its cutoffs, its curves and the worked example of its
Supplementary Figure 7. They need the paper's analysis files, which are not in this repository, and are skipped without them
(`IVTUNES_PAPER_ROOT` points to that folder).

## Citing IVTunes

If you use IVTunes, please cite:

Bryson, J. et al. Systematic benchmark of demultiplexing workflows for direct RNA sequencing. In preparation.

## Licence

MIT; see [LICENSE](LICENSE).
