# IVTunes

Sets a confidence cutoff for each barcode of a WarpDemuX run so that the barcode reaches a chosen precision, using IVT controls
sequenced in the same run (IVT normalisation; Bryson et al., in preparation).

In development. The design is in [SPEC.md](SPEC.md).

## Installation

IVTunes needs Python 3.11 or later and runs on Linux and macOS (pysam, which reads the BAM, does not support Windows; use WSL
there). From a copy of this repository:

```
pip install .
```

This installs the `ivtunes` command and its dependencies.

## Usage

```
ivtunes calibrate --warpdemux wdx_out/ --bam run.bam --design design.tsv --target 99.5 --out ivtunes_out/
```

`--warpdemux` is the WarpDemuX output folder, `--bam` the reads mapped as below, `--design` the table naming the IVT control on each
loaded barcode, and `--target` the precision wanted, in percent. The output folder holds the cutoffs (`cutoffs.tsv`), each read's
barcode at those cutoffs (`assignments.tsv.gz`), a report (`report.pdf`) and a log (`ivtunes.log`).

To try it on part of run 1 of the paper (WDX4: all of its IVT reads and 5% of its other reads, without read sequences):

```
ivtunes calibrate --warpdemux examples/fc1_wdx4/warpdemux --bam examples/fc1_wdx4/reads.bam --design examples/fc1_wdx4/design.tsv --target 99.5 --out example_out/
```

The cutoffs should be 0.144, 0.863, 0.829 and 0.712. The example is for trying IVTunes only; the rates used on your runs must come
from your own IVT controls.

### Runs without IVT controls

A run without IVT controls can use rates from one of your runs that had them, with the same model and loaded barcodes. Save them
with `--save-rates rates.tsv`, then run the other with `--rates rates.tsv` and the first run's design table, changing only the sample
names; its reads can be mapped to the genome alone. The rates are used as a whole, in place of any IVT reads in the run, and no range
is given.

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

No range is given where fewer than 10 misassigned IVT reads are behind the cutoff; the prediction there usually rests mainly on IVT
misassignment rates at lower cutoffs (the evidence prior).

## Tests

```
python tests/run.py          # or: pip install ".[test]", then pytest
```

The regression tests against the paper's analysis run when `IVTUNES_PAPER_ROOT` points to the analysis folder.

## Citing IVTunes

If you use IVTunes, please cite:

Bryson, J. et al. Systematic benchmark of demultiplexing workflows for direct RNA sequencing. In preparation.

## Licence

MIT; see [LICENSE](LICENSE).
