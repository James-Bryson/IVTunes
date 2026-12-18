# IVTunes

Sets a confidence cutoff for each barcode of a WarpDemuX run so that the barcode reaches a chosen precision, using IVT spike-ins
sequenced in the same run (IVT normalisation; Bryson et al., in preparation).

The design is in [SPEC.md](SPEC.md).

## Installation

IVTunes needs Python 3.11 or later and runs on Linux and macOS (pysam, which reads the BAM, does not support Windows; use WSL
there).

In the folder where you want the copy, clone the repository and install it in an environment of its own:

```
git clone https://github.com/James-Bryson/IVTunes.git
cd IVTunes
python3 -m venv env
source env/bin/activate
pip install .
```

This installs the `ivtunes` command and its dependencies into the folder `env`. In a new terminal, run `source env/bin/activate`
again before using `ivtunes`. Any other Python environment will do in its place.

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
on your runs must come from your own IVT spike-ins.

This example starts from reads that are already mapped. The [Walkthrough](#walkthrough) starts a step earlier, from basecalled
reads, and builds the reference and the mapped file.

## Usage

```
ivtunes calibrate --warpdemux wdx_out/ --bam run.bam --design design.tsv --target 99.5 --out ivtunes_out/
```

`--warpdemux` is the WarpDemuX output folder, `--bam` the reads mapped as in the [Walkthrough](#walkthrough), `--design` the table
naming the IVT paired with each loaded barcode, and `--target` the precision wanted, in percent. The output folder holds the
cutoffs (`cutoffs.tsv`), each read's barcode at those cutoffs (`assignments.tsv.gz`), a report (`report.pdf`) and a log
(`ivtunes.log`); see [Outputs](#outputs).

### Runs without IVT spike-ins

A run without IVT spike-ins can use rates from one of your runs that had them, with the same model and loaded barcodes. Save them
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

## Walkthrough

IVTunes takes three inputs: the WarpDemuX output folder, the reads mapped to a reference that includes the IVT sequences, and a
design table naming the IVT paired with each loaded barcode. WarpDemuX writes the first. This walkthrough makes the other two and
runs IVTunes on them, with reads from run 1 of the paper. Each step gives the command for the example, then what changes for your
own run.

The example is in `examples/walkthrough`: 74,007 basecalled reads (`basecalled.bam`), WarpDemuX's output for them (`warpdemux/`)
and the design table (`design.tsv`). Besides IVTunes it needs [minimap2](https://github.com/lh3/minimap2),
[samtools](https://www.htslib.org) and about 3 GB of memory, and takes under a minute. `./run.sh` in that folder runs every step in
one go.

Start in the repository folder, with IVTunes installed ([Installation](#installation)):

```
cd examples/walkthrough
```

### 1. The genome

The run's four samples are Arabidopsis, human, mouse and yeast. To stay small, the example uses one chromosome of each (35 MB to
download):

```
mkdir -p genome
curl -o genome/arabidopsis.fa.gz https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-59/fasta/arabidopsis_thaliana/dna/Arabidopsis_thaliana.TAIR10.dna.chromosome.4.fa.gz
curl -o genome/human.fa.gz https://ftp.ensembl.org/pub/release-112/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.22.fa.gz
curl -o genome/mouse.fa.gz https://ftp.ensembl.org/pub/release-112/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna.chromosome.19.fa.gz
curl -o genome/yeast.fa.gz https://ftp.ensembl.org/pub/release-112/fasta/saccharomyces_cerevisiae/dna/Saccharomyces_cerevisiae.R64-1-1.dna.chromosome.IV.fa.gz
```

For your own run, use the whole genome of each species in the library, which is usually a single file you already have. One
chromosome per species is a shortcut for this example only.

### 2. The IVT sequences

The IVT sequences are in one FASTA file. The paper's four (firefly and Renilla luciferase, AmpR and mRFP1) are in
`examples/ivt_sequences.fa`:

```
grep ">" ../ivt_sequences.fa
```

It prints their names:

```
>IVT_Renilla_luciferase
>IVT_Firefly_luciferase
>IVT_mRFP1
>IVT_AmpR
```

For your own run, make this FASTA file from your own IVT sequences (`>ivt_name_1`, then its sequence on the next line, and so
on). The IVT sequences must not be present within the samples.

### 3. The reference

The reads are mapped to the genome and the IVT sequences together, so that each IVT read is identified by the IVT sequence it
aligns to. The reference is the genome files followed by the IVT file:

```
gzip -dc genome/arabidopsis.fa.gz genome/human.fa.gz genome/mouse.fa.gz genome/yeast.fa.gz | awk 1 - ../ivt_sequences.fa > reference.fa
grep ">" reference.fa
```

The second command lists what the reference holds, here the four chromosomes and the four IVT sequences:

```
>4 dna:chromosome chromosome:TAIR10:4:1:18585056:1 REF
>22 dna:chromosome chromosome:GRCh38:22:1:50818468:1 REF
>19 dna:chromosome chromosome:GRCm39:19:1:61420004:1 REF
>IV dna:chromosome chromosome:R64-1-1:IV:1:1531933:1 REF
>IVT_Renilla_luciferase
>IVT_Firefly_luciferase
>IVT_mRFP1
>IVT_AmpR
```

For your own run, list your genome file or files, then your IVT file. Without gzip it is
`awk 1 genome.fa ivt_sequences.fa > reference.fa`.

Every sequence in the reference needs a unique name. The example has this because its chromosomes are numbered differently (4,
22, 19 and IV). When you merge the genomes of several species yourself, adding a species label in front of each name before
merging keeps them unique.

### 4. Mapping

```
samtools fastq basecalled.bam | minimap2 -ax splice -uf -k14 --secondary=no reference.fa - | samtools sort -o run.bam
samtools index run.bam
samtools idxstats run.bam
```

The last command gives, for each sequence of the reference, its length and the number of reads mapped to it (the final line counts
the reads that did not map, in its last column):

```
4	18585056	13793	0
22	50818468	4996	0
19	61420004	4231	0
IV	1531933	8940	0
IVT_Renilla_luciferase	971	9119	0
IVT_Firefly_luciferase	971	8957	0
IVT_mRFP1	678	14874	0
IVT_AmpR	861	9298	0
*	0	0	4
```

Every IVT sequence should have reads here. For your own run, `basecalled.bam` is the basecaller's output for the run that WarpDemuX
demultiplexed. These are the mapping settings of the paper, against a genome; mapping to a transcriptome changes how MAPQ behaves
and has not been tested.

### 5. The design table

The example's design table:

```
cat design.tsv
```

It prints:

```
barcode	ivt	sample
WDX_bc03	IVT_AmpR	ATH
WDX_bc04	IVT_mRFP1	HSAP
WDX_bc05	IVT_Firefly_luciferase	MMUS
WDX_bc07	IVT_Renilla_luciferase	SCER
```

It has one line per loaded barcode, with the columns separated by tabs:

| Column | Contents |
|---|---|
| `barcode` | The WarpDemuX barcode, written `WDX_bc03`, `bc03` or `3`. |
| `ivt` | The IVT paired with that barcode, by its name in the reference (the first word of its header line). |
| `sample` | Optional: a name for the sample, used in the outputs. |

For your own run, copy `examples/design_template.tsv` and edit it, keeping the tabs. List every barcode that was loaded; each is
paired with its own IVT. IVTunes stops when the table names an IVT sequence that is not in the reference, or when an IVT's reads
are mostly called to another barcode than the table gives it, and it warns when a barcode outside the table receives more than 5%
of the calls.

### 6. IVTunes

```
ivtunes calibrate --warpdemux warpdemux --bam run.bam --design design.tsv --target 99.5 --out ivtunes_out
```

It prints:

```
IVTunes: WDX4_rna004_v1_0, target 99.5%

  barcode               status                cutoff               predicted  retention
  bc03 (ATH)            calibrated             0.143    99.50% (+0.08/-0.07)      99.2%
  bc04 (HSAP)           calibrated             0.863    99.52% (+0.16/-0.17)      90.3%
  bc05 (MMUS)           calibrated             0.829    99.50% (+0.21/-0.23)      81.2%
  bc07 (SCER)           calibrated             0.712    99.50% (+0.15/-0.15)      91.8%
```

The cutoffs match those of the [Example](#example) to within 0.001. This walkthrough was run with minimap2 2.31 and samtools 1.24.
The exact version should matter little, as the paper's own mapping of these reads, made with minimap2 2.26, agrees with this one
for 99.8% of them. For your own run, `--warpdemux` is the output folder as WarpDemuX wrote it and `--target` the precision you
want; [Outputs](#outputs) describes what is written.

## The range of a predicted precision

Each predicted precision comes with a 90% range from 1,000 resamples of the run's IVT and sample reads. It covers counting noise
only, and assumes a sample's reads are misassigned as its IVT's are. On the paper's runs (targets 99, 99.5 and 99.9%), the
precision measured on ground-truth reads fell inside the range in 27 of 30 cases for three of the four samples. For the fourth
(yeast, with the Renilla IVT) it was 0.14 to 0.24 points above the prediction in 9 of 10 cases, on both flow cells and with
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

Bryson, J. et al. Benchmarking and IVT-based recalibration of barcode demultiplexing for nanopore direct RNA sequencing. In preparation.

## Licence

MIT; see [LICENSE](LICENSE).
