#!/bin/bash
# The walkthrough of the README, every step in one go. Needs minimap2, samtools, curl and ivtunes. Run it as ./run.sh
set -euo pipefail
cd "$(dirname "$0")"

# 1. The genome: one chromosome of each of the four samples
mkdir -p genome
curl -o genome/arabidopsis.fa.gz https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-59/fasta/arabidopsis_thaliana/dna/Arabidopsis_thaliana.TAIR10.dna.chromosome.4.fa.gz
curl -o genome/human.fa.gz https://ftp.ensembl.org/pub/release-112/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.22.fa.gz
curl -o genome/mouse.fa.gz https://ftp.ensembl.org/pub/release-112/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna.chromosome.19.fa.gz
curl -o genome/yeast.fa.gz https://ftp.ensembl.org/pub/release-112/fasta/saccharomyces_cerevisiae/dna/Saccharomyces_cerevisiae.R64-1-1.dna.chromosome.IV.fa.gz

# 2. The IVT sequences
grep ">" ../ivt_sequences.fa

# 3. The reference: the genome files, then the IVT sequences
gzip -dc genome/arabidopsis.fa.gz genome/human.fa.gz genome/mouse.fa.gz genome/yeast.fa.gz | awk 1 - ../ivt_sequences.fa > reference.fa
grep ">" reference.fa

# 4. Mapping, and the reads on each sequence of the reference
samtools fastq basecalled.bam | minimap2 -ax splice -uf -k14 --secondary=no reference.fa - | samtools sort -o run.bam
samtools index run.bam
samtools idxstats run.bam

# 5. The design table
cat design.tsv

# 6. IVTunes
ivtunes calibrate --warpdemux warpdemux --bam run.bam --design design.tsv --target 99.5 --out ivtunes_out
