"""Builds examples/walkthrough, the inputs of the README's walkthrough, from run 1 of the paper (WDX4): every read whose primary alignment is on an IVT
contig, and reads from one chromosome of each sample's genome (Arabidopsis 4, human 22, mouse 19, yeast IV), thinned so that the
four samples keep the proportions they had in the run. The four chromosomes have different names (4, 22, 19, IV), so their
files can be joined as downloaded; with human 19 and mouse 19 each genome's sequences would first need a label. The reads are written unaligned, as they came from the basecaller (in
their original orientation, without quality scores or tags), with WarpDemuX's predictions for the same reads.

Only sample reads that passed the alignment filter in the paper's mapping (MAPQ >= 60, at least 80% of the read aligned) are
taken. A read that maps equally well to its chromosome and elsewhere in the genome fails that filter on MAPQ; against a reference
of one chromosome per species it has nowhere else to go and would pass, which adds reads the full-genome mapping leaves out
(about 1,100 human and 1,700 mouse reads when they were kept, with human 19) and shifts the proportions and with them the cutoffs.

Run from the tool folder with the full inputs in devdata/full. Writes basecalled.bam, design.tsv and warpdemux/ in
examples/walkthrough and, for checking the walkthrough's mapping against the paper's, devdata/mapping_check/paper_mapping.tsv."""
import glob
import gzip
import hashlib
import io
import json
import os
import shutil

import pysam

SRC = "devdata/full"
WDX = glob.glob(f"{SRC}/flowcell1_warpdemux_final/warpdemux_*")[0]
OUT = "examples/walkthrough"
CHECK = "devdata/mapping_check"
CHROMOSOMES = ("ATH_4", "HSAP_22", "MMUS_19", "SCER_IV")           # one chromosome of each sample's genome


def fraction(read_id: str) -> float:
    return int.from_bytes(hashlib.sha1(read_id.encode()).digest()[:8], "big") / 2 ** 64


def passes(r) -> bool:
    n = r.infer_read_length() or 0
    return r.mapping_quality >= 60 and n > 0 and r.query_alignment_length / n >= 0.8


def primary(bam):
    for r in bam.fetch(until_eof=True):
        if not (r.is_secondary or r.is_supplementary or r.is_unmapped):
            yield r


def main():
    with open(f"{SRC}/design_FC1.tsv") as fh:
        ivt_contigs = {line.split("\t")[1] for line in fh.read().splitlines()[1:] if line.strip()}
    with pysam.AlignmentFile(f"{SRC}/flowcell1_combined_v6.sorted.bam") as bam:
        passing, genome = dict.fromkeys(CHROMOSOMES, 0), {c.split("_")[0]: 0 for c in CHROMOSOMES}
        for r in primary(bam):
            if r.reference_name not in ivt_contigs and passes(r):
                genome[r.reference_name.split("_")[0]] += 1                         # contigs are named <sample>_<chromosome>
                if r.reference_name in passing:
                    passing[r.reference_name] += 1
    share = {c: genome[c.split("_")[0]] / sum(genome.values()) for c in CHROMOSOMES}   # each sample's share of the run's passing reads
    total = min(passing[c] / share[c] for c in CHROMOSOMES)                         # the scarcest sample sets the size
    rate = {c: min(1.0, total * share[c] / passing[c]) for c in CHROMOSOMES}

    for path in (f"{OUT}/warpdemux", CHECK):                                        # only what this script writes
        if os.path.exists(path):
            shutil.rmtree(path)
    os.makedirs(f"{OUT}/warpdemux/predictions")
    os.makedirs(CHECK)
    keep, counts = set(), {}
    with pysam.AlignmentFile(f"{SRC}/flowcell1_combined_v6.sorted.bam") as bam, \
            pysam.AlignmentFile(f"{OUT}/basecalled.bam", "wb", header={"HD": {"VN": "1.6", "SO": "unsorted"}}) as out, \
            open(f"{CHECK}/paper_mapping.tsv", "w") as truth:
        truth.write("read_id\tcontig\tmapq\taligned_share\tpasses\n")
        rows = []
        for r in primary(bam):
            c = r.reference_name
            if not (c in ivt_contigs or (c in rate and passes(r) and fraction(r.query_name) < rate[c])):
                continue
            assert r.query_length == r.infer_read_length(), r.query_name                 # no hard clipping: the whole read is here
            rows.append((fraction(r.query_name + "order"), r.query_name, r.get_forward_sequence()))
            keep.add(r.query_name)
            key = (c if c in rate else "IVT", passes(r))
            counts[key] = counts.get(key, 0) + 1
            truth.write(f"{r.query_name}\t{c}\t{r.mapping_quality}\t{r.query_alignment_length / r.infer_read_length():.4f}\t{int(passes(r))}\n")
        for _, name, seq in sorted(rows):                                                # an order unrelated to where the reads map
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.flag, a.query_sequence = name, 4, seq
            a.reference_id, a.reference_start, a.mapping_quality = -1, -1, 0
            out.write(a)

    shards = sorted(glob.glob(f"{WDX}/predictions/barcode_predictions_*.csv.gz"), key=lambda f: int(f.rsplit("_", 1)[1].split(".")[0]))
    header, written = None, 0
    with open(f"{OUT}/warpdemux/predictions/barcode_predictions_0.csv.gz", "wb") as raw, \
            gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as packed, io.TextIOWrapper(packed) as out:   # no time stamp: the same bytes every build
        for f in shards:
            with gzip.open(f, "rt") as fh:
                first = fh.readline()
                if header is None:
                    header = first
                    out.write(header)
                assert first == header, f
                for line in fh:
                    if line.split(",", 1)[0] in keep:
                        out.write(line)
                        written += 1
    with open(f"{WDX}/command.json") as fh:
        command = json.load(fh)
    for path_field in ("input", "output", "read_id_csv", "export"):
        command.pop(path_field, None)
    with open(f"{OUT}/warpdemux/command.json", "w") as fh:
        json.dump(command, fh, indent=2)
        fh.write("\n")
    shutil.copy(f"{SRC}/design_FC1.tsv", f"{OUT}/design.tsv")

    print(f"{len(keep):,} reads written; {written:,} with WarpDemuX predictions")
    print("  each sample's share of the run's passing reads: " + ", ".join(f"{c} {share[c]:.2%}" for c in CHROMOSOMES))
    for c in list(CHROMOSOMES) + ["IVT"]:
        ok, bad = counts.get((c, True), 0), counts.get((c, False), 0)
        print(f"  {c:8s} {ok + bad:7,} reads, {ok:7,} passing the alignment filter in the paper's mapping"
              + (f"  (kept {rate[c]:.1%} of the chromosome's passing reads)" if c in rate else ""))
    sample = sum(counts.get((c, True), 0) for c in CHROMOSOMES)
    print("  shares among the passing sample reads: " + ", ".join(f"{c} {counts.get((c, True), 0) / sample:.1%}" for c in CHROMOSOMES))


if __name__ == "__main__":
    main()
