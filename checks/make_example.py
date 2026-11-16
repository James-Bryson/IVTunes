"""Builds examples/fc1_wdx4 from run 1 of the paper (WDX4): every read whose primary alignment is on an IVT contig, and 5% of the
other reads, chosen by a hash of the read ID. The BAM keeps the primary alignment records without sequences, qualities or tags,
and a header with the reference contigs only; command.json keeps WarpDemuX's settings without its paths.
Run from the tool folder with the full inputs in devdata/full."""
import glob
import gzip
import hashlib
import json
import os
import shutil

import pysam

SHARE = 0.05
SRC = "devdata/full"
WDX = glob.glob(f"{SRC}/flowcell1_warpdemux_final/warpdemux_*")[0]
OUT = "examples/fc1_wdx4"


def chosen(read_id: str) -> bool:
    return int.from_bytes(hashlib.sha1(read_id.encode()).digest()[:8], "big") < SHARE * 2 ** 64


def main():
    with open(f"{SRC}/design_FC1.tsv") as fh:
        ivt_contigs = {line.split("\t")[1] for line in fh.read().splitlines()[1:] if line.strip()}
    with pysam.AlignmentFile(f"{SRC}/flowcell1_combined_v6.sorted.bam") as bam:
        ivt_reads = {r.query_name for r in bam.fetch(until_eof=True)
                     if not (r.is_secondary or r.is_supplementary or r.is_unmapped) and r.reference_name in ivt_contigs}

    if os.path.exists(OUT):
        shutil.rmtree(OUT)
    os.makedirs(f"{OUT}/warpdemux/predictions")
    shards = sorted(glob.glob(f"{WDX}/predictions/barcode_predictions_*.csv.gz"), key=lambda f: int(f.rsplit("_", 1)[1].split(".")[0]))
    keep, header = set(), None
    with gzip.open(f"{OUT}/warpdemux/predictions/barcode_predictions_0.csv.gz", "wt") as out:
        for f in shards:
            with gzip.open(f, "rt") as fh:
                first = fh.readline()
                if header is None:
                    header = first
                    out.write(header)
                assert first == header, f
                for line in fh:
                    rid = line.split(",", 1)[0]
                    if rid in ivt_reads or chosen(rid):
                        keep.add(rid)
                        out.write(line)
    with open(f"{WDX}/command.json") as fh:
        command = json.load(fh)
    for path_field in ("input", "output", "read_id_csv", "export"):
        command.pop(path_field, None)
    with open(f"{OUT}/warpdemux/command.json", "w") as fh:
        json.dump(command, fh, indent=2)
        fh.write("\n")

    with pysam.AlignmentFile(f"{SRC}/flowcell1_combined_v6.sorted.bam") as bam:
        header = {"HD": bam.header.to_dict()["HD"], "SQ": bam.header.to_dict()["SQ"]}
        with pysam.AlignmentFile(f"{OUT}/reads.bam", "wb", header=header) as out:
            written = 0
            for r in bam.fetch(until_eof=True):
                if r.is_secondary or r.is_supplementary or r.query_name not in keep:
                    continue
                a = pysam.AlignedSegment(out.header)
                a.query_name, a.flag, a.mapping_quality = r.query_name, r.flag, r.mapping_quality
                a.reference_id = -1 if r.is_unmapped else out.get_tid(r.reference_name)
                a.reference_start = r.reference_start
                a.cigartuples = r.cigartuples
                out.write(a)
                written += 1
    shutil.copy(f"{SRC}/design_FC1.tsv", f"{OUT}/design.tsv")
    print(f"{len(keep):,} reads in the predictions ({len(keep & ivt_reads):,} on IVT contigs); {written:,} BAM records")


if __name__ == "__main__":
    main()
