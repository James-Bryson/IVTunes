"""Reading the inputs: design table, WarpDemuX folder, BAM, and counting. Small files are written to a temporary folder."""
import contextlib
import gzip
import json
import os
import re
import tempfile

import numpy as np
import pysam

from ivtunes.bam import classify_reads
from ivtunes.counts import count_calls
from ivtunes.design import barcode_number, read_design
from ivtunes.warpdemux import published_thresholds, read_predictions, self_check


@contextlib.contextmanager
def raises(exc, match):
    try:
        yield
    except exc as e:
        assert re.search(match, str(e)), f"{e!r} does not match {match!r}"
    else:
        raise AssertionError(f"{exc.__name__} not raised")


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "wt") as fh:
        fh.write(text)


def test_barcode_names():
    assert [barcode_number(x) for x in ("WDX_bc03", "bc03", "BC07", "03", "3", " 12 ")] == [3, 3, 7, 3, 3, 12]
    with raises(ValueError, "cannot read"):
        barcode_number("SCBC-01")


def test_design_table():
    with tempfile.TemporaryDirectory() as d:
        write(f"{d}/design.tsv", "barcode\tivt_contig\tsample\nWDX_bc03\tIVT_A\tleaf\nbc04\tIVT_B\t\n# a comment\n7\tIVT_C\troot\n")
        design = read_design(f"{d}/design.tsv")
        assert design.barcodes == [3, 4, 7] and design.ivt_contigs == ["IVT_A", "IVT_B", "IVT_C"]
        assert design.samples == ["leaf", "bc04", "root"] and design.ivt_index() == {"IVT_A": 0, "IVT_B": 1, "IVT_C": 2}
        write(f"{d}/dup.tsv", "barcode\tivt_contig\nbc03\tIVT_A\nbc03\tIVT_B\n")
        with raises(ValueError, "more than once"):
            read_design(f"{d}/dup.tsv")
        write(f"{d}/bad.tsv", "bc\tivt\nbc03\tIVT_A\n")
        with raises(ValueError, "first columns"):
            read_design(f"{d}/bad.tsv")
        write(f"{d}/spaces.tsv", "barcode  ivt_contig\nbc03  IVT_A\nbc04  IVT_B\n")
        with raises(ValueError, "tab-separated"):
            read_design(f"{d}/spaces.tsv")


HEADER = "#read_id,predicted_barcode,confidence_score,p03,p04,p05,p07,p-1\n"
ROWS = ["r1,3,0.85,0.9,0.05,0.03,0.01,0.01",        # barcode 3, kept by WarpDemuX
        "r2,-1,0.0,0.05,0.45,0.0,0.45,0.05",        # tie between 4 and 7: the higher number, 7
        "r3,-1,0.1,0.2,0.1,0.05,0.05,0.6",          # reject class most probable: no prediction
        "r4,5,0.5,0.05,0.05,0.7,0.0,0.2",           # barcode 5, kept
        "r5,-1,0.3,0.05,0.05,0.6,0.1,0.2"]          # barcode 5, below WarpDemuX's threshold


def warpdemux_run(d, model="WDX4_rna004_v1_0", command=True):
    run = f"{d}/wdx_out/warpdemux_{model}_x"
    write(f"{run}/predictions/barcode_predictions_0.csv.gz", HEADER + "\n".join(ROWS[:3]) + "\n")
    write(f"{run}/predictions/barcode_predictions_1.csv.gz", HEADER + "\n".join(ROWS[3:]) + "\n")
    if command:
        write(f"{run}/command.json", json.dumps({"command": "demux", "model_name": model}))
    return f"{d}/wdx_out"


def test_warpdemux_predictions():
    with tempfile.TemporaryDirectory() as d:
        pred = read_predictions(warpdemux_run(d))
        assert pred.model == "WDX4_rna004_v1_0" and pred.barcodes == [3, 4, 5, 7] and pred.warnings == []
        assert pred.read_id.tolist() == ["r1", "r2", "r3", "r4", "r5"]
        assert pred.barcode.tolist() == [3, 7, -1, 5, 5]
        assert pred.score_bin.tolist() == [850, 0, 100, 500, 300]
        thresholds = published_thresholds(pred)
        assert thresholds == {3: 850, 5: 301}          # bc05: just above the rejected 0.3, below the kept 0.5
        assert self_check(pred, thresholds) == 1.0
        # the same run found from its predictions folder
        again = read_predictions(f"{d}/wdx_out/warpdemux_WDX4_rna004_v1_0_x/predictions")
        assert again.read_id.tolist() == pred.read_id.tolist() and again.barcode.tolist() == pred.barcode.tolist()


def test_design_against_model():
    with tempfile.TemporaryDirectory() as d:
        write(f"{d}/design.tsv", "barcode\tivt_contig\nbc03\tIVT_A\nbc08\tIVT_B\n")
        with raises(ValueError, r"\[8\] are not among"):
            read_design(f"{d}/design.tsv").check_barcodes([3, 4, 5, 7])


def test_warpdemux_model_checks():
    with tempfile.TemporaryDirectory() as d:
        path = warpdemux_run(d)
        with raises(ValueError, "differs"):
            read_predictions(path, model="WDX10_rna004_v1_0")
    with tempfile.TemporaryDirectory() as d:
        path = warpdemux_run(d, command=False)
        with raises(ValueError, "give --model"):
            read_predictions(path)
        assert read_predictions(path, model="WDX4_rna004_v1_0").model == "WDX4_rna004_v1_0"
    with tempfile.TemporaryDirectory() as d:
        with raises(ValueError, "not supported"):
            read_predictions(warpdemux_run(d, model="WDX4_tRNA_rna004_v1_0"))
    with tempfile.TemporaryDirectory() as d:
        with raises(ValueError, "should have 6 barcodes"):
            read_predictions(warpdemux_run(d, model="WDX6_rna004_v1_0"))
    with tempfile.TemporaryDirectory() as d:
        assert "not been validated" in read_predictions(warpdemux_run(d, model="WDX4b_rna004_v1_0")).warnings[0]
    with tempfile.TemporaryDirectory() as d:
        with raises(ValueError, "no WarpDemuX predictions"):
            read_predictions(d)


def test_bam_classification():
    with tempfile.TemporaryDirectory() as d:
        header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "IVT_A", "LN": 1000}, {"SN": "chr1", "LN": 10000}]}
        reads = [("ivt", 0, 0, 60, "100M"),           # IVT read
                 ("sample", 0, 1, 60, "90M10S"),      # sample read, 90% aligned
                 ("short", 0, 1, 60, "70M30S"),       # 70% aligned: left out
                 ("lowq", 0, 1, 59, "100M"),          # MAPQ 59: left out
                 ("multi", 256, 1, 60, "100M"),       # secondary: ignored
                 ("multi", 4, -1, 0, None),           # its primary record is unmapped
                 ("ivt", 2048, 1, 60, "50M50H")]      # supplementary: ignored
        with pysam.AlignmentFile(f"{d}/r.bam", "wb", header=header) as out:
            for name, flag, ref, mapq, cigar in reads:
                a = pysam.AlignedSegment(out.header)
                a.query_name, a.flag, a.reference_id, a.mapping_quality = name, flag, ref, mapq
                a.reference_start = 100 if ref >= 0 else -1
                a.query_sequence = "A" * (50 if cigar == "50M50H" else 100)
                if cigar:
                    a.cigarstring = cigar
                out.write(a)
        rc = classify_reads(f"{d}/r.bam", {"IVT_A": 0}, wanted={"ivt", "sample", "missing"})
        assert rc.classes == {"ivt": 0, "sample": -1}
        assert rc.primary == 5 and rc.found == 2
        with raises(ValueError, r"\['IVT_a'\] are not in the BAM"):           # a misspelt contig in the design
            classify_reads(f"{d}/r.bam", {"IVT_A": 0, "IVT_a": 1})


def test_counts():
    barcode = np.array([3, 4, 6, -1, 7, 3, 4])
    score_bin = np.array([10, 20, 30, 40, 50, 60, 70])
    read_class = np.array([0, -1, 1, -1, -9, 1, 2])     # read 2 calls unused barcode 6; read 4 is not used
    ivt, sample = count_calls(barcode, score_bin, read_class, [3, 4, 7])
    expected_ivt = np.zeros_like(ivt)
    expected_ivt[0, 0, 10] = expected_ivt[1, 0, 60] = expected_ivt[2, 1, 70] = 1
    expected_sample = np.zeros_like(sample)
    expected_sample[1, 20] = 1
    assert np.array_equal(ivt, expected_ivt) and np.array_equal(sample, expected_sample)
