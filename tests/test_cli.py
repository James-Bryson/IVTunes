"""ivtunes calibrate end to end, on a small simulated run written as WarpDemuX output, a BAM and a design table."""
import contextlib
import gzip
import io
import json
import os
import tempfile

import numpy as np
import pysam

from ivtunes import calibrate
from ivtunes.cli import main
from ivtunes.pipeline import run

BARCODES = [3, 4, 5, 7]
CONTIGS = ["IVT_A", "IVT_B", "IVT_C", "IVT_D"]
CONFUSION = np.array([[0.970, 0.005, 0.010, 0.015], [0.006, 0.975, 0.008, 0.011],
                      [0.014, 0.006, 0.960, 0.020], [0.002, 0.009, 0.012, 0.977]])


def simulated_run(d, seed=0, proportions=(0.45, 0.15, 0.14, 0.26), ivt_per_barcode=3000, sample_reads=20000):
    """WarpDemuX folder, BAM and design for a 4-plex run. Correct calls score high and misassigned calls low."""
    rng = np.random.default_rng(seed)
    true = np.concatenate([np.repeat(np.arange(4), ivt_per_barcode), rng.choice(4, sample_reads, p=proportions)])
    is_ivt = np.arange(len(true)) < 4 * ivt_per_barcode
    called = np.array([rng.choice(4, p=CONFUSION[a]) for a in true])
    conf = np.where(called == true, rng.beta(5, 1.5, len(true)), rng.beta(1.2, 4, len(true)))
    conf = np.clip(np.round(conf, 3), 0.001, 1.0)
    ids = [f"read{i:06d}" for i in range(len(true))]
    run_dir = os.path.join(d, "wdx", "warpdemux_WDX4_rna004_v1_0_test")
    os.makedirs(os.path.join(run_dir, "predictions"))
    with open(os.path.join(run_dir, "command.json"), "w") as fh:
        json.dump({"command": "demux", "model_name": "WDX4_rna004_v1_0"}, fh)
    with gzip.open(os.path.join(run_dir, "predictions", "barcode_predictions_0.csv.gz"), "wt") as fh:
        fh.write("#read_id,predicted_barcode,confidence_score,p03,p04,p05,p07,p-1\n")
        for i, rid in enumerate(ids):
            p = np.zeros(4)
            other = (called[i] + 1 + rng.integers(3)) % 4
            p[called[i]], p[other] = 0.5 + conf[i] / 2, 0.5 - conf[i] / 2
            assigned = BARCODES[called[i]] if conf[i] >= 0.3 else -1
            fh.write(f"{rid},{assigned},{conf[i]:.3f}," + ",".join(f"{v:.4f}" for v in p) + ",0.0000\n")
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": c, "LN": 1000} for c in CONTIGS] + [{"SN": "chr1", "LN": 100000}]}
    with pysam.AlignmentFile(os.path.join(d, "run.bam"), "wb", header=header) as out:
        for i, rid in enumerate(ids):
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.flag, a.mapping_quality, a.reference_start = rid, 0, 60, 10
            a.reference_id = int(true[i]) if is_ivt[i] else 4
            a.query_sequence, a.cigarstring = "A" * 100, "100M"
            out.write(a)
    with open(os.path.join(d, "design.tsv"), "w") as fh:
        fh.write("barcode\tivt_contig\tsample\n" + "".join(f"bc{b:02d}\t{c}\ts{i + 1}\n" for i, (b, c) in enumerate(zip(BARCODES, CONTIGS))))
    return os.path.join(d, "wdx"), os.path.join(d, "run.bam"), os.path.join(d, "design.tsv")


def cli(*args):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = main(list(args))
    return code, out.getvalue(), err.getvalue()


def read_tsv(path):
    with open(path) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh]
    return [dict(zip(rows[0], r)) for r in rows[1:]]


def test_calibrate_end_to_end():
    with tempfile.TemporaryDirectory() as d:
        wdx, bam, design = simulated_run(d)
        code, out, err = cli("calibrate", "--warpdemux", wdx, "--bam", bam, "--design", design, "--target", "99",
                             "--out", f"{d}/out", "--save-rates", f"{d}/rates.tsv")
        assert code == 0, err
        assert sorted(os.listdir(f"{d}/out")) == ["assignments.tsv.gz", "cutoffs.tsv", "ivtunes.log", "report.pdf"]
        assert "WDX4_rna004_v1_0, target 99%" in out
        # the command gives the core's cutoffs
        r = run(wdx, bam, design, 99.0)
        rows = read_tsv(f"{d}/out/cutoffs.tsv")
        assert [row["barcode"] for row in rows] == ["bc03", "bc04", "bc05", "bc07"]
        assert [row["status"] for row in rows] == list(r.result.status) == ["calibrated"] * 4
        assert np.allclose([float(row["cutoff"]) for row in rows], r.result.cutoff)
        # WarpDemuX's threshold (0.3 in the simulation) is only bracketed by its calls: above every score it rejected, at or
        # below every score it kept
        for row, b in zip(rows, [3, 4, 5, 7]):
            t = round(float(row["published_threshold"]) * 1000)
            kept, rejected = r.pred.score_bin[r.pred.assigned == b], r.pred.score_bin[(r.pred.barcode == b) & (r.pred.assigned == -1)]
            assert rejected.max() < t <= kept.min() and rejected.max() < 300 <= kept.min()
        # assignments: one line per read; assigned exactly when called to a loaded barcode at or above its cutoff
        with gzip.open(f"{d}/out/assignments.tsv.gz", "rt") as fh:
            lines = [line.rstrip("\n").split("\t") for line in fh][1:]
        assert len(lines) == 4 * 3000 + 20000
        cut = dict(zip(["bc03", "bc04", "bc05", "bc07"], r.result.cutoff))
        assigned = [(b, float(s)) for _, b, s in lines if b != "unassigned"]
        assert assigned and all(s >= cut[b] - 1e-9 for b, s in assigned)
        # the range: given where at least 10 misassigned IVT reads are behind the cutoff, around the prediction; shown on screen
        for row in rows:
            if float(row["misassigned_ivt_behind"]) >= 10:
                assert float(row["predicted_low"]) <= float(row["predicted_precision"]) <= float(row["predicted_high"])
            else:
                assert row["predicted_low"] == row["predicted_high"] == ""
        assert any(row["predicted_low"] for row in rows) and "% (+" in out and "range over resamples" in out
        # saved rates, used again on the same run, give the same cutoffs, without a range
        code, out, err = cli("calibrate", "--warpdemux", wdx, "--bam", bam, "--design", design, "--target", "99",
                             "--out", f"{d}/out2", "--rates", f"{d}/rates.tsv")
        assert code == 0, err
        rows2 = read_tsv(f"{d}/out2/cutoffs.tsv")
        assert [row["cutoff"] for row in rows2] == [row["cutoff"] for row in rows]
        assert all(row["predicted_low"] == "" for row in rows2) and "no range with rates from another run" in out


def test_few_ivt_reads_are_flagged():
    with tempfile.TemporaryDirectory() as d:
        r = run(*simulated_run(d, ivt_per_barcode=1500, sample_reads=5000), 99.0)
        assert list(r.ivt_reads) == [1500] * 4
        assert sum("only 1,500 IVT reads, so its rates are uncertain" in w for w in r.warnings) == 4
    with tempfile.TemporaryDirectory() as d:
        r = run(*simulated_run(d, ivt_per_barcode=2000, sample_reads=5000), 99.0)
        assert not any("IVT reads, so" in w for w in r.warnings)
        assert not any("of the library" in w for w in r.warnings)     # every sample at 14% or more


def test_small_samples_are_flagged():
    with tempfile.TemporaryDirectory() as d:
        r = run(*simulated_run(d, proportions=(0.5, 0.24, 0.2, 0.06), sample_reads=5000), 99.0)
        flagged = [w for w in r.warnings if "of the library, so its predicted precision is less reliable" in w]
        assert len(flagged) == 1 and flagged[0].startswith("bc07 (s4): the sample is ")


def test_errors_are_reported_plainly():
    with tempfile.TemporaryDirectory() as d:
        wdx, bam, design = simulated_run(d, ivt_per_barcode=500, sample_reads=2000)
        args = ["calibrate", "--warpdemux", wdx, "--bam", bam, "--out", f"{d}/out"]
        code, _, err = cli(*args, "--design", design, "--target", "150")
        assert code == 1 and "between 50 and 100" in err
        with open(f"{d}/typo.tsv", "w") as fh:
            fh.write("barcode\tivt_contig\nbc03\tIVT_A\nbc04\tIVT_b\nbc05\tIVT_C\nbc07\tIVT_D\n")
        code, _, err = cli(*args, "--design", f"{d}/typo.tsv", "--target", "99")
        assert code == 1 and "['IVT_b'] are not in the BAM" in err
        with open(f"{d}/rates.tsv", "w") as fh:
            fh.write("# model\tWDX10_rna004_v1_0\n# barcodes\t3,4,5,7\n# grid\t1000\ntrue\tcalled\tbin\trate\n")
        code, _, err = cli(*args, "--design", design, "--target", "99", "--rates", f"{d}/rates.tsv")
        assert code == 1 and "same model and the same loaded barcodes" in err
        code, _, err = cli(*args, "--design", design, "--target", "99", "--rates", f"{d}/rates.tsv", "--save-rates", f"{d}/x.tsv")
        assert code == 1 and "cannot be combined" in err


def test_design_mistakes_are_caught():
    with tempfile.TemporaryDirectory() as d:
        wdx, bam, design = simulated_run(d, ivt_per_barcode=2000, sample_reads=8000)
        args = ["calibrate", "--warpdemux", wdx, "--bam", bam, "--target", "99", "--out", f"{d}/out"]
        # two IVTs swapped between their barcodes: an error naming the table
        with open(f"{d}/swapped.tsv", "w") as fh:
            fh.write("barcode\tivt_contig\nbc03\tIVT_B\nbc04\tIVT_A\nbc05\tIVT_C\nbc07\tIVT_D\n")
        code, _, err = cli(*args, "--design", f"{d}/swapped.tsv")
        assert code == 1 and "IVT_B is on bc03 in the design table" in err and "called bc04" in err
        # a loaded barcode left out: the run goes ahead with a warning
        with open(f"{d}/short.tsv", "w") as fh:
            fh.write("barcode\tivt_contig\nbc03\tIVT_A\nbc04\tIVT_B\nbc05\tIVT_C\n")
        code, out, err = cli(*args, "--design", f"{d}/short.tsv")
        assert code == 0, err
        assert "bc07 receives" in out and "is not in the design table" in out
        # the right table gives neither
        code, out, err = cli(*args, "--design", design)
        assert code == 0 and "design table" not in out


def test_rates_from_another_run_need_no_ivt_sequences():
    # a run without IVT controls, mapped to the genome alone: an error with its own rates, the same cutoffs with saved ones
    with tempfile.TemporaryDirectory() as d:
        wdx, bam, design = simulated_run(d, ivt_per_barcode=1000, sample_reads=10000)
        args = ["calibrate", "--warpdemux", wdx, "--design", design, "--target", "99"]
        code, _, err = cli(*args, "--bam", bam, "--out", f"{d}/out", "--save-rates", f"{d}/rates.tsv")
        assert code == 0, err
        genome_only = f"{d}/genome_only.bam"
        with pysam.AlignmentFile(bam) as src, pysam.AlignmentFile(genome_only, "wb", header={
                "HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 100000}]}) as out:
            for r in src.fetch(until_eof=True):
                a = pysam.AlignedSegment(out.header)
                a.query_name, a.query_sequence = r.query_name, r.query_sequence
                if r.reference_name == "chr1":
                    a.flag, a.reference_id, a.reference_start, a.mapping_quality, a.cigarstring = 0, 0, 10, 60, "100M"
                else:
                    a.flag, a.reference_id, a.reference_start = 4, -1, -1
                out.write(a)
        code, _, err = cli(*args, "--bam", genome_only, "--out", f"{d}/out2")
        assert code == 1 and "are not in the BAM" in err
        code, out, err = cli(*args, "--bam", genome_only, "--out", f"{d}/out2", "--rates", f"{d}/rates.tsv")
        assert code == 0, err
        assert [r["cutoff"] for r in read_tsv(f"{d}/out2/cutoffs.tsv")] == [r["cutoff"] for r in read_tsv(f"{d}/out/cutoffs.tsv")]
        assert "in the BAM" not in out
        # some IVT contigs present and others not is a typo in the design table, with or without saved rates
        with open(f"{d}/typo.tsv", "w") as fh:
            fh.write("barcode\tivt_contig\nbc03\tIVT_A\nbc04\tIVT_b\nbc05\tIVT_C\nbc07\tIVT_D\n")
        code, _, err = cli("calibrate", "--warpdemux", wdx, "--design", f"{d}/typo.tsv", "--target", "99", "--bam", bam,
                           "--out", f"{d}/out3", "--rates", f"{d}/rates.tsv")
        assert code == 1 and "['IVT_b'] are not in the BAM" in err


def test_example_run():
    # part of run 1 of the paper (WDX4): all IVT reads and 5% of the others; at 99.5% within 0.016 of the full run's cutoffs
    ex = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "examples", "fc1_wdx4")
    with tempfile.TemporaryDirectory() as d:
        code, out, err = cli("calibrate", "--warpdemux", f"{ex}/warpdemux", "--bam", f"{ex}/reads.bam", "--design", f"{ex}/design.tsv",
                             "--target", "99.5", "--out", d)
        assert code == 0, err
        rows = read_tsv(f"{d}/cutoffs.tsv")
        assert [r["cutoff"] for r in rows] == ["0.144", "0.863", "0.829", "0.712"]
        assert all(r["status"] == "calibrated" and r["predicted_low"] for r in rows) and "warnings:" not in out


def test_absent_sample_is_flagged():
    with tempfile.TemporaryDirectory() as d:
        wdx, bam, design = simulated_run(d, proportions=(0.5, 0.25, 0.25, 0.0))
        code, out, err = cli("calibrate", "--warpdemux", wdx, "--bam", bam, "--design", design, "--target", "99", "--out", f"{d}/out")
        assert code == 0, err
        rows = read_tsv(f"{d}/out/cutoffs.tsv")
        assert rows[3]["status"] == "too few reads" and rows[3]["cutoff"] == ""
        assert "bc07 (s4): only about" in out and "probably failed or is missing" in out
        with gzip.open(f"{d}/out/assignments.tsv.gz", "rt") as fh:
            assert not any(line.split("\t")[1] == "bc07" for line in fh)
