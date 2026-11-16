"""Development check: the readers against the paper's own per-read inputs, read by read, on the slice in devdata/, then a
calibration of the slice against the paper's cutoffs. Needs the paper's master table and raw WarpDemuX predictions
(IVTNORM_PAPER_INPUTS, the folder holding data/master_table.tsv.gz and analysis/subtables/wdx_raw_predictions.tsv.gz) and the
analysis folder (IVTNORM_PAPER_ROOT). Run from the tool folder: .venv/bin/python checks/compare_slice_with_paper.py
15 November 2026: zero differing reads in class, barcode and bin for all four runs; counts identical."""
import os, sys, numpy as np, pandas as pd
INPUTS, MM = os.environ["IVTNORM_PAPER_INPUTS"], os.environ["IVTNORM_PAPER_ROOT"]
from ivtnorm import calibrate
from ivtnorm.design import Design, barcode_number
from ivtnorm.warpdemux import read_predictions
from ivtnorm.bam import classify_reads
from ivtnorm.counts import count_calls
D = "devdata"; truth = [l.rstrip("\n").split("\t") for l in open(f"{D}/barcode_truth.tsv")][1:]
RUNS = {("FC1", "WDX4"): "flowcell1_warpdemux_final", ("FC1", "WDX10"): "flowcell1_warpdemux_WDX10",
        ("FC4", "WDX4"): "day2_flowcell2_warpdemux", ("FC4", "WDX10"): "day2_flowcell2_warpdemux_WDX10"}
ids = {fc: set(open(f"{D}/{fc}/read_ids.txt").read().split()) for fc in ("FC1", "FC4")}
allids = ids["FC1"] | ids["FC4"]
# the paper's inputs, restricted to the slice's reads
cols = ["read_id", "flow_cell", "target_type", "expected_barcode", "MAPQ", "read_length", "aligned_query_length"]
m = pd.concat(c[c.read_id.isin(allids)] for c in pd.read_csv(f"{INPUTS}/data/master_table.tsv.gz", sep="\t", usecols=cols, chunksize=2_000_000))
raw = pd.concat(c[c.read_id.isin(allids)] for c in pd.read_csv(f"{INPUTS}/analysis/subtables/wdx_raw_predictions.tsv.gz", sep="\t", chunksize=2_000_000))
print(f"slice reads in the master table {len(m):,} of {len(allids):,}; raw prediction rows {len(raw):,}")
t60 = pd.read_csv(f"{MM}/versions/H_aln80/tables/T60_calibration_per_sample.tsv", sep="\t")
for fc in ("FC1", "FC4"):
    rows = sorted((barcode_number(b), ivt) for f, b, ivt, sp in truth if f == fc)
    design = Design([b for b, _ in rows], [c for _, c in rows], [c for _, c in rows]); pos = {b: i for i, b in enumerate(design.barcodes)}
    rc = classify_reads(f"{D}/{fc}/reads.bam", design.ivt_index())
    mm_ = m[m.flow_cell == fc].set_index("read_id")
    for model in ("WDX4", "WDX10"):
        pred = read_predictions(f"{D}/{fc}/{RUNS[(fc, model)]}")
        x = mm_.reindex(pred.read_id)
        rl = x.read_length.fillna(0).to_numpy(); frac = np.where(rl > 0, x.aligned_query_length.fillna(0).to_numpy() / np.maximum(rl, 1), 0.0)
        ref = x.target_type.isin(["species", "IVT"]).to_numpy() & (x.MAPQ.fillna(0).to_numpy() >= 60) & (frac >= 0.8)
        expi = x.expected_barcode.map(lambda s: pos.get(barcode_number(s), -9) if isinstance(s, str) and s else -9).to_numpy()
        paper_cls = np.where(ref & (x.target_type == "IVT").to_numpy(), expi, np.where(ref & (x.target_type == "species").to_numpy(), -1, -9))
        ours_cls = np.array([rc.classes.get(r, -9) for r in pred.read_id])
        r = raw[(raw.flowcell == fc) & (raw.model == model)].set_index("read_id").reindex(pred.read_id)
        usable = r.bc_argmax.notna().to_numpy() & (r.bc_p1.to_numpy() > r.p_reject.to_numpy()) & ~np.isnan(r.confidence_score.to_numpy())
        paper_bc = np.where(usable, r.bc_argmax.map(lambda s: barcode_number(s) if isinstance(s, str) else -1).to_numpy(), -1)
        paper_bin = np.clip(np.round(np.nan_to_num(r.confidence_score.to_numpy()) * 1000).astype(int), 0, 1000)
        diff_cls = int((paper_cls != ours_cls).sum()); diff_bc = int((paper_bc != pred.barcode).sum()); diff_bin = int(((paper_bin != pred.score_bin) & (pred.barcode >= 0)).sum())
        ivt, sample = count_calls(pred.barcode, pred.score_bin, ours_cls, design.barcodes)
        p_ivt, p_sample = count_calls(paper_bc, paper_bin, paper_cls, design.barcodes)
        print(f"{fc} {model}: {len(pred.read_id):,} reads; differing class {diff_cls}, barcode {diff_bc}, bin {diff_bin}; "
              f"counts equal: IVT {np.array_equal(ivt, p_ivt)}, sample {np.array_equal(sample, p_sample)} ({int(sample.sum()):,} sample calls)")
        for T in (99.0, 99.5, 99.9):
            c = calibrate(sample, T, ivt_counts=ivt)
            p = t60[(t60.model == model) & (t60.fc == fc) & (t60.rule == "abundance-corrected") & (t60.source == "own run") & np.isclose(t60.target, T)].sort_values("panel_index")
            print(f"    {T}: cutoffs {np.round(c.cutoff, 3).tolist()} vs paper {p.cutoff.round(3).to_list()}; predicted {np.round(c.predicted, 2).tolist()} vs {p.predicted.round(2).to_list()}")
