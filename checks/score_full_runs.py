"""Development check: ivtnorm run as a user would on the paper's full runs (devdata/full/out/<run>_<target>, written by the
ivtnorm command alone), then scored here against the ground truth read from the BAMs (primary alignment, MAPQ >= 60, at least
80% aligned, species from the contig prefix) and compared with the paper's table T60 and summary T61. Needs IVTNORM_PAPER_ROOT.
Run from the tool folder: .venv/bin/python checks/score_full_runs.py"""
import gzip
import os

import numpy as np
import pandas as pd
import pysam

from ivtnorm.design import barcode_number

FULL = "devdata/full"
MM = os.environ["IVTNORM_PAPER_ROOT"]
T60 = pd.read_csv(f"{MM}/versions/H_aln80/tables/T60_calibration_per_sample.tsv", sep="\t")
T61 = pd.read_csv(f"{MM}/versions/H_aln80/tables/T61_calibration_summary.tsv", sep="\t")
TRUTH = pd.read_csv(f"{FULL}/../barcode_truth.tsv", sep="\t")
BAMS = {"FC1": "flowcell1_combined_v6.sorted.bam", "FC4": "flowcell4_combined_v6.sorted.bam"}
PANEL = [3, 4, 5, 7]                       # the paper's panel order


def ground_truth(fc):
    """read ID -> barcode number of the sample its species was loaded on, for the species ground-truth reads."""
    on = {r.expected_species: barcode_number(r.barcode_name) for r in TRUTH[TRUTH.flowcell == fc].itertuples()}
    out = {}
    with pysam.AlignmentFile(os.path.join(FULL, BAMS[fc])) as bam:
        for r in bam.fetch(until_eof=True):
            if r.is_secondary or r.is_supplementary or r.is_unmapped or r.mapping_quality < 60:
                continue
            n = r.infer_read_length()
            if n and r.query_alignment_length / n >= 0.8:
                sp = r.reference_name.split("_")[0]
                if sp in on:
                    out[r.query_name] = on[sp]
    return out


rows, worst = [], {"cutoff": 0.0, "predicted": 0.0, "achieved": 0.0, "retention": 0.0, "run": 0.0}
for fc in ("FC1", "FC4"):
    gt = ground_truth(fc)
    n_true = pd.Series(list(gt.values())).value_counts()                         # ground-truth reads per sample (by its barcode)
    for model in ("WDX4", "WDX10"):
        for target in (99, 99.5, 99.9):
            out = f"{FULL}/out/{fc}_{model}_{target}"
            cut = pd.read_csv(f"{out}/cutoffs.tsv", sep="\t")
            cut["b"] = cut.barcode.map(barcode_number)
            a = pd.read_csv(f"{out}/assignments.tsv.gz", sep="\t", usecols=["read_id", "barcode"])
            a = a[a.barcode != "unassigned"]
            a["b"] = a.barcode.map(barcode_number)
            a["true"] = a.read_id.map(gt)
            a = a[a.true.notna()]                                                  # species ground-truth reads that ivtnorm assigned
            correct = (a.true == a.b)
            ach = 100 * correct.groupby(a.b).mean()
            kept = a.true.value_counts()                                           # reads of each sample assigned to any barcode
            ret = 100 * kept / n_true
            ref = T60[(T60.model == model) & (T60.fc == fc) & (T60.rule == "abundance-corrected") & (T60.source == "own run")
                      & np.isclose(T60.target, target)].copy()
            ref["b"] = ref.panel_index.map(lambda i: PANEL[i])
            ref = ref.set_index("b")
            for r in cut.itertuples():
                p = ref.loc[r.b]
                d = dict(fc=fc, model=model, target=target, barcode=r.barcode, status=r.status, cutoff=r.cutoff, paper_cutoff=p.cutoff,
                         predicted=r.predicted_precision, paper_predicted=p.predicted, achieved=ach.get(r.b, np.nan),
                         paper_achieved=p.achieved, retention=ret.get(r.b, np.nan), paper_retention=p.retention_of_sample,
                         reached=r.status == "calibrated", paper_reached=bool(p.reached))
                rows.append(d)
                for k, (x, y) in {"cutoff": (d["cutoff"], d["paper_cutoff"]), "predicted": (d["predicted"], d["paper_predicted"]),
                                  "achieved": (d["achieved"], d["paper_achieved"]), "retention": (d["retention"], d["paper_retention"])}.items():
                    worst[k] = max(worst[k], abs(x - y))
            run_prec = 100 * correct.sum() / len(a)
            worst["run"] = max(worst["run"], abs(run_prec - ref.run_precision.iloc[0]))
R = pd.DataFrame(rows)
print(f"{len(R)} barcode x run x target cases; largest differences from the paper: cutoff {worst['cutoff']:.4f}, predicted "
      f"{worst['predicted']:.4f}, achieved {worst['achieved']:.4f}, retention {worst['retention']:.4f} (points), run precision "
      f"{worst['run']:.4f}; status agrees with 'reached' in {int((R.reached == R.paper_reached).sum())} of {len(R)}")
print("\nmean |achieved - target| over the 8 samples (Figure 4C), ivtnorm against the paper's T61:")
for (model, target), g in R.groupby(["model", "target"]):
    paper = T61[(T61.model == model) & np.isclose(T61.target, target) & (T61.rule == "abundance-corrected") & (T61.source == "own run")]
    print(f"  {model:6s} {target:5}: ivtnorm {np.mean(np.abs(g.achieved - target)):.3f}   paper {paper.mean_abs_dev.iloc[0]:.3f}")
R.to_csv(f"{FULL}/out/score_against_paper.tsv", sep="\t", index=False, float_format="%.4f")
