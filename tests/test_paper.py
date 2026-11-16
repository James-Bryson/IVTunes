"""Regression against the paper's analysis (80% ground truth). Runs only with the analysis folder available:
IVTNORM_PAPER_ROOT=/path/to/manuscript_merged."""
import functools
import os
import sys
import unittest

import numpy as np

from ivtnorm import GRID, calibrate, choose_cutoffs, evidence_prior, prior_applies, transfer_rates

MODELS = ("WDX4", "WDX10")
TARGETS = (99.0, 99.5, 99.9)


@functools.lru_cache(maxsize=1)
def paper():
    root = os.environ.get("IVTNORM_PAPER_ROOT")
    if not root:
        raise unittest.SkipTest("IVTNORM_PAPER_ROOT not set")
    os.environ.update(MM_REF="aln80", MM_OUT=os.path.join(root, "versions", "H_aln80"), MM_LAYOUT="B")
    sys.path.insert(0, os.path.join(root, "scripts"))
    import mm_calib as mc
    import mm_common as mm
    import pandas as pd
    t60 = pd.read_csv(os.path.join(os.environ["MM_OUT"], "tables", "T60_calibration_per_sample.tsv"), sep="\t")
    s8 = pd.read_csv(os.path.join(root, "working", "main_figures", "supplementary_figures", "data", "S8_C_inpanel_proportions_80pct.tsv"),
                     sep="\t")
    return mm, mc, mm.load_cubes(), t60, s8


def runs(models=MODELS):
    _, mc, cubes, _, _ = paper()
    for model in models:
        data = mc.Data(cubes, model)
        for fc in data.runs:
            yield model, fc, data


def table_rows(model, fc, source, target):
    t60 = paper()[3]
    return t60[(t60.model == model) & (t60.fc == fc) & (t60.rule == "abundance-corrected") & (t60.source == source)
               & np.isclose(t60.target, target)].sort_values("panel_index")


def test_prior_matches_the_analysis_code():
    mc = paper()[1]
    for model, fc, data in runs(MODELS + ("SeqTagger",)):
        for k in (0, 1, 5, 10, 20, 50):
            assert np.array_equal(evidence_prior(data.I[fc], k), mc.shrink_cum(data.I[fc], k)), (model, fc, k)


def test_curves_match_the_analysis_code():
    mc = paper()[1]
    for model, fc, data in runs():
        reference, calls = mc.predict(data, fc, "abundance-corrected", "own run")
        result = calibrate(data.species_calls(fc), 99.0, ivt_counts=data.I[fc])
        assert np.allclose(result.precision_curve, reference, rtol=1e-9, atol=1e-9, equal_nan=True), (model, fc)
        assert np.array_equal(result.calls_curve, calls), (model, fc)


def test_cutoffs_match_the_paper():
    for model, fc, data in runs():
        for target in TARGETS:
            result = calibrate(data.species_calls(fc), target, ivt_counts=data.I[fc])
            rows = table_rows(model, fc, "own run", target)
            assert len(rows) == 4, (model, fc, target)
            assert np.allclose(result.cutoff, rows.cutoff.to_numpy(), atol=1e-9, equal_nan=True), (model, fc, target)
            assert np.allclose(result.predicted, rows.predicted.to_numpy(), atol=1e-3, equal_nan=True), (model, fc, target)
            assert ((result.status == "calibrated") == rows.reached.to_numpy(bool)).all(), (model, fc, target)
            assert not (result.status == "too few reads").any(), (model, fc, target)


def test_thin_cutoffs_and_the_prior():
    # At 99.9%, 8 cutoffs have fewer than 10 misassigned IVT reads behind them; the prior changes the counts behind 7 of them.
    # The exception is WDX4 run 2 bc07 (human), whose 9 reads come from IVTs still well evidenced at its cutoff.
    thin = []
    for model, fc, data in runs():
        result = calibrate(data.species_calls(fc), 99.9, ivt_counts=data.I[fc])
        prior = prior_applies(data.I[fc], result.cutoff_bin)
        thin += [(model, fc, b, bool(prior[b])) for b in np.flatnonzero(result.misassigned_behind < 10)]
    assert len(thin) == 8 and sum(p for *_, p in thin) == 7, thin


def test_rates_from_the_other_run_match_the_paper():
    mc = paper()[1]
    for model, fc, data in runs():
        reference, _ = mc.predict(data, fc, "abundance-corrected", "other run")
        for target in TARGETS:
            result = calibrate(data.species_calls(fc), target, rates=transfer_rates(data.I[mc.other(model, fc)]))
            assert np.allclose(result.precision_curve, reference, rtol=1e-9, atol=1e-9, equal_nan=True), (model, fc)
            rows = table_rows(model, fc, "other run", target)
            assert len(rows) == 4 and np.allclose(result.cutoff, rows.cutoff.to_numpy(), atol=1e-9, equal_nan=True), (model, fc, target)


def test_cutoff_choice_matches_the_analysis_code():
    mc = paper()[1]
    for model, fc, data in runs(MODELS + ("SeqTagger",)):
        precision, calls = mc.predict(data, fc, "abundance-corrected", "own run")
        for target in np.round(np.arange(95, 99.999, 0.01), 2):
            ours, _, _ = choose_cutoffs(precision, calls, target)
            reference = [-1 if q is None else q for q in mc.select(precision, calls, target)]
            assert ours.tolist() == reference, (model, fc, target)


def test_proportions_match_supplementary_figure_8():
    s8 = paper()[4]
    for model, fc, data in runs():
        result = calibrate(data.species_calls(fc), 99.0, ivt_counts=data.I[fc])
        reference = s8[(s8.model == model) & (s8.fc == fc)].estimated_inpanel_share.to_numpy() / 100
        assert np.allclose(result.proportions, reference, atol=1e-5), (model, fc)


def test_worked_example():
    # Supplementary Figure 7: WDX4 run 1, bc05 (panel index 2), 96.84% at c = 0.23 and 99.02% at c = 0.621
    for model, fc, data in runs(("WDX4",)):
        if fc == "FC1":
            result = calibrate(data.species_calls(fc), 99.0, ivt_counts=data.I[fc])
            assert round(result.precision_curve[2, int(round(0.23 * GRID))], 2) == 96.84
            assert round(result.precision_curve[2, int(round(0.621 * GRID))], 2) == 99.02
            assert result.cutoff[2] == 0.621
