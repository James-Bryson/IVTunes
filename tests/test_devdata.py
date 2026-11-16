"""The readers on a slice of the paper's runs (all IVT-mapped reads plus a sample of the others, as WarpDemuX and minimap2 wrote
them). Runs when the slice is present (tool/devdata, or IVTNORM_DEVDATA); the comparison with the paper's counts also needs
IVTNORM_PAPER_ROOT."""
import functools
import os
import unittest

import numpy as np

from ivtnorm.bam import classify_reads
from ivtnorm.counts import count_calls
from ivtnorm.design import Design, barcode_number
from ivtnorm.warpdemux import published_thresholds, read_predictions, self_check

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = {("FC1", "WDX4"): "flowcell1_warpdemux_final", ("FC1", "WDX10"): "flowcell1_warpdemux_WDX10",
        ("FC4", "WDX4"): "day2_flowcell2_warpdemux", ("FC4", "WDX10"): "day2_flowcell2_warpdemux_WDX10"}


def devdata():
    d = os.environ.get("IVTNORM_DEVDATA", os.path.join(HERE, "..", "devdata"))
    if not os.path.exists(os.path.join(d, "barcode_truth.tsv")):
        raise unittest.SkipTest("slice of the paper's runs not present")
    return d


def design(fc):
    """The flow cell's design in barcode order (the order of the paper's count tables)."""
    with open(os.path.join(devdata(), "barcode_truth.tsv")) as fh:
        rows = sorted((barcode_number(b), ivt) for f, b, ivt, _ in (l.rstrip("\n").split("\t") for l in list(fh)[1:]) if f == fc)
    return Design([b for b, _ in rows], [c for _, c in rows], [c for _, c in rows])


@functools.lru_cache(maxsize=None)
def counts(fc, model):
    d = devdata()
    pred = read_predictions(os.path.join(d, fc, RUNS[(fc, model)]))
    rc = classify_reads(os.path.join(d, fc, "reads.bam"), design(fc).ivt_index(), wanted=set(pred.read_id))
    cls = np.array([rc.classes.get(r, -9) for r in pred.read_id])
    return pred, rc, count_calls(pred.barcode, pred.score_bin, cls, design(fc).barcodes)


def test_slice_reads_cleanly():
    for (fc, model) in RUNS:
        pred, rc, _ = counts(fc, model)
        assert pred.model == f"{model}_rna004_v1_0" and pred.warnings == [], (fc, model)
        assert self_check(pred, published_thresholds(pred)) >= 0.999, (fc, model)
        assert rc.found / len(pred.read_id) > 0.999, (fc, model)


def test_slice_ivt_counts_equal_the_paper():
    root = os.environ.get("IVTNORM_PAPER_ROOT")
    if not root:
        raise unittest.SkipTest("IVTNORM_PAPER_ROOT not set")
    from test_paper import paper                       # the paper's count tables, loaded once
    mc, cubes = paper()[1], paper()[2]
    for (fc, model) in RUNS:
        _, _, (ivt, _) = counts(fc, model)
        assert np.array_equal(ivt, mc.Data(cubes, model).I[fc]), (fc, model)
