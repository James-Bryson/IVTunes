"""ivtunes calibrate: from a WarpDemuX folder, a BAM and a design table to per-barcode cutoffs."""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .bam import classify_reads
from .core import CALIBRATED, GRID, NOT_REACHED, RANGE, TOO_FEW, Calibration, calibrate, precision_range, prior_applies
from .counts import count_calls
from .design import Design, read_design
from .warpdemux import SELF_CHECK, Predictions, published_thresholds, read_predictions, self_check

MIN_FOUND = 0.9               # share of WarpDemuX's reads expected in the BAM
MIN_EVIDENCE = 10             # misassigned IVT reads behind a cutoff
FEW_IVT_READS = 2000          # IVT reads on a barcode (from the paper's Figure 4E)
SMALL_PROPORTION = 0.10       # a sample's estimated share of the library (from the paper's Figure 6)
UNLISTED_CALLS = 0.05         # share of the calls going to a barcode outside the design (about 1% each for the unloaded
                              # barcodes of the paper's WDX10 runs, 17% or more for a loaded one)


@dataclass
class Run:
    design: Design
    pred: Predictions
    target: float
    thresholds: dict                  # WarpDemuX's threshold per barcode number, in bins
    agreement: float                  # share of WarpDemuX's calls reproduced (self-check)
    reads_in_bam: float               # share of WarpDemuX's reads found in the BAM
    ivt_calls: np.ndarray             # in-panel calls of each barcode's IVT reads
    ivt_reads: np.ndarray             # each barcode's IVT reads that pass the alignment filter, called or not
    result: Calibration
    published_precision: np.ndarray   # predicted precision at WarpDemuX's thresholds
    rates_from: str                   # "this run" or the rates file
    low: np.ndarray                   # range of the predicted precision at the cutoff (NaN where none is given)
    high: np.ndarray
    prior_behind: np.ndarray          # the evidence prior changes the IVT counts behind the cutoff (False with --rates)
    warnings: list = field(default_factory=list)

    def name(self, i: int) -> str:
        return f"bc{self.design.barcodes[i]:02d} ({self.design.samples[i]})"

    def thin(self, i: int) -> bool:
        """A cutoff with too few misassigned IVT reads behind it for a range (only known with this run's own IVT reads)."""
        return self.result.cutoff_bin[i] >= 0 and bool(self.result.misassigned_behind[i] < MIN_EVIDENCE)

    def predicted_text(self, i: int, minus: str = "-") -> str:
        """'99.50% (+0.07/-0.08)'; with an asterisk and no range where the cutoff is thin; '' without a cutoff."""
        res = self.result
        if res.cutoff_bin[i] < 0:
            return ""
        p = res.predicted[i]
        if np.isfinite(self.low[i]):
            return f"{p:.2f}% (+{max(self.high[i] - p, 0):.2f}/{minus}{max(p - self.low[i], 0):.2f})"
        return f"{p:.2f}%*" if self.thin(i) else f"{p:.2f}%"

    def range_note(self) -> str:
        if self.rates_from != "this run":
            return "no range with rates from another run"
        note = f"{RANGE}% range over resamples of this run's reads (counting noise only)"
        if any(self.thin(i) for i in range(len(self.design.barcodes))):
            note += f"; * no range, fewer than {MIN_EVIDENCE} misassigned IVT reads behind the cutoff"
        return note


def run(warpdemux: str, bam: str, design_path: str, target: float, model: str | None = None, rates=None, rates_from=None) -> Run:
    """Read the inputs, run every check, and calibrate. rates: transfer rates from another run, already read (see outputs.read_rates)."""
    if not 50 < target < 100:
        raise ValueError(f"--target is a precision in percent between 50 and 100, got {target}")
    design = read_design(design_path)
    pred = read_predictions(warpdemux, model)
    design.check_barcodes(pred.barcodes)
    thresholds = published_thresholds(pred)
    agreement = self_check(pred, thresholds)
    if agreement < SELF_CHECK:
        raise ValueError(f"the predictions reproduce WarpDemuX's own calls for only {agreement:.2%} of reads (expected at least "
                         f"{SELF_CHECK:.1%}); the prediction files may not be in the format IVTunes expects")
    reads = classify_reads(bam, design.ivt_index(), wanted=set(pred.read_id), ivt_optional=rates is not None)
    read_class = np.fromiter((reads.classes.get(r, -9) for r in pred.read_id), dtype=int, count=len(pred.read_id))
    ivt, sample = count_calls(pred.barcode, pred.score_bin, read_class, design.barcodes)
    ivt_calls = ivt.sum((1, 2))
    ivt_reads = np.bincount(read_class[read_class >= 0], minlength=len(design.barcodes))
    if rates is None:
        absent = [i for i in range(len(design.barcodes)) if ivt_calls[i] == 0]
        if absent:
            raise ValueError("no IVT reads passing the alignment filter were called to a loaded barcode for "
                             + ", ".join(f"{design.ivt_contigs[i]} (bc{design.barcodes[i]:02d})" for i in absent)
                             + "; check the design table and that the IVT was in this run")
        per = ivt.sum(2)                              # each barcode's IVT reads, by the barcode they were called
        swapped = [(i, int(per[i].argmax())) for i in range(len(design.barcodes))
                   if per[i].argmax() != i and per[i].max() > ivt_calls[i] / 2]
        if swapped:
            raise ValueError("; ".join(f"{design.ivt_contigs[i]} is on bc{design.barcodes[i]:02d} in the design table, but "
                                       f"{per[i, j] / ivt_calls[i]:.0%} of its reads are called bc{design.barcodes[j]:02d}"
                                       for i, j in swapped) + ". Check which IVT is on which barcode in the design table")
        result = calibrate(sample, target, ivt_counts=ivt)
    else:
        result = calibrate(sample, target, rates=rates)
    idx = [thresholds.get(b) for b in design.barcodes]
    published = np.array([result.precision_curve[i, t] if t is not None else np.nan for i, t in enumerate(idx)])
    low = high = np.full(len(design.barcodes), np.nan)
    prior = np.zeros(len(design.barcodes), dtype=bool)
    if rates is None:                                 # the range needs this run's IVT reads
        low, high = precision_range(ivt, sample, result.cutoff_bin)
        thin = ~(result.misassigned_behind >= MIN_EVIDENCE)
        low[thin], high[thin] = np.nan, np.nan
        prior = prior_applies(ivt, result.cutoff_bin)
    r = Run(design, pred, target, thresholds, agreement, reads.found / max(len(pred.read_id), 1), ivt_calls, ivt_reads, result,
            published, "this run" if rates is None else rates_from or "another run", low, high, prior)
    r.warnings = warnings(r, own_rates=rates is None)
    return r


def warnings(r: Run, own_rates: bool) -> list:
    out = list(r.pred.warnings)
    if r.reads_in_bam < MIN_FOUND:
        out.append(f"only {r.reads_in_bam:.1%} of WarpDemuX's reads are in the BAM; check that both come from the same run "
                   f"(splitting reads during basecalling also changes read IDs)")
    called = r.pred.barcode[r.pred.barcode >= 0]
    for b in sorted(set(r.pred.barcodes) - set(r.design.barcodes)):
        share = float(np.mean(called == b)) if len(called) else 0.0
        if share > UNLISTED_CALLS:
            out.append(f"bc{b:02d} receives {share:.1%} of the calls but is not in the design table; if it was loaded, add it, "
                       f"as the cutoffs of the other barcodes are wrong without it")
    res = r.result
    for i in range(len(r.design.barcodes)):
        name = r.name(i)
        if res.status[i] == TOO_FEW:
            out.append(f"{name}: only about {res.estimated_reads[i]:.0f} reads estimated for this sample, so it has probably failed "
                       f"or is missing; no cutoff set and its reads are unassigned")
            continue
        if own_rates and r.ivt_reads[i] < FEW_IVT_READS:
            out.append(f"{name}: only {r.ivt_reads[i]:,} IVT reads, so its rates are uncertain")
        if res.status[i] == NOT_REACHED:
            out.append(f"{name}: the target is out of reach; the best cutoff, {res.cutoff[i]:.3f}, gives a predicted "
                       f"{res.predicted[i]:.2f}%")
        if own_rates and res.misassigned_behind[i] < MIN_EVIDENCE:
            if r.prior_behind[i]:
                out.append(f"{name}: fewer than {MIN_EVIDENCE} misassigned IVT reads behind the cutoff, so its predicted precision "
                           f"rests mainly on IVT misassignment rates at lower cutoffs (the evidence prior) and no range is given")
            else:
                out.append(f"{name}: fewer than {MIN_EVIDENCE} misassigned IVT reads behind the cutoff, so no range is given")
        if res.proportions[i] < SMALL_PROPORTION:
            out.append(f"{name}: the sample is {res.proportions[i]:.1%} of the library, so its predicted precision is less reliable")
    return out


def assignments(r: Run) -> np.ndarray:
    """Each read's barcode number if called to a loaded barcode at or above its cutoff, else -1."""
    pos = np.full(max(r.pred.barcodes) + 1, -1)
    pos[r.design.barcodes] = np.arange(len(r.design.barcodes))
    i = np.where(r.pred.barcode >= 0, pos[np.clip(r.pred.barcode, 0, None)], -1)
    cut = np.append(r.result.cutoff_bin, -1)[i]                 # i = -1 picks the appended -1
    keep = (i >= 0) & (cut >= 0) & (r.pred.score_bin >= cut)
    return np.where(keep, r.pred.barcode, -1)


__all__ = ["Run", "run", "assignments", "CALIBRATED", "NOT_REACHED", "TOO_FEW", "GRID", "RANGE"]
