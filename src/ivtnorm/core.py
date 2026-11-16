"""IVT normalisation: transfer rates, sample proportions, predicted precision and cutoffs.

All counts are held per score bin. Bin k contains predictions with round(score * GRID) == k, and a cutoff at bin k keeps
bins k and above. Barcodes are indexed by their position in the design (0 .. n-1). Precision is in percent.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np

GRID = 1000          # bins per unit of WarpDemuX confidence, i.e. steps of 0.001
MIN_CALLS = 100      # sample calls required behind a cutoff
PRIOR = 10           # pseudo-events of the evidence prior
RESAMPLES = 1000     # resamples behind the range of a predicted precision
RANGE = 90           # percent of resampled values the range covers


def cumulative(counts: np.ndarray) -> np.ndarray:
    """Counts at or above each bin (reverse cumulative sum over the last axis)."""
    counts = np.asarray(counts, dtype=float)
    return np.flip(np.cumsum(np.flip(counts, -1), -1), -1)


def evidence_prior(ivt_counts: np.ndarray, k: float = PRIOR) -> np.ndarray:
    """Cumulative IVT counts [a, b, bin] with the evidence prior applied.

    For IVT barcode a at a cutoff, with M misassigned and N in-panel calls at or above it, and g the misassignment rate over the
    stretch from the cutoff down to the last cutoff with at least k misassigned calls above it, the misassigned count is estimated
    as (M + k) / (N + k / g) * N and split among destinations in that stretch's proportions. Counts with M >= k are unchanged.
    k = 0 returns the plain cumulative counts.
    """
    cum = cumulative(ivt_counts)
    if not k:
        return cum
    n_codes, _, n_bins = cum.shape
    out = np.zeros_like(cum)
    for a in range(n_codes):
        n = cum[a].sum(0)
        mis = n - cum[a, a]
        evidenced = np.flatnonzero(mis >= k)
        last = int(evidenced.max()) if evidenced.size else 0
        window = np.minimum(np.arange(n_bins), last)
        n_w, mis_w = n[window], mis[window]
        with np.errstate(divide="ignore", invalid="ignore"):
            g = np.where(n_w > 0, mis_w / np.maximum(n_w, 1), 0.0)
            rate = np.where((g > 0) & (n > 0), (mis + k) / (n + k / np.where(g > 0, g, 1.0)), 0.0)
        mis_hat = rate * n
        dest = cum[a][:, window].copy()
        dest[a] = 0
        total = dest.sum(0)
        share = np.where(total > 0, dest / np.where(total > 0, total, 1.0), 0.0)
        out[a] = mis_hat[None, :] * share
        out[a, a] = n - mis_hat
    return out


def transfer_rates(ivt_counts: np.ndarray, prior: float = PRIOR) -> np.ndarray:
    """Rates r[a, b, bin]: IVT calls of barcode a to barcode b at or above each bin, over a's in-panel IVT calls at no cutoff."""
    cum = evidence_prior(ivt_counts, prior)
    calls = cum[:, :, 0].sum(1)
    if np.any(calls <= 0):
        missing = [int(a) for a in np.flatnonzero(calls <= 0)]
        raise ValueError(f"no in-panel IVT calls for barcode index {missing}")
    return cum / calls[:, None, None]


def proportions(rates: np.ndarray, sample_counts: np.ndarray) -> np.ndarray:
    """Sample proportions pi solving calls[b] = sum_a pi[a] r[a, b, 0], from the sample calls at no cutoff. Sums to 1.

    If the exact solution has a negative proportion (a sample that is absent or nearly so, whose barcode's calls are mostly
    misassigned reads of the others), the proportions are the non-negative least-squares fit instead, which sets that sample to 0.
    """
    a = rates[:, :, 0].T
    calls = np.asarray(sample_counts, dtype=float).sum(-1)
    try:
        pi = np.linalg.solve(a, calls)
    except np.linalg.LinAlgError:
        raise ValueError("the transfer rates at no cutoff do not determine the proportions (singular matrix)") from None
    if np.any(pi < 0):
        from scipy.optimize import nnls
        pi = nnls(a, calls)[0]
    if pi.sum() <= 0:
        raise ValueError("no sample calls to the loaded barcodes")
    return pi / pi.sum()


def misassigned_into(ivt_counts: np.ndarray) -> np.ndarray:
    """IVT reads of other barcodes called b at or above each bin, [b, bin] (raw counts, without the prior)."""
    cum = cumulative(ivt_counts)
    return cum.sum(0) - np.stack([cum[b, b] for b in range(cum.shape[0])])


def prior_applies(ivt_counts: np.ndarray, bins: np.ndarray, k: float = PRIOR) -> np.ndarray:
    """Per barcode b: whether the evidence prior changes the counts of another barcode's IVT reads called b at bins[b], i.e. whether
    bins[b] lies above that IVT's last cutoff with at least k misassigned calls (as in evidence_prior). False where bins[b] < 0."""
    cum = cumulative(ivt_counts)
    n_codes = cum.shape[0]
    mis = cum.sum(1) - np.stack([cum[a, a] for a in range(n_codes)])
    last = [int(np.flatnonzero(m >= k).max()) if np.any(m >= k) else 0 for m in mis]
    bins = np.asarray(bins, dtype=int)
    return np.array([bool(k) and bins[b] >= 0 and any(bins[b] > last[a] for a in range(n_codes) if a != b) for b in range(n_codes)])


def predicted_precision(pi: np.ndarray, rates: np.ndarray) -> np.ndarray:
    """Predicted precision P[b, bin] in percent; NaN where no calls are expected."""
    expected = np.asarray(pi, dtype=float)[:, None, None] * rates
    total = expected.sum(0)
    correct = np.stack([expected[b, b] for b in range(expected.shape[0])])
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(total > 0, 100 * correct / total, np.nan)


def choose_cutoffs(precision: np.ndarray, calls: np.ndarray, target: float, min_calls: int = MIN_CALLS):
    """Per barcode: the lowest bin whose predicted precision reaches the target with at least min_calls calls at or above it;
    otherwise the bin with the highest predicted precision among those with enough calls (lowest bin on ties).

    Returns (bins, reached, reach): bins[b] is -1 where no bin has min_calls calls, reach[b] the highest predicted precision
    among bins with enough calls (NaN where there are none).
    """
    n_codes = precision.shape[0]
    bins = np.full(n_codes, -1, dtype=int)
    reached = np.zeros(n_codes, dtype=bool)
    reach = np.full(n_codes, np.nan)
    for b in range(n_codes):
        p = np.where((calls[b] >= min_calls) & np.isfinite(precision[b]), precision[b], -np.inf)
        if not np.isfinite(p.max()):
            continue
        reach[b] = p.max()
        ok = p >= target
        if ok.any():
            bins[b], reached[b] = int(np.argmax(ok)), True
        else:
            bins[b] = int(np.argmax(p))
    return bins, reached, reach


def precision_range(ivt_counts: np.ndarray, sample_counts: np.ndarray, bins: np.ndarray, *, resamples: int = RESAMPLES,
                    level: float = RANGE, prior: float = PRIOR, seed: int = 0):
    """Range of the predicted precision at bins[b] for each barcode b (-1 for none).

    The IVT reads of each barcode are resampled over called barcode and bin, the sample reads over barcode and bin, and the rates,
    proportions and precision are recalculated on each resample. Returns (low, high), the central `level` percent of the
    resampled values, NaN where bins[b] < 0. Covers counting noise only. Fixed seed, so the same counts give the same range.
    """
    ivt = np.asarray(ivt_counts, dtype=float)
    sample = np.asarray(sample_counts, dtype=float)
    bins = np.asarray(bins, dtype=int)
    n = sample.shape[0]
    rng = np.random.default_rng(seed)
    flat = ivt.reshape(n, -1)
    n_ivt = flat.sum(1)
    n_sample = sample.sum()
    has = np.flatnonzero(bins >= 0)
    values = np.full((resamples, has.size), np.nan)
    for i in range(resamples):
        iv = np.stack([rng.multinomial(int(round(n_ivt[a])), flat[a] / n_ivt[a]) for a in range(n)]).reshape(ivt.shape)
        sa = rng.multinomial(int(round(n_sample)), sample.ravel() / n_sample).reshape(sample.shape)
        try:
            rates = transfer_rates(iv, prior)
            values[i] = predicted_precision(proportions(rates, sa), rates)[has, bins[has]]
        except ValueError:            # a resample that leaves a barcode without IVT calls: left out
            continue
    low, high = np.full(n, np.nan), np.full(n, np.nan)
    if has.size:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)          # a column with no finite value gives NaN
            low[has], high[has] = np.nanpercentile(values, [50 - level / 2, 50 + level / 2], axis=0)
    return low, high


CALIBRATED, NOT_REACHED, TOO_FEW = "calibrated", "target not reached", "too few reads"


@dataclass
class Calibration:
    """Result of calibrate(). Arrays are per barcode unless noted; cutoff_bin is -1 where no cutoff is set (status TOO_FEW)."""
    target: float
    status: np.ndarray                 # CALIBRATED, NOT_REACHED (cutoff with the highest prediction) or TOO_FEW (no cutoff)
    cutoff_bin: np.ndarray
    cutoff: np.ndarray                 # cutoff_bin / GRID (NaN where none)
    predicted: np.ndarray              # predicted precision at the cutoff
    reach: np.ndarray                  # highest predicted precision with at least min_calls calls
    retention: np.ndarray              # share of the barcode's sample calls kept
    misassigned_behind: np.ndarray     # IVT reads of other barcodes called b at or above the cutoff (raw counts); NaN with saved rates
    proportions: np.ndarray
    estimated_reads: np.ndarray        # proportion x the run's in-panel sample calls
    precision_curve: np.ndarray        # [b, bin]
    calls_curve: np.ndarray            # sample calls at or above each bin, [b, bin]
    rates: np.ndarray                  # [a, b, bin]


def calibrate(sample_counts: np.ndarray, target: float, *, ivt_counts: np.ndarray | None = None, rates: np.ndarray | None = None,
              min_calls: int = MIN_CALLS, prior: float = PRIOR) -> Calibration:
    """Choose a cutoff per barcode for the target precision (percent).

    sample_counts[b, bin]: sample reads called b in each score bin. Rates come from ivt_counts[a, b, bin] (IVT reads of barcode a
    called b in each bin) or are given directly (rates measured on another run with the same model and loaded barcodes).
    A barcode gets no cutoff (TOO_FEW) if its sample's estimated reads, or the calls behind every cutoff, are fewer than min_calls.
    """
    if (ivt_counts is None) == (rates is None):
        raise ValueError("give exactly one of ivt_counts and rates")
    sample_counts = np.asarray(sample_counts, dtype=float)
    if sample_counts.ndim != 2 or sample_counts.shape[1] != GRID + 1:
        raise ValueError(f"sample_counts must be [barcode, bin] with {GRID + 1} bins, got {sample_counts.shape}")
    if rates is None:
        ivt_counts = np.asarray(ivt_counts, dtype=float)
        if ivt_counts.shape != (sample_counts.shape[0],) * 2 + sample_counts.shape[1:]:
            raise ValueError(f"ivt_counts {ivt_counts.shape} does not match sample_counts {sample_counts.shape}")
        rates = transfer_rates(ivt_counts, prior)
        leaked = misassigned_into(ivt_counts)
    else:
        rates = np.asarray(rates, dtype=float)
        if rates.shape != (sample_counts.shape[0],) * 2 + sample_counts.shape[1:]:
            raise ValueError(f"rates {rates.shape} do not match sample_counts {sample_counts.shape}")
        leaked = None
    pi = proportions(rates, sample_counts)
    precision = predicted_precision(pi, rates)
    calls = cumulative(sample_counts)
    estimated_reads = pi * calls[:, 0].sum()
    bins, reached, reach = choose_cutoffs(precision, calls, target, min_calls)
    too_few = (bins < 0) | (estimated_reads < min_calls)
    bins[too_few], reach[too_few] = -1, np.nan
    status = np.where(too_few, TOO_FEW, np.where(reached, CALIBRATED, NOT_REACHED))
    idx = np.arange(len(bins))
    has = bins >= 0
    pick = np.where(has, bins, 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        retention = np.where(has, calls[idx, pick] / calls[:, 0], np.nan)
    return Calibration(
        target=float(target),
        status=status,
        cutoff_bin=bins,
        cutoff=np.where(has, bins / GRID, np.nan),
        predicted=np.where(has, precision[idx, pick], np.nan),
        reach=reach,
        retention=retention,
        misassigned_behind=np.where(has, leaked[idx, pick], np.nan) if leaked is not None else np.full(len(bins), np.nan),
        proportions=pi,
        estimated_reads=estimated_reads,
        precision_curve=precision,
        calls_curve=calls,
        rates=rates,
    )
