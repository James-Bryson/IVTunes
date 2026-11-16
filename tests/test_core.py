import contextlib
import re

import numpy as np

from ivtnorm import (CALIBRATED, TOO_FEW, calibrate, choose_cutoffs, cumulative, evidence_prior, misassigned_into,
                     precision_range, predicted_precision, prior_applies, proportions, transfer_rates)


@contextlib.contextmanager
def raises(exc, match):
    """As pytest.raises, so that the tests also run without pytest."""
    try:
        yield
    except exc as e:
        assert re.search(match, str(e)), f"{e!r} does not match {match!r}"
    else:
        raise AssertionError(f"{exc.__name__} not raised")

BINS = 1001


def test_cumulative():
    assert cumulative(np.array([1, 2, 3, 4])).tolist() == [10, 9, 7, 4]


def toy_counts():
    """Two barcodes on a three-bin grid. Barcode 0: 90 correct (bins 0-2), 10 to barcode 1; barcode 1: 40 correct, 10 to 0."""
    ivt = np.zeros((2, 2, 3))
    ivt[0, 0] = [10, 30, 50]
    ivt[0, 1] = [6, 3, 1]
    ivt[1, 1] = [5, 15, 20]
    ivt[1, 0] = [7, 2, 1]
    return ivt


def test_prior_off_gives_plain_counts():
    ivt = toy_counts()
    assert np.array_equal(evidence_prior(ivt, k=0), cumulative(ivt))


def test_prior_keeps_well_evidenced_counts():
    ivt = toy_counts()
    out = evidence_prior(ivt, k=5)
    cum = cumulative(ivt)
    for a in range(2):
        mis = cum[a].sum(0) - cum[a, a]
        ok = mis >= 5
        assert np.allclose(out[a][:, ok], cum[a][:, ok])
        assert np.allclose(out[a].sum(0), cum[a].sum(0))      # in-panel calls are preserved at every cutoff
        assert not np.allclose(out[a][:, ~ok], cum[a][:, ~ok])


def test_prior_applies_exactly_where_it_changes_the_counts():
    ivt = toy_counts()
    plain, shrunk = cumulative(ivt), evidence_prior(ivt, k=5)
    for b in range(2):
        for c in range(3):
            bins = np.array([-1, -1])
            bins[b] = c
            applies = prior_applies(ivt, bins, k=5)
            changed = not np.isclose(shrunk[1 - b, b, c], plain[1 - b, b, c])
            assert applies[b] == changed and not applies[1 - b], (b, c)
    assert not prior_applies(ivt, np.array([2, 2]), k=0).any()


def test_hand_worked_precision():
    # rates at a single cutoff: barcode 0 calls 0 at 0.9 and 1 at 0.1; barcode 1 calls 0 at 0.2 and 1 at 0.8
    rates = np.array([[[0.9], [0.1]], [[0.2], [0.8]]])
    pi = np.array([2 / 3, 1 / 3])
    p = predicted_precision(pi, rates)[:, 0]
    assert np.allclose(p, [100 * (2 / 3 * 0.9) / (2 / 3 * 0.9 + 1 / 3 * 0.2), 100 * (1 / 3 * 0.8) / (2 / 3 * 0.1 + 1 / 3 * 0.8)])


def test_proportions_recovered_exactly():
    rng = np.random.default_rng(1)
    rates = rng.uniform(0.001, 0.02, size=(4, 4, 1))
    rates[np.arange(4), np.arange(4)] = 0.95
    pi = np.array([0.45, 0.15, 0.14, 0.26])
    calls = (pi[:, None] * rates[:, :, 0]).sum(0)[:, None] * 1e6
    assert np.allclose(proportions(rates, calls), pi)


def test_rate_denominator_does_not_change_predictions():
    ivt = toy_counts()
    sample = np.array([[200.0, 300, 500], [60, 90, 150]])
    rates = transfer_rates(ivt, prior=0)
    scaled = rates * np.array([3.0, 0.5])[:, None, None]
    p1 = predicted_precision(proportions(rates, sample), rates)
    p2 = predicted_precision(proportions(scaled, sample), scaled)
    assert np.allclose(p1, p2)


def test_worked_example_from_the_paper():
    # Supplementary Figure 7 (WDX4 run 1, bc05), from the values printed in the figure: proportions and the rates into bc05 at the
    # published 99% threshold (c = 0.23) and at the chosen cutoff (c = 0.621). The figure gives 96.84% and 99.02%; its inputs are
    # rounded, so agreement is to a few hundredths.
    pi = np.array([0.442, 0.158, 0.135, 0.265])
    for into_bc05, expected in (([0.0033, 0.0041, 0.945, 0.0078], 96.84), ([0.0007, 0.0010, 0.890, 0.0028], 99.02)):
        rates = np.full((4, 4, 1), 0.001)
        rates[:, 2, 0] = into_bc05
        assert abs(predicted_precision(pi, rates)[2, 0] - expected) < 0.03


def test_choose_cutoffs():
    precision = np.array([[98.0, 99.2, 99.6, 99.9],      # reaches 99.5 at bin 2
                          [97.0, 98.5, 98.5, 98.0],      # never reaches: best at bin 1 (lowest on ties)
                          [99.9, 99.9, 99.9, 99.9]])     # too few calls everywhere
    calls = np.array([[1000, 500, 200, 50], [1000, 500, 200, 150], [99, 50, 20, 10]])
    bins, reached, reach = choose_cutoffs(precision, calls, 99.5, min_calls=100)
    assert bins.tolist() == [2, 1, -1]
    assert reached.tolist() == [True, False, False]
    assert np.allclose(reach[:2], [99.6, 98.5]) and np.isnan(reach[2])


def test_misassigned_into():
    # barcode 1's IVT reads called 0: [7, 2, 1] per bin; barcode 0's called 1: [6, 3, 1]
    assert misassigned_into(toy_counts()).tolist() == [[10, 3, 1], [10, 4, 1]]


def test_input_checks():
    with raises(ValueError, "bins"):
        calibrate(np.full((2, 3), 500.0), 99.0, ivt_counts=toy_counts())
    with raises(ValueError, "singular"):
        proportions(np.ones((2, 2, 1)), np.ones((2, 1)))
    ivt, sample, _, _ = simulated_run(seed=1)
    ivt[1] = 0
    with raises(ValueError, "no in-panel IVT calls"):
        calibrate(sample, 99.0, ivt_counts=ivt)
    with raises(ValueError, "exactly one"):
        calibrate(sample, 99.0)


def test_reported_quantities_at_the_cutoff():
    ivt, sample, _, _ = simulated_run(seed=2)
    result = calibrate(sample, 99.0, ivt_counts=ivt)
    behind = misassigned_into(ivt)
    for b in range(4):
        k = result.cutoff_bin[b]
        assert result.cutoff[b] == k / 1000
        assert result.predicted[b] == result.precision_curve[b, k]
        assert result.retention[b] == result.calls_curve[b, k] / result.calls_curve[b, 0]
        assert result.misassigned_behind[b] == behind[b, k]


def test_absent_sample():
    # the sample on barcode index 3 is missing: its barcode's calls are only the other samples' misassigned reads
    ivt, sample, _, truth = simulated_run(seed=6, pi=[0.5, 0.25, 0.25, 0.0])
    result = calibrate(sample, 99.0, ivt_counts=ivt)
    assert result.proportions[3] == 0 and result.status.tolist() == [CALIBRATED] * 3 + [TOO_FEW]
    assert np.isnan(result.cutoff[3]) and np.isnan(result.predicted[3])
    assert np.allclose(result.proportions[:3], [0.5, 0.25, 0.25], atol=0.01)
    assert np.all((result.predicted[:3] > 0) & (result.predicted[:3] <= 100))
    for b in range(3):
        assert abs(truth[b, result.cutoff_bin[b]] - result.predicted[b]) < 0.3
    # a sample at 0.05% of the library (about 200 of 400,000 reads): proportions stay non-negative, predictions within 0-100%
    ivt, sample, _, _ = simulated_run(seed=7, pi=[0.5, 0.25, 0.2495, 0.0005])
    result = calibrate(sample, 99.0, ivt_counts=ivt)
    assert np.all(result.proportions >= 0)
    finite = np.isfinite(result.precision_curve)
    assert np.all((result.precision_curve[finite] >= 0) & (result.precision_curve[finite] <= 100))


def test_too_few_reads():
    # a trace sample of 40 reads (expected counts, so the estimate is exact): below the 100 required, so no cutoff even though its
    # barcode has thousands of calls, nearly all of them other samples' misassigned reads. With sampled counts the estimate for such
    # a sample varies by hundreds of reads, and those runs end as NOT_REACHED with a low predicted precision instead.
    ivt, sample, _, _ = simulated_run(pi=[0.5, 0.25, 0.2499, 0.0001], expected=True)
    result = calibrate(sample, 99.0, ivt_counts=ivt)
    assert np.isclose(result.estimated_reads[3], 40) and result.calls_curve[3, 0] > 1000
    assert result.status[3] == TOO_FEW and result.cutoff_bin[3] == -1 and np.isnan(result.cutoff[3])
    assert (result.status[:3] == CALIBRATED).all()
    # the same run with the minimum lowered to 10 sets a cutoff for it
    assert calibrate(sample, 99.0, ivt_counts=ivt, min_calls=10).status[3] != TOO_FEW


def simulated_run(seed=0, ivt_reads=10_000, sample_reads=400_000, expected=False, pi=None):
    """Four barcodes; correct calls score high and misassigned calls low, identically for IVT and sample reads."""
    rng = np.random.default_rng(seed)
    grid = np.arange(BINS) / (BINS - 1)
    correct = grid ** 4 / (grid ** 4).sum()
    wrong = (1 - grid) ** 2 / ((1 - grid) ** 2).sum()
    confusion = np.array([[0.970, 0.005, 0.010, 0.015], [0.006, 0.975, 0.008, 0.011],
                          [0.014, 0.006, 0.960, 0.020], [0.002, 0.009, 0.012, 0.977]])
    cell = np.array([[confusion[a, b] * (correct if a == b else wrong) for b in range(4)] for a in range(4)])   # P(called b, bin | a)
    pi = np.array([0.45, 0.15, 0.14, 0.26] if pi is None else pi)
    if expected:
        ivt = ivt_reads * cell
        sample = sample_reads * (pi[:, None, None] * cell).sum(0)
    else:
        ivt = np.stack([rng.multinomial(ivt_reads, cell[a].ravel()).reshape(4, BINS) for a in range(4)]).astype(float)
        per_sample = rng.multinomial(sample_reads, pi)
        sample = sum(rng.multinomial(per_sample[a], cell[a].ravel()).reshape(4, BINS) for a in range(4)).astype(float)
    true_rates = cumulative(cell)
    true_precision = predicted_precision(pi, true_rates)
    return ivt, sample, pi, true_precision


def test_exact_when_counts_are_expected_values():
    ivt, sample, pi, true_precision = simulated_run(expected=True)
    result = calibrate(sample, 99.0, ivt_counts=ivt, prior=0)
    assert np.allclose(result.proportions, pi)
    assert np.allclose(result.precision_curve, true_precision, equal_nan=True)


def test_simulated_run():
    # The error in the predicted error rate should be of the size expected from counting the misassigned IVT reads behind each
    # cutoff: relative error x sqrt(reads behind) stays below 5 (over 20 seeds the largest was 4.7, typically 2 to 3).
    ivt, sample, pi, true_precision = simulated_run(seed=3)
    result = calibrate(sample, 99.5, ivt_counts=ivt)
    assert np.allclose(result.proportions, pi, atol=0.005)
    cum = cumulative(ivt)
    leaked = cum.sum(0) - np.stack([cum[b, b] for b in range(4)])
    evidenced = leaked >= 30
    true_error = 100 - true_precision[evidenced]
    relative = np.abs((100 - result.precision_curve[evidenced]) - true_error) / true_error
    assert np.max(relative * np.sqrt(leaked[evidenced])) < 5
    for b in range(4):
        assert result.status[b] == CALIBRATED
        assert abs(true_precision[b, result.cutoff_bin[b]] - 99.5) < 0.3


def test_rates_from_another_run():
    ivt, sample, pi, _ = simulated_run(seed=4)
    other_ivt, _, _, _ = simulated_run(seed=5)
    own = calibrate(sample, 99.0, ivt_counts=ivt)
    borrowed = calibrate(sample, 99.0, rates=transfer_rates(other_ivt))
    assert np.isnan(borrowed.misassigned_behind).all()
    assert np.allclose(own.proportions, borrowed.proportions, atol=0.01)
    assert np.all(np.abs(own.cutoff - borrowed.cutoff) < 0.1)


def test_precision_range():
    # The same counts give the same range; no range without a cutoff; four times the IVT reads, about half the width.
    ivt, sample, _, _ = simulated_run(seed=3)
    res = calibrate(sample, 99.5, ivt_counts=ivt)
    bins = res.cutoff_bin.copy()
    bins[1] = -1
    low, high = precision_range(ivt, sample, bins, resamples=200)
    again = precision_range(ivt, sample, bins, resamples=200)
    assert np.array_equal(low, again[0], equal_nan=True) and np.array_equal(high, again[1], equal_nan=True)
    assert np.isnan(low[1]) and np.isnan(high[1])
    keep = bins >= 0
    assert np.all(low[keep] <= res.predicted[keep]) and np.all(res.predicted[keep] <= high[keep])
    deep_ivt, deep_sample, _, _ = simulated_run(seed=3, ivt_reads=40_000)
    deep = calibrate(deep_sample, 99.5, ivt_counts=deep_ivt)
    deep_low, deep_high = precision_range(deep_ivt, deep_sample, deep.cutoff_bin, resamples=200)
    assert np.median(deep_high - deep_low) < 0.7 * np.median(high[keep] - low[keep])


def test_precision_range_coverage():
    # Where IVT and sample reads are misassigned alike, as simulated here, the 90% range should hold the true precision at the
    # cutoff in about 90% of cases (141 of 160 over seeds 100-139).
    inside = n = 0
    for seed in range(100, 130):
        ivt, sample, _, true = simulated_run(seed=seed)
        res = calibrate(sample, 99.5, ivt_counts=ivt)
        low, high = precision_range(ivt, sample, res.cutoff_bin, resamples=200)
        ok = (res.cutoff_bin >= 0) & (res.misassigned_behind >= 10)
        t = true[np.arange(4), res.cutoff_bin]
        inside += int(((t >= low) & (t <= high))[ok].sum())
        n += int(ok.sum())
    assert n >= 100 and 0.8 <= inside / n <= 0.97, (inside, n)
