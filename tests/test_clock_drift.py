"""Theory run 03: HypoClock's loss with age in neurons against blood (``clock_drift.hypoclock_rows``, ratios)."""

import numpy as np
import pytest

from entropy_age.experiments.clock_drift import age_slope, hypoclock_rows, neuron_blood_ratios


def _cohort(loss_per_decade: float, n: int = 300, seed: int = 0):
    rng = np.random.default_rng(seed)
    age = rng.uniform(20, 90, n)
    cells = rng.normal(size=(n, 2))
    hypo = 0.6 - loss_per_decade * age / 10 + 0.01 * cells[:, 0] + rng.normal(0, 0.002, n)
    return hypo, age, cells


def test_age_slope_is_the_ols_slope_per_decade_with_covariates_held():
    hypo, age, cells = _cohort(0.004)
    slope, boot = age_slope(hypo, age, cells, np.random.default_rng(1), draws=50)
    x = np.column_stack([np.ones(age.size), age / 10, cells])
    assert slope == pytest.approx(np.linalg.lstsq(x, hypo, rcond=None)[0][1])
    assert slope == pytest.approx(-0.004, abs=3e-4) and boot.size == 50


def test_neuron_blood_ratio_reads_the_planted_share_and_refuses_a_blood_that_does_not_lose():
    rng = np.random.default_rng(2)
    rows, boots = [], []
    for label, tissue, loss in (("n", "neurons", 0.001), ("b", "blood", 0.004), ("flat", "blood", 0.0)):
        hypo, age, _ = _cohort(loss, seed=len(rows))
        row, boot = hypoclock_rows(label, tissue, "test", hypo, age, None, "none", rng, 200)
        assert row["loss_per_decade"] == pytest.approx(loss, abs=1e-3)  # loss is the negative slope
        rows.append(row)
        boots.append(boot)
    ratios = neuron_blood_ratios(rows, boots)
    assert ratios.height == 2  # one neuron group against each blood group
    against_b = ratios.filter(ratios["blood"] == "b (none)").row(0, named=True)
    assert against_b["ratio"] == pytest.approx(0.25, abs=0.05)
    assert against_b["ci_low"] < 0.25 < against_b["ci_high"]
    against_flat = ratios.filter(ratios["blood"] == "flat (none)").row(0, named=True)
    assert np.isnan(against_flat["ci_low"])  # a blood loss not above 0 gives no ratio interval: unknown
