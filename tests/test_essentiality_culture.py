"""Theory test 3: essentiality beyond expression in culture, per doubling and under arrest."""

import numpy as np
import polars as pl

from entropy_age.experiments.essentiality_culture import (
    MIN_LEFT,
    STEPS,
    Genes,
    arrest_design,
    essentiality_rows,
    fe_slope,
    fit_left,
    interval,
    rate_matrix,
    series_design,
    sturm_arrest_samples,
)
from entropy_age.stochasticity import binary_entropy


def _levels(rng, n_cpg):
    return rng.uniform(0.05, 0.3, n_cpg)


def test_rate_matrix_recovers_planted_entropy_slope_within_units():
    rng = np.random.default_rng(0)
    units = np.repeat(["a", "b", "c"], 8)
    t = np.tile(np.linspace(0, 40, 8), 3)
    start = _levels(rng, 50)
    rate = rng.uniform(0, 0.002, 50)
    offset = np.repeat([0.0, 0.05, -0.03], 8)[:, None]  # a unit's own level: absorbed by its intercept
    x = start + offset + t[:, None] * rate
    fit = series_design(units, t, None, None)
    got = fit.rates["per 10 doublings"] @ rate_matrix(x, fit.design, t <= 5)["entropy"]
    # the least-squares entropy slope computed directly, per CpG, with unit intercepts
    h = binary_entropy(x)
    expected = []
    for j in range(50):
        d = np.column_stack([(units == u).astype(float) for u in "abc"] + [t / 10])
        expected.append(np.linalg.lstsq(d, h[:, j], rcond=None)[0][-1])
    assert np.allclose(got, expected)
    assert np.all(got > 0)  # levels below 0.5 rising: entropy rises


def test_hinge_gives_early_and_late_slopes():
    units = np.repeat(["a", "b"], 20)
    t = np.tile(np.linspace(0, 60, 20), 2)
    hinge = 30.0
    y = 0.01 * t + 0.02 * np.maximum(t - hinge, 0)  # late slope three times the early one
    fit = series_design(units, t, None, hinge)
    coef = np.linalg.lstsq(fit.design, y, rcond=None)[0]
    assert np.isclose(fit.rates["early, per 10 doublings"] @ coef, 0.1)
    assert np.isclose(fit.rates["late, per 10 doublings"] @ coef, 0.3)
    assert np.isclose(fit.rates["late minus early"] @ coef, 0.2)


def test_arrest_design_separates_the_arms_with_shared_chips():
    rng = np.random.default_rng(1)
    days = np.tile(np.linspace(0, 120, 6), 4)
    arrested = np.repeat([False, True, False, True], 6)
    units = np.repeat(["l1|div", "l1|arr", "l2|div", "l2|arr"], 6)
    chips = rng.choice(["c1", "c2", "c3"], days.size)
    chip_shift = {"c1": 0.0, "c2": 0.4, "c3": -0.3}
    y = 0.5 * days / 100 * ~arrested + np.array([chip_shift[c] for c in chips])
    fit = arrest_design(units, arrested, days, chips)
    coef = np.linalg.lstsq(fit.design, y, rcond=None)[0]
    assert np.isclose(fit.rates["dividing, per 100 days"] @ coef, 0.5)
    assert np.isclose(fit.rates["arrested, per 100 days"] @ coef, 0.0, atol=1e-9)
    assert np.isclose(fit.rates["arrested minus dividing"] @ coef, -0.5)


def test_fit_left_refuses_a_slope_that_chips_fix():
    units = np.array(["a"] * 4)
    t = np.array([1.0, 1.0, 5.0, 5.0])
    fixed = fit_left(series_design(units, t, np.array(["c1", "c1", "c2", "c2"]), None))
    assert fixed["per 10 doublings"] < MIN_LEFT
    crossed = fit_left(series_design(units, np.array([1.0, 5.0, 2.0, 6.0]), np.array(["c1", "c1", "c2", "c2"]), None))
    assert crossed["per 10 doublings"] > 0.9


def test_fe_slope_absorbs_strata():
    rng = np.random.default_rng(2)
    codes = np.repeat([0, 1, 2], 300)
    x = rng.normal(size=900)
    y = 0.4 * x + np.repeat([5.0, -2.0, 1.0], 300) + rng.normal(scale=0.05, size=900)
    assert abs(fe_slope(y, x, np.empty((900, 0)), codes) - 0.4) < 0.01


def _genes(rng, n_genes=400, per_gene=3):
    entrez = np.repeat(np.arange(n_genes), per_gene)
    expression = np.repeat(rng.normal(5, 2, n_genes), per_gene)
    effect = np.repeat(rng.normal(0, 0.5, n_genes), per_gene) - 0.2 * (expression - 5)  # essential genes expressed
    n = entrez.size
    genes = Genes([f"cg{i}" for i in range(n)], entrez, effect, rng.uniform(50, 54, n), rng.random(n) < 0.7)
    return genes, expression


def test_essentiality_held_by_expression_vanishes_when_drift_follows_expression_only():
    rng = np.random.default_rng(3)
    genes, expression = _genes(rng)
    n = len(genes.cpg)
    baseline = rng.uniform(0.02, 0.2, n)
    rate = -0.3 * expression + rng.normal(scale=0.2, size=n)  # drift follows expression, not essentiality
    rows = {
        r["held"]: r
        for r in essentiality_rows(
            rate, 1.0, genes, np.ones(n, bool), baseline, expression, 30, np.random.default_rng(0)
        )
    }
    assert rows[STEPS[0]]["coef"] > 0.3  # essential genes look shielded while expression is not held
    assert abs(rows[STEPS[2]]["coef"]) < 0.1  # nothing left once expression is held
    assert rows[STEPS[0]]["gene_low"] > 0


def test_essentiality_beyond_expression_is_found():
    rng = np.random.default_rng(4)
    genes, expression = _genes(rng)
    n = len(genes.cpg)
    rate = 0.5 * genes.effect - 0.1 * expression + rng.normal(scale=0.2, size=n)
    keep = np.ones(n, bool)
    keep[:30] = False  # CpGs left out are left out of every step
    rows = essentiality_rows(rate, 2.0, genes, keep, rng.uniform(0, 0.2, n), expression, 30, np.random.default_rng(0))
    held = {r["held"]: r for r in rows}
    assert abs(held[STEPS[2]]["coef"] - 0.25) < 0.05  # in units of the scale (2.0)
    assert held[STEPS[2]]["gene_low"] > 0 and held[STEPS[2]]["p_genes"] < 0.05


def test_interval_without_draws_is_unknown():
    low, high, p = interval(np.array([np.nan, np.nan]))
    assert np.isnan(low) and np.isnan(high) and np.isnan(p)


def test_sturm_arrest_samples_keep_lines_with_both_arms():
    rows = [
        ("s1", "HC1", "Study part 3", "control", "Ambient", 20.0),
        ("s2", "HC1", "Study part 3", "Contact_Inhibition", "Ambient", 30.0),
        ("s3", "HC2", "Study part 3", "control", "Ambient", 20.0),  # no arrested sister: out
        ("s4", "HC1", "Study part 3", "DEX", "Ambient", 20.0),  # other agent: out
        ("s5", "HC1", "Study part 2", "Contact_Inhibition", "Ambient", 20.0),  # other part: out
        ("s6", "HC1", "Study part 3", "control", "3%", 25.0),  # no arrested sister at 3 %: out
    ]
    s = pl.DataFrame(rows, schema=["sample", "donor", "subexperiment", "agent", "oxygen", "days"], orient="row")
    kept = sturm_arrest_samples(s)
    assert sorted(kept["sample"].to_list()) == ["s1", "s2"]
    assert kept.filter(pl.col("arrested"))["sample"].to_list() == ["s2"]
    assert kept["group"].n_unique() == 1 and kept["unit"].n_unique() == 2


def test_support_does_not_move_with_the_time_origin():
    rng = np.random.default_rng(5)
    days = np.tile(np.linspace(18, 43, 6), 4)
    arrested = np.repeat([False, True, False, True], 6)
    units = np.repeat(["l1|div", "l1|arr", "l2|div", "l2|arr"], 6)
    chips = rng.choice(["c1", "c2", "c3", "c4"], days.size)
    a = fit_left(arrest_design(units, arrested, days, chips))
    b = fit_left(arrest_design(units, arrested, days - 18, chips))
    assert all(np.isclose(a[k], b[k]) for k in a)
    assert all(fit_left(arrest_design(units, arrested, days, None))[k] == 1.0 for k in a)


def test_late_slope_is_estimable_when_every_sample_is_past_the_hinge():
    units = np.repeat(["a", "b"], 5)
    t = np.tile(np.linspace(40, 60, 5), 2)
    left = fit_left(series_design(units, t, None, 30.0))
    assert left["late, per 10 doublings"] == 1.0  # t and the hinge column differ by a constant: the sum is identified
    assert left["early, per 10 doublings"] == 0.0 and left["late minus early"] == 0.0


def test_unsupported_regressions_are_unknown_not_zero():
    rng = np.random.default_rng(6)
    genes, expression = _genes(rng)
    n = len(genes.cpg)
    rate = rng.normal(size=n)
    none = essentiality_rows(rate, 1.0, genes, np.ones(n, bool), rng.uniform(0, 0.2, n), np.full(n, np.nan), 5, rng)
    assert all(np.isnan(r["coef"]) and np.isnan(r["gene_low"]) for r in none)
    flat = Genes(genes.cpg, genes.entrez, np.zeros(n), genes.breadth, genes.island)
    rows = essentiality_rows(rate, 1.0, flat, np.ones(n, bool), rng.uniform(0, 0.2, n), expression, 5, rng)
    assert all(np.isnan(r["coef"]) for r in rows)
    assert np.isnan(fe_slope(rate, np.zeros(n), np.empty((n, 0)), np.zeros(n, int)))
