"""Theory test 5 helpers: scoring against controls, the contrast, the reference-free components and the gap draws."""

import numpy as np
import pytest

from entropy_age.experiments.ipf_shield import (
    array_components,
    contrast,
    gap_draws,
    gap_plan,
    interval,
    r2_on,
    scores_vs_controls,
    top_variable,
)
from entropy_age.experiments.per_person import score_against
from entropy_age.protection import fit_reference, gene_counts


def _lungs(seed: int, n_control: int = 40, n_case: int = 50, p: int = 400, gain: float = 0.0):
    rng = np.random.default_rng(seed)
    level = rng.uniform(0.02, 0.9, p)
    island = rng.random(p) < 0.5
    n = n_control + n_case
    x = np.clip(level + rng.normal(0, 0.03, (n, p)), 0.001, 0.999)
    members = {f"g{j}": [f"c{i}" for i in range(4 * j, 4 * j + 4)] for j in range(20)}  # 80 set CpGs
    features = [f"c{i}" for i in range(p)]
    in_set, genes = gene_counts(features, members)
    control = np.r_[np.ones(n_control, bool), np.zeros(n_case, bool)]
    x[np.ix_(~control, in_set)] = np.clip(x[np.ix_(~control, in_set)] + gain, 0.001, 0.999)
    return x, control, island, {"housekeeping": (in_set, genes)}


def test_scores_against_controls_match_direct_scoring():
    x, control, island, sets = _lungs(1)
    member = sets["housekeeping"][0]
    got = scores_vs_controls(x, control, island, sets)
    ref = fit_reference(x[control], island, ~member)
    cases = np.flatnonzero(~control)
    direct = score_against(x[cases], ref, sets)
    np.testing.assert_allclose(got["S_housekeeping"][cases], direct["S_housekeeping"])
    i = np.flatnonzero(control)[3]
    others = np.flatnonzero(control & (np.arange(control.size) != i))
    loo = score_against(x[i : i + 1], fit_reference(x[others], island, ~member), sets)
    assert got["P_housekeeping"][i] == pytest.approx(loo["P_housekeeping"][0])
    assert np.isfinite(got["S_housekeeping"]).all()


def test_a_gain_at_set_cpgs_gives_positive_shift_in_cases_only():
    x, control, island, sets = _lungs(2, gain=0.04)
    s = scores_vs_controls(x, control, island, sets)["S_housekeeping"]
    assert s[~control].mean() > 0.05  # a directed gain shows as S above zero (units of sqrt(m (1 - m)))
    assert abs(s[control].mean()) < 0.2 * s[~control].mean()
    r = contrast(s, ~control, np.zeros((s.size, 0)))
    assert r["ci_low"] > 0


def test_contrast_recovers_a_known_effect_and_its_interval_covers_it():
    rng = np.random.default_rng(3)
    covered = 0
    for _ in range(200):
        n = 120
        case = rng.random(n) < 0.5
        age = rng.uniform(20, 80, n)
        y = 0.3 * case + 0.01 * age + rng.normal(0, 1, n)
        r = contrast(y, case, age[:, None])
        covered += r["ci_low"] <= 0.3 <= r["ci_high"]
    assert 0.9 <= covered / 200 <= 0.99


def test_contrast_drops_an_aliased_nuisance_column_and_refuses_an_aliased_case():
    rng = np.random.default_rng(4)
    case = rng.random(100) < 0.5
    age = rng.uniform(20, 80, 100)
    y = 1.0 * case + rng.normal(0, 0.1, 100)
    r = contrast(y, case, np.column_stack([age, 2 * age]))
    assert r["effect"] == pytest.approx(1.0, abs=0.1)
    assert r["dof"] == 100 - 3  # intercept, case, age: the doubled age column is dropped
    aliased = contrast(y, case, np.column_stack([age, case.astype(float)]))
    assert np.isnan(aliased["effect"]) and np.isnan(aliased["ci_low"])


def test_composition_driven_difference_shrinks_with_array_components():
    rng = np.random.default_rng(5)
    n, p = 200, 300
    case = rng.random(n) < 0.5
    w = np.clip(0.3 + 0.2 * case + rng.normal(0, 0.05, n), 0, 1)  # cases carry more of cell type A
    a, b = rng.uniform(0, 1, p), rng.uniform(0, 1, p)
    block = w[:, None] * a + (1 - w[:, None]) * b + rng.normal(0, 0.01, (n, p))
    y = w + rng.normal(0, 0.02, n)  # a measure moved only by the mix
    raw = contrast(y, case, np.zeros((n, 0)))["effect"]
    held = contrast(y, case, array_components(block, 1))["effect"]
    assert raw > 0.15 and abs(held) < 0.2 * raw
    assert r2_on(case.astype(float), array_components(block, 1)) > 0.5


def test_components_also_absorb_a_pure_disease_effect():
    # the circular case: no cell mix, a disease severity moves the block CpGs and the measure alike; the components
    # take the effect away just as they take a mix away, so a shrinking difference is necessary for a mix change and
    # not proof of one
    rng = np.random.default_rng(9)
    n, p = 200, 300
    case = rng.random(n) < 0.5
    severity = case * rng.uniform(0.5, 1.5, n)
    block = rng.normal(0, 0.02, (n, p)) + 0.2 * severity[:, None] * rng.uniform(0.5, 1.0, p)
    y = 0.2 * severity + rng.normal(0, 0.02, n)
    raw = contrast(y, case, np.zeros((n, 0)))["effect"]
    held = contrast(y, case, array_components(block, 1))["effect"]
    assert raw > 0.15 and abs(held) < 0.2 * raw


def test_within_group_scoring_cancels_a_shift_common_to_the_group():
    x, control, island, sets = _lungs(10, gain=0.04)
    against_controls = scores_vs_controls(x, control, island, sets)["S_housekeeping"][~control]
    own = scores_vs_controls(x[~control], np.ones(int((~control).sum()), bool), island, sets)["S_housekeeping"]
    assert against_controls.mean() > 0.05
    assert abs(own.mean()) < 0.2 * against_controls.mean()


def test_top_variable_picks_the_widest_columns():
    rng = np.random.default_rng(7)
    x = rng.normal(0, 1, (30, 10))
    x[:, [2, 7]] *= 10
    assert set(top_variable(x, 2)) == {2, 7}
    assert top_variable(x, 99).size == 10


def test_gap_draws_centre_on_the_point_gap():
    rng = np.random.default_rng(8)
    n, p = 80, 300
    ages = rng.uniform(20, 80, n)
    level = rng.uniform(0.05, 0.9, p)
    island = rng.random(p) < 0.5
    spread = np.where(np.arange(p) < 60, 0.0001, 0.0006)  # set CpGs (first 60) spread less with age: a negative gap
    sd = 0.01 + (ages[:, None] - 20) * spread
    x = np.clip(level + rng.normal(0, 1, (n, p)) * sd, 0, 1)
    in_set = np.arange(p) < 60
    sets = {"housekeeping": (in_set, [np.array([j]) for j in range(60)])}
    cov = np.zeros((n, 0))
    point, plan = gap_plan(x, ages, cov, island, sets)
    draws = gap_draws(x, ages, cov, sets, plan, 40, rng)
    d = draws[("dispersion_slope", "housekeeping")]
    lo, hi = interval(d)
    assert point[("dispersion_slope", "housekeeping")] < 0
    assert lo <= point[("dispersion_slope", "housekeeping")] <= hi


def test_interval_refuses_too_few_finite_draws():
    assert np.isnan(interval(np.r_[np.arange(12.0), np.full(20, np.nan)])[0])
    lo, hi = interval(np.linspace(0, 1, 1001))
    assert lo == pytest.approx(0.025) and hi == pytest.approx(0.975)
