"""Theory test 9: within-person change split into directed and divergent parts, noise and leverage biases removed."""

import numpy as np
import polars as pl

from entropy_age.experiments.tissue_contrast import _matched_sd
from entropy_age.experiments.within_person import consecutive_pairs
from entropy_age.experiments.within_person import pair_metrics as satsa_pair_metrics
from entropy_age.experiments.within_person_split import (
    Cohort,
    chip_effects,
    draw_pairs,
    fast_gaps,
    make_pairs,
    pair_metrics,
    span_variance,
    spans,
    split_half_sq,
    youngest_arrays,
)


def _walk(rng, n_people=300, draws=3, b=(0.0, 0.0), q=(0.0, 0.0), noise=(0.02, 0.02)):
    person = np.repeat(np.arange(n_people), draws)
    age = np.concatenate([np.sort(rng.uniform(40, 60, draws)) for _ in range(n_people)])
    k = len(b)
    walk = np.zeros((person.size, k))
    for p in range(n_people):
        rows = np.flatnonzero(person == p)
        steps = rng.normal(size=(draws - 1, k)) * np.sqrt(np.diff(age[rows])[:, None] * np.array(q))
        walk[rows] = np.vstack([np.zeros(k), np.cumsum(steps, axis=0)])
    x = 0.3 + np.array(b) * (age[:, None] - 50) + walk + rng.normal(size=walk.shape) * np.array(noise)
    return person.astype(str), age, x


def test_pair_metrics_match_within_person():
    rng = np.random.default_rng(1)
    person, age, x = _walk(rng, b=(0.002, 0.0), q=(0.0, 0.001))
    first, second = consecutive_pairs(person, age)
    old = satsa_pair_metrics(x, age, np.zeros(age.size, bool), first, second)
    new = pair_metrics(x[second] - x[first], age[second] - age[first])
    for k in ("directed", "divergence", "floor"):
        assert np.allclose(old[k], new[k])


def test_split_halves_are_unbiased_for_squared_directed_change_with_shared_arrays():
    """Three draws a person (adjacent pairs share an array), no directed change, two noise levels: |b| calls the quiet
    CpG shielded, the split-half product does not; with a true slope it recovers b^2."""
    quiet, noisy, sloped = [], [], []
    for seed in range(40):
        rng = np.random.default_rng(seed)
        person, age, x = _walk(rng, n_people=150, b=(0.0, 0.0, 0.003), q=(0.0, 0.0, 0.0), noise=(0.01, 0.04, 0.02))
        first, second, _ = draw_pairs(person, age)
        dx, dt = x[second] - x[first], age[second] - age[first]
        m = pair_metrics(dx, dt)
        sq = split_half_sq(dx, dt, None, person[first], rng)
        quiet.append((m["abs_directed"][0], sq[0]))
        noisy.append((m["abs_directed"][1], sq[1]))
        sloped.append(sq[2])
    quiet, noisy = np.array(quiet), np.array(noisy)
    assert noisy[:, 0].mean() > 2.5 * quiet[:, 0].mean()  # the bias that would fake a shield
    se = noisy[:, 1].std() / np.sqrt(len(noisy))
    assert abs(noisy[:, 1].mean()) < 3 * se and abs(noisy[:, 1].mean() - quiet[:, 1].mean()) < 3 * se
    assert abs(np.mean(sloped) - 0.003**2) < 0.15 * 0.003**2


def test_span_variance_is_unbiased_where_the_plain_fit_is_not():
    """Measurement noise only (q = 0) with fitted covariates: leverage makes the plain fit's divergence negative on
    average; the corrected one is near zero, and it finds a real walk."""
    plain, fixed, walk = [], [], []
    for seed in range(200):
        rng = np.random.default_rng(seed)
        n = 25
        dt = rng.exponential(3.0, n)
        extra = np.column_stack([(dt / 3) ** k + 0.1 * rng.normal(size=n) for k in (2, 3, 4)])
        dx = rng.normal(scale=0.05, size=(n, 2))
        dx[:, 1] += rng.normal(size=n) * np.sqrt(0.001 * dt)
        plain.append(pair_metrics(dx, dt, extra)["divergence"][0])
        v = span_variance(dx, dt, extra)
        fixed.append(v["divergence_span"][0])
        walk.append(v["divergence_span"][1])
    se = np.std(fixed) / np.sqrt(len(fixed))
    assert abs(np.mean(fixed)) < 3 * se
    assert np.mean(plain) < np.mean(fixed) - 3 * se
    assert abs(np.mean(walk) - 0.001) < 0.3 * 0.001


def test_cell_change_is_held_in_the_directed_part():
    rng = np.random.default_rng(4)
    n = 600
    dt = rng.uniform(1, 8, n)
    dfrac = rng.normal(scale=0.05, size=(n, 2)) + 0.01 * dt[:, None]  # cell mix drifts with time too
    dx = 0.001 * dt[:, None] + 0.4 * dfrac[:, :1] + rng.normal(scale=0.005, size=(n, 1))
    assert abs(pair_metrics(dx, dt, dfrac)["directed"][0] - 0.001) < 3e-4
    assert pair_metrics(dx, dt)["directed"][0] > 3e-3


def test_draw_pairs_set_replicates_aside_and_spans_join_the_ends():
    person = np.array(["a", "a", "a", "b", "b", "a"])
    age = np.array([30.0, 30.0, 35.0, 40.0, 44.0, 39.0])
    first, second, reps = draw_pairs(person, age)
    assert sorted(zip(first.tolist(), second.tolist(), strict=True)) == [(0, 2), (2, 5), (3, 4)]
    assert reps.tolist() == [[0], [1]]
    s1, s2 = spans(first, second, person)
    assert sorted(zip(s1.tolist(), s2.tolist(), strict=True)) == [(0, 5), (3, 4)]
    assert youngest_arrays(person, age).tolist() == [True, False, False, True, False, False]


def test_make_pairs_keeps_samples_and_cpgs_aligned():
    """A shuffled cohort whose values encode the array: every pair must subtract the right arrays and columns."""
    rng = np.random.default_rng(2)
    people = pl.DataFrame(
        {
            "sample": [f"s{i}" for i in range(6)],
            "person": ["p", "q", "p", "q", "p", "q"],
            "cluster": ["t"] * 6,
            "age": [50.0, 30.0, 40.0, 33.0, 45.0, 36.0],
            "chip": ["c"] * 6,
        }
    )
    x = np.arange(6)[:, None] * 100.0 + np.arange(4)[None, :] * 7.0
    c = Cohort("toy", people, ["a", "b", "c", "d"], x, rng.dirichlet(np.ones(12), 6), np.ones(6, bool), x + 1000)
    p = make_pairs(c, "draws", np.array([1, 3]))
    got = sorted(zip(p.dt.tolist(), p.dx[:, 0].tolist(), p.dx[:, 1].tolist(), strict=True))
    # p: 40 (s2) -> 45 (s4) -> 50 (s0); q: 30 (s1) -> 33 (s3) -> 36 (s5)
    assert got == [(3.0, 200.0, 200.0), (3.0, 200.0, 200.0), (5.0, -400.0, -400.0), (5.0, 200.0, 200.0)]
    assert sorted(zip(p.span_dt.tolist(), p.span_dx[:, 0].tolist(), strict=True)) == [(6.0, 400.0), (10.0, -200.0)]
    assert np.all(make_pairs(c, "chip held").dx == make_pairs(c, "draws").dx)  # a constant offset cancels
    assert make_pairs(c, "cells held").extra.shape == (4, 11)


def test_fast_gaps_equal_compare_groups():
    rng = np.random.default_rng(9)
    n = 3000
    features = [f"cg{i}" for i in range(n)]
    stratum = rng.integers(0, 12, n).astype(str)
    values = rng.normal(size=(n, 2))
    values[:40, 1] = np.nan
    frame = pl.DataFrame({"feature": features, "stratum": stratum, "m0": values[:, 0], "m1": values[:, 1]})
    member = rng.random(n) < 0.2
    membership = pl.DataFrame({"feature": [f for f, k in zip(features, member, strict=True) if k], "group": "hk"})
    table = _matched_sd(frame, membership, ("m0", "m1"), 0, 1)
    codes = np.unique(stratum, return_inverse=True)[1]
    fast = fast_gaps(values, codes, {"hk": member})["hk"]
    assert np.allclose(fast, table.sort("metric")["matched_diff"].to_numpy())


def test_chip_effects_remove_offsets_keep_age_and_leave_each_array_out():
    rng = np.random.default_rng(6)
    chips = np.repeat(np.arange(30), 8)
    age = rng.uniform(20, 60, chips.size) + 0.5 * chips  # later chips hold slightly older people
    offset = rng.normal(scale=0.05, size=30)
    own = rng.normal(scale=0.01, size=chips.size)
    x = (0.01 * age + offset[chips] + own)[:, None]
    adjusted = x - chip_effects(x, age, chips.astype(str))
    assert abs(np.polyfit(age, adjusted[:, 0], 1)[0] - 0.01) < 1e-3
    resid = adjusted[:, 0] - 0.01 * age
    assert resid.std() < 0.02  # the offsets (SD 0.05) are gone
    assert np.corrcoef(resid, own)[0, 1] > 0.9  # an array's own deviation is not subtracted from itself
    assert np.all(chip_effects(x[:3], age[:3], np.array(["a", "a", "b"])) == 0)


def test_weighted_spans_stay_unbiased_in_a_resample():
    """A resample repeats people; their copies share one error. Entered as weights the correction holds (q = 0 gives
    zero on average) and the slope-variance sensitivity finds personal slopes as such."""
    fixed, slope_var = [], []
    for seed in range(100):
        rng = np.random.default_rng(seed)
        n = 300
        dt = rng.uniform(1, 12, n)
        dx = rng.normal(scale=0.05, size=(n, 2))
        dx[:, 1] += rng.normal(scale=0.004, size=n) * dt  # personal slopes, SD 0.004 per year
        counts = np.bincount(rng.integers(0, n, n), minlength=n)
        keep = counts > 0
        v = span_variance(dx[keep], dt[keep], None, counts[keep])
        fixed.append(v["divergence_span"][0])
        slope_var.append(v["slope_var_span"][1])
    assert abs(np.mean(fixed)) < 3 * np.std(fixed) / np.sqrt(len(fixed))
    se = np.std(slope_var) / np.sqrt(len(slope_var))
    assert abs(np.mean(slope_var) - 0.004**2) < 3 * se and se < 0.25 * 0.004**2


def test_replicates_on_the_same_chip_are_not_used():
    people = pl.DataFrame(
        {
            "sample": ["a", "b", "c", "d", "e"],
            "person": ["p", "p", "p", "q", "q"],
            "cluster": ["p", "p", "p", "q", "q"],
            "age": [30.0, 30.0, 34.0, 50.0, 50.0],
            "chip": ["c1", "c2", "c3", "c4", "c4"],
        }
    )
    x = np.arange(5.0)[:, None]
    c = Cohort("toy", people, ["a"], x, np.full((5, 12), 1 / 12), np.ones(5, bool), x)
    p = make_pairs(c, "with replicates")
    assert sorted(p.dt.tolist()) == [0.0, 4.0]  # p's other-chip replicate kept, q's same-chip one left out


def test_shares_put_both_parts_on_one_scale_and_apply_the_rule():
    from entropy_age.experiments.within_person_split import shares

    def rows(directed, divergent, extra=None):
        base = {"cohort": "c", "variant": "draws", "group": "hk", "span_years": 4.0, **(extra or {})}
        return [
            {**base, "metric": "directed_sq", "matched_diff": directed},
            {**base, "metric": "divergence_span", "matched_diff": divergent},
            {**base, "metric": "floor", "matched_diff": 9.0},
        ]

    table = pl.DataFrame(rows(-1e-6, -2e-6))
    boots = pl.DataFrame([r for b in range(3) for r in rows(-1e-6 * (1 + b / 10), -2e-6, {"boot": b})])
    out = shares(table, boots).row(0, named=True)
    assert np.isclose(out["directed_ms"], -16e-6) and np.isclose(out["divergent_ms"], -8e-6)
    assert np.isclose(out["total_ms"], -24e-6) and np.isclose(out["share"], 1 / 3)
    assert np.isclose(out["rule"], -8e-6 + 0.25 * 24e-6)
    assert out["total_ms_high"] < 0
