"""Timing tissues: the timing coefficient is recovered at fixed expression, the interaction equals the difference of
separate fits, unidentified fits stay unknown, CpG rows stay aligned, and contrasts subtract within resamples."""

import numpy as np
import polars as pl
import pytest

from entropy_age.experiments.timing_tissues import (
    ALL_DONORS,
    BACKGROUND,
    CONTRASTS,
    DIFF,
    HELD,
    HK,
    SIZED,
    TIMING,
    CpgFrame,
    cpg_frame,
    donor_rows,
    effects,
    first_donors,
    measures,
    summarise,
    tertile_rows,
    tertiles,
    weighted_slope,
    with_contrasts,
)
from entropy_age.experiments.tissue_contrast import Prepared


def _frame(rng, n=6000, hk_effect=0.3, bg_effect=0.1, expr_on_timing=1.0):
    """CpGs where drift = island shift + effect x lateness - 0.5 x expression; expression rises with earliness, so a
    fit without expression mixes the two."""
    timing = rng.normal(size=n)  # higher = earlier
    lateness = -(timing - timing.mean()) / timing.std()
    expression = expr_on_timing * timing + rng.normal(size=n)
    group = np.where(np.arange(n) % 2 == 0, HK, BACKGROUND)
    island = rng.random(n) < 0.5
    baseline = rng.uniform(0, 0.2, size=n)
    effect = np.where(group == HK, hk_effect, bg_effect)
    y = 0.4 * island + effect * lateness - 0.5 * expression + rng.normal(scale=0.2, size=n)
    cf = CpgFrame(
        features=np.array([f"cg{i}" for i in range(n)]),
        columns=np.arange(n),
        island=island,
        lateness=lateness,
        tertile=tertiles(timing),
        domain=np.where(rng.random(n) < 0.05, "commonPMD", "neither"),
        context=np.where(rng.random(n) < 0.5, "Island|I", "Shore|II"),
        block=np.arange(n) // 3,
        expression=expression,
        breadth=np.full(n, 50.0),
        group=group,
    )
    return cf, {"kl_slope": y}, baseline


def _get(rows, group, held, timing=TIMING[0]):
    (r,) = [r for r in rows if r["group"] == group and r["held"] == held and r["timing"] == timing]
    return r["estimate"]


def test_expression_held_recovers_the_timing_effect_and_the_plain_fit_does_not():
    rng = np.random.default_rng(1)
    cf, values, baseline = _frame(rng)
    rows = effects(cf, values, baseline, np.ones(cf.features.size))
    assert _get(rows, HK, HELD[2]) == pytest.approx(0.3, abs=0.03)
    assert _get(rows, BACKGROUND, HELD[2]) == pytest.approx(0.1, abs=0.03)
    plain, decile = _get(rows, HK, HELD[0]), _get(rows, HK, HELD[1])
    assert abs(decile - 0.3) < abs(plain - 0.3) / 3  # deciles leave a little of the confounding
    assert plain > 0.5  # later replication with less expression: the plain fit overstates the effect


@pytest.mark.parametrize("held", HELD)
def test_the_interaction_equals_the_difference_of_separate_fits(held):
    """Each group with its own strata and covariate slopes: the fully interacted fit is the two separate fits."""
    rng = np.random.default_rng(5)
    cf, values, baseline = _frame(rng)
    w = rng.integers(0, 3, size=cf.features.size)
    rows = effects(cf, values, baseline, w)
    for timing in TIMING:
        diff = _get(rows, DIFF, held, timing)
        assert diff == pytest.approx(_get(rows, HK, held, timing) - _get(rows, BACKGROUND, held, timing), abs=1e-8)


def test_no_timing_effect_gives_zero_and_tertile_contrast_has_the_sign_of_the_effect():
    rng = np.random.default_rng(2)
    cf, values, baseline = _frame(rng, hk_effect=0.0, bg_effect=0.0)
    rows = effects(cf, values, baseline, np.ones(cf.features.size))
    assert _get(rows, HK, HELD[2]) == pytest.approx(0.0, abs=0.03)
    cf, values, baseline = _frame(rng, hk_effect=0.5, bg_effect=0.0, expr_on_timing=0.0)
    rows = effects(cf, values, baseline, np.ones(cf.features.size))
    assert _get(rows, HK, HELD[0], TIMING[1]) > 0.5  # late minus early tertile spans more than one SD


def test_weights_repeat_rows_and_match_explicit_stratum_dummies():
    rng = np.random.default_rng(3)
    n = 200
    x, y = rng.normal(size=n), rng.normal(size=n)
    strata = (np.arange(n) % 4).astype(str)
    cov = rng.normal(size=(n, 1))
    w = rng.integers(0, 3, size=n)
    idx = np.repeat(np.arange(n), w)
    got = weighted_slope(y, x, cov, strata, w)
    assert got == pytest.approx(weighted_slope(y[idx], x[idx], cov[idx], strata[idx], np.ones(idx.size)))
    dummies = (strata[idx][:, None] == np.unique(strata)[None, :]).astype(float)
    design = np.column_stack([x[idx], cov[idx], dummies])
    coef, *_ = np.linalg.lstsq(design, y[idx], rcond=None)
    assert got == pytest.approx(coef[0])


def test_unidentified_fits_are_unknown():
    rng = np.random.default_rng(6)
    n = 300
    x, y = rng.normal(size=n), rng.normal(size=n)
    strata = (np.arange(n) % 3).astype(str)
    ones = np.ones(n)
    assert np.isnan(weighted_slope(y, np.zeros(n), np.empty((n, 0)), strata, ones))  # no spread
    assert np.isnan(weighted_slope(y, x, np.empty((n, 0)), strata, np.zeros(n)))  # nothing drawn
    assert np.isnan(weighted_slope(y, x, (2 * x + 1)[:, None], strata, ones))  # aliased with a covariate
    per_stratum = np.array([1.0, 2.0, 3.0])[np.arange(n) % 3]
    assert np.isnan(weighted_slope(y, per_stratum, np.empty((n, 0)), strata, ones))  # constant within strata
    odd = np.array([0.1, 0.2, 0.7])[np.arange(n) % 3]  # non-integer constants leave float noise after demeaning
    assert np.isnan(weighted_slope(y, odd, np.empty((n, 0)), strata, ones))
    assert np.isnan(weighted_slope(y[:20], np.full(20, 0.1), np.empty((20, 0)), strata[:20], ones[:20]))  # constant


def test_tertiles_split_in_thirds_with_higher_signal_earlier():
    assert tertiles(np.arange(9.0)).tolist() == ["late"] * 3 + ["mid"] * 3 + ["early"] * 3


def test_tertile_gap_is_the_set_minus_its_stratum_background():
    from entropy_age.stochasticity import baseline_strata

    rng = np.random.default_rng(4)
    cf, values, baseline = _frame(rng, n=600)
    rows = tertile_rows(cf, values, baseline)
    assert sum(r["cpgs"] for r in rows) == int((cf.group == HK).sum())
    y = values["kl_slope"]
    strata = np.char.add(cf.island.astype(str), baseline_strata(baseline, 10).astype(str))
    sel = (cf.group == HK) & (cf.tertile == "early")
    expected = np.mean([y[i] - y[(cf.group == BACKGROUND) & (strata == strata[i])].mean() for i in np.flatnonzero(sel)])
    assert rows[0]["tertile"] == "early"
    assert rows[0]["gap_kl_slope"] == pytest.approx(expected)


def test_cpg_frame_keeps_matrix_columns_aligned_through_a_shuffled_annotation():
    rng = np.random.default_rng(7)
    n_cpg, n_donor = 40, 30
    features = [f"cg{i:03d}" for i in range(n_cpg)]
    ages = np.linspace(20, 80, n_donor)
    x = np.clip(rng.uniform(0.05, 0.9, size=n_cpg)[None, :] + rng.normal(0, 0.03, (n_donor, n_cpg)), 0.01, 0.99)
    p = Prepared("t", x, ages, None, features, np.arange(n_donor), None)
    order = rng.permutation(n_cpg)[:-5]  # shuffled, and five CpGs carry no annotation
    ann = pl.DataFrame(
        {
            "cpg": [features[i] for i in order],
            "cpg_island": [bool(i % 2) for i in order],
            "island_relation": ["Island"] * order.size,
            "probe_type": ["II"] * order.size,
            "block": [f"1:{i // 10}" for i in order],
            "timing": [float(i) if i != order[0] else float("nan") for i in order],
            "domain": ["neither"] * order.size,
            "entrez": list(range(order.size)),
            "Whole Blood": [float(i) for i in order],
            "breadth": [50] * order.size,
        }
    )
    members = {HK: {"cg001", "cg003"}, "any set": {"cg001", "cg003", "cg005"}}
    cf = cpg_frame(p, ann, sorted(ann["block"].unique().to_list()), members, "Whole Blood")
    assert cf.features.tolist() == [features[c] for c in cf.columns]
    assert sorted(cf.features.tolist()) == sorted(features[i] for i in order[1:])  # NaN timing left out
    assert cf.expression.tolist() == [float(int(f[2:])) for f in cf.features]  # expression travels with its CpG
    group = dict(zip(cf.features.tolist(), cf.group.tolist(), strict=True))
    assert {f for f, g in group.items() if g == HK} <= {"cg001", "cg003"}
    assert group.get("cg005", "") == ""  # another set: neither housekeeping nor background
    assert np.all(np.diff(cf.lateness[np.argsort([int(f[2:]) for f in cf.features])]) < 0)  # higher signal, earlier
    values, baseline, sd = measures(p, cf, None, None)
    assert baseline == pytest.approx(x[ages <= np.quantile(ages, 0.2)].mean(axis=0)[cf.columns], rel=0.2)
    assert np.nanstd(values["kl_slope"]) == pytest.approx(1.0)
    flat = Prepared("flat", np.full_like(x, 0.5), ages, None, features, np.arange(n_donor), None)
    with pytest.raises(ValueError, match="no spread"):
        measures(flat, cf, None, None)
    lenient, _, _ = measures(flat, cf, None, None, strict=False)
    assert all(np.isnan(v).all() for v in lenient.values())


def test_donor_rows_follow_the_drawn_donors():
    donors = np.array(["a", "b", "c"])
    assert donor_rows(donors, np.array(["b", "b", "z", "a"])).tolist() == [0, 1, 1]


def test_first_donors_share_one_order_across_tissues():
    order = np.array(["e", "c", "a", "d", "b"])
    colon, muscle = np.array(["a", "b", "c", "d"]), np.array(["b", "c", "e"])
    assert colon[first_donors(colon, order, 2)].tolist() == ["a", "c"]
    assert muscle[first_donors(muscle, order, 2)].tolist() == ["c", "e"]  # c drawn in both


def test_contrasts_subtract_per_resample_and_summary_covers_them():
    a, b = next(iter(CONTRASTS.values()))
    keys = {"metric": "kl_slope", "group": HK, "held": HELD[1], "timing": TIMING[0]}
    point = pl.DataFrame(
        [{"sampling": ALL_DONORS, "tissue": t, **keys, "estimate": v} for t, v in ((a, 0.3), (b, 0.1))]
    )
    boot = pl.DataFrame(
        [
            {"sampling": s, "boot": i, "tissue": t, **keys, "estimate": v + i / 100}
            for s in (ALL_DONORS, SIZED)
            for i in range(50)
            for t, v in ((a, 0.3), (b, 0.1))
        ]
    )
    point, boot = with_contrasts(point), with_contrasts(boot)
    name = next(iter(CONTRASTS))
    assert point.filter(pl.col("tissue") == name)["estimate"].item() == pytest.approx(0.2)
    assert boot.filter(pl.col("tissue") == name)["estimate"].to_numpy() == pytest.approx(np.full(100, 0.2))
    summary = summarise(point, boot, 50)
    row = summary.filter((pl.col("tissue") == name) & (pl.col("sampling") == ALL_DONORS)).row(0, named=True)
    assert row["low"] == pytest.approx(0.2) and row["high"] == pytest.approx(0.2)
    assert row["p_boot"] == pytest.approx(1 / 50)
    sized = summary.filter((pl.col("tissue") == a) & (pl.col("sampling") == SIZED)).row(0, named=True)
    assert sized["estimate"] == pytest.approx(0.3 + 0.245)  # the median of the resamples
    nan_point = point.with_columns(estimate=pl.lit(float("nan")))
    unknown = summarise(nan_point, boot, 50).filter(pl.col("sampling") == ALL_DONORS)
    assert unknown["estimate"].null_count() == unknown.height and unknown["p_boot"].null_count() == unknown.height
    # 50 finite resamples of 60 attempted is under 90 %: no interval, and no size-matched estimate
    short = summarise(point, boot, 60)
    full = short.filter(pl.col("sampling") == ALL_DONORS)
    assert full["low"].null_count() == full.height and full["estimate"].null_count() == 0
    assert short.filter(pl.col("sampling") == SIZED)["estimate"].null_count() == 3  # both tissues and their contrast
    assert summarise(point, boot.head(0), 50)["low"].null_count() == point.height  # no resample at all
    assert summarise(nan_point, boot.head(0), 50)["estimate"].null_count() == point.height
