"""Cell-type variability: pooled group means, their spread, fixed bins, twins on the same set CpGs, and a gap made by
variability closing once it is matched while a real one stays."""

import numpy as np
import polars as pl
import pytest

from entropy_age.experiments.celltype_variability import (
    ALL,
    BLOOD,
    BRAIN,
    COARSE,
    EVERY,
    FINE_Q,
    FINE_TWIN,
    HANNUM,
    LOWEST,
    MONOCYTES,
    NONE,
    OWN_Q,
    QUINTILE,
    STATE,
    STATE_Q,
    WINDOW_Q,
    _values,
    age_estimable,
    atlas_variability,
    composition,
    contrast,
    edges,
    fixed_bins,
    group_means,
    plan_gaps,
    plans,
    summarise,
    variability,
)
from entropy_age.experiments.read_level import WIDTH
from entropy_age.experiments.tissue_contrast import Prepared


def _counts(code_counts: dict[int, int]) -> np.ndarray:
    row = np.zeros(2**WIDTH, dtype=np.int32)
    for code, n in code_counts.items():
        row[code] = n
    return row


def test_group_means_pool_reads_not_sample_means_and_need_enough_reads():
    full, none_, first_only = 0b1111, 0b0000, 0b1000
    counts = np.stack(
        [
            np.stack([_counts({full: 2}), _counts({first_only: 3})]),  # sample 1 of group a: 2 reads, all methylated
            np.stack([_counts({none_: 8}), _counts({none_: 3})]),  # sample 2 of group a: 8 reads, none methylated
            np.stack([_counts({full: 12}), _counts({full: 2})]),  # group b
        ]
    )
    names, anchor, window = group_means(counts, np.array(["a", "a", "b"]), min_reads=10)
    assert names == ["a", "b"]
    assert anchor[0, 0] == pytest.approx(2 / 10)  # pooled reads; the mean of sample means would be 0.5
    assert window[0, 0] == pytest.approx(2 / 10)
    assert np.isnan(anchor[0, 1]) and np.isnan(window[0, 1])  # 3 + 3 pooled reads, under 10
    assert anchor[1, 0] == pytest.approx(1.0) and np.isnan(anchor[1, 1])  # 2 reads
    _, a6, w6 = group_means(counts, np.array(["a", "a", "b"]), min_reads=6)
    assert a6[0, 1] == pytest.approx(3 / 6)  # the probe's own CpG: methylated on 3 of 6 reads
    assert w6[0, 1] == pytest.approx(3 / 24)  # the window: 3 methylated of 24 CpG calls


def test_variability_is_the_spread_of_measured_group_means_and_needs_most_groups():
    means = np.array([[0.0, 0.1, np.nan], [1.0, 0.1, np.nan], [0.5, np.nan, 0.2], [np.nan, np.nan, 0.4]])
    sd = variability(means, min_share=0.75)
    assert sd[0] == pytest.approx(np.std([0.0, 1.0, 0.5]))
    assert np.isnan(sd[1]) and np.isnan(sd[2])  # two of four groups measured
    panels = atlas_variability(["x|Blood", "y|Blood", "z|Liver", "w|Brain"], means)
    assert set(panels) == {ALL, BLOOD, BRAIN}
    assert panels[BLOOD][0] == pytest.approx(0.5)  # the two blood groups only: |0 - 1| / 2
    assert np.isnan(panels[BRAIN]).all()  # one group cannot have a spread


def test_fixed_bins_cut_every_cohort_at_the_atlas_values_and_mark_missing():
    cuts = edges(np.arange(100.0), 5)
    assert fixed_bins(np.array([0.0, 19.7, 19.8, 99.0, 500.0, np.nan]), cuts).tolist() == [
        "0",
        "0",
        "1",
        "4",
        "4",
        NONE,
    ]


def _cohort(rng, n=20_000):
    """CpGs whose drift rises with variability; one set sits at low variability with no drift of its own, another
    drifts less at any variability."""
    var = rng.gamma(2.0, 0.05, n)
    level = rng.uniform(0, 0.3, n)
    island = rng.uniform(size=n) < 0.6
    drift = 4.0 * var + rng.normal(0, 0.1, n)
    invariant = (var < np.quantile(var, 0.3)) & (rng.uniform(size=n) < 0.3)
    shielded = rng.uniform(size=n) < 0.05
    drift = np.where(shielded, drift - 0.5, drift)
    return var, level, island, drift, {"housekeeping": invariant, "non_essential": shielded & ~invariant}


def _bins(var):
    q, d = edges(var, 5), edges(var, 10)
    return {
        "quintile": fixed_bins(var, q),
        "decile": fixed_bins(var, d),
        "own": fixed_bins(var, q),
        "window": fixed_bins(var, q),
    }


def test_a_gap_made_by_variability_closes_once_it_is_matched_and_a_real_one_stays():
    var, level, island, drift, sets = _cohort(np.random.default_rng(3))
    state = np.where(np.random.default_rng(5).uniform(size=var.size) < 0.5, "1_TssA", "15_Quies")
    has_var = np.ones(var.size, dtype=bool)
    rows = plan_gaps({"kl_slope": drift}, plans(island, level, _bins(var), state, has_var, sets))
    gap = {(r["matching"], r["reference"], r["group"]): r["matched_diff"] for r in rows}
    assert gap[(COARSE, COARSE, "housekeeping")] < -0.2  # the invariant set looks shielded
    assert abs(gap[(QUINTILE, f"{COARSE} | {QUINTILE}", "housekeeping")]) < 0.6 * abs(
        gap[(COARSE, COARSE, "housekeeping")]
    )
    assert abs(gap[(LOWEST, f"{COARSE} | {LOWEST}", "housekeeping")]) < 0.05
    assert gap[(QUINTILE, f"{COARSE} | {QUINTILE}", "non_essential")] == pytest.approx(-0.5, abs=0.08)
    # a state unrelated to drift removes nothing; variability beyond it does
    assert gap[(STATE, f"{COARSE} | {STATE}", "housekeeping")] == pytest.approx(
        gap[(f"{COARSE} | {STATE}", f"{COARSE} | {STATE}", "housekeeping")], abs=0.05
    )
    assert abs(gap[(STATE_Q, f"{STATE} | {STATE_Q}", "housekeeping")]) < 0.6 * abs(
        gap[(f"{STATE} | {STATE_Q}", f"{STATE} | {STATE_Q}", "housekeeping")]
    )
    n = {(r["matching"], r["reference"], r["group"]): r["n"] for r in rows}
    assert n[(EVERY, EVERY, "housekeeping")] == sets["housekeeping"].sum()


def test_a_set_cpg_without_a_control_leaves_the_row_and_its_twin_and_never_becomes_a_control():
    """Five variability levels of four CpGs; the top level holds set CpGs only. They leave both the matched row and
    its twin (counting them as controls would pull the twin's control mean from 8.5 to 11.5)."""
    var = np.repeat(np.arange(5.0), 4)
    in_set = np.tile([True, True, False, False], 5) | (var == 4)
    island, level, state = np.ones(20, dtype=bool), np.zeros(20), np.array(["s"] * 20)
    bins = {k: fixed_bins(var, np.arange(6.0) - 0.5) for k in ("quintile", "decile", "own", "window")}
    bins = {k: np.where(v == "0", "0", v) for k, v in bins.items()}
    rows = plan_gaps({"m": np.arange(20.0)}, plans(island, level, bins, state, np.ones(20, bool), {"s": in_set}))
    found = {(r["matching"], r["reference"]): r for r in rows}
    twin = f"{COARSE} | {QUINTILE}"
    assert found[(COARSE, COARSE)]["n"] == 12
    assert found[(QUINTILE, twin)]["n"] == 8 and found[(twin, twin)]["n"] == 8
    assert found[(QUINTILE, twin)]["matched_diff"] == pytest.approx(-2.0)
    assert found[(twin, twin)]["matched_diff"] == pytest.approx(6.5 - 8.5)


def test_the_lowest_quintile_scope_and_its_twin_use_the_same_set_cpgs():
    """In the lowest quintile one level stratum has set CpGs only; they have controls elsewhere at that level, so
    without deciding support inside the scope the twin would count them and the scope would not."""
    var = np.array([0.0] * 6 + [1.0] * 6)
    level = np.array([0.1, 0.1, 0.1, 0.9, 0.9, 0.9] * 2)
    in_set = np.array([True, False, False, True, True, True, False, False, False, False, False, False])
    island, state = np.ones(12, dtype=bool), np.array(["s"] * 12)
    bins = {k: np.where(var == 0, "0", "4") for k in ("quintile", "decile", "own", "window")}
    values = np.arange(12.0)
    rows = plan_gaps({"m": values}, plans(island, level, bins, state, np.ones(12, bool), {"s": in_set}))
    found = {(r["matching"], r["reference"]): r for r in rows}
    twin = f"{COARSE} | {LOWEST}"
    assert found[(LOWEST, twin)]["n"] == 1 and found[(twin, twin)]["n"] == 1  # CpG 0 only
    assert found[(LOWEST, twin)]["matched_diff"] == pytest.approx(0 - 1.5)  # against CpGs 1, 2
    # the twin: CpG 0 against every low-level non-set CpG of the pool (1, 2, 6, 7, 8 by level decile ties)
    low = (level < 0.5) & ~in_set
    assert found[(twin, twin)]["matched_diff"] == pytest.approx(0 - values[low].mean())


def test_composition_quintile_shares_sum_to_one():
    var, *_, sets = _cohort(np.random.default_rng(4))
    table = pl.DataFrame(composition(var, fixed_bins(var, edges(var, 5)), sets))
    shares = table.select(pl.sum_horizontal(f"quintile_{k}" for k in range(1, 6))).to_series().to_numpy()
    assert np.allclose(shares, 1.0)
    median = dict(table.select("group", "median").iter_rows())
    assert median["housekeeping"] < median["no set"]


def _rows(tissue, coarse, fine, draw=None):
    head = {"tissue": tissue, "group": "housekeeping", "metric": "kl_slope", "n": 5}
    if draw is not None:
        head["draw"] = draw
    twin = f"{COARSE} | {QUINTILE}"
    return [
        head | {"matching": twin, "reference": twin, "matched_diff": coarse},
        head | {"matching": QUINTILE, "reference": twin, "matched_diff": fine},
    ]


def test_summary_and_contrast_pair_twins_and_draws_and_count_failed_draws():
    point = pl.DataFrame(_rows(HANNUM, -0.4, -0.1) + _rows(MONOCYTES, -0.2, -0.18))
    spread = pl.DataFrame({"tissue": [HANNUM, MONOCYTES], "metric": ["kl_slope"] * 2, "sd": [2.0, 1.0]})
    # draws: Hannum's shares 0.75, 0.5, then a failed draw; monocytes' 0.1, 0.3, 0.2
    boot = pl.DataFrame(
        _rows(HANNUM, -0.4, -0.1, 0)
        + _rows(HANNUM, -0.4, -0.2, 1)
        + _rows(HANNUM, float("nan"), float("nan"), 2)
        + _rows(MONOCYTES, -0.2, -0.18, 0)
        + _rows(MONOCYTES, -0.2, -0.14, 1)
        + _rows(MONOCYTES, -0.2, -0.16, 2)
    )
    out = {(r["tissue"], r["matching"]): r for r in summarise(point, boot, spread).to_dicts()}
    h = out[(HANNUM, QUINTILE)]
    assert h["gap_sd"] == pytest.approx(-0.05) and h["share_removed"] == pytest.approx(0.75)
    assert h["n_boot"] == 3 and h["n_valid"] == 2
    assert h["gap_lo"] == pytest.approx(-0.1) and h["gap_hi"] == pytest.approx(-0.05)  # the failed draw left out
    assert out[(MONOCYTES, QUINTILE)]["share_removed"] == pytest.approx(0.1)
    summary = summarise(point, boot, spread)
    c = contrast(point, boot, spread, summary).row(0, named=True)
    assert c["tissue"] == HANNUM and c["share_diff"] == pytest.approx(0.65)
    assert c["n_pairs"] == 3 and c["n_valid_share"] == 2 and c["n_valid_delta"] == 2
    # paired by draw: 0.75 - 0.1 and 0.5 - 0.3; mispaired draws would give other values
    assert c["share_diff_lo"] == pytest.approx(0.2) and c["share_diff_hi"] == pytest.approx(0.65)


def test_no_share_interval_when_the_twin_shows_no_shield():
    point = pl.DataFrame(_rows(HANNUM, -0.01, -0.005))
    boot = pl.DataFrame([r for i, c in enumerate([-0.02, 0.01, -0.01]) for r in _rows(HANNUM, c, c / 2, i)])
    spread = pl.DataFrame({"tissue": [HANNUM], "metric": ["kl_slope"], "sd": [1.0]})
    row = summarise(point, boot, spread).filter(pl.col("matching") == QUINTILE).row(0, named=True)
    assert row["share_lo"] is None and row["share_hi"] is None
    assert row["delta_lo"] is not None  # the additive change stays


def test_the_contrast_gives_no_share_interval_when_either_twin_shows_no_shield_but_keeps_the_change():
    point = pl.DataFrame(_rows(HANNUM, -0.4, -0.1) + _rows(MONOCYTES, -0.01, -0.005))
    boot = pl.DataFrame(
        [r for i in range(3) for r in _rows(HANNUM, -0.4, -0.1 - 0.05 * i, i)]
        + [r for i, c in enumerate([-0.02, 0.01, -0.01]) for r in _rows(MONOCYTES, c, c / 2, i)]
    )
    spread = pl.DataFrame({"tissue": [HANNUM, MONOCYTES], "metric": ["kl_slope"] * 2, "sd": [1.0, 1.0]})
    c = contrast(point, boot, spread, summarise(point, boot, spread)).row(0, named=True)
    assert c["share_diff_lo"] is None and c["share_diff_hi"] is None
    assert c["delta_diff_lo"] is not None and c["n_valid_delta"] == 3


def test_age_that_a_covariate_carries_whole_is_not_estimable_and_its_draw_is_invalid():
    rng = np.random.default_rng(8)
    age = rng.uniform(20, 80, 40)
    x = rng.uniform(0.2, 0.8, (40, 5))
    fine = Prepared("t", x, age, rng.normal(size=(40, 2)), [f"c{i}" for i in range(5)], np.arange(40), None)
    collinear = Prepared(
        "t", x, age, np.column_stack([2 * age + 1, rng.normal(size=40)]), fine.features, fine.donors, None
    )
    rows = np.arange(40)
    assert age_estimable(fine, rows) and not age_estimable(collinear, rows)
    assert all(v is None for v in _values(collinear, np.arange(5)).values())
    assert all(v is not None for v in _values(fine, np.arange(5)).values())


def test_an_invalid_measure_gives_nan_gaps_not_missing_rows_and_the_fine_check_has_its_own_twin():
    var, level, island, drift, sets = _cohort(np.random.default_rng(6), n=4000)
    state = np.array(["s"] * var.size)
    plan_list = plans(island, level, _bins(var), state, np.ones(var.size, bool), sets)
    rows = plan_gaps({"kl_slope": None, "entropy_slope": drift}, plan_list)
    assert len(rows) == 2 * len(plan_list)
    assert all(np.isnan(r["matched_diff"]) for r in rows if r["metric"] == "kl_slope")
    fine = [r for r in rows if r["matching"] == FINE_Q and r["metric"] == "entropy_slope"]
    assert fine and all(r["reference"] == FINE_TWIN for r in fine)
    assert any(r["matching"] == FINE_TWIN for r in rows)


def test_a_panel_with_no_value_bins_everything_as_none_and_an_empty_scope_counts_zero():
    assert edges(np.array([np.nan, np.nan]), 5).size == 0
    assert set(fixed_bins(np.array([0.1, np.nan]), np.array([]))) == {NONE}
    var = np.linspace(0.5, 1.0, 50)  # nothing in the atlas's lowest quintile below
    bins = {k: fixed_bins(var, np.array([0.0, 0.1, 2.0])) for k in ("quintile", "decile", "own", "window")}
    bins = {k: np.where(v == "0", "0", "4") for k, v in bins.items()}
    rows = plan_gaps(
        {"m": var}, plans(np.ones(50, bool), var, bins, np.array(["s"] * 50), np.ones(50, bool), {"s": var > 0.9})
    )
    scope = [r for r in rows if r["matching"] == LOWEST]
    assert scope and scope[0]["n"] == 0 and np.isnan(scope[0]["matched_diff"])


def test_a_panel_with_no_measured_cpg_gives_no_matching_rather_than_a_copy_of_its_twin():
    var, level, island, drift, sets = _cohort(np.random.default_rng(9), n=3000)
    bins = _bins(var) | {"own": np.full(var.size, NONE)}
    rows = plan_gaps(
        {"m": drift}, plans(island, level, bins, np.array(["s"] * var.size), np.ones(var.size, bool), sets)
    )
    matchings = {r["matching"] for r in rows}
    assert OWN_Q not in matchings and f"{COARSE} | {OWN_Q}" not in matchings
    assert WINDOW_Q in matchings
