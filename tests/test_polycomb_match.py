"""Polycomb match: pools hold the right states, and a gap made only by Polycomb look-alikes closes without them."""

import numpy as np
import polars as pl
import pytest

from entropy_age.experiments.polycomb_match import (
    ANY_PC,
    COARSE,
    COLUMNS,
    INACTIVE_NO_PC,
    MIN_CONTROLS,
    NO_PC,
    NO_STATE,
    PC_ONLY,
    POOLS,
    composition,
    gaps,
    joint_mask,
    long_form,
    main_rows,
    pool_mask,
    summarise,
    with_states,
)

ACTIVE, QUIES, REPR, BIV, HET = "1_TssA", "15_Quies", "13_ReprPC", "10_TssBiv", "9_Het"
MAP = {"A": ("A",)}
M = COLUMNS[0]
WHOLE = "A | all set CpGs"
STRICT = f"{INACTIVE_NO_PC}, >={MIN_CONTROLS} per stratum"


def test_each_state_falls_in_the_pools_its_marks_put_it_in():
    states = np.array([ACTIVE, QUIES, HET, "8_ZNF/Rpts", REPR, "14_ReprPCWk", BIV, "12_EnhBiv", NO_STATE])
    got = {pool: set(states[pool_mask(states, pool)]) for pool in POOLS}
    assert got[INACTIVE_NO_PC] == {QUIES, HET, "8_ZNF/Rpts"}
    assert got[NO_PC] == {ACTIVE, QUIES, HET, "8_ZNF/Rpts"}
    assert got[PC_ONLY] == {REPR, "14_ReprPCWk"}
    assert got[ANY_PC] == {REPR, "14_ReprPCWk", BIV, "12_EnhBiv"}
    assert all(NO_STATE not in s for s in got.values())
    with pytest.raises(ValueError, match="unknown pool"):
        pool_mask(states, "nonsense")


def test_a_joint_map_needs_the_state_to_qualify_in_both():
    frame = pl.DataFrame({"state_A": [QUIES, QUIES, REPR, NO_STATE], "state_B": [QUIES, REPR, REPR, QUIES]})
    assert joint_mask(frame, ("A", "B"), INACTIVE_NO_PC).tolist() == [True, False, False, False]
    assert joint_mask(frame, ("A", "B"), PC_ONLY).tolist() == [False, False, True, False]
    assert joint_mask(frame, ("A",), NO_PC).tolist() == [True, True, False, False]


def _table(rng, n=12_000):
    """Polycomb CpGs gain 1 SD of drift (and methylation); every other CpG drifts alike, whatever its state. The set
    sits in active states, so against all look-alikes it looks shielded only because they include Polycomb CpGs.
    The last fifth are extra candidates outside the reference."""
    states = rng.choice([ACTIVE, QUIES, HET, REPR, BIV, NO_STATE], size=n, p=[0.35, 0.2, 0.05, 0.2, 0.1, 0.1])
    drift = rng.normal(size=n) + 1.0 * np.isin(states, [REPR, BIV])
    island = rng.uniform(size=n) < 0.7
    reference = np.arange(n) < int(0.8 * n)
    frame = pl.DataFrame(
        {
            "feature": [f"cg{i:05d}" for i in range(n)],
            "baseline": rng.uniform(0, 0.3, n),
            "cpg_island": island,
            "reference": reference,
            "state_A": states,
            **{m: drift for m in COLUMNS},
        }
    )
    in_set = (states == ACTIVE) & reference & (rng.uniform(size=n) < 0.4)
    membership = pl.DataFrame({"feature": frame["feature"].filter(pl.Series(in_set)), "group": "housekeeping"})
    return frame, membership, in_set, island


def _rows(frame, membership):
    return {(r["scope"], r["matching"], r["group"]): r for r in gaps(frame, membership, MAP)}


def test_a_gap_made_by_polycomb_look_alikes_closes_against_non_polycomb_pools_and_widens_against_polycomb():
    frame, membership, in_set, island = _table(np.random.default_rng(21))
    rows = _rows(frame, membership)
    assert rows[(WHOLE, COARSE, "housekeeping")][M] < -0.25  # the look-alikes carry Polycomb drift
    assert abs(rows[(WHOLE, INACTIVE_NO_PC, "housekeeping")][M]) < 0.1
    assert abs(rows[(WHOLE, NO_PC, "housekeeping")][M]) < 0.1
    assert rows[(WHOLE, PC_ONLY, "housekeeping")][M] == pytest.approx(-1.0, abs=0.15)
    assert rows[(WHOLE, ANY_PC, "housekeeping")][M] == pytest.approx(-1.0, abs=0.15)
    assert rows[("A | pools as sets", COARSE, PC_ONLY)][M] > 0.5  # the Polycomb pool drifts more than its look-alikes
    # the reference gap uses reference controls only; a pool draws from every candidate
    assert rows[(WHOLE, COARSE, "housekeeping")]["n"] == in_set.sum()
    assert rows[("A | island set CpGs", COARSE, "housekeeping")]["n"] == (in_set & island).sum()
    quies_or_het = frame["state_A"].is_in([QUIES, HET]).to_numpy()
    assert rows[(WHOLE, INACTIVE_NO_PC, "housekeeping")]["n_pool"] == (quies_or_het & ~in_set).sum()
    assert rows[(WHOLE, COARSE, "housekeeping")]["n_pool"] == (frame["reference"].to_numpy() & ~in_set).sum()


def test_island_set_cpgs_take_island_controls_only():
    frame, membership, in_set, island = _table(np.random.default_rng(24))
    values = frame[M].to_numpy().copy()
    values[~island & ~in_set] += 5.0  # non-island controls drift far more: were they used, the gap would fall
    frame = frame.with_columns(pl.Series(M, values))
    assert abs(_rows(frame, membership)[("A | island set CpGs", NO_PC, "housekeeping")][M]) < 0.1


def test_look_alikes_come_from_the_set_cpgs_own_level_decile_of_the_reference():
    frame, membership, in_set, _ = _table(np.random.default_rng(22))
    # inactive CpGs only at high young levels, the set only at low: no inactive look-alike shares a set CpG's decile
    level = frame["baseline"].to_numpy().copy()
    quies = frame["state_A"].is_in([QUIES, HET]).to_numpy()
    level[quies] = 0.25 + 0.05 * (level[quies] / 0.3)
    level[in_set] = 0.05 * (level[in_set] / 0.3)
    rows = _rows(frame.with_columns(baseline=pl.Series(level)), membership)
    assert rows[(WHOLE, INACTIVE_NO_PC, "housekeeping")]["n_matched"] == 0
    assert np.isnan(rows[(WHOLE, INACTIVE_NO_PC, "housekeeping")][M])
    assert rows[(WHOLE, PC_ONLY, "housekeeping")]["n_matched"] == in_set.sum()


def test_extra_candidates_do_not_move_the_reference_deciles():
    frame, membership, _, _ = _table(np.random.default_rng(25))
    level = frame["baseline"].to_numpy().copy()
    extra = ~frame["reference"].to_numpy()
    before = _rows(frame, membership)[(WHOLE, COARSE, "housekeeping")]
    level[extra] = 0.001  # every extra candidate piles into the lowest level
    after = _rows(frame.with_columns(baseline=pl.Series(level)), membership)[(WHOLE, COARSE, "housekeeping")]
    assert after[M] == pytest.approx(before[M])


def test_thin_strata_are_dropped_and_the_paired_reference_uses_the_same_set_cpgs():
    frame, membership, in_set, island = _table(np.random.default_rng(26))
    states = frame["state_A"].to_numpy().copy()
    # leave only 15 inactive controls in all: every stratum is under the minimum
    inactive = np.isin(states, [QUIES, HET])
    keep_few = np.flatnonzero(inactive & ~in_set)[:15]
    states[inactive] = ACTIVE
    states[keep_few] = QUIES
    rows = _rows(frame.with_columns(state_A=pl.Series(states)), membership)
    loose = rows[(WHOLE, INACTIVE_NO_PC, "housekeeping")]
    strict = rows[(WHOLE, STRICT, "housekeeping")]
    assert 0 < loose["min_controls"] < MIN_CONTROLS and loose["n_matched"] > 0
    assert strict["n"] == 0 and strict["n_matched"] == 0
    twin = rows[(WHOLE, f"{COARSE} | {INACTIVE_NO_PC}", "housekeeping")]
    assert twin["n"] == loose["n"] and twin["n_matched"] == loose["n_matched"]
    assert loose["n_matched"] < in_set.sum()  # strata with no inactive control drop out of both rows


def test_summary_subtracts_each_rows_own_reference_within_the_same_resample():
    head = {"scope": "s", "group": "housekeeping", "n": 5, "n_pool": 9, "min_controls": 3, "n_matched": 5}
    rows = [
        head | {"matching": m, "reference": r, "abs_level_diff": 0.0} | dict.fromkeys(COLUMNS, v)
        for m, r, v in ((COARSE, COARSE, -0.4), ("pool", "twin", -0.1), ("twin", "twin", -0.3))
    ]
    point = long_form(rows).with_columns(tissue=pl.lit("t"))
    boot = pl.concat([point.with_columns(pl.col("matched_diff") + s, boot=pl.lit(i)) for i, s in enumerate([0, 1])])
    spread = pl.DataFrame({"tissue": ["t"] * len(COLUMNS), "metric": list(COLUMNS), "sd": [2.0] * len(COLUMNS)})
    out = {r["matching"]: r for r in summarise(point, boot, spread).filter(pl.col("metric") == M).to_dicts()}
    assert out["pool"]["gap_sd"] == pytest.approx(-0.05) and out["pool"]["delta_sd"] == pytest.approx(0.1)
    assert out["pool"]["delta_lo"] == pytest.approx(0.1) and out["pool"]["delta_hi"] == pytest.approx(0.1)
    assert out[COARSE]["delta_sd"] == pytest.approx(0.0)
    assert out[COARSE]["gap_lo"] == pytest.approx(-0.2) and out[COARSE]["gap_hi"] == pytest.approx(0.3)


def test_states_join_by_feature_whatever_the_order():
    table = pl.DataFrame({"feature": ["c", "a", "b"], "x": [3, 1, 2]})
    states = pl.DataFrame({"feature": ["a", "b"], "state_A": [QUIES, REPR]})
    out = with_states(table, states, {"a", "c"})
    assert out["state_A"].to_list() == [NO_STATE, QUIES, REPR]
    assert out["reference"].to_list() == [True, True, False]


def test_composition_shares_count_pools_and_leave_empty_groups_null():
    frame, membership, in_set, _ = _table(np.random.default_rng(23))
    table = composition(frame, membership, MAP)
    every = table.filter(pl.col("group") == "every candidate CpG").row(0, named=True)
    states = frame["state_A"]
    assert every["cpgs"] == frame.height
    assert every[PC_ONLY] == pytest.approx((states == REPR).mean())
    assert every[ANY_PC] == pytest.approx(states.is_in([REPR, BIV]).mean())
    assert every["no_state"] == pytest.approx((states == NO_STATE).mean())
    house = table.filter(pl.col("group") == "housekeeping").row(0, named=True)
    assert house["cpgs"] == in_set.sum() and house[NO_PC] == pytest.approx(1.0)
    empty = table.filter(pl.col("group") == "core_essential").row(0, named=True)
    assert empty["cpgs"] == 0 and empty[NO_PC] is None


def test_the_tracked_summary_keeps_pool_rows_of_the_main_measures_only():
    frame, membership, _, _ = _table(np.random.default_rng(27))
    summary = long_form(gaps(frame, membership, MAP)).with_columns(gap_sd=pl.col("matched_diff"))
    kept = main_rows(summary)
    assert set(kept["metric"].unique()) == {"kl_slope", "slope"}
    assert not kept["matching"].str.starts_with(f"{COARSE} |").any()
    assert (
        kept.filter(pl.col("matching") == COARSE).height
        == summary.filter((pl.col("matching") == COARSE) & pl.col("metric").is_in(["kl_slope", "slope"])).height
    )
