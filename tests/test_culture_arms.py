import numpy as np
import polars as pl
import pytest

from entropy_age.experiments.culture_arms import (
    _identified,
    _resample_lines,
    arm_table,
    arrest_contrasts,
    arrest_summary,
    oxygen_of,
    oxygen_pairs,
    rate_effects,
    verdict,
    without_oxygen,
)

ARMS = (
    ("agent=control", 0.6),
    ("agent=slow", 0.2),
    ("agent=Contact_Inhibition", 0.003),
    ("oxygen=3%, agent=control", 0.6),
)


def _scores(per_pd, per_day, share, seed, arms=ARMS, lines=5, oxygen_boost=1.0, unit_shift=0.0):
    """Lines x arms with their own division rates; drift = per_pd * PD + per_day * days, P = share * drift.

    ``unit_shift`` gives each line its own level, faster division and less drift per doubling, so that across lines
    drift per day does not follow the rate and only a fit within experiments finds the elasticity of 1."""
    rng = np.random.default_rng(seed)
    rows = []
    for line in range(lines):
        speed = 1 + unit_shift * line
        for label, rate in arms:
            boost = oxygen_boost if label == "agent=control" else 1.0
            for k in range(8):
                days = 10.0 + 12 * k
                pd_ = rate * speed * days + rng.normal(0, 0.05)
                drift = boost * per_pd / speed * pd_ + per_day * days  # faster lines drift less per doubling
                b = 0.01 + unit_shift * 0.05 * line + drift + rng.normal(0, 1e-4)
                rows.append(
                    {
                        "subexperiment": "x",
                        "donor": f"L{line}",
                        "arm": label,
                        "days": days,
                        "doublings_gained": pd_,
                        "B_hk": b,
                        "P_hk": share * drift + rng.normal(0, 1e-5),
                        "C_hk": drift + rng.normal(0, 1e-4),
                        "Q_hk": share * drift + rng.normal(0, 1e-5),
                    }
                )
    return pl.DataFrame(rows)


def test_division_only_drift_gives_elasticity_one_and_flat_per_doubling():
    arms = arm_table(_scores(per_pd=0.002, per_day=0.0, share=-0.3, seed=1), "hk")
    e = rate_effects(arms)
    assert abs(e["elasticity_C_per_day"] - 1) < 0.05 and abs(e["elasticity_B_per_day"] - 1) < 0.05
    assert abs(e["C_per_10_pd_per_doubled_rate"]) < 0.001
    assert abs(e["across_C_per_100_days_at_rate_0"]) < 0.005  # no drift without divisions
    assert abs(e["across_C_per_10_pd_from_rate"] - 0.02) < 0.002
    assert abs(e["share_PB_per_doubled_rate"]) < 0.01
    shares = arms.filter(pl.col("agent") != "Contact_Inhibition")["share_PB"].to_numpy()
    assert np.allclose(shares, -0.3, atol=0.01)


def test_time_only_drift_gives_elasticity_zero_and_more_drift_per_doubling_when_slow():
    arms = arm_table(_scores(per_pd=0.0, per_day=0.0005, share=-0.3, seed=2), "hk")
    e = rate_effects(arms)
    assert abs(e["elasticity_C_per_day"]) < 0.05
    assert e["C_per_10_pd_per_doubled_rate"] < -0.005  # a doubled rate halves drift per doubling
    sel = arms.filter(pl.col("agent") == "Contact_Inhibition")
    assert np.allclose(sel["C_per_100_days"], 0.05, atol=0.005)
    assert sel["C_per_10_pd"].is_nan().all() and sel["share_PB"].is_nan().all()


def test_within_experiment_fit_is_not_the_pooled_one():
    """Lines differ in level and in every arm's rate; per-day drift follows the rate within each line."""
    arms = arm_table(_scores(per_pd=0.002, per_day=0.0, share=-0.3, seed=5, unit_shift=0.8), "hk")
    arms = arms.with_columns(subexperiment=pl.col("donor"))
    assert abs(rate_effects(arms)["elasticity_C_per_day"] - 1) < 0.05
    one = arms.filter(pl.col("donor") == "L0")
    assert np.isnan(rate_effects(one)["elasticity_C_per_day"])  # one experiment is under MIN_UNITS


def test_excluded_agents_stay_in_the_table_and_out_of_the_fits():
    s = _scores(per_pd=0.002, per_day=0.0, share=-0.3, seed=3)
    s = s.with_columns(
        arm=pl.when(pl.col("arm") == "agent=slow").then(pl.lit("agent=5-azacytidine")).otherwise(pl.col("arm"))
    )
    arms = arm_table(s, "hk")
    assert arms.filter(pl.col("agent") == "5-azacytidine")["excluded"].all()
    assert rate_effects(arms)["arms"] == arms.height - arms["excluded"].sum()


def test_a_line_drawn_twice_enters_as_two_lines():
    arms = arm_table(_scores(per_pd=0.002, per_day=0.0, share=-0.3, seed=6, lines=2), "hk")
    for seed in range(20):
        draw = _resample_lines(arms, np.random.default_rng(seed))
        assert draw.height == arms.height
        assert (draw["subexperiment"] + draw["donor"]).n_unique() == 2


def test_arrest_is_compared_with_its_own_dividing_arm():
    s = _scores(per_pd=0.002, per_day=0.0001, share=-0.3, seed=7)
    table, boots = arrest_contrasts(s, "hk", np.random.default_rng(0), draws=50)
    want = 0.0001 / (0.0001 + 0.002 * 0.6)  # arrested drift per day over dividing drift per day
    assert table.height == 5 and set(table["dividing_arm"]) == {"agent=control"}
    assert set(table["window"]) == {"shared days"}
    summary = arrest_summary(table, boots)
    row = summary.filter(pl.col("measure") == "C_per_100_days_fraction")
    assert row["contrasts"][0] == 5 and abs(row["mean"][0] - want) < 0.03
    assert row["ci_low"][0] <= row["mean"][0] <= row["ci_high"][0]
    assert abs(float(table["C_per_100_days_fraction"].mean()) - want) < 0.03
    assert (table["rate_pd_per_day_fraction"].abs() < 0.02).all()


def test_oxygen_pairs_differ_only_in_oxygen():
    arms = (
        ("serum=15%", 0.6),
        ("oxygen=Low 3% O2, serum=15%", 0.6),
        ("serum=5%", 0.4),
        ("agent=control", 0.6),
        ("oxygen=3%, agent=control", 0.6),
    )
    s = _scores(per_pd=0.002, per_day=0.0, share=-0.3, seed=4, arms=arms, oxygen_boost=1.5)
    pairs, _ = oxygen_pairs(s, "hk", np.random.default_rng(0), draws=50)
    assert sorted(set(pairs["pair"])) == ["agent=control", "serum=15%"]  # serum=5% has no 3 % twin
    ctrl = pairs.filter(pl.col("pair") == "agent=control")
    assert abs(float(ctrl["C_per_10_pd_diff"].mean()) - 0.01) < 0.002  # (1.5 - 1) x 0.002, per 10 PD
    assert (ctrl["share_PB_diff"].abs() < 0.02).all()
    serum = pairs.filter(pl.col("pair") == "serum=15%")
    assert (serum["C_per_10_pd_diff"].abs() < 0.002).all()


def test_labels():
    assert oxygen_of("standard") == "ambient" and oxygen_of("oxygen=Low 3% O2") == "3%"
    assert without_oxygen("oxygen=3%, agent=DEX") == "agent=DEX" and without_oxygen("oxygen=Low 3% O2") == "standard"
    with pytest.raises(ValueError):
        oxygen_of("oxygen=10%, agent=control")


def test_bootstrap_copies_do_not_identify_a_within_experiment_fit():
    arms = arm_table(_scores(per_pd=0.002, per_day=0.0, share=-0.3, seed=8, lines=1), "hk")
    copies = pl.concat([arms.with_columns(subexperiment=pl.lit(f"x#{i}"), donor=pl.lit(f"L0#{i}")) for i in range(4)])
    e = rate_effects(copies)
    assert np.isnan(e["elasticity_C_per_day"]) and e["elasticity_C_units"] == 1


def test_verdict_and_reasons():
    assert verdict(-0.05, 0.08, 0.1) == "within margin"
    assert verdict(0.12, 0.3, 0.1) == "outside margin"
    assert verdict(-0.05, 0.2, 0.1) == "undecided"
    assert verdict(float("nan"), 0.2, 0.1) == "not estimable"
    s = _scores(per_pd=0.002, per_day=0.0001, share=-0.3, seed=9).filter(pl.col("arm") != "agent=control")
    table, boots = arrest_contrasts(s, "hk", np.random.default_rng(0), draws=20)
    assert table.height == 5 and not boots
    assert (table["reason"] == "no dividing arm with enough samples in this experiment").all()


def test_joint_fit_refuses_aliased_terms():
    s = _scores(per_pd=0.002, per_day=0.0, share=-0.3, seed=10).rename({"doublings_gained": "doublings"})
    assert _identified(s, "C_hk")
    assert not _identified(s.with_columns(days=pl.lit(30.0)), "C_hk")  # days constant: the day term is aliased
    one_rate = s.with_columns(doublings=pl.col("days") * 0.5)  # doublings proportional to days everywhere
    assert not _identified(one_rate, "C_hk")
