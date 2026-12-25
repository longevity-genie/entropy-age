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


# ----------------------------------------------------------------------------- one model across series
from entropy_age.experiments.culture_arms import (  # noqa: E402
    MIN_SAMPLES,
    TERT_COURSE,
    TERT_SERIES,
    mitotic_loss,
    mortal_immortal,
    pace_arm_table,
    pace_effects,
    pace_fit,
    pace_quantities,
    pace_samples,
    pace_sizes,
    pd_left_share,
    per_doubling,
    rate_space,
    rate_space_effects,
    separating_experiments,
)

PER_PD, PER_DAY = 0.004, 0.002  # look-alike drift C per 10 doublings and per 100 days
SHARE_PD, SHARE_DAY = -0.4, -0.1  # the set's gap as a share of each component, kept apart on purpose


def _series(name, arms, lines, seed, days_recorded=True, jitter=0.0):
    """Lines x arms of one series; C = PER_PD * PD/10 + PER_DAY * days/100 plus a line level, Q its shares."""
    rng = np.random.default_rng(seed)
    rows = []
    for line in range(lines):
        level = 0.01 * line
        for arm, rate in arms:
            for k in range(6):
                days = 8.0 + 15 * k
                pd_ = rate * days * (1 + jitter * rng.normal()) + rng.normal(0, 0.05) if rate else 0.0
                c_pd, c_day = PER_PD * pd_ / 10, PER_DAY * days / 100
                rows.append(
                    {
                        "series": name,
                        "subexperiment": "s",
                        "donor": f"{name[0]}{line}",
                        "arm": arm,
                        "days": days if days_recorded else None,
                        "doublings_gained": pd_,
                        "C_hk": level + c_pd + c_day + rng.normal(0, 1e-5),
                        "Q_hk": SHARE_PD * c_pd + SHARE_DAY * c_day + rng.normal(0, 1e-6),
                        "B_hk": level + c_pd + c_day,
                        "P_hk": SHARE_PD * c_pd + SHARE_DAY * c_day,
                    }
                )
    return pl.DataFrame(rows, schema_overrides={"days": pl.Float64})


def _pace():
    return pl.concat(
        [
            _series("Arms", (("agent=control", 0.5), ("agent=slow", 0.1), ("agent=Contact_Inhibition", 0.002)), 4, 1),
            _series("Passaged", (("standard", 0.3),), 3, 2, jitter=0.3),
            _series("Confluent", (("agent=Contact_Inhibition", 0.0),), 2, 3),
            _series("BJ", (("standard", 0.4),), 2, 4, days_recorded=False),
        ],
        how="diagonal_relaxed",
    )


def test_shared_fit_recovers_both_terms_and_series_without_spread_stay_unknown():
    f = _pace()
    shared = pace_fit(f, "C_hk")
    assert shared["all|per_10_pd"] == pytest.approx(PER_PD, rel=0.02)
    assert shared["all|per_100_days"] == pytest.approx(PER_DAY, rel=0.02)
    assert shared["lines"] == 9  # BJ has no days and drops out of the days model
    by = pace_fit(f, "C_hk", by_series=True)
    assert np.isnan(by["Confluent|per_10_pd"])  # no doublings in confluent cultures: unknown, not 0
    assert by["Confluent|per_100_days"] == pytest.approx(PER_DAY, rel=0.05)
    assert "BJ|per_10_pd" not in by
    pd_only = pace_fit(f, "C_hk", by_series=True, days=False)
    assert pd_only["BJ|per_10_pd"] > PER_PD  # with days omitted, time drift loads on doublings
    assert pd_only["Confluent|per_10_pd"] != pd_only["Confluent|per_10_pd"]  # NaN


def test_floor_share_and_shield_share_per_component():
    f = _pace()
    rates = {"Arms": 0.5, "Passaged": 0.3}
    q = pace_quantities(f, "hk", rates)
    for series, r in rates.items():
        expected = PER_DAY / (PER_DAY + 10 * r * PER_PD)
        assert q[f"floor_share|C|{series}"] == pytest.approx(expected, rel=0.03)
    assert q["shield_share|Q/C|per_10_pd"] == pytest.approx(SHARE_PD, abs=0.01)
    assert q["shield_share|Q/C|per_100_days"] == pytest.approx(SHARE_DAY, abs=0.01)


def test_pace_effects_intervals_cover_the_truth_and_leave_one_series_out():
    e = pace_effects(_pace(), "hk", np.random.default_rng(0), draws=40)
    row = e.filter((pl.col("model") == "shared") & (pl.col("score") == "C") & (pl.col("key") == "per_100_days"))
    r = row.row(0, named=True)
    assert r["ci_low"] <= PER_DAY <= r["ci_high"] and r["loso_low"] <= r["estimate"] <= r["loso_high"]
    rates = dict(e.filter(pl.col("model") == "median_rate").select("key", "estimate").iter_rows())
    assert rates["Arms"] == pytest.approx(0.3, abs=0.01)  # median of 0.5 and 0.1; the arrested arm is not dividing
    assert np.isnan(rates["Confluent"]) and np.isnan(rates["BJ"])


def test_pace_samples_keeps_the_agent_fits_selection():
    f = _pace()
    extra = f.head(6).with_columns(arm=pl.lit("agent=5-azacytidine"))
    tert = f.head(6).with_columns(subexperiment=pl.lit(TERT_COURSE))
    short = f.head(MIN_SAMPLES - 1).with_columns(arm=pl.lit("agent=rare"))
    kept = pace_samples({"x": pl.concat([f, extra, tert, short])})
    assert kept.height == f.height


def test_per_doubling_shares_and_the_shared_window():
    rng = np.random.default_rng(5)
    rows = []
    for cells, share, top in (("immortal", -0.4, 30.0), ("mortal", -0.1, 50.0)):
        for line in ("A", "B"):
            for pd_ in np.linspace(0, top, 9):
                c = PER_PD * pd_ / 10
                rows.append(
                    {
                        "series": "S",
                        "cells": cells,
                        "donor": line,
                        "doublings_gained": pd_,
                        "B_hk": 0.1 + c,
                        "P_hk": share * c + rng.normal(0, 1e-6),
                        "C_hk": c,
                        "Q_hk": share * c,
                    }
                )
    f = pl.DataFrame(rows)
    assert per_doubling(f.filter(pl.col("cells") == "mortal"), "hk")["share_PB"] == pytest.approx(-0.1, abs=0.01)
    m = mortal_immortal(f, "hk", np.random.default_rng(1), draws=20)
    shared = m.filter(pl.col("window").str.starts_with("doublings") & (pl.col("measure") == "share_QC"))
    assert dict(shared.select("cells", "samples").iter_rows()) == {"immortal": 18.0, "mortal": 10.0}
    est = dict(shared.select("cells", "estimate").iter_rows())
    assert est["immortal"] == pytest.approx(-0.4, abs=0.01) and est["mortal"] == pytest.approx(-0.1, abs=0.01)


def test_pd_left_share_separates_arms_from_one_passaged_arm():
    f = _pace()
    assert pd_left_share(f.filter(pl.col("series") == "Arms")) > 0.3  # arms at different rates pull them apart
    one = f.filter(pl.col("series") == "Arms", pl.col("arm") == "agent=control")
    assert pd_left_share(one) < 0.01  # one arm at a constant rate: doublings follow days
    assert np.isnan(pd_left_share(f.filter(pl.col("series") == "Confluent")))  # no doublings at all
    assert np.isnan(pd_left_share(f.filter(pl.col("series") == "BJ")))  # no days recorded


def test_pd_left_share_reads_within_experiments_only():
    """Experiments started at different days but each at one constant rate: no spread is left within them, though
    across them days and doublings are unrelated."""
    rows = [
        {"subexperiment": "s", "donor": f"L{u}", "days": 100.0 * u + d, "doublings_gained": 0.3 * d}
        for u in range(4)
        for d in (0.0, 10.0, 20.0, 30.0)
    ]
    assert pd_left_share(pl.DataFrame(rows)) < 1e-9


def test_floor_share_only_for_series_whose_scores_entered_the_fit():
    f = _pace()
    unknown = _series("Unfloored", (("standard", 0.4),), 3, 6).with_columns(C_hk=pl.lit(float("nan")))
    q = pace_quantities(pl.concat([f, unknown], how="diagonal_relaxed"), "hk", {"Arms": 0.5, "Unfloored": 0.4})
    assert np.isfinite(q["floor_share|C|Arms"])
    assert np.isnan(q["floor_share|C|Unfloored"])  # its C is unknown: no model-implied value
    assert np.isfinite(q["floor_share|B|Unfloored"])  # its B entered the B fit


def test_pace_effects_gives_no_interval_on_few_lines_and_none_for_counts():
    e = pace_effects(_pace(), "hk", np.random.default_rng(0), draws=30)
    few = e.filter((pl.col("model") == "series") & pl.col("key").str.starts_with("Passaged|"))  # 3 lines
    assert few.height and few["ci_low"].is_nan().all() and (few["note"] == "too few lines").all()
    arms = e.filter((pl.col("model") == "series") & pl.col("key").str.starts_with("Arms|"))  # 4 lines
    assert (arms["lines"] == 4).all()
    counts = e.filter(pl.col("key").is_in(["samples", "experiments", "lines"]))
    assert counts.height and counts["ci_low"].is_null().all()


def test_mitotic_loss_labels_join_the_mortal_table():
    rows = []
    for gse, series, sub, arm in (
        ("GSE268145", "BJ fibroblasts, mortal and hTERT (GSE268145)", "hTERT", "hTERT"),
        ("GSE197512", "Endicott fibroblasts and others (GSE197512)", TERT_COURSE, "vector=TERT"),
        ("GSE197512", "Endicott fibroblasts and others (GSE197512)", "Baseline profiling", "standard"),
        ("GSE999", "other", TERT_COURSE, "vector=TERT"),
    ):
        for k in range(4):
            rows.append(
                {
                    "gse": gse,
                    "series": series,
                    "subexperiment": sub,
                    "arm": arm,
                    "unit": "u",
                    "doublings_gained": 10.0 * k,
                    "loss_pmd": (3.0 if gse == "GSE999" else 1.5) * k,
                }
            )
    m = mitotic_loss(pl.DataFrame(rows))
    assert set(m["series"].to_list()) == {"BJ fibroblasts, mortal and hTERT (GSE268145)", TERT_SERIES}
    assert m["loss_pmd_per_10_pd"].to_list() == pytest.approx([1.5, 1.5])


def test_pace_sizes_carries_the_split_diagnostic_per_series():
    f = _pace()
    sizes = pace_sizes(f)
    left = dict(sizes.select("series", "pd_left_share").iter_rows())
    assert left["Arms"] == pytest.approx(pd_left_share(f.filter(pl.col("series") == "Arms")))
    assert np.isnan(left["BJ"]) and np.isnan(left["Confluent"])
    assert sizes["samples"].sum() == f.height


# ----------------------------------------------------------------------------- a mitotic clock at fixed drift
from entropy_age.experiments.culture_arms import clock_pace, clock_pace_quantities  # noqa: E402


def _clock_frame(per_pd_at_fixed_b: float, seed: int = 0):
    """The pace frame with B_housekeeping (look-alike drift, its own day term) and a clock = 5 B + a planted doubling
    term not carried by B."""
    rng = np.random.default_rng(seed)
    f = _pace().filter(pl.col("days").is_not_null())
    b = f["B_hk"].to_numpy() + rng.normal(0, 1e-3, f.height)
    clock = 5 * b + per_pd_at_fixed_b * f["doublings_gained"].to_numpy() / 10 + rng.normal(0, 1e-4, f.height)
    return f.with_columns(B_housekeeping=pl.Series(b), epiTOC2=pl.Series(clock))


def test_pace_fit_covariate_recovers_the_doubling_term_at_fixed_drift():
    f = _clock_frame(0.02)
    held = pace_fit(f, "epiTOC2", covariates=("B_housekeeping",))
    assert held["all|per_10_pd"] == pytest.approx(0.02, abs=2e-3)
    assert held["all|B_housekeeping"] == pytest.approx(5.0, rel=0.02)
    assert held["all|per_100_days"] == pytest.approx(0.0, abs=2e-3)  # the clock's day term rides on B only
    free = pace_fit(f, "epiTOC2")
    assert free["all|per_10_pd"] == pytest.approx(0.02 + 5 * PER_PD, rel=0.05)  # B's own doubling term, unheld


def test_clock_pace_reads_no_doubling_term_when_the_clock_only_follows_drift():
    f = _clock_frame(0.0)
    q = clock_pace_quantities(f, ["epiTOC2"])
    assert q["epiTOC2|doublings + days + B|shared|per_10_pd"] == pytest.approx(0.0, abs=2e-3)
    table = clock_pace(f, ["epiTOC2"], np.random.default_rng(0), draws=40)
    row = table.filter(
        (pl.col("model") == "doublings + days + B") & (pl.col("scope") == "shared") & (pl.col("term") == "per_10_pd")
    ).row(0, named=True)
    assert row["ci_low"] <= 0 <= row["ci_high"]
    assert table.filter(pl.col("term") == "samples")["ci_low"].is_null().all()  # sizes carry no interval


def test_only_series_with_arms_of_different_rates_are_primary():
    f = _pace().rename({c: c.replace("_hk", "_housekeeping") for c in ("C_hk", "Q_hk", "B_hk", "P_hk")})
    rule = {r["series"]: r for r in separating_experiments(pace_arm_table(f, "housekeeping")).to_dicts()}
    assert rule["Arms"]["primary"] and rule["Arms"]["separating"] == 4
    assert not rule["Passaged"]["primary"] and rule["Passaged"]["separating"] == 0  # curvature is not separation
    assert not rule["Confluent"]["primary"]
    assert "BJ" not in rule  # no days recorded


def test_rate_space_recovers_the_floor_and_the_doubling_term():
    f = _series("Arms", (("agent=control", 0.5), ("agent=slow", 0.1), ("agent=Contact_Inhibition", 0.002)), 6, 1)
    f = f.rename({c: c.replace("_hk", "_housekeeping") for c in ("C_hk", "Q_hk", "B_hk", "P_hk")})
    e = rate_space_effects(pace_arm_table(f, "housekeeping"), np.random.default_rng(0), draws=40)
    for which in ("all", "dividing"):
        for weights in ("span", "between", "equal"):
            sel = e.filter(arms=which, weights=weights, scope="shared", score="C")
            got = dict(zip(sel["term"], sel["estimate"], strict=True))
            assert got["c0 shared"] == pytest.approx(PER_DAY, rel=0.05)
            assert got["per_10_pd"] == pytest.approx(PER_PD, rel=0.05)
    q = e.filter(arms="all", weights="span", scope="shared", score="Q", term="c0 shared")["estimate"][0]
    assert q == pytest.approx(SHARE_DAY * PER_DAY, rel=0.1)


def test_rate_space_without_a_floor_reads_zero():
    f = _series("Arms", (("agent=control", 0.5), ("agent=slow", 0.1)), 6, 1)
    f = f.with_columns(C_hk=PER_PD * pl.col("doublings_gained") / 10)
    f = f.rename({c: c.replace("_hk", "_housekeeping") for c in ("C_hk", "Q_hk", "B_hk", "P_hk")})
    q = rate_space(pace_arm_table(f, "housekeeping"))
    assert q["all|span|shared|C|c0 shared"] == pytest.approx(0, abs=0.02 * PER_DAY)


def _arms_with_scatter(sd):
    """Arms on the line c0 + c1 x rate, scattered between arms by ``sd`` while each slope's own error is tiny."""
    rng = np.random.default_rng(3)
    rows = []
    for line in range(8):
        for agent, rate in (("control", 0.5), ("slow", 0.2), ("Contact_Inhibition", 0.0)):
            y = PER_DAY + 10 * rate * PER_PD + rng.normal(0, sd)
            row = {"series": "Arms", "subexperiment": "s", "donor": f"d{line}", "agent": agent, "samples": 6}
            row |= {"days_span": 100.0 if line else 1000.0, "rate_pd_per_day": rate}
            for score in ("C", "Q", "B", "P"):
                row |= {f"{score}_per_100_days": y, f"{score}_se": 1e-6 if line else 1e-8}
            rows.append(row)
    return pl.DataFrame(rows)


def test_between_arm_scatter_brings_the_weights_near_equal_and_leaves_span_to_one_line():
    q = rate_space(_arms_with_scatter(0.005))
    between, equal, span = (q[f"all|{w}|shared|C|c0 shared"] for w in ("between", "equal", "span"))
    assert between == pytest.approx(equal, rel=0.01)
    assert abs(span - equal) > 10 * abs(between - equal)


def test_the_measured_arrest_is_set_beside_the_intercept_and_shows_a_bent_line():
    a = _arms_with_scatter(0)
    q = rate_space(a)
    assert q["all|equal|shared|C|measured shared"] == pytest.approx(PER_DAY)
    assert q["all|equal|shared|C|c0 less measured shared"] == pytest.approx(0, abs=1e-9)
    bent = a.with_columns(
        C_per_100_days=pl.when(pl.col("agent") == "Contact_Inhibition").then(0.0).otherwise("C_per_100_days")
    )
    assert rate_space(bent)["all|equal|shared|C|c0 less measured shared"] > 0
    assert not any("measured" in k for k in q if k.startswith("dividing"))


def test_an_arrested_arm_with_a_noisy_rate_is_not_dividing():
    a = _arms_with_scatter(0).with_columns(
        rate_pd_per_day=pl.when(pl.col("agent") == "Contact_Inhibition").then(0.08).otherwise("rate_pd_per_day")
    )
    assert rate_space(a)["dividing|equal|shared|C|arms"] == 16


def test_rate_space_gives_no_interval_on_a_series_with_few_lines():
    a = _arms_with_scatter(0.001)
    few = a.filter(pl.col("donor").is_in(["d1", "d2"])).with_columns(series=pl.lit("Few"))
    e = rate_space_effects(pl.concat([a, few]), np.random.default_rng(0), draws=30)
    sel = e.filter(arms="all", weights="equal", scope="series", score="C")
    got = {r["term"]: r for r in sel.to_dicts()}
    assert np.isnan(got["c0 Few"]["ci_low"]) and got["c0 Few"]["note"] == "too few lines"
    assert np.isfinite(got["c0 Arms"]["ci_low"])
