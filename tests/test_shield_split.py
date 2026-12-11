"""Theory test 1: the shield share split into numerator A and denominator B (shield_split)."""

import numpy as np
import polars as pl
import pytest

from entropy_age.experiments.shield_split import clock_links, death_models, exposure_links, partial, parts
from entropy_age.experiments.sjlife_deaths import EXPOSURES


def _people(rng, n: int, risk_of) -> tuple[pl.DataFrame, dict[str, np.ndarray]]:
    """People whose look-alikes drift by B and whose set CpGs move less (A = 0.3 + 0.6 B + own noise), so F falls as B
    rises; death drawn from ``risk_of(A, B)``."""
    age = rng.uniform(20, 60, n)
    b = 1 + 0.15 * rng.normal(size=n)
    a = 0.3 + 0.6 * b + 0.1 * rng.normal(size=n)
    risk = -3 + 0.03 * (age - 40) + risk_of(a, b)
    died = rng.uniform(size=n) < 1 / (1 + np.exp(-risk))
    people = pl.DataFrame(
        {
            "age": age,
            "female": rng.uniform(size=n) < 0.5,
            "survivor": rng.uniform(size=n) < 0.9,
            "diagnosis": rng.choice(["ALL", "HL", "control"], n),
            **{e: rng.integers(0, 2, n).astype(float) for e in EXPOSURES},
            "age_at_death": np.where(died, age + 1.0, np.nan),
            "barcode": [f"{i % 30}_R01C01" for i in range(n)],
        }
    ).with_columns(pl.col("age_at_death").fill_nan(None))
    return people, parts(a - b, b)


def test_parts_round_trip():
    p, b = np.array([-0.1, 0.05, -0.3]), np.array([0.5, 1.0, 1.5])
    s = parts(p, b)
    assert np.allclose(s["A"] - s["B"], s["P"]) and np.allclose(s["P"] / s["B"], s["F"])
    assert np.allclose(s["B"] * (1 + s["F"]), s["A"])


def test_death_carried_by_b_leaves_a_null_at_fixed_b():
    rng = np.random.default_rng(3)
    people, split = _people(rng, 6000, lambda a, b: 4.0 * (b - 1))
    rows = {r["term"]: r for r in death_models(people, {"A": split["A"], "B": split["B"]})}
    assert rows["B"]["odds_ratio"] > 1.3 and rows["B"]["p"] < 1e-4
    assert rows["A"]["low"] < 1 < rows["A"]["high"]
    # F alone is then below 1 (a "stronger shield" with more deaths) although A has no risk of its own
    f = death_models(people, {"F": split["F"]})[0]
    assert f["odds_ratio"] < 1 and f["p"] < 0.01


def test_death_carried_by_the_numerator_shows_at_fixed_b():
    rng = np.random.default_rng(4)
    people, split = _people(rng, 6000, lambda a, b: -6.0 * (a - 0.6 * b))
    rows = {r["term"]: r for r in death_models(people, {"A": split["A"], "B": split["B"]})}
    assert rows["A"]["odds_ratio"] < 0.8 and rows["A"]["p"] < 0.01
    assert rows["B"]["odds_ratio"] > 1  # B enters with the opposite sign: the risk sits in A - B
    adj = death_models(people, {"A": split["A"]}, extra=rng.normal(size=(people.height, 3)))
    assert adj[0]["adjusted"] and adj[0]["deaths"] == rows["A"]["deaths"]


def test_clock_links_separate_denominator_from_numerator():
    rng = np.random.default_rng(5)
    n = 2000
    age = rng.uniform(20, 70, n)
    divisions = rng.normal(size=n)
    b = 1 + 0.15 * divisions + 0.05 * rng.normal(size=n)
    design = np.column_stack([np.ones(n), age])
    clock = 0.02 * age + divisions + 0.3 * rng.normal(size=n)
    # T6: A follows B only
    only_b = parts(0.3 - 0.4 * b + 0.05 * rng.normal(size=n), b)
    r = {(x["term"], x["given"]): x for x in clock_links(clock, only_b, design)}
    assert r[("B", "")]["r"] > 0.5 and r[("F", "")]["r"] < 0
    assert r[("A", "B")]["low"] < 0 < r[("A", "B")]["high"]
    # T2/T3: the numerator falls with divisions at a given B
    lower = parts(0.3 - 0.4 * b - 0.1 * divisions + 0.03 * rng.normal(size=n), b)
    r = {(x["term"], x["given"]): x for x in clock_links(clock, lower, design)}
    assert r[("A", "B")]["r"] < -0.3 and r[("A", "B")]["high"] < 0
    assert r[("A", "B")]["n"] == n and r[("A", "B")]["df"] == n - 4


def test_clock_links_drop_rows_without_a_clock():
    rng = np.random.default_rng(6)
    n = 200
    split = parts(rng.normal(size=n), 1 + rng.uniform(size=n))
    clock = rng.normal(size=n)
    clock[:7] = np.nan
    rows = clock_links(clock, split, np.ones((n, 1)))
    assert {x["n"] for x in rows} == {n - 7}


def test_partial_refuses_too_few_degrees_of_freedom():
    rng = np.random.default_rng(7)
    with pytest.raises(ValueError):
        partial(rng.normal(size=12), rng.normal(size=12), np.column_stack([np.ones(12), rng.normal(size=12)]))


def test_exposure_raising_b_leaves_a_null_at_fixed_b():
    rng = np.random.default_rng(8)
    n = 4000
    people, _ = _people(rng, n, lambda a, b: 0.0 * a)
    alk = people[EXPOSURES[3]].to_numpy()
    b = 1 + 0.4 * alk + 0.1 * rng.normal(size=n)
    split = parts(0.1 * rng.normal(size=n), b)
    rows = {(r["exposure"], r["term"]): r for r in exposure_links(people, split, np.ones((n, 1)))}
    assert rows[(EXPOSURES[3], "B")]["r"] > 0.3
    assert rows[(EXPOSURES[3], "A")]["low"] < 0 < rows[(EXPOSURES[3], "A")]["high"]
    assert rows[(EXPOSURES[3], "A")]["n"] == int(people["survivor"].sum())


def test_parts_refuse_an_undefined_share():
    with pytest.raises(ValueError):
        parts(np.array([0.1, 0.2]), np.array([1.0, 0.0]))
    with pytest.raises(ValueError):
        parts(np.array([np.nan, 0.2]), np.array([1.0, 1.0]))


def test_epitoc2_under_coverage_is_unknown_not_scored():
    from entropy_age.experiments.shield_split import _epitoc2

    cpgs = [f"cg{i:03d}" for i in range(20)]
    coef = {
        "epiTOC2": pl.DataFrame({"cpg": cpgs, "delta": [0.01] * 20, "beta0": [0.05] * 20}),
        "epiTOC3": pl.DataFrame({"cpg": cpgs[:2], "delta": [0.01] * 2, "beta0": [0.05] * 2}),
        "HypoClock": pl.DataFrame({"cpg": cpgs[:2]}),
        "RepliTali": pl.DataFrame({"term": ["(Intercept)", cpgs[0]], "coefficient": [1.0, 1.0]}),
        "epiCMIT": pl.DataFrame({"cpg": cpgs[:2], "class": ["hyper", "hypo"]}),
    }
    rng = np.random.default_rng(9)
    samples = ["s1", "s2", "s3"]
    full = pl.DataFrame({"cpg": cpgs, **{s: rng.uniform(0.05, 0.2, 20) for s in samples}})
    scores, row = _epitoc2(full, samples, coef)
    assert row["passed"] and np.isfinite(scores).all()
    expected = 2 * ((full["s2"].to_numpy() - 0.05) / (0.01 * 0.95)).mean()
    assert np.isclose(scores[1], expected)
    short = full.head(16)  # 80 % of the weight measured
    scores, row = _epitoc2(short, samples, coef)
    assert scores is None and not row["passed"]


def test_clogit_matches_brute_force_and_recovers_a_within_stratum_effect():
    from itertools import combinations

    from scipy import optimize

    from entropy_age.experiments.shield_split import clogit

    rng = np.random.default_rng(10)
    strata = np.repeat(np.arange(60), 6)
    x = rng.normal(size=(strata.size, 2))
    base = rng.normal(scale=2.0, size=60)[strata]  # strong stratum effects
    y = (rng.uniform(size=strata.size) < 1 / (1 + np.exp(-(base - 1 + 0.8 * x[:, 0])))).astype(float)
    beta, se, used, converged = clogit(y, x, strata)
    assert converged

    def nll(b):  # the conditional likelihood by enumerating every case set
        total = 0.0
        for g in np.unique(strata):
            i = np.flatnonzero(strata == g)
            d = int(y[i].sum())
            if 0 < d < i.size:
                eta = x[i] @ b
                denom = sum(np.exp(eta[list(c)].sum()) for c in combinations(range(i.size), d))
                total += eta[y[i] == 1].sum() - np.log(denom)
        return -total

    ref = optimize.minimize(nll, np.zeros(2), method="Nelder-Mead", options={"xatol": 1e-8, "fatol": 1e-10}).x
    assert np.allclose(beta, ref, atol=1e-3)
    assert used == sum(6 for g in range(60) if 0 < y[strata == g].sum() < 6)
    assert 0.4 < beta[0] < 1.2 and abs(beta[1]) < 3 * se[1]


def test_conditional_chip_removes_a_chip_level_confounder():
    from entropy_age.experiments.shield_split import death_fit

    rng = np.random.default_rng(11)
    n = 4000
    chip = rng.integers(0, 500, n)
    chip_risk = rng.normal(scale=1.0, size=500)
    marker = chip_risk[chip] + 0.3 * rng.normal(size=n)  # follows the chip, no effect within it
    age = rng.uniform(20, 60, n)
    died = rng.uniform(size=n) < 1 / (1 + np.exp(-(-3 + 1.5 * chip_risk[chip])))
    people = pl.DataFrame(
        {
            "age": age,
            "female": rng.uniform(size=n) < 0.5,
            "survivor": np.ones(n, dtype=bool),
            "diagnosis": rng.choice(["ALL", "HL"], n),
            **{e: rng.integers(0, 2, n).astype(float) for e in EXPOSURES},
            "age_at_death": np.where(died, age + 1.0, np.nan),
            "barcode": [f"{c}_R01C01" for c in chip],
        }
    ).with_columns(pl.col("age_at_death").fill_nan(None))
    cond = death_fit(people, {"m": marker}, chip_mode="conditional")[0]
    assert cond["low"] < 1 < cond["high"]
    assert cond["informative"] < n
    with pytest.raises(ValueError):
        death_fit(people.drop("barcode"), {"m": marker}, chip_mode="conditional")


def test_death_fit_drops_separating_covariates_and_refuses_few_deaths():
    from entropy_age.experiments.shield_split import death_fit, separable

    assert separable(np.array([0.0, 0, 1, 1]), np.array([1.0, 0, 0, 0]))  # no death among the ones
    assert not separable(np.array([0.0, 0, 1, 1]), np.array([1.0, 0, 1, 0]))
    assert not separable(np.array([0.1, 0.2, 0.3, 0.4]), np.array([1.0, 0, 0, 0]))
    rng = np.random.default_rng(12)
    people, split = _people(rng, 3000, lambda a, b: 4.0 * (b - 1))
    died = people["age_at_death"].is_not_null().to_numpy()
    # a diagnosis level nobody who died carries: its coefficient has no finite estimate
    diagnosis = np.where(~died & (rng.uniform(size=died.size) < 0.05), "never died", people["diagnosis"].to_numpy())
    chips = [f"{i % 400}_R01C01" for i in range(died.size)]  # array chips hold about 8 arrays
    people = people.with_columns(diagnosis=pl.Series(diagnosis), barcode=pl.Series(chips))
    for mode in ("centred", "conditional"):
        row = death_fit(people, {"B": split["B"]}, chip_mode=mode)[0]
        assert row["dropped"] >= 1 and row["converged"] and row["odds_ratio"] > 1.2
    few = rng.uniform(size=died.size) < 0.02
    assert death_fit(people, {"B": split["B"]}, subset=few & died | ~died & (rng.uniform(size=died.size) < 0.1)) == []


def test_conditional_separation_is_found_within_chips():
    from entropy_age.experiments.shield_split import conditionally_separable

    strata = np.array([0, 0, 1, 1, 2, 2, 3, 3])
    y = np.array([1.0, 0, 1, 0, 1, 0, 1, 0])
    # pooled, every cell is filled; within the chips that vary, the death always carries the 1
    x = np.array([1.0, 0, 1, 0, 1, 1, 0, 0])
    assert conditionally_separable(x, y, strata)
    assert not conditionally_separable(np.array([1.0, 0, 0, 1, 1, 1, 0, 0]), y, strata)
    assert conditionally_separable(np.array([1.0, 1, 0, 0, 1, 1, 0, 0]), y, strata)  # constant within each chip


def test_b_checks_repeat_on_blood_draws_only():
    from entropy_age.experiments.shield_split import b_checks

    rng = np.random.default_rng(13)
    people, split = _people(rng, 3000, lambda a, b: 4.0 * (b - 1))
    source = np.where(rng.uniform(size=people.height) < 0.1, "saliva", "blood")
    chips = [f"{i % 400}_R01C01" for i in range(people.height)]
    people = people.with_columns(source=pl.Series(source), barcode=pl.Series(chips))
    rows = b_checks(people, split["B"], rng.normal(size=(people.height, 3)), {})
    groups = {r["group"] for r in rows}
    assert {"all survivors", "blood draws only"} <= groups
    alive = {r["group"]: r["alive"] + r["deaths"] for r in rows if r["chip"] == "centred" and r["adjustment"] == "none"}
    kept = int((people["survivor"].to_numpy() & (source == "blood")).sum())
    assert alive["blood draws only"] == kept < alive["all survivors"]
    assert not {r["group"] for r in b_checks(people.drop("source"), split["B"], np.zeros((people.height, 3)), {})} & {
        "blood draws only"
    }


def test_degenerate_terms_are_not_called_converged():
    from entropy_age.experiments.shield_split import conditionally_separable, death_fit

    rng = np.random.default_rng(14)
    people, split = _people(rng, 3000, lambda a, b: 4.0 * (b - 1))
    people = people.with_columns(barcode=pl.Series([f"{i % 400}_R01C01" for i in range(people.height)]))
    twin = death_fit(people, {"B": split["B"], "B again": split["B"].copy()})
    assert not twin[0]["converged"]
    # a shift of a continuous covariate does not change whether it separates
    strata = np.array([0, 0, 1, 1])
    y = np.array([1.0, 0, 0, 1])
    x = np.array([1.0, 0.0, 1.0, 0.0])
    assert conditionally_separable(x + 100.0, y, strata) == conditionally_separable(x, y, strata) is False
