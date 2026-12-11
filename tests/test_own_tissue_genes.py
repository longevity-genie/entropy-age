"""Own-tissue genes (theory test 10): the specific sets follow the thresholds, gaps are taken against the background of
the same stratum, the within-CpG gradient ignores differences between CpGs, contrasts combine the right cells, and
gene draws move every CpG of a gene together."""

import numpy as np
import polars as pl

from entropy_age.experiments.own_tissue_genes import (
    ALL_FOUR,
    BACKGROUND,
    HK,
    MATCHINGS,
    TISSUES,
    CpgFrame,
    contrasts,
    gene_weights,
    gradient_rows,
    residuals,
    specific,
    specific_sets,
    summarise,
    tissue_gaps,
    within_cpg_slope,
)

T = list(TISSUES)


def test_specific_sets_thresholds_exclusion_and_unknowns():
    expr = pl.DataFrame(
        {
            "entrez": [1, 2, 3, 4, 5, 6],
            T[0]: [6.0, 6.0, 3.0, 6.0, 6.0, 6.0],
            T[1]: [1.0, 5.0, 0.0, 1.0, 1.0, np.nan],
            T[2]: [1.0, 1.0, 0.0, 1.0, 1.0, 1.0],
            T[3]: [1.0, 1.0, 0.0, 1.0, 1.0, 1.0],
        }
    )
    sets = specific_sets(expr, T, high=4.0, fold=2.0, exclude={4})
    # 1 and 5 pass; 2 is within four-fold of T[1]; 3 too low; 4 excluded; 6 unknown in T[1]
    assert sets[T[0]] == {1, 5}
    assert sets[T[1]] == set()


def _frame(n_bg=4000, n_set=40, seed=0):
    rng = np.random.default_rng(seed)
    n = n_bg + 4 * n_set + n_set
    group = np.array([BACKGROUND] * n_bg + [specific(t) for t in T for _ in range(n_set)] + [HK] * n_set)
    entrez = np.arange(n) // 2  # two CpGs per gene
    expression = {t: rng.normal(2.0, 1.0, size=n) for t in T}
    for t in T:
        expression[t][group == specific(t)] += 4.0
    cf = CpgFrame(
        features=[f"cg{i}" for i in range(n)],
        entrez=entrez,
        island=rng.random(n) < 0.5,
        group=group,
        strict=np.zeros(n, dtype=bool),
        expression=expression,
    )
    return cf, rng


def test_residuals_against_own_stratum_background():
    y = np.array([1.0, 3.0, 10.0, 20.0, 2.5, 15.0, 7.0])
    strata = np.array(["a", "a", "b", "b", "a", "b", "c"])
    bg = np.array([True, True, True, True, False, False, False])
    r = residuals(y, strata, bg)
    assert np.isclose(r[4], 0.5) and np.isclose(r[5], 0.0)
    assert np.isnan(r[6])  # no background in stratum c


def test_tissue_gaps_recover_a_set_shift_under_level_and_island():
    cf, rng = _frame()
    n = len(cf.features)
    baseline = rng.uniform(0, 1, size=n)
    y = 2.0 * baseline + 0.5 * cf.island + rng.normal(scale=0.05, size=n)
    y[cf.group == specific(T[0])] -= 0.3
    rows, resid = tissue_gaps(cf, T[0], {"kl_slope": y}, baseline, np.ones(n))
    get = {(r["matching"], r["set"]): r["estimate"] for r in rows}
    assert abs(get[(MATCHINGS[0], specific(T[0]))] + 0.3) < 0.08
    assert abs(get[(MATCHINGS[0], specific(T[1]))]) < 0.08
    assert abs(get[(MATCHINGS[0], HK)]) < 0.08
    assert resid["kl_slope"].shape == (n,)


def test_within_cpg_slope_ignores_between_cpg_differences():
    rng = np.random.default_rng(1)
    n = 500
    level = rng.normal(scale=5.0, size=n)[:, None]  # large CpG offsets, correlated with mean expression
    e = rng.normal(size=(n, 4)) + level
    r = 3.0 * level - 0.4 * e + rng.normal(scale=0.01, size=(n, 4))
    # the pooled slope would be dominated by the offsets; the within-CpG slope is -0.4
    assert abs(within_cpg_slope(r, e, np.ones(n)) + 0.4) < 0.01
    assert np.isnan(within_cpg_slope(r, np.ones((n, 4)), np.ones(n)))


def test_gradient_rows_find_drift_falling_with_own_expression():
    cf, rng = _frame()
    n = len(cf.features)
    resid = {
        t: {
            m: -0.1 * cf.expression[t] + rng.normal(scale=0.01, size=n)
            for m in ("kl_slope", "entropy_slope", "dispersion_slope")
        }
        for t in T
    }
    rows = gradient_rows(cf, resid, np.ones(n))
    got = {(r["metric"], r["set"]): r["estimate"] for r in rows}
    assert abs(got[("kl_slope", "tissue-specific")] + 0.1) < 0.01
    assert abs(got[("kl_slope", BACKGROUND)] + 0.1) < 0.01
    assert np.isnan(got[("kl_slope", "tissue-specific strict")])  # no strict CpGs


def _gap_table(diag=-0.3, off=0.1, hk=-0.2):
    rows = []
    for s in T:
        for t in T:
            rows.append(
                {
                    "metric": "kl_slope",
                    "matching": MATCHINGS[0],
                    "kind": "gap",
                    "set": specific(s),
                    "tissue": t,
                    "estimate": diag if s == t else off,
                }
            )
    rows += [
        {"metric": "kl_slope", "matching": MATCHINGS[0], "kind": "gap", "set": HK, "tissue": t, "estimate": hk}
        for t in T
    ]
    return pl.DataFrame(rows)


def test_contrasts_combine_the_right_cells():
    c = contrasts(_gap_table())
    get = {(r["kind"], r["set"], r["tissue"]): r["estimate"] for r in c.iter_rows(named=True)}
    assert np.isclose(get[("own minus elsewhere", "tissue-specific", T[2])], -0.4)
    assert np.isclose(get[("own minus other sets", "tissue-specific", T[1])], -0.4)
    assert np.isclose(get[("own minus housekeeping", "tissue-specific", ALL_FOUR)], -0.1)
    assert np.isclose(
        get[("own minus elsewhere", "tissue-specific", ALL_FOUR)],
        get[("own minus other sets", "tissue-specific", ALL_FOUR)],
    )
    # strict sets absent: unknown, not zero
    assert np.isnan(get[("own minus elsewhere", "tissue-specific strict", ALL_FOUR)])


def test_contrasts_keep_resamples_apart():
    a = _gap_table(diag=-0.3).with_columns(boot=pl.lit(1))
    b = _gap_table(diag=0.1).with_columns(boot=pl.lit(2))
    c = contrasts(pl.concat([a, b]))
    sel = c.filter(
        (pl.col("kind") == "own minus elsewhere")
        & (pl.col("tissue") == ALL_FOUR)
        & (pl.col("set") == "tissue-specific")
    ).sort("boot")
    assert np.allclose(sel["estimate"].to_numpy(), [-0.4, 0.0])


def test_gene_weights_move_a_gene_s_cpgs_together():
    cf, _ = _frame()
    w = gene_weights(np.random.default_rng(3), cf)
    assert np.all(w[cf.group == BACKGROUND] == 1)
    for name in [specific(T[0]), HK]:
        mask = cf.group == name
        per_gene = pl.DataFrame({"g": cf.entrez[mask], "w": w[mask]}).group_by("g").agg(pl.col("w").n_unique())
        assert per_gene["w"].max() == 1
        genes = np.unique(cf.entrez[mask]).size
        assert w[mask].sum() == 2 * genes  # draws sum to the gene count, two CpGs each


def test_summarise_refuses_intervals_from_too_few_resamples():
    point = pl.DataFrame(
        {
            "sampling": ["a"],
            "metric": ["m"],
            "matching": ["x"],
            "kind": ["gap"],
            "set": ["s"],
            "tissue": ["t"],
            "estimate": [-0.2],
        }
    )
    boot = pl.concat(
        [
            point.with_columns(boot=pl.lit(i), estimate=pl.lit(v))
            for i, v in enumerate([-0.1, -0.3, float("nan"), float("nan")])
        ]
    )
    out = summarise(point, boot, n_boot=4)
    assert out["low"][0] is None and out["resamples"][0] == 2
    out = summarise(point, boot.filter(pl.col("estimate").is_finite()), n_boot=2)
    assert out["low"][0] is not None and out["low"][0] <= -0.1 and out["p_boot"][0] == 0.5


def test_build_frame_keeps_set_cpgs_out_of_specific_sets_and_background():
    from entropy_age.experiments.own_tissue_genes import build_frame

    ann = pl.DataFrame({"cpg": ["a", "b", "c", "d", "e"], "entrez": [1, 1, 2, 3, 9], "cpg_island": [True] * 5})
    expr = pl.DataFrame({"entrez": [1, 2, 3], **{t: [1.0, 2.0, 3.0] for t in T}})
    sets = {T[0]: {1}, T[1]: set(), T[2]: set(), T[3]: set()}
    strict = {T[0]: {1}, T[1]: set(), T[2]: set(), T[3]: set()}
    members = {HK: {"c"}, "any set": {"b", "c"}}
    cf = build_frame(["a", "b", "c", "d", "e"], ann, expr, sets, strict, members)
    assert cf.features == ["a", "b", "c", "d"]  # e has no expression
    assert list(cf.group) == [specific(T[0]), "", HK, BACKGROUND]
    assert list(cf.strict) == [True, False, False, False]
