"""Own-tissue genes (theory test 10): the specific sets follow the thresholds, gaps are taken against the background of
the same stratum, the expression matching changes what is compared, the panel gradient ignores differences between
CpGs and between tissues, contrasts combine the right cells, and gene draws move every CpG of a gene together."""

import numpy as np
import polars as pl

from entropy_age.experiments.own_tissue_genes import (
    ALL_FOUR,
    BACKGROUND,
    HK,
    MATCHINGS,
    TISSUES,
    VARIANTS,
    CpgFrame,
    build_frame,
    contrasts,
    gap_rows,
    gene_weights,
    gradient_rows,
    panel_slope,
    pooled,
    residuals,
    specific,
    specific_sets,
    summarise,
    tissue_residuals,
)

T = list(TISSUES)


def test_specific_sets_thresholds_exclusion_ceiling_and_unknowns():
    expr = pl.DataFrame(
        {
            "entrez": [1, 2, 3, 4, 5, 6],
            T[0]: [6.0, 6.0, 3.0, 6.0, 6.0, 6.0],
            T[1]: [0.5, 5.0, 0.0, 1.0, 3.0, np.nan],
            T[2]: [1.0, 1.0, 0.0, 1.0, 1.0, 1.0],
            T[3]: [1.0, 1.0, 0.0, 1.0, 1.0, 1.0],
        }
    )
    sets = specific_sets(expr, T, high=4.0, fold=2.0, exclude={4})
    # 1 and 5 pass; 2 is within four-fold of T[1]; 3 too low; 4 excluded; 6 unknown in T[1]
    assert sets[T[0]] == {1, 5}
    assert sets[T[1]] == set()
    silent = specific_sets(expr, T, high=4.0, fold=2.0, exclude={4}, ceiling=1.0)
    assert silent[T[0]] == {1}  # 5 reaches 3.0 in T[1]


def _frame(n_bg=4000, n_set=40, seed=0):
    rng = np.random.default_rng(seed)
    n = n_bg + 4 * n_set + n_set
    group = np.array([BACKGROUND] * n_bg + [specific(t) for t in T for _ in range(n_set)] + [HK] * n_set)
    entrez = np.arange(n) // 2  # two CpGs per gene
    expression = {t: rng.normal(2.0, 1.0, size=n) for t in T}
    for t in T:
        expression[t][group == specific(t)] += 4.0
    in_sets = np.isin(group, [specific(t) for t in T])
    cf = CpgFrame(
        features=[f"cg{i}" for i in range(n)],
        entrez=entrez,
        island=rng.random(n) < 0.5,
        group=group,
        variant={v: in_sets & ((np.arange(n) % 4 < 2) if v else True) for v in VARIANTS},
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
    assert np.isnan(residuals(y, strata, bg, min_background=3)[4])  # two background CpGs are too few


def test_gaps_recover_a_set_shift_and_the_expression_matching_removes_it():
    cf, rng = _frame()
    n = len(cf.features)
    baseline = rng.uniform(0, 1, size=n)
    # drift falls with own expression everywhere; the lung set is highly expressed in lung, so it looks shielded under
    # island x level and not once the expression decile is matched
    is_set = cf.group == specific(T[0])
    cf.expression[T[0]][:] = np.where(is_set, rng.uniform(5, 8, size=n), rng.uniform(0, 8, size=n))  # fine deciles
    y = 2.0 * baseline + 0.5 * cf.island - 0.1 * cf.expression[T[0]] + rng.normal(scale=0.02, size=n)
    resid = {t: tissue_residuals(cf, T[0], {"kl_slope": y}, baseline, np.ones(n)) for t in T}
    rows = gap_rows(cf, resid, np.ones(n), "SD")
    get = {(r["matching"], r["set"]): r for r in rows if r["tissue"] == T[0]}
    assert get[(MATCHINGS[0], specific(T[0]))]["estimate"] < -0.2  # 0.1 x (6.5 - 4.0)
    assert abs(get[(MATCHINGS[1], specific(T[0]))]["estimate"]) < 0.1
    assert abs(get[(MATCHINGS[0], specific(T[1]))]["estimate"]) < 0.1
    assert get[(MATCHINGS[0], specific(T[0]))]["cpgs"] == 40
    assert get[(MATCHINGS[0], specific(T[0], "strict"))]["cpgs"] == 20


def test_gaps_weight_the_background_and_compare_the_same_cpgs_in_every_tissue():
    cf, rng = _frame()
    n = len(cf.features)
    strata = np.zeros(n)
    bg = cf.group == BACKGROUND
    y = np.where(bg, np.where(np.arange(n) % 2 == 0, 0.0, 1.0), 1.0)
    w = np.where(bg & (np.arange(n) % 2 == 1), 3.0, 1.0)  # odd background CpGs (value 1) drawn three times
    assert np.isclose(residuals(y, strata, bg, 1, w)[~bg][0], 1.0 - 0.75)
    # a lung-set CpG with no background in its stratum in one tissue leaves every tissue's lung gap
    resid = {t: {("kl_slope", MATCHINGS[0]): np.where(bg, 0.0, 1.0)} for t in T}
    first = np.flatnonzero(cf.group == specific(T[0]))[0]
    resid[T[1]][("kl_slope", MATCHINGS[0])][first] = np.nan
    rows = gap_rows(cf, resid, np.ones(n), "SD")
    counts = {r["tissue"]: r["cpgs"] for r in rows if r["set"] == specific(T[0])}
    assert set(counts.values()) == {39}


def test_panel_slope_ignores_cpg_and_tissue_offsets():
    rng = np.random.default_rng(1)
    n = 500
    level = rng.normal(scale=5.0, size=n)[:, None]  # large CpG offsets, correlated with mean expression
    tissue = np.array([[0.0, 2.0, -1.0, 3.0]])  # tissue offsets in both, correlated
    e = rng.normal(size=(n, 4)) + level + tissue
    r = 3.0 * level + 1.5 * tissue - 0.4 * e + rng.normal(scale=0.01, size=(n, 4))
    assert abs(panel_slope(r, e, np.ones(n)) + 0.4) < 0.01
    assert abs(panel_slope(r, e, np.ones(n), tissue_effects=False) + 0.4) > 0.1  # tissue offsets leak in
    assert np.isnan(panel_slope(r, np.ones((n, 4)), np.ones(n)))


def test_gradient_rows_find_drift_falling_with_own_expression():
    cf, rng = _frame()
    n = len(cf.features)
    resid = {t: {("kl_slope", MATCHINGS[0]): -0.1 * cf.expression[t] + rng.normal(scale=0.01, size=n)} for t in T}
    rows = gradient_rows(cf, resid, np.ones(n), "SD")
    got = {(r["kind"], r["set"]): r["estimate"] for r in rows}
    assert abs(got[("gradient", pooled())] + 0.1) < 0.01
    assert abs(got[("gradient", pooled("strict"))] + 0.1) < 0.01
    assert abs(got[("gradient", BACKGROUND)] + 0.1) < 0.01


def _gap_table():
    """Asymmetric: the gap of set i in tissue j is 0.1 i + 0.01 j, minus 1 on the diagonal; housekeeping -0.2 j."""
    rows = []
    for i, s in enumerate(T):
        for j, t in enumerate(T):
            est = 0.1 * i + 0.01 * j - (1.0 if i == j else 0.0)
            rows.append(
                {"metric": "m", "matching": "x", "kind": "gap", "set": specific(s), "tissue": t, "estimate": est}
            )
    rows += [
        {"metric": "m", "matching": "x", "kind": "gap", "set": HK, "tissue": t, "estimate": -0.2 * j}
        for j, t in enumerate(T)
    ]
    return pl.DataFrame(rows)


def test_contrasts_combine_the_right_cells():
    c = contrasts(_gap_table())
    get = {(r["kind"], r["set"], r["tissue"]): r["estimate"] for r in c.iter_rows(named=True)}
    i = 2  # tissue T[2]
    own = 0.1 * i + 0.01 * i - 1.0
    elsewhere = np.mean([0.1 * i + 0.01 * j for j in range(4) if j != i])  # same set, other tissues
    others = np.mean([0.1 * k + 0.01 * i for k in range(4) if k != i])  # other sets, same tissue
    assert np.isclose(get[("own", pooled(), T[i])], own)
    assert np.isclose(get[("elsewhere", pooled(), T[i])], elsewhere)
    assert np.isclose(get[("own minus elsewhere", pooled(), T[i])], own - elsewhere)
    assert np.isclose(get[("own minus other sets", pooled(), T[i])], own - others)
    assert np.isclose(get[("own minus housekeeping", pooled(), T[i])], own + 0.2 * i)
    alls = [get[("own minus elsewhere", pooled(), t)] for t in T]
    assert np.isclose(get[("own minus elsewhere", pooled(), ALL_FOUR)], np.mean(alls))
    # other definitions absent from the table: unknown, not zero
    assert np.isnan(get[("own minus elsewhere", pooled("strict"), ALL_FOUR)])


def test_contrasts_keep_resamples_and_scales_apart():
    a = _gap_table().with_columns(boot=pl.lit(1), scale=pl.lit("SD"))
    b = _gap_table().with_columns(boot=pl.lit(2), scale=pl.lit("SD"), estimate=pl.col("estimate") * 0)
    d = _gap_table().with_columns(boot=pl.lit(1), scale=pl.lit("raw"), estimate=pl.col("estimate") * 2)
    c = contrasts(pl.concat([a, b, d]))
    sel = c.filter(
        (pl.col("kind") == "own minus elsewhere") & (pl.col("tissue") == ALL_FOUR) & (pl.col("set") == pooled())
    ).sort("scale", "boot")
    assert sel.height == 3
    sd1, sd2, raw = sel["estimate"].to_list()  # "SD" sorts before "raw"
    assert np.isclose(sd2, 0.0) and np.isclose(raw, 2 * sd1) and sd1 < -0.9


def test_gene_weights_move_a_gene_s_cpgs_together():
    cf, _ = _frame()
    w = gene_weights(np.random.default_rng(3), cf)
    for name in [specific(T[0]), HK, BACKGROUND]:
        mask = cf.group == name
        per_gene = pl.DataFrame({"g": cf.entrez[mask], "w": w[mask]}).group_by("g").agg(pl.col("w").n_unique())
        assert per_gene["w"].max() == 1
        genes = np.unique(cf.entrez[mask]).size
        assert w[mask].sum() == 2 * genes  # draws sum to the gene count, two CpGs each
        assert (w[mask] == 0).any() and (w[mask] > 1).any()  # a real draw, not unit weights


def test_build_frame_keeps_set_cpgs_out_of_specific_sets_and_background():
    ann = pl.DataFrame({"cpg": ["a", "b", "c", "d", "e"], "entrez": [1, 1, 2, 3, 9], "cpg_island": [True] * 5})
    expr = pl.DataFrame({"entrez": [1, 2, 3], **{t: [1.0, 2.0, 3.0] for t in T}})
    sets = {v: {t: ({1} if t == T[0] else set()) for t in T} for v in VARIANTS}
    sets["strict"][T[0]] = set()
    members = {HK: {"c"}, "any set": {"b", "c"}}
    cf = build_frame(["a", "b", "c", "d", "e"], ann, expr, sets, members)
    assert cf.features == ["a", "b", "c", "d"]  # e has no expression
    assert list(cf.group) == [specific(T[0]), "", HK, BACKGROUND]
    assert list(cf.variant["strict"]) == [False, False, False, False]
    assert list(cf.variant["silent elsewhere"]) == [True, False, False, False]


def test_summarise_refuses_intervals_from_too_few_resamples():
    point = pl.DataFrame(
        {
            "sampling": ["a"],
            "scale": ["SD"],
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


def test_gene_weights_share_one_draw_for_a_gene_in_two_groups():
    cf, _ = _frame()
    entrez = cf.entrez.copy()
    hk = np.flatnonzero(cf.group == HK)
    entrez[0] = entrez[hk[0]]  # a background CpG of a housekeeping gene
    cf2 = CpgFrame(cf.features, entrez, cf.island, cf.group, cf.variant, cf.expression)
    for seed in range(20):
        w = gene_weights(np.random.default_rng(seed), cf2)
        assert w[0] == w[hk[0]]
