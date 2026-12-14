import numpy as np
import polars as pl

from entropy_age.experiments.mesa_expression import (
    BREADTH_CLASSES,
    FIXED_EXPRESSION,
    NO_PROBE,
    breadth,
    breadth_class,
    cell_counts,
    coupling,
    cpg_expression,
    expression_bins,
    fixed_expression_gaps,
    gene_level,
    gradient,
    stratum_residual,
    top_decile_gaps,
    units_by_gene,
)


def test_gene_level_keeps_the_best_expressed_probe():
    values = np.array([[1.0, 1.0], [5.0, 7.0], [2.0, 2.0], [9.0, 9.0]])
    genes, expr = gene_level(["p1", "p2", "p3", "p4"], values, {"p1": "A", "p2": "A", "p3": "B"})
    assert genes == ["A", "B"]
    assert expr.tolist() == [[5.0, 7.0], [2.0, 2.0]]


def test_cpg_expression_takes_promoter_links_and_the_best_gene():
    links = pl.DataFrame(
        {
            "cpg": ["c1", "c1", "c2", "c3"],
            "symbol": ["A", "B", "C", "A"],
            "promoter": [True, True, True, False],
        }
    )
    level, gene = cpg_expression(["c1", "c2", "c3"], links, {"A": 3.0, "B": 8.0})
    assert gene == ["B", None, None]
    assert level[0] == 8.0 and np.isnan(level[1]) and np.isnan(level[2])


def test_expression_bins_marks_missing():
    level = np.array([np.nan, *np.arange(20.0)])
    bins = expression_bins(level, 10)
    assert bins[0] == NO_PROBE
    assert set(bins[1:]) == {str(i) for i in range(1, 11)}
    assert bins[1] == "1" and bins[-1] == "10"


def test_stratum_residual_centres_each_stratum():
    r = stratum_residual(np.array([1.0, 3.0, 10.0, 20.0]), np.array(["a", "a", "b", "b"]))
    assert r.tolist() == [-1.0, 1.0, -5.0, 5.0]


def test_gradient_finds_less_drift_at_higher_expression():
    rng = np.random.default_rng(0)
    n = 2000
    level = rng.random(n)
    bins = expression_bins(level, 10)
    values = 1.0 - level + rng.normal(0, 0.1, n)  # expressed genes drift less
    genes = [f"g{i}" for i in range(n)]
    rows = gradient(values, np.zeros(n, dtype=str), bins, genes, np.ones(n, bool))
    assert len(rows) == 10
    assert rows[0]["relative_slope_sd"] > 0 > rows[-1]["relative_slope_sd"]
    assert rows[0]["spearman"] < -0.8


def test_coupling_recovers_a_negative_link_and_a_null_near_zero():
    rng = np.random.default_rng(1)
    people, genes = 200, 50
    expr = rng.normal(size=(genes, people))
    meth = -0.5 * expr + rng.normal(size=(genes, people))
    design = np.column_stack([np.ones(people), rng.normal(size=people)])
    row = coupling(meth, expr, design, 50, rng)
    assert row["mean_r"] < -0.3 and row["share_negative"] > 0.95
    assert abs(row["null_mean"]) < 0.05 and row["p_permutation"] < 0.05


# ----------------------------------------------------------------------------- mesa_breadth (run 02, theories 2, 7)
def test_breadth_counts_unmethylated_groups_scaled_to_the_measured_and_needs_most_groups():
    means = np.array(
        [
            [0.02, 0.50, np.nan, 0.05],
            [0.05, 0.50, np.nan, 0.50],
            [0.09, 0.05, np.nan, np.nan],
            [0.50, 0.50, 0.01, 0.08],
        ]
    )
    b = breadth(means)
    assert b[0] == 3.0  # three of four below 0.10
    assert b[1] == 1.0
    assert np.isnan(b[2])  # one group measured, fewer than three of four
    assert np.isclose(b[3], 2 * 4 / 3)  # two of three measured, scaled to four
    classes = breadth_class(np.array([0.0, 14.9, 15.0, 29.9, 30.0, 33.0, np.nan]))
    assert classes.tolist() == ["<15", "<15", "15-29", "15-29", ">=30", ">=30", NO_PROBE]


def _breadth_cohort(rng, n=12_000, shield=0.0):
    """CpGs with an expression bin and a breadth class; broad CpGs drift less (by 1.0) whatever their set, and set
    CpGs, enriched among broad ones, drift ``shield`` less on top."""
    expr = rng.integers(1, 11, n).astype(str)
    in_set = rng.random(n) < 0.2
    broad = np.where(in_set, rng.random(n) < 0.8, rng.random(n) < 0.3)
    classes = np.where(broad, ">=30", "<15")
    values = rng.normal(0, 0.3, n) - 1.0 * broad - shield * in_set
    coarse = np.where(rng.random(n) < 0.5, "True|1", "False|1")
    genes = [np.array([i]) for i in np.flatnonzero(in_set)]
    return values, in_set, genes, expr, classes, coarse


def test_matching_on_breadth_at_fixed_expression_removes_a_gap_breadth_made_and_keeps_a_real_one():
    for shield, removed in ((0.0, True), (0.5, False)):
        values, in_set, genes, expr, classes, coarse = _breadth_cohort(np.random.default_rng(3), shield=shield)
        pool = np.ones(values.size, dtype=bool)
        rows = fixed_expression_gaps(
            {"kl_slope": values}, {"hk": (in_set, genes)}, coarse, expr, {"breadth class": classes}, pool, 50, 1
        )
        by = {r["matching"]: r for r in rows}
        twin = by[f"{FIXED_EXPRESSION} | {FIXED_EXPRESSION} + breadth class"]
        fine = by[f"{FIXED_EXPRESSION} + breadth class"]
        assert fine["reference"] == twin["matching"] and twin["n_set"] == fine["n_set"] == in_set.sum()
        assert twin["gap_sd"] < -0.3  # broad set CpGs look shielded at fixed expression
        assert np.isclose(fine["share_removed"], 1 - fine["gap_sd"] / twin["gap_sd"])
        assert fine["share_ci_low"] <= fine["share_removed"] <= fine["share_ci_high"]
        if removed:
            assert abs(fine["gap_sd"]) < 0.05 and fine["share_removed"] > 0.85
        else:
            assert fine["gap_sd"] < -0.3 and fine["share_removed"] < 0.6


def test_top_decile_rows_take_the_scope_s_cpgs_and_a_narrow_group_that_drifts_like_controls_has_no_gap():
    rng = np.random.default_rng(5)
    n = 10_000
    expr = rng.integers(1, 11, n).astype(str)
    classes = rng.choice(np.array(BREADTH_CLASSES), n)
    hk = rng.random(n) < 0.2
    values = rng.normal(0, 0.3, n) - 0.8 * hk  # only the set drifts less, at every breadth
    gene = [f"g{i // 2}" for i in range(n)]  # two CpGs per gene
    coarse = np.full(n, "True|1")
    pool = rng.random(n) < 0.95
    groups = {"housekeeping": hk, "in no set": ~hk}
    rows = top_decile_gaps({"kl_slope": values}, groups, gene, expr, classes, coarse, pool, ~hk, 40, 2)
    by = {(r["group"], r["matching"]): r for r in rows}
    narrow = by[("in no set", "top decile, breadth <15")]
    assert narrow["n_set"] == int((~hk & pool & (expr == "10") & (classes == "<15")).sum())
    assert abs(narrow["gap_sd"]) < 0.1
    assert by[("housekeeping", "top decile, breadth <15")]["gap_sd"] < -1.0
    assert by[("housekeeping", "every level, every breadth")]["n_set"] == int((hk & pool).sum())
    assert np.isnan(by[("in no set", "every level, every breadth")]["gap_sd"])  # every control is the scope: no gap
    counts = cell_counts(groups, gene, expr, classes, pool)
    assert sum(r["cpgs"] for r in counts) == int(pool.sum())  # every pooled CpG once (none has bin "none")
    assert sum(u.size for u in units_by_gene(gene, hk & pool)) == int((hk & pool).sum())
