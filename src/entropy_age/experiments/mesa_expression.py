"""Promoter activity measured in the same cells: is the shield what expression predicts? (roadmap RM40 item 4)

The corrected reading of this project is that the shield is a property of active promoters, not of essential genes
(R108). Until now activity came from reference maps of other people's cells. MESA measured CD14+ monocytes of the
same 1,202 people twice: methylation on the 450k array (GSE56046, deposited values, no IDATs) and expression on the
HT-12 array (GSE56045); the samples join one to one on the participant id in the title. CD4+ T cells of 214 of
them were measured the same way (GSE56581, GSE56580) and are analysed beside the monocytes.

1. **Matching on the gene's own expression.** Per-CpG age slopes as in ``sorted_cells`` (race-sex-site and
   contamination scores held). Set CpGs against matched CpGs under four matchings: island x level; + the decile of
   the gene's mean expression in these monocytes (a CpG whose gene has no probe on the expression array is its own
   class); + the chromatin state of blood mononuclear cells (Roadmap E062); + both. The share of the gap each
   removes says how much of the shield expression in the same cells accounts for.
2. **A gradient outside the gene sets.** Among promoter CpGs of genes in no set, each CpG's slope minus the mean of
   its island x level stratum, by expression decile, and its rank correlation with expression across genes. If the
   shield is promoter activity, well-expressed genes outside every set are shielded too.
3. **Positive control.** Per gene, the correlation across people of promoter methylation and expression, both
   residualised on age and the covariates. Promoter methylation silences, so the mean should be negative; if it
   is not, the two series are not joined correctly.

Expression per gene: the probe with the highest mean among the gene's probes. ``entropy-age figures
mesa_expression`` as a Slurm job.
"""

from __future__ import annotations

import gzip
import sys
from pathlib import Path

import numpy as np
import polars as pl
from scipy import stats

from entropy_age.data.annotation import AnnotationLayout
from entropy_age.experiments.chromatin_match import N_RESAMPLES, matched_gaps, sample_resampled_gaps
from entropy_age.experiments.chromatin_match import _states as chromatin_states
from entropy_age.experiments.common import Context, write_table
from entropy_age.experiments.per_person import _sets
from entropy_age.experiments.shield_clocks import residual
from entropy_age.experiments.sorted_cells import covariates, normalized_path, read_betas, read_people
from entropy_age.experiments.syndromes import matrix_path
from entropy_age.experiments.tissue_contrast import Prepared, _features, _lifespan_metrics
from entropy_age.protection import matched_scores, resampled_gaps
from entropy_age.stochasticity import baseline_strata

#: cell type -> (methylation series, expression series); both arrays in the same samples
SERIES = {"CD14+ monocytes": ("GSE56046", "GSE56045"), "CD4+ T cells": ("GSE56581", "GSE56580")}
#: the series whose folder holds the expression platform annotation
PLATFORM_DIR = "GSE56045"
PLATFORM = "GPL10558.annot.gz"
METRICS = ("kl_slope", "entropy_slope", "dispersion_slope")
NO_PROBE = "none"
BINS = 10
PERMUTATIONS = {"paper": 200, "quick": 20}
DONOR_BOOT = {"paper": 200, "quick": 10}


def read_expression(matrix: Path) -> tuple[list[str], list[str], np.ndarray]:
    """Probe ids, participant ids (from the sample titles) and the probes x samples table of a series matrix."""
    titles, skip = [], 0
    with gzip.open(matrix, "rt") as handle:
        for i, line in enumerate(handle):
            if line.startswith("!Sample_title"):
                titles = [c.strip().strip('"').split("_")[0] for c in line.rstrip("\n").split("\t")[1:]]
            if line.startswith("!series_matrix_table_begin"):
                skip = i + 1
                break
    frame = pl.read_csv(matrix, separator="\t", skip_rows=skip, comment_prefix="!", null_values=["", "null", "NA"])
    values = frame.select(frame.columns[1:]).to_numpy().astype(float)
    return frame[frame.columns[0]].to_list(), titles, values


def read_platform(path: Path) -> dict[str, str]:
    """Expression probe -> gene symbol from GEO's platform annotation; probes of no or several genes left out."""
    out = {}
    with gzip.open(path, "rt", errors="replace") as handle:
        started = False
        for line in handle:
            if not started:
                started = line.startswith("ID\t")
                continue
            cells = line.rstrip("\n").split("\t")
            if len(cells) > 2 and cells[2] and "///" not in cells[2]:
                out[cells[0]] = cells[2]
    return out


def gene_level(probes: list[str], values: np.ndarray, symbol_of: dict[str, str]) -> tuple[list[str], np.ndarray]:
    """Genes and their genes x samples expression: per gene the probe with the highest mean."""
    means = np.nanmean(values, axis=1)
    best: dict[str, int] = {}
    for i, probe in enumerate(probes):
        gene = symbol_of.get(probe)
        if gene is not None and (gene not in best or means[i] > means[best[gene]]):
            best[gene] = i
    genes = sorted(best)
    return genes, values[[best[g] for g in genes]]


def cpg_expression(features: list[str], links: pl.DataFrame, gene_mean: dict[str, float]) -> tuple[np.ndarray, list]:
    """Per CpG: the mean expression of its promoter's gene (the best expressed, when several) and that gene; NaN and
    ``None`` when no gene of the CpG has a probe on the expression array."""
    by_cpg: dict[str, list[str]] = {}
    for cpg, symbol in links.filter(pl.col("promoter")).select("cpg", "symbol").iter_rows():
        by_cpg.setdefault(cpg, []).append(symbol)
    level, gene = np.full(len(features), np.nan), [None] * len(features)
    for i, f in enumerate(features):
        known = [g for g in by_cpg.get(f, []) if g in gene_mean]
        if known:
            gene[i] = max(known, key=gene_mean.__getitem__)
            level[i] = gene_mean[gene[i]]
    return level, gene


def expression_bins(level: np.ndarray, n: int = BINS) -> np.ndarray:
    """``"none"`` for a CpG without an expression value, else its bin ``"1"``..``"n"`` of expression among the rest."""
    out = np.full(level.size, NO_PROBE, dtype="<U4")
    known = np.isfinite(level)
    if known.any():
        out[known] = (baseline_strata(level[known], n) + 1).astype(str)
    return out


def stratum_residual(values: np.ndarray, strata: np.ndarray) -> np.ndarray:
    """Each value minus the mean of its stratum."""
    out = np.empty(values.size)
    for s in np.unique(strata):
        sel = strata == s
        out[sel] = values[sel] - values[sel].mean()
    return out


def gradient(values: np.ndarray, base: np.ndarray, bins: np.ndarray, genes: list, eligible: np.ndarray) -> list[dict]:
    """Among ``eligible`` CpGs: the slope relative to its island x level stratum (strata means from eligible CpGs),
    in SDs of ``values``, per expression bin (mean over genes, SE over genes), and the rank correlation with the bin
    across genes."""
    idx = np.flatnonzero(eligible & (bins != NO_PROBE))
    resid = stratum_residual(values[idx], base[idx]) / values.std()
    frame = (
        pl.DataFrame({"gene": [genes[i] for i in idx], "bin": bins[idx].astype(int), "resid": resid})
        .group_by("gene", maintain_order=True)
        .agg(pl.col("bin").first(), pl.col("resid").mean())
    )
    rho, p = stats.spearmanr(frame["bin"].to_numpy(), frame["resid"].to_numpy())
    rows = [
        {
            "bin": int(b),
            "genes": sel.height,
            "relative_slope_sd": float(sel["resid"].mean()),
            "se": float(sel["resid"].std() / np.sqrt(sel.height)) if sel.height > 1 else float("nan"),
            "spearman": float(rho),
            "p_spearman": float(p),
        }
        for (b,), sel in frame.sort("bin").group_by("bin", maintain_order=True)
    ]
    return rows


def coupling(meth: np.ndarray, expr: np.ndarray, design: np.ndarray, n_perm: int, rng) -> dict:
    """Mean over genes of the across-people correlation of methylation and expression residuals (genes x people
    each), with a null from permuting the people of one layer (one permutation for all genes)."""

    def standardise(a: np.ndarray) -> np.ndarray:
        r = np.vstack([residual(row, design) for row in a])
        r -= r.mean(axis=1, keepdims=True)
        sd = r.std(axis=1, keepdims=True)
        return r / np.where(sd > 0, sd, np.nan)

    zm, ze = standardise(meth), standardise(expr)
    r = np.nanmean(zm * ze, axis=1)
    null = np.array([np.nanmean(np.nanmean(zm * ze[:, rng.permutation(ze.shape[1])], axis=1)) for _ in range(n_perm)])
    observed = float(np.nanmean(r))
    return {
        "genes": int(np.isfinite(r).sum()),
        "mean_r": observed,
        "share_negative": float(np.nanmean(r < 0)),
        "null_mean": float(null.mean()),
        "null_sd": float(null.std()),
        "p_permutation": float((1 + (np.abs(null) >= abs(observed)).sum()) / (1 + n_perm)),
    }


def run(ctx: Context) -> list[Path]:
    paths = ctx.paths
    platform = paths.input / "geo" / PLATFORM_DIR / PLATFORM
    out = ctx.out_dir("mesa_expression")
    features, probes, membership = _features(paths, ctx.rng(140_000))
    links = pl.read_parquet(AnnotationLayout(paths).links_450k)
    tables: dict[str, list[dict]] = {
        "matched_gaps": [],
        "gradient": [],
        "set_expression": [],
        "coupling": [],
        "donor_intervals": [],
    }
    for cell, (methylation, expression) in SERIES.items():
        needed = [normalized_path(paths, methylation), matrix_path(paths, expression), platform]
        if not all(p.exists() for p in needed):
            print(f"mesa_expression: {cell}: missing {[p.name for p in needed if not p.exists()]}", file=sys.stderr)
            continue
        for name, rows in one_cell(ctx, cell, methylation, expression, platform, features, probes, membership, links):
            tables[name] += [{"cell": cell, **r} for r in rows]
    for name, rows in tables.items():
        if rows:
            write_table(pl.DataFrame(rows), out / name)
    return []


def one_cell(ctx, cell, methylation, expression, platform, features, probes, membership, links):
    """The four tables of one cell type, as (name, rows) pairs."""
    paths, scale = ctx.paths, str(ctx.scale.name)
    people = read_people(matrix_path(paths, methylation)).drop_nulls("age")
    probe_ids, titles, table = read_expression(matrix_path(paths, expression))
    column = {t: j for j, t in enumerate(titles)}
    people = people.filter(pl.col("id").is_in(titles))
    ids = people["id"].to_list()
    genes, expr = gene_level(probe_ids, table[:, [column[i] for i in ids]], read_platform(platform))
    gene_mean = dict(zip(genes, np.nanmean(expr, axis=1).tolist(), strict=True))
    print(
        f"mesa_expression: {cell}: {len(ids)} people with both layers, {len(genes)} genes", file=sys.stderr, flush=True
    )

    x = read_betas(normalized_path(paths, methylation), features, ids)
    ok = ~np.isnan(x).any(axis=0)
    x, feats = x[:, ok], [f for f, k in zip(features, ok, strict=True) if k]
    cov = covariates(people)
    ages = people["age"].to_numpy()
    metrics = _lifespan_metrics(Prepared(cell, x, ages, cov, feats, np.array(ids), cov))
    island_of = dict(probes.select("cpg", "cpg_island").iter_rows())
    island = np.array([bool(island_of.get(f, False)) for f in feats])
    level, gene = cpg_expression(feats, links, gene_mean)
    bins = expression_bins(level)
    state = chromatin_states(feats, probes, paths)["E062"]
    levels = baseline_strata(metrics["baseline"].to_numpy(), 10).astype(str)
    base = np.char.add(np.char.add(island.astype(str), "|"), levels)
    with_expr = np.char.add(np.char.add(base, "|"), bins)
    variants = {
        "island x level": base,
        "+ own expression decile": with_expr,
        "+ chromatin state (E062)": np.char.add(np.char.add(base, "|"), state),
        "+ expression + state": np.char.add(np.char.add(with_expr, "|"), state),
    }
    sets = _sets(feats, membership.filter(pl.col("feature").is_in(feats)))
    in_any = np.any([s for s, _ in sets.values()], axis=0)
    gaps, grad = [], []
    for metric in METRICS:
        values = metrics[metric].to_numpy()
        gaps += [{"metric": metric, **r} for r in matched_gaps(values, sets, variants, N_RESAMPLES[scale], ctx.seed)]
        grad += [{"metric": metric, **r} for r in gradient(values, base, bins, gene, ~in_any)]
    # where the sets sit on the expression scale
    where = [
        {"group": g, "bin": b, "cpgs": int(((bins == b) & s).sum()), "share": float(((bins == b) & s).sum() / s.sum())}
        for g, (s, _) in {**sets, "outside the sets": (~in_any, [])}.items()
        for b in [NO_PROBE, *map(str, range(1, BINS + 1))]
    ]
    # positive control: per gene, promoter methylation against expression across people
    row_of = {g: i for i, g in enumerate(genes)}
    by_gene: dict[str, list[int]] = {}
    for j, g in enumerate(gene):
        if g is not None:
            by_gene.setdefault(g, []).append(j)
    used = sorted(by_gene)
    meth = np.vstack([x[:, by_gene[g]].mean(axis=1) for g in used])
    design = np.column_stack([np.ones(len(ids)), ages, cov[:, np.ptp(cov, axis=0) > 1e-12]])
    row = coupling(meth, expr[[row_of[g] for g in used]], design, PERMUTATIONS[scale], ctx.rng(141_000))
    control = [{**row, "people": len(ids), "cpgs": len(feats)}]
    # donor resampling (protocol P1): the gaps and the share each matching removes, carrying the sampling of people
    prepared = Prepared(cell, x, ages, cov, feats, np.array(ids), cov)
    donors = sample_resampled_gaps(prepared, np.zeros(len(ids)), sets, variants, DONOR_BOOT[scale], ctx.rng(142_000))
    return [
        ("matched_gaps", gaps),
        ("gradient", grad),
        ("set_expression", where),
        ("coupling", control),
        ("donor_intervals", donors),
    ]


# ----------------------------------------------------------------------------- breadth (run 02, theories 2 and 7)
# ``figures mesa_breadth``: is the shield breadth across lineages, or level in the cell? Two refuting tests of
# theory/README.md run 02 on the monocytes, on the CpG list above (``tissue_contrast._features``, as in
# ``celltype_variability``). Per CpG: its gene's monocyte expression decile (``expression_bins``), its Loyfer atlas
# all-types variability quintile (``celltype_variability``'s fixed edges) and its breadth, the number of the 33 atlas
# groups in which it is unmethylated (group mean below ``UNMETHYLATED``), scaled to 33 when fewer groups are
# measured and classed ``<15``, ``15-29``, ``>=30`` (the thresholds the theory names). Only CpGs with a variability
# (and so a breadth) enter.
#
# * ``at fixed expression``: each set against look-alikes of the same island status, young-level decile and
#   expression decile, then with the variability quintile or the breadth class added. Each finer matching is paired
#   with its twin on the same contributing set CpGs (``celltype_variability.paired``), and its share removed is taken
#   draw by draw over the same gene resamples. "Unmethylated in every lineage" is refuted if variability removes
#   nothing once expression is held.
# * ``top expression decile``: CpGs whose gene is in the top monocyte decile, per breadth class and per group
#   (housekeeping, core-essential, in no set, any gene), each against island x level look-alikes among the CpGs in
#   no gene set, beside each group's gap at every level. "Breadth, not level" is refuted if narrow (<15) top-decile
#   CpGs are shielded like housekeeping ones.
#
# Intervals resample genes (for the top-decile rows, the expression gene); donors are not resampled here.
UNMETHYLATED = 0.10
BREADTH_CLASSES = ("<15", "15-29", ">=30")
ATLAS_TYPES = 33
FIXED_EXPRESSION = "island x level x expression decile"
BREADTH_METRICS = ("kl_slope", "entropy_slope", "dispersion_slope")


def breadth(means: np.ndarray, min_share: float = 0.75, threshold: float = UNMETHYLATED) -> np.ndarray:
    """Per window: in how many groups (rows of ``means``) the CpG is unmethylated (mean below ``threshold``), scaled
    to all groups when some are not measured; NaN where fewer than ``min_share`` of the groups (and fewer than two)
    are measured, as ``celltype_variability.variability`` asks."""
    finite = np.isfinite(means)
    n = finite.sum(axis=0)
    need = max(2, int(np.ceil(min_share * means.shape[0])))
    count = (finite & (np.where(finite, means, np.inf) < threshold)).sum(axis=0)
    return np.where(n >= need, count * means.shape[0] / np.maximum(n, 1), np.nan)


def breadth_class(values: np.ndarray, total: int = ATLAS_TYPES) -> np.ndarray:
    """``<15``, ``15-29`` or ``>=30`` of 33 groups (scaled when ``total`` differs); ``none`` for NaN."""
    low, high = 15 * total / ATLAS_TYPES, 30 * total / ATLAS_TYPES
    out = np.full(values.shape, NO_PROBE, dtype="<U5")
    ok = np.isfinite(values)
    v = values[ok]
    out[ok] = np.where(v < low, BREADTH_CLASSES[0], np.where(v < high, BREADTH_CLASSES[1], BREADTH_CLASSES[2]))
    return out


def units_by_gene(gene: list, mask: np.ndarray) -> list[np.ndarray]:
    """Indices of the ``mask`` CpGs grouped by gene (a CpG without a gene is its own unit), in first-seen order: the
    units a gene resample draws."""
    order: dict = {}
    for i in np.flatnonzero(mask):
        order.setdefault(gene[i] if gene[i] is not None else ("cpg", int(i)), []).append(int(i))
    return [np.array(v, dtype=int) for v in order.values()]


def _within(genes: list[np.ndarray], cpgs: np.ndarray, in_set: np.ndarray) -> list[np.ndarray]:
    """``genes`` (indices over all CpGs) re-indexed into the CpGs of the mask ``cpgs``, keeping the plan's set CpGs
    (``in_set``, over ``cpgs``); genes left empty are dropped."""
    remap = np.full(cpgs.size, -1)
    remap[cpgs] = np.arange(int(cpgs.sum()))
    out = []
    for g in genes:
        r = remap[g]
        r = r[r >= 0]
        r = r[in_set[r]]
        if r.size:
            out.append(r)
    return out


def plan_rows(values: dict[str, np.ndarray], plan, genes: list[np.ndarray], n: int, seed: int) -> dict:
    """Per measure: (gap in SD of the measure over the plan's CpGs, its ``n`` gene-resampling draws, set CpGs). The
    same seed for a plan and its twin makes their draws pair, since both hold the same set CpGs and genes."""
    from entropy_age.experiments.celltype_variability import supported

    units = _within(genes, plan.cpgs, plan.in_set)
    matched = supported(plan.in_set, plan.strata, np.ones(plan.in_set.size, dtype=bool)).any()
    out = {}
    for metric, v in values.items():
        sub = v[plan.cpgs]
        if not units or not matched:  # no set CpG, or no stratum holds a control: no gap, said as NaN
            out[metric] = (float("nan"), np.full(n, np.nan), 0)
            continue
        sd = float(sub.std())
        gap = float(matched_scores(sub[None, :], plan.in_set, plan.strata)[0][0]) / sd
        draws = resampled_gaps(sub[None, :], units, plan.strata, n, np.random.default_rng(seed))[:, 0] / sd
        out[metric] = (gap, draws, int(sum(u.size for u in units)))
    return out


def _quantile(draws: np.ndarray, q: float) -> float:
    return float(np.nanquantile(draws, q)) if np.isfinite(draws).any() else float("nan")


def _row(analysis, group, matching, reference, metric, result, twin=None) -> dict:
    gap, draws, n_set = result
    row = {
        "analysis": analysis,
        "group": group,
        "matching": matching,
        "reference": reference,
        "metric": metric,
        "n_set": n_set,
        "gap_sd": gap,
        "ci_low": _quantile(draws, 0.025),
        "ci_high": _quantile(draws, 0.975),
        "share_removed": float("nan"),
        "share_ci_low": float("nan"),
        "share_ci_high": float("nan"),
    }
    if twin is not None:
        twin_gap, twin_draws, _ = twin
        with np.errstate(divide="ignore", invalid="ignore"):
            share = 1 - draws / twin_draws
        row |= {
            "share_removed": 1 - gap / twin_gap,
            "share_ci_low": _quantile(share, 0.025),
            "share_ci_high": _quantile(share, 0.975),
        }
    return row


def fixed_expression_gaps(
    values: dict[str, np.ndarray],
    sets: dict[str, tuple[np.ndarray, list[np.ndarray]]],
    coarse: np.ndarray,
    expr_bins: np.ndarray,
    finer: dict[str, np.ndarray],
    pool: np.ndarray,
    n: int,
    seed: int,
) -> list[dict]:
    """Test 2: each set at fixed expression (``coarse`` x ``expr_bins``) and with each ``finer`` label (variability
    quintile, breadth class) added, every finer row paired with its twin on the same set CpGs (twin rows carry
    ``matching == reference``); also expression's own share over ``coarse``, and each label over ``coarse`` alone."""
    from entropy_age.experiments.celltype_variability import _join, paired

    with_expr = _join(coarse, expr_bins)
    pairs = [(FIXED_EXPRESSION, "island x level", with_expr, coarse)]
    for label, bins in finer.items():
        pairs.append((f"{FIXED_EXPRESSION} + {label}", FIXED_EXPRESSION, _join(with_expr, bins), with_expr))
        pairs.append((f"island x level + {label}", "island x level", _join(coarse, bins), coarse))
    rows = []
    for group, (in_set, genes) in sets.items():
        for name, twin_name, strata, twin_strata in pairs:
            plan, twin = paired(name, f"{twin_name} | {name}", group, in_set, pool, strata, twin_strata)
            fine, ref = plan_rows(values, plan, genes, n, seed), plan_rows(values, twin, genes, n, seed)
            for metric in values:
                rows.append(_row("at fixed expression", group, twin.matching, twin.matching, metric, ref[metric]))
                rows.append(_row("at fixed expression", group, name, twin.matching, metric, fine[metric], ref[metric]))
    return rows


def top_decile_gaps(
    values: dict[str, np.ndarray],
    groups: dict[str, np.ndarray],
    gene: list,
    expr_bins: np.ndarray,
    classes: np.ndarray,
    coarse: np.ndarray,
    pool: np.ndarray,
    controls: np.ndarray,
    n: int,
    seed: int,
    top: str = str(BINS),
) -> list[dict]:
    """Test 7: within ``pool``, the CpGs of each group (a mask) at every level, then those whose gene is in the
    ``top`` expression decile, all together and per breadth class, each against island x level look-alikes drawn
    from ``controls`` (CpGs in no gene set, so a shielded set never sits among another scope's controls) less the
    scope itself. Gene resamples draw the expression gene (a CpG without one is its own unit)."""
    from entropy_age.experiments.celltype_variability import Plan

    rows = []
    for group, mask in groups.items():
        scopes = {"every level, every breadth": mask, "top decile, every breadth": mask & (expr_bins == top)}
        scopes |= {f"top decile, breadth {c}": mask & (expr_bins == top) & (classes == c) for c in BREADTH_CLASSES}
        for scope, in_set in scopes.items():
            cpgs = pool & (in_set | controls)
            plan = Plan(scope, "island x level, controls in no set", group, cpgs, in_set[cpgs], coarse[cpgs])
            res = plan_rows(values, plan, units_by_gene(gene, in_set & pool), n, seed)
            ref = "island x level, controls in no set"
            rows += [_row("top expression decile", group, scope, ref, m, r) for m, r in res.items()]
    return rows


def cell_counts(groups: dict[str, np.ndarray], gene: list, expr_bins, classes, pool) -> list[dict]:
    """CpGs and genes of each group in every expression bin x breadth class of the pool."""
    rows = []
    for group, mask in groups.items():
        for b in [NO_PROBE, *map(str, range(1, BINS + 1))]:
            for c in BREADTH_CLASSES:
                sel = np.flatnonzero(mask & pool & (expr_bins == b) & (classes == c))
                found = {gene[i] for i in sel if gene[i] is not None}
                rows.append(
                    {"group": group, "expression_bin": b, "breadth": c, "cpgs": int(sel.size), "genes": len(found)}
                )
    return rows


def run_breadth(ctx: Context) -> list[Path]:
    from entropy_age.experiments import celltype_variability as cv
    from entropy_age.experiments.read_level import GSE as ATLAS_GSE
    from entropy_age.experiments.read_level import INDEX, probe_windows

    paths, scale = ctx.paths, str(ctx.scale.name)
    cell, (methylation, expression) = "CD14+ monocytes", SERIES["CD14+ monocytes"]
    platform = paths.input / "geo" / PLATFORM_DIR / PLATFORM
    folder = paths.input / "geo" / ATLAS_GSE
    needed = [normalized_path(paths, methylation), matrix_path(paths, expression), platform, paths.interim / INDEX]
    needed += [folder / d for d in cv.ATLAS_DIRS]
    missing = [str(p) for p in needed if not p.exists()]
    if missing:
        print(f"mesa_breadth: missing {', '.join(missing)}; nothing run", file=sys.stderr)
        return []
    out = ctx.out_dir("mesa_breadth")
    features, probes, membership = _features(paths, ctx.rng(140_000))
    windows = probe_windows(paths, features)
    samples, names, anchor, _ = cv._atlas(ctx, folder, windows)
    var_all, width = cv.variability(anchor), breadth(anchor)
    cuts = cv.edges(var_all, 5)
    var_of = dict(zip(windows["cpg"].to_list(), var_all.tolist(), strict=True))
    width_of = dict(zip(windows["cpg"].to_list(), width.tolist(), strict=True))

    links = pl.read_parquet(AnnotationLayout(paths).links_450k)
    people = read_people(matrix_path(paths, methylation)).drop_nulls("age")
    probe_ids, titles, table = read_expression(matrix_path(paths, expression))
    column = {t: j for j, t in enumerate(titles)}
    people = people.filter(pl.col("id").is_in(titles))
    ids = people["id"].to_list()
    genes, expr = gene_level(probe_ids, table[:, [column[i] for i in ids]], read_platform(platform))
    gene_mean = dict(zip(genes, np.nanmean(expr, axis=1).tolist(), strict=True))
    x = read_betas(normalized_path(paths, methylation), features, ids)
    ok = ~np.isnan(x).any(axis=0)
    x, feats = x[:, ok], [f for f, k in zip(features, ok, strict=True) if k]
    cov = covariates(people)
    metrics = _lifespan_metrics(Prepared(cell, x, people["age"].to_numpy(), cov, feats, np.array(ids), cov))
    island_of = dict(probes.select("cpg", "cpg_island").iter_rows())
    island = np.array([bool(island_of.get(f, False)) for f in feats])
    level, gene = cpg_expression(feats, links, gene_mean)
    expr_bins = expression_bins(level)
    var = np.array([var_of.get(f, np.nan) for f in feats], dtype=float)
    wide = np.array([width_of.get(f, np.nan) for f in feats], dtype=float)
    classes = breadth_class(wide)
    finite = np.all([np.isfinite(metrics[m].to_numpy()) for m in (*BREADTH_METRICS, "baseline")], axis=0)
    pool = finite & np.isfinite(var) & np.isfinite(wide)
    levels = baseline_strata(metrics["baseline"].to_numpy(), 10).astype(str)
    coarse = np.char.add(np.char.add(island.astype(str), "|"), levels)
    values = {m: metrics[m].to_numpy() for m in BREADTH_METRICS}
    sets = _sets(feats, membership.filter(pl.col("feature").is_in(feats)))
    in_any = np.any([s for s, _ in sets.values()], axis=0)
    print(
        f"mesa_breadth: atlas {samples.height} samples in {len(names)} groups; {len(ids)} people, {len(feats)} CpGs, "
        f"{int(pool.sum())} with a variability and breadth",
        file=sys.stderr,
        flush=True,
    )
    n = N_RESAMPLES[scale]
    finer = {"variability quintile": cv.fixed_bins(var, cuts), "breadth class": classes}
    fixed = fixed_expression_gaps(values, sets, coarse, expr_bins, finer, pool, n, ctx.seed)
    groups = {g: s for g, (s, _) in sets.items() if g != "non_essential"}
    groups |= {"in no set": ~in_any, "any gene": np.ones(len(feats), dtype=bool)}
    top = top_decile_gaps(values, groups, gene, expr_bins, classes, coarse, pool, ~in_any, n, ctx.seed)
    gaps = pl.DataFrame(fixed + top).with_columns(cell=pl.lit(cell))
    write_table(gaps.select("cell", pl.exclude("cell")), out / "gaps")
    write_table(pl.DataFrame(cell_counts(groups, gene, expr_bins, classes, pool)), out / "counts")
    size = {
        "people": len(ids),
        "cpgs": len(feats),
        "cpgs_in_pool": int(pool.sum()),
        "atlas_samples": samples.height,
        "atlas_groups": len(names),
        **{f"pool_breadth_{c}": int((pool & (classes == c)).sum()) for c in BREADTH_CLASSES},
    }
    write_table(pl.DataFrame([size]), out / "sizes")
    return []
