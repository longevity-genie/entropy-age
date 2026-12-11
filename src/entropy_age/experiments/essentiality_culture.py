"""Theory test 3: at a fixed expression decile, does DepMap essentiality lower drift per doubling in culture, does
that difference grow with doublings, and is it absent in arrested arms? (``theory/README.md``, test 3)

Purifying selection among dividing cells (T3) predicts a protection of essential promoters that follows fitness
beyond expression, grows as divisions accumulate and is absent where cells do not divide. Activity- and
replication-coupled maintenance (T1, T2) predict no essentiality effect beyond expression.

Per promoter CpG of a broadly expressed gene (``essentiality_gradient``'s population: one gene per CpG, expressed at
1 TPM or more in at least 50 GTEx tissues, with a DepMap 24Q4 mean gene effect), the rates of binary entropy,
relative entropy to the earliest samples and dispersion are fitted per CpG by least squares with one intercept per
culture unit, and, in a second version, chip intercepts as well (the Sturm chip check: chips are crossed with lines,
``solo_wcgw_culture``); a rate is estimated only where chips leave it 2 % of its precision (``fit_left``). Each
rate is then regressed across CpGs on the gene's DepMap effect, with island status x starting level decile as strata,
then the culture's own expression decile added to the strata, then expression (log2 TPM + 1) and GTEx breadth as
covariates (``essentiality_gradient.slope``). The effect is more negative for more essential genes, so **a
coefficient above 0 means more essential genes drift less**. Rates are in SD of the per-CpG rate of the series' main
fit; intervals resample genes, and separately culture units (lines).

Fits:

- Sturm GSE179847, untreated healthy lines at ambient oxygen (``sturm_expression.control_cultures``), one intercept
  per line and course (lifespan baseline, study parts 3 and 4): per 10 doublings; and a hinge at the median
  doubling, giving the rate before and after it and their difference (growth).
  Expression: same-study RNA (GSE179848) of the untreated healthy cultures at 21 % oxygen.
- Sturm study part 3, three lines at 21 % and 3 % oxygen, contact-inhibited arms beside their dividing sister arms,
  fitted jointly (shared chip intercepts), per 100 days in each arm and the difference. Expression: the mean of the
  part-3 RNA of both arms, so the two arms and their difference are held on the same decile. Two variants: arrested
  samples cut to the days the dividing sisters span, and each arm on its own arm's RNA (the difference row then
  still on the mean). Lines are resampled whole (both oxygen levels and arms).
- Endicott GSE197512, the four fibroblast lines of the baseline series, per 10 doublings and the hinge; and the
  mitomycin-C arms of three lines beside their dividing controls, per 100 days. Endicott has no RNA: the expression
  decile comes from the Sturm fibroblast RNA (a different study; endothelial and smooth-muscle lines in the
  mitomycin arms are matched on fibroblast expression).

``entropy-age figures essentiality_culture`` (needs the SeSAMe rebuilds of GSE179847 and GSE197512, GSE179848's TPM
table, DepMap and GTEx as for ``essentiality_gradient``). Tables in ``data/output/essentiality_culture``.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl

from entropy_age.data import reprocessed
from entropy_age.data.annotation import AnnotationLayout
from entropy_age.data.cohorts import _characteristics
from entropy_age.data.cohorts import layout as cohort_layout
from entropy_age.experiments.brain_replication import complete_matrix
from entropy_age.experiments.common import Context, dummies, write_table
from entropy_age.experiments.essentiality_gradient import (
    BROAD,
    DEPMAP,
    GTEX,
    cpg_entrez,
    depmap_effects,
    gtex_expression,
)
from entropy_age.experiments.mesa_expression import cpg_expression, expression_bins
from entropy_age.experiments.sturm_expression import EXPRESSION, TPM, control_cultures, control_rna, gene_means
from entropy_age.stochasticity import baseline_strata, binary_entropy, relative_entropy

STURM, ENDICOTT = "GSE179847", "GSE197512"
METRICS = ("entropy", "kl", "dispersion")
STEPS = ("island x level", "+ own expression decile", "+ expression and breadth")
N_GENE_BOOT = {"paper": 200, "quick": 20}
N_UNIT_BOOT = {"paper": 200, "quick": 10}
MIN_LEFT = 0.02  # a rate whose regressor keeps under 2 % of its variance within units (and chips) is not estimated
YOUNG = 0.2
MIN_CPGS = 100


# ----------------------------------------------------------------------------- per-CpG rates
def rate_matrix(x: np.ndarray, design: np.ndarray, young: np.ndarray) -> dict[str, np.ndarray]:
    """Per metric, the least-squares coefficients (design columns x CpGs) of every CpG's entropy, relative entropy to
    the mean of the ``young`` rows, and dispersion (absolute residual of the level from the same design, scaled by
    the binomial spread at the CpG's mean level)."""
    pinv = np.linalg.pinv(design)
    level = np.clip(x.mean(axis=0), 0.01, 0.99)
    dispersion = np.abs(x - design @ (pinv @ x)) / np.sqrt(level * (1 - level))
    return {
        "entropy": pinv @ binary_entropy(x),
        "kl": pinv @ relative_entropy(x, x[young].mean(axis=0)),
        "dispersion": pinv @ dispersion,
    }


def contrast_variance(design: np.ndarray, w: np.ndarray) -> float:
    """``w' (D'D)^+ w``: the sampling variance of the contrast ``w`` per unit of residual variance; infinite when ``w``
    is not in the row space of the design (not estimable)."""
    pinv = np.linalg.pinv(design)
    if not np.allclose(w @ pinv @ design, w, atol=1e-8 * max(1.0, float(np.abs(w).max()))):
        return float("inf")
    return float(w @ pinv @ pinv.T @ w)


def full_dummies(labels: np.ndarray) -> np.ndarray:
    """One column per level (no intercept beside them)."""
    return np.column_stack([(labels == level).astype(float) for level in np.unique(labels)])


@dataclass
class Fit:
    """One design: named rate columns (contrasts over design columns) and the nuisance it holds."""

    name: str
    design: np.ndarray
    rates: dict[str, np.ndarray]  # rate name -> weights over design columns
    nuisance_cols: int  # the first ``nuisance_cols`` columns are intercepts (units, then chips)
    unit_cols: int  # the first ``unit_cols`` columns are the unit intercepts


def series_design(units: np.ndarray, t: np.ndarray, chips: np.ndarray | None, hinge: float | None) -> Fit:
    """Per 10 doublings with unit (and chip) intercepts; with ``hinge``, slopes before and after it and the change."""
    nuisance = full_dummies(units) if chips is None else np.column_stack([full_dummies(units), dummies(chips)])
    k = nuisance.shape[1]
    if hinge is None:
        return Fit(
            "per 10 doublings",
            np.column_stack([nuisance, t / 10]),
            {"per 10 doublings": _e(k + 1, k)},
            k,
            len(np.unique(units)),
        )
    design = np.column_stack([nuisance, t / 10, np.maximum(t - hinge, 0) / 10])
    early, change = _e(k + 2, k), _e(k + 2, k + 1)
    rates = {"early, per 10 doublings": early, "late, per 10 doublings": early + change, "late minus early": change}
    return Fit("hinge", design, rates, k, len(np.unique(units)))


def arrest_design(units: np.ndarray, arrested: np.ndarray, days: np.ndarray, chips: np.ndarray | None) -> Fit:
    """Dividing and arrested arms in one fit: unit intercepts (unit = line x oxygen x arm), shared chip intercepts, and
    a slope on days per arm (per 100 days)."""
    nuisance = full_dummies(units) if chips is None else np.column_stack([full_dummies(units), dummies(chips)])
    k = nuisance.shape[1]
    design = np.column_stack([nuisance, days / 100 * ~arrested, days / 100 * arrested])
    dividing, stopped = _e(k + 2, k), _e(k + 2, k + 1)
    rates = {
        "dividing, per 100 days": dividing,
        "arrested, per 100 days": stopped,
        "arrested minus dividing": stopped - dividing,
    }
    return Fit("arrest", design, rates, k, len(np.unique(units)))


def _e(n: int, i: int) -> np.ndarray:
    out = np.zeros(n)
    out[i] = 1.0
    return out


def fit_left(fit: Fit) -> dict[str, float]:
    """Per rate, the support chip intercepts leave it: the variance of the rate's estimate in the design without chips
    over that in the full design (1 without chips; 0 when the rate is not estimable). It does not change when the
    time origin moves, and it judges a contrast as a whole."""
    chips = np.arange(fit.unit_cols, fit.nuisance_cols)
    reduced = np.delete(fit.design, chips, axis=1)
    out = {}
    for rate, w in fit.rates.items():
        full = contrast_variance(fit.design, w)
        if not np.isfinite(full):
            out[rate] = 0.0
            continue
        base = contrast_variance(reduced, np.delete(w, chips))
        out[rate] = float(min(1.0, base / full)) if np.isfinite(base) and full > 0 else 0.0
    return out


# ----------------------------------------------------------------------------- essentiality across CpGs
def factorize(strata: np.ndarray) -> np.ndarray:
    return np.unique(strata, return_inverse=True)[1]


def fe_slope(y: np.ndarray, x: np.ndarray, cov: np.ndarray, codes: np.ndarray) -> float:
    """Coefficient of ``x`` in ``y ~ x + cov`` with ``codes`` as fixed effects (absorbed by demeaning)."""
    m = np.column_stack([y, x, cov]) if cov.size else np.column_stack([y, x])
    n = np.bincount(codes)
    means = np.zeros((n.size, m.shape[1]))
    np.add.at(means, codes, m)
    means /= np.maximum(n, 1)[:, None]
    d = m - means[codes]
    if not np.isfinite(d).all() or (d[:, 1] ** 2).sum() <= 1e-12 * max(1, d.shape[0]):
        return float("nan")  # no within-stratum spread of the effect (or a value missing): not estimable
    coef, *_ = np.linalg.lstsq(d[:, 1:], d[:, 0], rcond=None)
    return float(coef[0])


def gene_boot(y, x, cov, codes, by_gene: list[np.ndarray], n: int, rng: np.random.Generator) -> np.ndarray:
    """Draws of ``fe_slope`` with genes resampled (all CpGs of a drawn gene together)."""
    draws = np.empty(n)
    for b in range(n):
        pick = np.concatenate([by_gene[i] for i in rng.integers(0, len(by_gene), len(by_gene))])
        draws[b] = fe_slope(y[pick], x[pick], cov[pick], codes[pick])
    return draws


def interval(draws: np.ndarray) -> tuple[float, float, float]:
    """2.5 % and 97.5 % quantiles and the two-sided share of draws on the other side of zero; NaN without draws."""
    draws = draws[np.isfinite(draws)]
    if draws.size == 0:
        return float("nan"), float("nan"), float("nan")
    p = float(min(1.0, 2 * min((draws <= 0).mean(), (draws >= 0).mean())))
    return float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975)), p


@dataclass
class Genes:
    """The CpGs of the test with their gene, DepMap effect, GTEx breadth, island status."""

    cpg: list[str]
    entrez: np.ndarray
    effect: np.ndarray
    breadth: np.ndarray
    island: np.ndarray


def tested_genes(paths) -> Genes:
    lay = AnnotationLayout(paths)
    probes = pl.read_parquet(lay.probes_450k).filter(pl.col("promoter") & ~pl.col("chr").is_in(["X", "Y"]))
    hgnc = pl.read_parquet(lay.hgnc)
    g = (
        cpg_entrez(pl.read_parquet(lay.links_450k), hgnc)
        .join(depmap_effects(paths.input / DEPMAP), on="entrez", maintain_order="left")
        .join(gtex_expression(paths.input / GTEX, hgnc, []), on="entrez", maintain_order="left")
        .filter((pl.col("breadth") >= BROAD) & pl.col("effect").is_not_nan())
        .join(probes.select(pl.col("cpg"), "cpg_island"), on="cpg", maintain_order="left")
        .filter(pl.col("cpg_island").is_not_null())
        .sort("cpg")
    )
    return Genes(
        g["cpg"].to_list(),
        g["entrez"].to_numpy(),
        g["effect"].to_numpy().astype(float),
        g["breadth"].to_numpy().astype(float),
        g["cpg_island"].to_numpy().astype(bool),
    )


def essentiality_rows(
    rate: np.ndarray,
    scale: float,
    genes: Genes,
    keep: np.ndarray,
    baseline: np.ndarray,
    expression: np.ndarray,
    n_boot: int,
    rng: np.random.Generator,
) -> list[dict]:
    """Per held step, the coefficient of the rate (in SD units, ``scale``) on the DepMap effect, with gene intervals;
    NaN (unknown) when too few CpGs, no finite scale or no spread of the effect leave nothing to estimate."""
    keep = keep & np.isfinite(rate) & np.isfinite(expression)
    if keep.sum() < MIN_CPGS or not (np.isfinite(scale) and scale > 0):
        nan = float("nan")
        return [{"held": step, "coef": nan, "gene_low": nan, "gene_high": nan, "p_genes": nan} for step in STEPS]
    y = rate[keep] / scale
    effect, entrez, expr = genes.effect[keep], genes.entrez[keep], expression[keep]
    base = np.char.add(genes.island[keep].astype(str), baseline_strata(baseline[keep], 10).astype(str))
    with_decile = np.char.add(np.char.add(base, "|"), expression_bins(expr))
    codes = {STEPS[0]: factorize(base), STEPS[1]: factorize(with_decile), STEPS[2]: factorize(with_decile)}
    none = np.empty((y.size, 0))
    cov = {STEPS[0]: none, STEPS[1]: none, STEPS[2]: np.column_stack([expr, genes.breadth[keep]])}
    _, inverse = np.unique(entrez, return_inverse=True)
    order = np.argsort(inverse, kind="stable")
    by_gene = np.split(order, np.flatnonzero(np.diff(inverse[order])) + 1)
    rows = []
    for step in STEPS:
        est = fe_slope(y, effect, cov[step], codes[step])
        low, high, p = interval(gene_boot(y, effect, cov[step], codes[step], by_gene, n_boot, rng))
        rows.append({"held": step, "coef": est, "gene_low": low, "gene_high": high, "p_genes": p})
    return rows


# ----------------------------------------------------------------------------- one series
@dataclass
class Series:
    label: str
    x: np.ndarray  # samples x CpGs (the tested CpGs measured in every sample)
    keep: np.ndarray  # tested CpGs kept (measured everywhere)
    samples: pl.DataFrame  # unit, t, chip, (arrested)
    kind: str  # "doublings" or "arrest"
    expression: dict[str, np.ndarray]  # rate name (or "default") -> per tested CpG log2 TPM + 1


def run_series(s: Series, genes: Genes, ctx: Context, stream: int) -> tuple[list[dict], list[dict], list[dict]]:
    """Essentiality rows, drift rows and design rows of one series, plain and with chip intercepts."""
    scale_name = str(ctx.scale.name)
    units = s.samples["unit"].to_numpy()
    t = s.samples["t"].to_numpy().astype(float)
    chips = s.samples["chip"].to_numpy()
    young = t <= np.quantile(t, YOUNG)
    baseline = np.full(len(genes.cpg), np.nan)
    baseline[s.keep] = s.x[young].mean(axis=0)
    rows, drift, design_rows = [], [], []
    scales: dict[str, float] = {}
    for chip in (False, True):
        fits = (
            [
                series_design(units, t, chips if chip else None, None),
                series_design(units, t, chips if chip else None, float(np.median(t))),
            ]
            if s.kind == "doublings"
            else [arrest_design(units, s.samples["arrested"].to_numpy(), t, chips if chip else None)]
        )
        for fit in fits:
            left = fit_left(fit)
            coefs = rate_matrix(s.x, fit.design, young)
            for rate, w in fit.rates.items():
                design_rows.append(
                    {
                        "series": s.label,
                        "chip": chip,
                        "fit": fit.name,
                        "rate": rate,
                        "support": left[rate],
                        "samples": int(t.size),
                        "units": int(np.unique(units).size),
                        "chips": int(np.unique(chips).size),
                        "cpgs": int(s.keep.sum()),
                    }
                )
                if left[rate] < MIN_LEFT:
                    continue
                expr = s.expression.get(rate, s.expression["default"])
                ok = s.keep & np.isfinite(expr)
                for metric in METRICS:
                    full = np.full(len(genes.cpg), np.nan)
                    full[s.keep] = w @ coefs[metric]
                    scale = scales.setdefault(metric, float(np.nanstd(full)))  # first fit (plain, main) sets the unit
                    drift.append(
                        {
                            "series": s.label,
                            "chip": chip,
                            "fit": fit.name,
                            "rate": rate,
                            "metric": metric,
                            "mean_rate_sd": float(np.nanmean(full) / scale),
                            "mean_rate_raw": float(np.nanmean(full)),
                        }
                    )
                    rng = ctx.rng(stream + 97 * METRICS.index(metric) + 7 * int(chip))
                    for r in essentiality_rows(full, scale, genes, ok, baseline, expr, N_GENE_BOOT[scale_name], rng):
                        rows.append(
                            {
                                "series": s.label,
                                "chip": chip,
                                "fit": fit.name,
                                "rate": rate,
                                "metric": metric,
                                **r,
                                "cpgs": int(ok.sum()),
                                "genes": int(np.unique(genes.entrez[ok]).size),
                            }
                        )
    return rows, drift, design_rows


def unit_boot(s: Series, genes: Genes, ctx: Context, stream: int, scales: dict[str, float]) -> list[dict]:
    """Lines resampled with replacement (each drawn unit's samples, with its own intercept): intervals of the
    expression-held coefficient (step 2) for every rate, plain fits only."""
    rng = ctx.rng(stream)
    units_all = s.samples["unit"].to_numpy()
    group = s.samples["group"].to_numpy()  # what is resampled together (a line; in arrest a line x oxygen pair)
    levels = np.unique(group)
    t_all = s.samples["t"].to_numpy().astype(float)
    hinge = float(np.median(t_all))
    draws: dict[tuple[str, str], list[float]] = {}
    for _ in range(N_UNIT_BOOT[str(ctx.scale.name)]):
        picked = rng.choice(levels, levels.size)
        rows, labels = [], []
        for j, g in enumerate(picked):
            idx = np.flatnonzero(group == g)
            rows.append(idx)
            labels.append(np.char.add(units_all[idx].astype(str), f"#{j}"))
        rows_i, units = np.concatenate(rows), np.concatenate(labels)
        x, t = s.x[rows_i], t_all[rows_i]
        young = t <= np.quantile(t, YOUNG)
        if s.kind == "doublings":
            fits = [series_design(units, t, None, None), series_design(units, t, None, hinge)]
        else:
            fits = [arrest_design(units, s.samples["arrested"].to_numpy()[rows_i], t, None)]
        baseline = np.full(len(genes.cpg), np.nan)
        baseline[s.keep] = x[young].mean(axis=0)
        for fit in fits:
            left = fit_left(fit)
            coefs = rate_matrix(x, fit.design, young)
            for rate, w in fit.rates.items():
                expr = s.expression.get(rate, s.expression["default"])
                ok = s.keep & np.isfinite(expr)
                for metric in METRICS:
                    value = float("nan")
                    if left[rate] >= MIN_LEFT:
                        full = np.full(len(genes.cpg), np.nan)
                        full[s.keep] = w @ coefs[metric]
                        value = essentiality_point(full / scales[metric], genes, ok, baseline, expr)
                    draws.setdefault((rate, metric), []).append(value)
    out = []
    for (rate, metric), d in draws.items():
        arr = np.array(d)
        low, high, p = interval(arr)
        out.append(
            {
                "series": s.label,
                "rate": rate,
                "metric": metric,
                "held": STEPS[1],
                "unit_low": low,
                "unit_high": high,
                "p_units": p,
                "draws_used": int(np.isfinite(arr).sum()),
                "draws": arr.size,
            }
        )
    return out


def essentiality_point(y_full: np.ndarray, genes: Genes, keep: np.ndarray, baseline: np.ndarray, expr: np.ndarray):
    """Step-2 coefficient (island x level x own expression decile as strata), no interval."""
    base = np.char.add(genes.island[keep].astype(str), baseline_strata(baseline[keep], 10).astype(str))
    codes = factorize(np.char.add(np.char.add(base, "|"), expression_bins(expr[keep])))
    return fe_slope(y_full[keep], genes.effect[keep], np.empty((int(keep.sum()), 0)), codes)


def decile_rows(s: Series, genes: Genes, label_rate: str, rate: np.ndarray, baseline, expr) -> list[dict]:
    """Mean residual (after island x level x own expression decile) per DepMap-effect decile, in SD of the rate."""
    keep = s.keep & np.isfinite(expr) & np.isfinite(rate)
    base = np.char.add(genes.island[keep].astype(str), baseline_strata(baseline[keep], 10).astype(str))
    codes = factorize(np.char.add(np.char.add(base, "|"), expression_bins(expr[keep])))
    y = rate[keep] / np.nanstd(rate)
    n = np.bincount(codes)
    resid = y - (np.bincount(codes, y) / n)[codes]
    effect = genes.effect[keep]
    dec = np.searchsorted(np.quantile(effect, np.linspace(0, 1, 11)[1:-1]), effect)
    return [
        {
            "series": s.label,
            "rate": label_rate,
            "decile": int(d) + 1,
            "effect_median": float(np.median(effect[dec == d])),
            "residual_sd": float(resid[dec == d].mean()),
            "cpgs": int((dec == d).sum()),
        }
        for d in range(10)
    ]


# ----------------------------------------------------------------------------- inputs
def _chip_of(paths, gse: str) -> dict[str, str]:
    qc = reprocessed.read_qc(paths, gse).filter(pl.col("passed"))
    return dict(qc.select("sample", pl.col("chip").cast(pl.String)).iter_rows())


def _matrix(paths, gse: str, samples: list[str], genes: Genes) -> tuple[np.ndarray, np.ndarray]:
    betas = reprocessed.by_accession(paths, gse, {x: x for x in samples})
    x, feats = complete_matrix(betas, genes.cpg, samples)
    kept = set(feats)
    return x, np.array([c in kept for c in genes.cpg])


def _expression(paths, genes: Genes, rna_ids: list[str]) -> np.ndarray:
    rna_dir = paths.input / "geo" / EXPRESSION
    mean = gene_means(rna_dir / TPM, rna_ids)
    level, _ = cpg_expression(genes.cpg, pl.read_parquet(AnnotationLayout(paths).links_450k), mean)
    return level


def arrest_rna(chars: pl.DataFrame, treatment: str) -> list[str]:
    """RNA sample numbers of study part 3, healthy lines, one treatment (``Control`` or ``Contact_Inhibition``)."""
    keep = chars.filter(
        (pl.col("study_part") == "3") & (pl.col("treatments") == treatment) & (pl.col("clinical_condition") == "Normal")
    )
    return keep["rnaseq_sampleid"].to_list()


def sturm_arrest_samples(samples: pl.DataFrame) -> pl.DataFrame:
    """Study part 3: contact-inhibited arms and their dividing control sisters, lines that have both."""
    s = samples.filter(
        (pl.col("subexperiment") == "Study part 3")
        & pl.col("agent").is_in(["control", "Contact_Inhibition"])
        & pl.col("donor").str.starts_with("HC")
        & pl.col("days").is_not_null()
    )
    both = s.group_by("donor", "oxygen").agg(pl.col("agent").n_unique().alias("arms")).filter(pl.col("arms") == 2)
    s = s.join(both.select("donor", "oxygen"), on=["donor", "oxygen"], how="semi")
    return s.with_columns(
        arrested=pl.col("agent") == "Contact_Inhibition",
        group=pl.col("donor"),  # resampled whole: both oxygen levels and both arms of a line
        unit=pl.col("donor") + "|" + pl.col("oxygen") + "|" + pl.col("agent"),
        t=pl.col("days"),
    ).sort("unit", "t", "sample")


def shared_window(frame: pl.DataFrame) -> pl.DataFrame:
    """Arrested samples cut to the days the dividing sisters span (Sturm's controls end near day 70, the
    contact-inhibited arms run to day 142), so the two arms' rates cover the same time."""
    last = frame.filter(~pl.col("arrested"))["t"].max()
    return frame.filter(~pl.col("arrested") | (pl.col("t") <= last))


def endicott_mmc_samples(samples: pl.DataFrame) -> pl.DataFrame:
    """Mitomycin-C arrest: MMC arms and their dividing controls (the pre-split sample left out)."""
    s = samples.filter((pl.col("subexperiment") == "Growth arrest: MMC") & pl.col("agent").is_in(["control", "MMC"]))
    return s.with_columns(
        arrested=pl.col("agent") == "MMC",
        group=pl.col("donor"),
        unit=pl.col("donor") + "|" + pl.col("agent"),
        t=pl.col("days"),
    ).sort("unit", "t", "sample")


def endicott_dividing(samples: pl.DataFrame) -> pl.DataFrame:
    """Baseline profiling of the fibroblast lines (expression proxy from Sturm fibroblasts fits these only)."""
    s = samples.filter(
        (pl.col("subexperiment") == "Baseline profiling")
        & pl.col("donor").str.contains("fibroblast")
        & pl.col("doublings").is_not_null()
    )
    return s.with_columns(group=pl.col("donor"), unit=pl.col("donor"), t=pl.col("doublings")).sort("unit", "t")


def _with_chip(frame: pl.DataFrame, chip_of: dict[str, str]) -> pl.DataFrame:
    frame = frame.filter(pl.col("sample").is_in(list(chip_of)))
    return frame.with_columns(chip=pl.col("sample").replace_strict(chip_of, default=None))


def run(ctx: Context) -> list[Path]:
    paths = ctx.paths
    need = [paths.input / DEPMAP, paths.input / GTEX, paths.input / "geo" / EXPRESSION / TPM]
    missing = [str(p) for p in need if not p.exists()]
    missing += [g for g in (STURM, ENDICOTT) if not reprocessed.available(paths, g)]
    if missing:
        print(f"essentiality_culture: inputs missing ({', '.join(missing)}); nothing run", file=sys.stderr)
        return []
    out = ctx.out_dir("essentiality_culture")
    genes = tested_genes(paths)
    print(f"essentiality_culture: {len(genes.cpg)} CpGs of {np.unique(genes.entrez).size} broad genes", file=sys.stderr)
    chars = _characteristics(paths.input / "geo" / EXPRESSION / f"{EXPRESSION}_series_matrix.txt.gz")
    control_expr = _expression(paths, genes, control_rna(chars))
    divide_expr = _expression(paths, genes, arrest_rna(chars, "Control"))
    arrest_expr = _expression(paths, genes, arrest_rna(chars, "Contact_Inhibition"))
    mean_expr = (divide_expr + arrest_expr) / 2

    sturm_samples = pl.read_parquet(cohort_layout("sturm", paths).samples)
    endicott_samples = pl.read_parquet(cohort_layout("endicott", paths).samples)
    chips_s, chips_e = _chip_of(paths, STURM), _chip_of(paths, ENDICOTT)
    frames = {
        "Sturm dividing": (
            STURM,
            _with_chip(control_cultures(sturm_samples), chips_s).with_columns(
                group=pl.col("donor"), unit=pl.col("donor") + "|" + pl.col("subexperiment"), t=pl.col("doublings")
            ),
            "doublings",
            {"default": control_expr},
        ),
        "Sturm contact inhibition": (
            STURM,
            _with_chip(sturm_arrest_samples(sturm_samples), chips_s),
            "arrest",
            {"default": mean_expr},
        ),
        "Sturm contact inhibition, shared window": (
            STURM,
            shared_window(_with_chip(sturm_arrest_samples(sturm_samples), chips_s)),
            "arrest",
            {"default": mean_expr},
        ),
        "Sturm contact inhibition, own-arm expression": (
            STURM,
            _with_chip(sturm_arrest_samples(sturm_samples), chips_s),
            "arrest",
            {"default": mean_expr, "dividing, per 100 days": divide_expr, "arrested, per 100 days": arrest_expr},
        ),
        "Endicott fibroblasts dividing": (
            ENDICOTT,
            _with_chip(endicott_dividing(endicott_samples), chips_e),
            "doublings",
            {"default": control_expr},
        ),
        "Endicott mitomycin C": (
            ENDICOTT,
            _with_chip(endicott_mmc_samples(endicott_samples), chips_e),
            "arrest",
            {"default": control_expr},
        ),
    }
    rows, drift, design, units, deciles, sizes = [], [], [], [], [], []
    for i, (label, (gse, frame, kind, expression)) in enumerate(frames.items()):
        x, keep = _matrix(paths, gse, frame["sample"].to_list(), genes)
        s = Series(label, x, keep, frame, kind, expression)
        r, d, des = run_series(s, genes, ctx, 300_000 + 1000 * i)
        rows += r
        drift += d
        design += des
        scales = {}
        main_rate = "per 10 doublings" if kind == "doublings" else "dividing, per 100 days"
        young = frame["t"].to_numpy() <= np.quantile(frame["t"].to_numpy(), YOUNG)
        baseline = np.full(len(genes.cpg), np.nan)
        baseline[keep] = x[young].mean(axis=0)
        main = (
            series_design(frame["unit"].to_numpy(), frame["t"].to_numpy().astype(float), None, None)
            if (kind == "doublings")
            else arrest_design(
                frame["unit"].to_numpy(), frame["arrested"].to_numpy(), frame["t"].to_numpy().astype(float), None
            )
        )
        coefs = rate_matrix(x, main.design, young)
        for metric in METRICS:
            full = np.full(len(genes.cpg), np.nan)
            full[keep] = main.rates[main_rate] @ coefs[metric]
            scales[metric] = float(np.nanstd(full))
            if metric == "entropy":
                for rate, w in main.rates.items():
                    rr = np.full(len(genes.cpg), np.nan)
                    rr[keep] = w @ coefs[metric]
                    expr = expression.get(rate, expression["default"])
                    deciles += decile_rows(s, genes, rate, rr, baseline, expr)
        units += unit_boot(s, genes, ctx, 400_000 + 1000 * i, scales)
        sizes.append(
            {
                "series": label,
                "samples": frame.height,
                "units": frame["unit"].n_unique(),
                "lines": frame["group"].n_unique(),
                "chips": frame["chip"].n_unique(),
                "t_min": float(frame["t"].min()),
                "t_max": float(frame["t"].max()),
                "cpgs": int(keep.sum()),
            }
        )
        print(
            f"essentiality_culture: {label} done ({frame.height} samples, {int(keep.sum())} CpGs)",
            file=sys.stderr,
            flush=True,
        )
    table = pl.DataFrame(rows).join(
        pl.DataFrame(units).filter(pl.col("held") == STEPS[1]).drop("held").with_columns(chip=pl.lit(False)),
        on=["series", "chip", "rate", "metric"],
        how="left",
        maintain_order="left",
    )
    table = table.with_columns(
        [
            pl.when(pl.col("held") == STEPS[1]).then(pl.col(c)).otherwise(None).alias(c)
            for c in ("unit_low", "unit_high", "p_units", "draws_used", "draws")
        ]
    )
    write_table(table, out / "essentiality")
    write_table(pl.DataFrame(drift), out / "drift")
    write_table(pl.DataFrame(design), out / "design")
    write_table(pl.DataFrame(deciles), out / "deciles")
    write_table(pl.DataFrame(sizes), out / "sizes")
    return []
