"""Prediction 2 along a turnover gradient, and lifespan interventions, in the same mice (GSE279437).

Huang et al. profiled 11 tissues of the same male mice on the mammalian methylation array: young
and aged controls, and aged mice treated with exenatide (a GLP-1 receptor agonist) or rapamycin.
If selection among cells protects essential genes from entropy, the protection should grow with
cell turnover: largest in white blood cells, colon and spleen, smaller in liver, kidney and
adipose, smallest in muscle, heart and brain. Chromatin protection alone predicts no such order.

Measures, all on promoter CpGs of autosomes, each set against background CpGs of the same CpG-island
status and young-control level decile (``compare_groups``), in SD of the metric:

* **aging drift** - aged minus young controls (``drift_metrics`` with a 0/1 age): entropy gain,
  change in spread, and absolute change of the mean;
* **dispersion among aged mice** - how far aged animals differ from each other, with treatment
  groups as covariates (the Lunnon measure, here with an independent young baseline);
* **per-group dispersion** for the interventions. Selection predicts that slowing proliferation
  (rapamycin) weakens the protection in renewing tissue. With 5 rapamycin mice this is exploratory.

GEO gives young/aged labels but no numeric ages, so there are no age slopes. Animals are resampled
within their treatment group for the bootstrap, the same animals in every tissue.

**Chips (audit 2026-11-18).** Aged and young controls were often hybridised on different arrays: in spleen and
adipose no chip holds both, in colon and kidney one does (``chip_overlap``: animals, shared chips and positions,
and how much of the age indicator chip or position explains). ``aging`` is the original, unadjusted contrast.
``aging, within chip`` keeps the controls on chips that hold both ages and adds chip intercepts; it exists only
where at least 2 aged and 2 young controls share chips, so its class contrasts compare fewer tissues (spleen
drops out of the renewing class). ``aging, same tissues`` is the unadjusted contrast on exactly those tissues, so
the change from adjusting for chip and the change from dropping tissues can be told apart. A resample in which a
tissue's shared chips lose an age group leaves that tissue out of that resample.
"""

from __future__ import annotations

import os
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl
from scipy.stats import false_discovery_control

from entropy_age import plots
from entropy_age.data.cohorts import layout as cohort_layout
from entropy_age.data.matrix import FeatureMatrix
from entropy_age.data.mouse import MouseAnnotationLayout, mouse_membership
from entropy_age.experiments.common import Context, dummies, rescale, write_table
from entropy_age.experiments.tissue_contrast import _STATE, SET_LABELS, SETS, _interval, _matched_sd, _run_parallel
from entropy_age.stochasticity import baseline_strata, dispersion_levels, drift_metrics

#: tissue -> turnover class, in plotting order
TURNOVER: dict[str, str] = {
    "white blood cells": "renewing",
    "colon": "renewing",
    "spleen": "renewing",
    "liver": "slow",
    "kidney": "slow",
    "adipose": "slow",
    "skeletal muscle": "post-mitotic",
    "heart": "post-mitotic",
    "frontal cortex": "post-mitotic",
    "hippocampus": "post-mitotic",
    "hypothalamus": "post-mitotic",
}
CLASSES = ("renewing", "slow", "post-mitotic")
AGING_METRICS = ("entropy_slope", "dispersion_slope", "abs_slope", "kl_slope")
#: within chip, when every chip is one aged-young pair (``paired_only``): dispersion is not identifiable
PAIRED_METRICS = tuple(m for m in AGING_METRICS if m != "dispersion_slope")
INTERVENTION_GROUPS = ("Aged_ctrl", "Aged_exenatide", "Aged_rapamycin")
MIN_GROUP = 4  # fewer animals than this give no per-group dispersion
BACKGROUND = 60_000
MAX_MISSING = 0.05


@dataclass(frozen=True, slots=True)
class MouseTissue:
    name: str
    x: np.ndarray
    groups: np.ndarray  # treatment group per row, e.g. "Aged_rapamycin"
    donors: np.ndarray
    features: list[str]
    chips: np.ndarray | None = None  # physical array per row (audit 2026-11-18)
    positions: np.ndarray | None = None  # array position (RxxCxx) per row


# ----------------------------------------------------------------------------- inputs
def _features(paths, rng: np.random.Generator) -> tuple[list[str], pl.DataFrame, pl.DataFrame]:
    lay = MouseAnnotationLayout(paths)
    probes = pl.read_parquet(lay.probes).filter(pl.col("promoter") & ~pl.col("chr").is_in(["X", "Y", "MT"]))
    membership = mouse_membership(probes, pl.read_parquet(lay.gene_sets)).filter(pl.col("group").is_in(SETS))
    members = set(membership["feature"].to_list())
    rest = sorted(set(probes["cpg"].to_list()) - members)
    background = sorted(rng.choice(rest, size=min(BACKGROUND, len(rest)), replace=False).tolist())
    return sorted(members | set(background)), probes, membership


def _tissues(paths, features: list[str]) -> dict[str, MouseTissue]:
    lay = cohort_layout("huang", paths)
    samples = pl.read_parquet(lay.samples)
    frame = pl.scan_parquet(lay.betas).filter(pl.col("cpg").is_in(features)).collect()
    samples = samples.filter(pl.col("sample").is_in(frame.columns))  # rebuilt betas lack arrays that failed QC
    out = {}
    for tissue in TURNOVER:
        s = samples.filter(pl.col("tissue") == tissue).sort("group", "donor")
        if s.height == 0:
            continue
        m = FeatureMatrix.from_frame(
            frame.select("cpg", *s["sample"].to_list()),
            feature_col="cpg",
            samples=s["sample"].to_list(),
            max_missing=MAX_MISSING,
        )
        names = s["sample"].str.split("_")
        out[tissue] = MouseTissue(
            tissue,
            m.values,
            s["group"].to_numpy(),
            s["donor"].to_numpy(),
            m.features,
            names.list.get(0).to_numpy(),
            names.list.get(1, null_on_oob=True).fill_null("").to_numpy(),
        )
    return out


# ----------------------------------------------------------------------------- metrics
def _strata(metrics: pl.DataFrame, probes: pl.DataFrame, baseline: np.ndarray) -> pl.DataFrame:
    """Replace ``baseline`` by the young-control mean and add the island x decile stratum."""
    metrics = metrics.with_columns(baseline=pl.Series(baseline))
    metrics = metrics.join(
        probes.select(pl.col("cpg").alias("feature"), "cpg_island"), on="feature", how="left", maintain_order="left"
    )
    decile = baseline_strata(baseline, 10)
    return metrics.with_columns(stratum=pl.format("{}|{}", pl.col("cpg_island").fill_null(False), pl.Series(decile)))


def tissue_measures(t: MouseTissue, rows: np.ndarray, probes: pl.DataFrame) -> dict[str, tuple[pl.DataFrame, tuple]]:
    """Every measure of one tissue on the animals in ``rows``: name -> (metrics, metric columns)."""
    x, g = t.x[rows], t.groups[rows]
    young = g == "Young_ctrl"
    if not young.any():
        return {}
    ref = x[young].mean(axis=0)
    out: dict[str, tuple[pl.DataFrame, tuple]] = {}
    pair = young | (g == "Aged_ctrl")
    if (g == "Aged_ctrl").sum() >= 2 and young.sum() >= 2:
        aged = (g[pair] == "Aged_ctrl").astype(float)
        drift = drift_metrics(x[pair], aged, t.features, spearman=False)
        out["aging"] = (_strata(drift, probes, ref), AGING_METRICS)
        within = _within_chip(t, rows, pair, probes, ref)
        if within is not None:
            out["aging, within chip"] = within
            out["aging, same tissues"] = out["aging"]  # unadjusted, on the tissues the within-chip one keeps
    old = np.array([s.startswith("Aged") for s in g])
    if old.sum() > 4:
        cov = dummies(g[old])
        disp = dispersion_levels(x[old], t.features, covariates=cov if cov.shape[1] else None)
        out["aged dispersion"] = (_strata(disp, probes, ref), ("dispersion",))
    for group in INTERVENTION_GROUPS:
        sel = g == group
        if sel.sum() >= MIN_GROUP:
            out[f"dispersion {group}"] = (_strata(dispersion_levels(x[sel], t.features), probes, ref), ("dispersion",))
    return out


def shared_chips(chips: np.ndarray, aged: np.ndarray) -> np.ndarray:
    """Chips holding both aged and young controls: the only ones where age is not confounded with chip."""
    return np.array([c for c in np.unique(chips) if aged[chips == c].any() and (~aged[chips == c]).any()])


def _within_chip(t: MouseTissue, rows: np.ndarray, pair: np.ndarray, probes, ref):
    """The aging contrast within chips: controls on shared chips only, chip intercepts as covariates; None where
    fewer than 2 aged and 2 young controls sit on shared chips (not identifiable)."""
    if t.chips is None:
        return None
    chips = t.chips[rows][pair]
    aged = t.groups[rows][pair] == "Aged_ctrl"
    keep = np.isin(chips, shared_chips(chips, aged))
    if aged[keep].sum() < 2 or (~aged[keep]).sum() < 2:
        return None
    cov = dummies(chips[keep])
    drift = drift_metrics(
        t.x[rows][pair][keep],
        aged[keep].astype(float),
        t.features,
        covariates=cov if cov.shape[1] else None,
        spearman=False,
    )
    # decided on the tissue's full design, so a bootstrap draw keeps the point estimate's metrics
    sel = np.isin(t.groups, ["Aged_ctrl", "Young_ctrl"])
    full_aged = t.groups[sel] == "Aged_ctrl"
    full_keep = np.isin(t.chips[sel], shared_chips(t.chips[sel], full_aged))
    metrics = PAIRED_METRICS if paired_only(t.chips[sel][full_keep], full_aged[full_keep]) else AGING_METRICS
    return _strata(drift, probes, ref), metrics


def paired_only(chips: np.ndarray, aged: np.ndarray) -> bool:
    """True when every chip holds exactly one aged and one young animal. With chip intercepts the two residuals of a
    chip are then equal in size, so the dispersion slope is 0 by construction (R92: hypothalamus, sd 6e-16)."""
    return all((aged[chips == c].sum(), (~aged[chips == c]).sum()) == (1, 1) for c in np.unique(chips))


def chip_overlap(t: MouseTissue) -> dict:
    """Per tissue: aged and young controls (animals), chips and positions they share, and how much of the age
    indicator's variance chip or position explains (1 = fully confounded)."""
    sel = np.isin(t.groups, ["Aged_ctrl", "Young_ctrl"])
    aged = t.groups[sel] == "Aged_ctrl"
    row = {"tissue": t.name, "turnover": TURNOVER[t.name], "aged": int(aged.sum()), "young": int((~aged).sum())}
    row["aged_animals"] = int(np.unique(t.donors[sel][aged]).size)
    row["young_animals"] = int(np.unique(t.donors[sel][~aged]).size)
    for name, v in (("chips", t.chips), ("positions", t.positions)):
        if v is None:
            continue
        v = v[sel]
        shared = shared_chips(v, aged)
        y = aged.astype(float)
        resid = y.copy()
        for k in np.unique(v):
            resid[v == k] -= y[v == k].mean()
        row[name] = int(np.unique(v).size)
        row[f"shared_{name}"] = int(shared.size)
        row[f"r2_age_on_{name}"] = float(1 - (resid @ resid) / ((y - y.mean()) @ (y - y.mean())))
        if name == "chips":
            on = np.isin(v, shared)
            row["aged_on_shared_chips"] = int((on & aged).sum())
            row["young_on_shared_chips"] = int((on & ~aged).sum())
    return row


def _rows(t: MouseTissue, measure: str, metrics: pl.DataFrame, names, membership, permutations: int, seed: int):
    table = _matched_sd(metrics, membership, names, permutations, seed)
    return table.with_columns(tissue=pl.lit(t.name), turnover=pl.lit(TURNOVER[t.name]), measure=pl.lit(measure))


# ----------------------------------------------------------------------------- bootstrap
def _boot(seed: int) -> list[dict]:
    """One resample; ``_run_parallel`` installs the state into ``tissue_contrast._STATE``."""
    state = _STATE
    tissues, probes, membership, animals = state["tissues"], state["probes"], state["membership"], state["animals"]
    rng = np.random.default_rng(seed)
    picked = np.concatenate(
        [rng.choice(group, size=group.size, replace=True) for group in animals.values()]  # within treatment group
    )
    out = []
    for t in tissues.values():
        index: dict[str, int] = {d: i for i, d in enumerate(t.donors)}
        rows = np.array([index[d] for d in picked if d in index])
        for measure, (metrics, names) in tissue_measures(t, rows, probes).items():
            table = _rows(t, measure, metrics, names, membership, 0, seed)
            out += [
                {"boot": seed, **r}
                for r in table.select("tissue", "measure", "metric", "group", "matched_diff").to_dicts()
            ]
    return out


# ----------------------------------------------------------------------------- run
def run(ctx: Context) -> list[Path]:
    lay = cohort_layout("huang", ctx.paths)
    needed = [lay.betas, lay.samples, MouseAnnotationLayout(ctx.paths).probes]
    missing = [str(p) for p in needed if not p.exists()]
    if missing:
        print(
            f"mouse: inputs missing ({', '.join(missing)}); run `entropy-age fetch annotation`, "
            "`entropy-age fetch mouse-annotation` and `entropy-age fetch cohort huang` first. Nothing was run.",
            file=sys.stderr,
        )
        return []
    plots.apply_style()
    out = ctx.out_dir("mouse_tissues")
    workers = int(os.environ.get("ENTROPY_AGE_WORKERS", "1"))
    default = 200 if ctx.scale.name == "paper" else 100
    n_boot = int(os.environ.get("ENTROPY_AGE_BOOT", default))
    if n_boot != default:
        print(f"mouse: ENTROPY_AGE_BOOT={n_boot} replaces the default {default} resamples", file=sys.stderr)

    features, probes, membership = _features(ctx.paths, ctx.rng(130_000))
    tissues = _tissues(ctx.paths, features)
    write_table(
        pl.DataFrame(
            [
                {"tissue": t.name, "turnover": TURNOVER[t.name], "cpgs": len(t.features)}
                | {g: int((t.groups == g).sum()) for g in sorted(set(t.groups.tolist()))}
                for t in tissues.values()
            ],
            infer_schema_length=None,
        ).fill_null(0),
        out / "tissues",
    )
    write_table(
        membership.group_by("group", maintain_order=True).agg(
            pl.len().alias("cpgs"), pl.col("gene").n_unique().alias("genes")
        ),
        out / "set_sizes",
    )
    write_table(pl.DataFrame([chip_overlap(t) for t in tissues.values()]), out / "chip_overlap")

    point = []
    for t in tissues.values():
        for measure, (metrics, names) in tissue_measures(t, np.arange(t.x.shape[0]), probes).items():
            point.append(_rows(t, measure, metrics, names, membership, 1000, 3))
    point = pl.concat(point, how="diagonal")
    point = point.with_columns(p_bh=pl.Series(false_discovery_control(point["p_permutation"].to_numpy(), method="bh")))
    write_table(point, out / "point_estimates")

    groups: dict[str, set[str]] = {}
    for t in tissues.values():
        for donor, group in zip(t.donors.tolist(), t.groups.tolist(), strict=True):
            groups.setdefault(group, set()).add(donor)
    animals = {g: np.array(sorted(d)) for g, d in sorted(groups.items())}
    state = {"tissues": tissues, "probes": probes, "membership": membership, "animals": animals}
    boot = pl.DataFrame(_run_parallel(_boot, [5000 + b for b in range(n_boot)], workers, state))
    # A resample can make a within-chip contrast identifiable in a tissue where the full sample has none: such rows
    # measure nothing the point estimate has and are left out (2026-11-18, R92's first run).
    keys = ["tissue", "measure", "metric"]
    boot = boot.join(point.select(keys).unique(), on=keys, how="semi", maintain_order="left")
    boot = rescale(boot, point, keys)
    boot.write_parquet(out / "bootstrap.parquet")

    summary = summarise(point, boot)
    write_table(summary, out / "contrasts")
    return [_figure(ctx, point, boot, summary)]


def _mean_by_class(frame: pl.DataFrame, value: str) -> pl.DataFrame:
    return frame.group_by("boot", "measure", "metric", "group", "turnover", maintain_order=True).agg(
        pl.col(value).mean()
    )


def summarise(point: pl.DataFrame, boot: pl.DataFrame) -> pl.DataFrame:
    """Turnover-class contrasts and intervention effects, each with a bootstrap interval.

    * ``renewing - post-mitotic`` and ``slow - post-mitotic``: the class means of a set's matched
      difference (negative = more protection in the faster-renewing class);
    * ``<treatment> - Aged_ctrl``: the change of a set's matched dispersion difference under the
      treatment, per turnover class (positive for an essential set = weaker protection).
    """
    with_class = boot.with_columns(turnover=pl.col("tissue").replace_strict(TURNOVER))
    by_class = _mean_by_class(with_class, "matched_diff_sd")
    rows = []
    for (measure, metric, group), sel in by_class.group_by("measure", "metric", "group", maintain_order=True):
        if measure.startswith("dispersion Aged_"):
            continue
        wide = sel.pivot(on="turnover", index="boot", values="matched_diff_sd")
        for faster in ("renewing", "slow"):
            if faster not in wide.columns or "post-mitotic" not in wide.columns:
                continue
            diff = (wide[faster] - wide["post-mitotic"]).drop_nulls().to_numpy()
            if diff.size < 10:
                continue
            lo, hi, p = _interval(diff)
            rows.append(
                {
                    "contrast": f"{faster} - post-mitotic",
                    "measure": measure,
                    "metric": metric,
                    "group": group,
                    "difference": float(np.median(diff)),
                    "ci_low": lo,
                    "ci_high": hi,
                    "p_bootstrap": p,
                }
            )
    treated = with_class.filter(pl.col("measure").str.starts_with("dispersion Aged_"))
    treated = treated.with_columns(arm=pl.col("measure").str.strip_prefix("dispersion "))
    for (group, turnover), sel in treated.group_by("group", "turnover", maintain_order=True):
        wide = (
            sel.group_by("boot", "arm", maintain_order=True)
            .agg(pl.col("matched_diff_sd").mean())
            .pivot(on="arm", index="boot", values="matched_diff_sd")
        )
        for arm in INTERVENTION_GROUPS[1:]:
            if arm not in wide.columns or "Aged_ctrl" not in wide.columns:
                continue
            diff = (wide[arm] - wide["Aged_ctrl"]).drop_nulls().to_numpy()
            if diff.size < 10:
                continue
            lo, hi, p = _interval(diff)
            rows.append(
                {
                    "contrast": f"{arm} - Aged_ctrl ({turnover})",
                    "measure": "dispersion",
                    "metric": "dispersion",
                    "group": group,
                    "difference": float(np.median(diff)),
                    "ci_low": lo,
                    "ci_high": hi,
                    "p_bootstrap": p,
                }
            )
    if not rows:
        return pl.DataFrame(
            schema={
                "contrast": pl.String,
                "measure": pl.String,
                "metric": pl.String,
                "group": pl.String,
                "difference": pl.Float64,
                "ci_low": pl.Float64,
                "ci_high": pl.Float64,
                "p_bootstrap": pl.Float64,
            }
        )
    return pl.DataFrame(rows).sort("contrast", "measure", "metric", "group")


# ----------------------------------------------------------------------------- figure
METRIC_NAMES = {
    "entropy_slope": "binary entropy",
    "kl_slope": "relative entropy",
    "abs_slope": "|mean change|",
    "dispersion_slope": "dispersion",
    "dispersion": "spread",
}
MEASURE_NAMES = {
    "aging": "all tissues",
    "aging, same tissues": "shared chips",
    "aging, within chip": "within chip",
    "aged dispersion": "aged mice",
}


def _figure(ctx: Context, point: pl.DataFrame, boot: pl.DataFrame, summary: pl.DataFrame) -> Path:
    """Figure S6 at the page width it prints at."""
    plots.print_style()
    fig = plots.plt.figure(figsize=(plots.PAGE, 7.6), layout="constrained")
    top, bottom = fig.subfigures(2, 1, height_ratios=(1, 2.0))
    axes = [*top.subplots(1, 2), *bottom.subplots(1, 2, gridspec_kw={"width_ratios": (1, 1)})]
    colors = {g: plots.PALETTE[i] for i, g in enumerate(SETS)}
    tissues = [t for t in TURNOVER if t in set(point["tissue"].to_list())]

    def by_tissue(ax, measure: str, metric: str, title: str) -> None:
        for j, group in enumerate(SETS):
            for i, tissue in enumerate(tissues):
                where = (
                    (pl.col("tissue") == tissue)
                    & (pl.col("measure") == measure)
                    & (pl.col("metric") == metric)
                    & (pl.col("group") == group)
                )
                est = point.filter(where)
                if est.height == 0:
                    continue
                v = boot.filter(where)["matched_diff_sd"].to_numpy()
                xx = i + (j - 1) * 0.22
                if v.size:
                    lo, hi = np.quantile(v, [0.025, 0.975])
                    ax.plot([xx, xx], [lo, hi], color=colors[group], lw=0.8)
                ax.scatter(
                    [xx], est["matched_diff_sd"], color=colors[group], s=7, label=SET_LABELS[group] if i == 0 else None
                )
        for boundary in (2.5, 5.5):
            ax.axvline(boundary, color=plots.MUTED, lw=0.5, ls=":")
        ax.axhline(0, color=plots.MUTED, lw=0.6)
        ax.set_xticks(range(len(tissues)), tissues, rotation=45, ha="right")
        ax.set(ylabel="Set minus matched CpGs (SD)")
        ax.set_title(title, loc="left", fontsize=7)

    by_tissue(axes[0], "aging", "kl_slope", "Relative-entropy gain with age (aged minus young)")
    top.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center", ncol=3, handletextpad=0.1)
    by_tissue(axes[1], "aged dispersion", "dispersion", "Spread among aged mice")
    axes[1].set_ylabel("")

    names = pl.col("metric").replace_strict(METRIC_NAMES)
    gradient = summary.filter(pl.col("contrast") == "renewing - post-mitotic").with_columns(
        label=pl.format(
            "{} · {} · {}",
            pl.col("group").replace_strict(SET_LABELS),
            pl.col("measure").replace_strict(MEASURE_NAMES),
            names,
        )
    )
    plots.contrast_rows(
        axes[2],
        gradient.sort("group", "measure", "metric"),
        "Renewing − post-mitotic",
        "Difference (SD); < 0 = more protection\nwhere cells renew",
    )
    arms = summary.filter(pl.col("contrast").str.contains("- Aged_ctrl")).with_columns(
        label=pl.format(
            "{} · {}",
            pl.col("group").replace_strict(SET_LABELS),
            pl.col("contrast").str.replace("Aged_", "").str.replace(" - Aged_ctrl", ""),
        )
    )
    plots.contrast_rows(
        axes[3],
        arms.sort("group", "contrast"),
        "Treatment effect",
        "Change of the gap (SD)",
    )
    for ax, letter in zip(axes, "abcd", strict=True):  # the letter in the title, so the layout keeps it in the figure
        ax.set_title(f"{letter}   {ax.get_title(loc='left')}", loc="left", fontsize=7.5)
    return plots.save(fig, ctx.figure_path("mouse_tissues"))


def redraw(ctx: Context) -> list[Path]:
    """Figure S6 again from the tables ``run`` wrote, with nothing recomputed."""
    out = ctx.paths.output / "mouse_tissues"
    point, boot = pl.read_parquet(out / "point_estimates.parquet"), pl.read_parquet(out / "bootstrap.parquet")
    return [_figure(ctx, point, boot, pl.read_parquet(out / "contrasts.parquet"))]
