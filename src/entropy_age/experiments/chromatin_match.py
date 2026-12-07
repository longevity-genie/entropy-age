"""Does chromatin state account for the essential-gene protection? (roadmap RM7)

Every cohort test so far matches gene-set CpGs to background CpGs on CpG-island status and starting level.
If essential genes drift less because their promoters sit in active, open chromatin, matching on the
chromatin state as well should remove most of the gap; if something beyond chromatin protects them (for
instance selection among cells), the gap should survive.

Each 450k promoter CpG takes the state of a Roadmap Epigenomics 15-state chromHMM segmentation
(``entropy_age.data.chromatin``): peripheral-blood mononuclear cells (E062) for blood, dorsolateral
prefrontal cortex (E073) for brain, and blood neutrophils (E030) as a second blood reference. Drift
metrics are those of ``figures tissues``: in Hannum blood and Jaffe cortex the partial age slopes of
entropy and of dispersion; in Lunnon's same-donor tissues the between-person dispersion. For each set and
tissue the matched gap is computed with strata

* island x level (the cohort tests' matching),
* island x level x the tissue's own chromatin state,
* island x level x the other tissue's state (a control: a state that is not the tissue's own should remove
  less),
* in brain also island x level x neuron and glia accessibility (quartiles of mean log2 CPM in NeuN+ and NeuN-
  nuclei of prefrontal cortex, GSE96614, or no peak), alone and with the bulk state,

in SDs of the metric. Its interval comes from resampling the set's genes (the same draws for every
variant, so the share of the gap removed has a paired interval). The interval covers which genes are in
the set, not which people are in the cohort.

Run as a job after ``entropy-age fetch annotation`` (it adds the probe positions) and
``entropy-age fetch chromatin``: ``entropy-age figures chromatin``.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl

from entropy_age import plots
from entropy_age.data.annotation import AnnotationLayout
from entropy_age.data.chromatin import (
    EPIGENOMES,
    STATES,
    ChromatinLayout,
    cpg_peak_values,
    cpg_states,
    read_segmentation,
    read_sorted_atac,
)
from entropy_age.experiments.common import Context, write_table
from entropy_age.experiments.per_person import _sets
from entropy_age.experiments.tissue_contrast import (
    SET_LABELS,
    SETS,
    _dispersion_metrics,
    _features,
    _hannum,
    _inputs_missing,
    _jaffe,
    _lifespan_metrics,
    _lunnon,
)
from entropy_age.protection import matched_scores, resampled_gaps
from entropy_age.stochasticity import baseline_strata

#: tissue -> (its own epigenome, the other tissue's epigenome)
OWN_AND_OTHER = {
    "blood (Hannum)": ("E062", "E073"),
    "cortex (Jaffe)": ("E073", "E062"),
    "whole blood": ("E062", "E073"),
    # each Lunnon region with its nearest Roadmap brain map; the cerebellum has none and is left out (RM43)
    "frontal cortex": ("E073", "E062"),
    "superior temporal gyrus": ("E072", "E062"),
    "entorhinal cortex": ("E071", "E062"),
}
#: the one region the sorted BA9 (prefrontal) accessibility describes
SORTED_ATAC_TISSUES = ("cortex (Jaffe)", "frontal cortex")
N_RESAMPLES = {"paper": 200, "quick": 40}
NO_STATE = "none"
#: the matchings' kinds, in the colour order of the figure
KINDS = (
    "island x level",
    "+ own state",
    "+ other state",
    "+ sorted ATAC",
    "+ own state + sorted ATAC",
    "+ both blood states",
    "+ neutrophil state",
)


KIND_LABELS = {
    "island x level": "island × young level",
    "+ own state": "+ the tissue's own chromatin state",
    "+ other state": "+ the other tissue's state",
    "+ sorted ATAC": "+ sorted neuron and glia accessibility",
    "+ own state + sorted ATAC": "+ own state and sorted accessibility",
    "+ both blood states": "+ both blood maps (E062, E030)",
    "+ neutrophil state": "+ neutrophil state (E030)",
}


#: one distinct colour per matching (the shared palette repeats an orange for two of them)
KIND_COLOURS = dict(
    zip(KINDS, ("#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#8c564b", "#e377c2", "#ff7f0e"), strict=True)
)


def kind_of(matching: str) -> str:
    """The colour group of a matching; blood's second own-tissue map (neutrophils, E030) gets its own."""
    if matching.startswith("+ own state (E030"):
        return "+ neutrophil state"
    return matching.split(" (")[0]


def strata_variants(island: np.ndarray, baseline: np.ndarray, states: dict[str, np.ndarray], tissue: str) -> dict:
    """The stratum label of every CpG under each matching: island x level, then with a chromatin state added."""
    base = np.char.add(np.char.add(island.astype(str), "|"), baseline_strata(baseline, 10).astype(str))
    own, other = OWN_AND_OTHER[tissue]
    variants = {"island x level": base}
    variants[f"+ own state ({own})"] = np.char.add(np.char.add(base, "|"), states[own])
    variants[f"+ other state ({other})"] = np.char.add(np.char.add(base, "|"), states[other])
    if own == "E062":
        variants["+ own state (E030)"] = np.char.add(np.char.add(base, "|"), states["E030"])
        # both blood maps held at once: a set CpG is compared only with CpGs of the same state in mononuclear cells
        # and in neutrophils (RM43 item 3)
        both = np.char.add(np.char.add(states["E062"], "|"), states["E030"])
        variants["+ both blood states (E062, E030)"] = np.char.add(np.char.add(base, "|"), both)
    if tissue in SORTED_ATAC_TISSUES and "NeuN+" in states:
        cells = np.char.add(np.char.add(states["NeuN+"], "|"), states["NeuN-"])
        variants["+ sorted ATAC (NeuN+, NeuN-)"] = np.char.add(np.char.add(base, "|"), cells)
        own_state = variants[f"+ own state ({own})"]
        variants["+ own state + sorted ATAC"] = np.char.add(np.char.add(own_state, "|"), cells)
    return variants


def accessibility_bins(values: np.ndarray) -> np.ndarray:
    """``"0"`` for a CpG in no peak, else the quartile (``"1"``-``"4"``) of its accessibility among CpGs in a peak."""
    out = np.full(values.size, "0", dtype="<U1")
    open_ = np.isfinite(values)
    if open_.any():
        out[open_] = (baseline_strata(values[open_], 4) + 1).astype(str)
    return out


def matched_gaps(
    values: np.ndarray, sets: dict, variants: dict[str, np.ndarray], n_resamples: int, seed: int
) -> list[dict]:
    """Per set and matching: the gap in SDs of ``values``, its gene-resampling draws, and the share removed."""
    sd = float(values.std())
    rows = []
    for group, (in_set, genes) in sets.items():
        draws_by_variant = {}
        for variant, strata in variants.items():
            gap = float(matched_scores(values[None, :], in_set, strata)[0][0]) / sd
            draws = resampled_gaps(values[None, :], genes, strata, n_resamples, np.random.default_rng(seed))[:, 0] / sd
            draws_by_variant[variant] = (gap, draws)
        base_gap, base_draws = draws_by_variant["island x level"]
        for variant, (gap, draws) in draws_by_variant.items():
            share = 1 - draws / base_draws
            rows.append(
                {
                    "group": group,
                    "matching": variant,
                    "gap_sd": gap,
                    "ci_low": float(np.quantile(draws, 0.025)),
                    "ci_high": float(np.quantile(draws, 0.975)),
                    "share_removed": 1 - gap / base_gap,
                    "share_ci_low": float(np.quantile(share, 0.025)),
                    "share_ci_high": float(np.quantile(share, 0.975)),
                    "n_set": int(in_set.sum()),
                }
            )
    return rows


def sample_resampled_gaps(
    prepared, units: np.ndarray, sets: dict, variants: dict[str, np.ndarray], n: int, rng, metric: str = "kl_slope"
) -> list[dict]:
    """Intervals that carry the sampling of donors (or of cultures within a line, or animals): per resample the
    samples are drawn with replacement within each value of ``units`` (one value for everyone: plain donor
    resampling), the per-CpG slopes refitted, and every matching's gap taken with the strata and the scaling SD of
    the full sample. Per set and matching: the gap's 2.5th and 97.5th percentiles, and those of the share of the
    "island x level" gap that the matching removes (paired within each resample). Resamples whose fit fails are
    left out; an interval needs at least half of ``n``."""
    index = [np.flatnonzero(units == u) for u in np.unique(units)]
    full_sd = float(_lifespan_metrics(prepared)[metric].to_numpy().std())
    draws: dict[tuple[str, str], list[float]] = {}
    for _ in range(n):
        rows = np.concatenate([rng.choice(i, i.size, replace=True) for i in index])
        values = _lifespan_metrics(prepared, rows)[metric].to_numpy()
        if not np.isfinite(values).all():
            continue
        for group, (in_set, _) in sets.items():
            for variant, strata in variants.items():
                gap = float(matched_scores(values[None, :], in_set, strata)[0][0]) / full_sd
                draws.setdefault((group, variant), []).append(gap)
    rows_out = []
    for (group, variant), v in draws.items():
        base = np.array(draws[(group, "island x level")])
        arr = np.array(v)
        ok = len(v) >= n / 2
        share = 1 - arr / base
        rows_out.append(
            {
                "group": group,
                "matching": variant,
                "metric": metric,
                "resamples": len(v),
                "donor_ci_low": float(np.quantile(arr, 0.025)) if ok else float("nan"),
                "donor_ci_high": float(np.quantile(arr, 0.975)) if ok else float("nan"),
                "share_donor_ci_low": float(np.quantile(share, 0.025)) if ok else float("nan"),
                "share_donor_ci_high": float(np.quantile(share, 0.975)) if ok else float("nan"),
            }
        )
    return rows_out


def state_composition(states: np.ndarray, sets: dict) -> list[dict]:
    """Share of each set's CpGs, and of the CpGs outside every set, in each chromatin state."""
    member = np.any([s for s, _ in sets.values()], axis=0)
    rows = []
    for group, in_set in [*((g, s) for g, (s, _) in sets.items()), ("background", ~member)]:
        n = int(in_set.sum())
        for state in (*STATES, NO_STATE):
            rows.append({"group": group, "state": state, "share": float((states[in_set] == state).sum() / n)})
    return rows


def _states(features: list[str], probes: pl.DataFrame, paths) -> dict[str, np.ndarray]:
    if "pos" not in probes.columns:
        raise ValueError("the 450k probe table has no positions: rerun `entropy-age fetch annotation`")
    frame = pl.DataFrame({"cpg": features}).join(
        probes.select("cpg", "chr", "pos"), on="cpg", how="left", maintain_order="left"
    )
    layout = ChromatinLayout(paths)
    out = {}
    for epigenome in EPIGENOMES:
        state = cpg_states(frame, read_segmentation(layout.segmentation(epigenome)))
        out[epigenome] = state.fill_null(NO_STATE).to_numpy().astype(str)
    peaks = read_sorted_atac(layout.sorted_brain)
    for column, key in (("neuron", "NeuN+"), ("glia", "NeuN-")):
        out[key] = accessibility_bins(cpg_peak_values(frame, peaks, column))
    return out


def run(ctx: Context) -> list[Path]:
    if _inputs_missing(ctx, "chromatin"):
        return []
    layout = ChromatinLayout(ctx.paths)
    missing = [str(layout.segmentation(e)) for e in EPIGENOMES] + [str(layout.sorted_brain)]
    missing = [m for m in missing if not Path(m).exists()]
    if missing:
        print(
            f"chromatin: run `entropy-age fetch chromatin` first ({', '.join(missing)}); nothing was run",
            file=sys.stderr,
        )
        return []
    plots.apply_style()
    out = ctx.out_dir("chromatin_match")
    n_resamples = N_RESAMPLES[str(ctx.scale.name)]
    features, probes, membership = _features(ctx.paths, ctx.rng(120_000))
    probes = pl.read_parquet(AnnotationLayout(ctx.paths).probes_450k).filter(pl.col("cpg").is_in(features))
    island = dict(probes.select("cpg", "cpg_island").iter_rows())

    tissues = {"blood (Hannum)": _hannum(ctx.paths, features), "cortex (Jaffe)": _jaffe(ctx.paths, features)}
    lunnon = _lunnon(ctx.paths, features)
    rows, composition = [], []
    for label, p, metric_fn, metric_names in [
        *((k, v, _lifespan_metrics, ("entropy_slope", "dispersion_slope", "kl_slope")) for k, v in tissues.items()),
        *((k, v, _dispersion_metrics, ("dispersion",)) for k, v in lunnon.items() if k in OWN_AND_OTHER),
    ]:
        metrics = metric_fn(p)
        feats = metrics["feature"].to_list()
        states = _states(feats, probes, ctx.paths)
        sets = _sets(feats, membership)
        isl = np.array([bool(island.get(f, False)) for f in feats])
        variants = strata_variants(isl, metrics["baseline"].to_numpy(), states, label)
        for metric in metric_names:
            values = metrics[metric].to_numpy()
            finite = np.isfinite(values)
            if not finite.all():
                raise ValueError(f"{label}: {int((~finite).sum())} CpGs with no {metric}")
            rows += [
                {"tissue": label, "metric": metric, **r}
                for r in matched_gaps(values, sets, variants, n_resamples, seed=ctx.seed)
            ]
        own = OWN_AND_OTHER[label][0]
        composition += [{"tissue": label, "epigenome": own, **r} for r in state_composition(states[own], sets)]
        print(f"chromatin: {label} done ({len(feats)} CpGs)", file=sys.stderr, flush=True)

    gaps = pl.DataFrame(rows)
    composition = pl.DataFrame(composition)
    write_table(gaps, out / "matched_gaps")
    write_table(composition, out / "state_composition")
    return [_figure(ctx, gaps, composition)]


def redraw(ctx: Context) -> list[Path]:
    """Figure 4 again from ``matched_gaps`` and ``state_composition``, with nothing recomputed."""
    out = ctx.paths.output / "chromatin_match"
    gaps = pl.read_parquet(out / "matched_gaps.parquet")
    return [_figure(ctx, gaps, pl.read_parquet(out / "state_composition.parquet"))]


#: one marker per matching, so the matchings stay apart in greyscale and for red-green colour blindness
KIND_MARKERS = dict(zip(KINDS, ("o", "s", "^", "D", "v", "P", "X"), strict=True))
#: Roadmap 15-state model names as the legend spells them
STATE_NAMES = {
    "1_TssA": "active TSS",
    "2_TssAFlnk": "flanking active TSS",
    "3_TxFlnk": "transcription at 5', 3'",
    "4_Tx": "strong transcription",
    "5_TxWk": "weak transcription",
    "6_EnhG": "genic enhancer",
    "7_Enh": "enhancer",
    "8_ZNF/Rpts": "ZNF genes and repeats",
    "9_Het": "heterochromatin",
    "10_TssBiv": "bivalent TSS",
    "11_BivFlnk": "flanking bivalent TSS",
    "12_EnhBiv": "bivalent enhancer",
    "13_ReprPC": "Polycomb repressed",
    "14_ReprPCWk": "weak Polycomb repressed",
    "15_Quies": "quiescent",
}


def _figure(ctx: Context, gaps: pl.DataFrame, composition: pl.DataFrame) -> Path:
    """Figure 4 at the page width it prints at; matchings told apart by colour and marker."""
    plots.print_style()
    fig = plots.plt.figure(figsize=(plots.PAGE, 5.9), layout="constrained")
    upper, lower = fig.subfigures(2, 1, height_ratios=[1, 1.5]).tolist()  # each row sets its own column widths
    axes = [*upper.subplots(1, 2, width_ratios=[1.25, 1]), *lower.subplots(1, 2, width_ratios=[1.7, 1])]

    ax = axes[0]
    comp = composition.filter(pl.col("tissue") == "blood (Hannum)")
    groups = [*SETS, "background"]
    bottom = np.zeros(len(groups))
    shown = [s for s in STATES if comp.filter(pl.col("state") == s)["share"].max() >= 0.02]
    cmap = plots.plt.get_cmap("tab20")
    for k, state in enumerate([*shown, "other"]):
        if state == "other":
            share = np.array(
                [1 - comp.filter((pl.col("group") == g) & pl.col("state").is_in(shown))["share"].sum() for g in groups]
            )
        else:
            share = np.array(
                [comp.filter((pl.col("group") == g) & (pl.col("state") == state))["share"].sum() for g in groups]
            )
        ax.bar(range(len(groups)), share, bottom=bottom, color=cmap(k), label=STATE_NAMES.get(state, "other states"))
        bottom += share
    ax.set_xticks(range(len(groups)), [SET_LABELS.get(g, g) for g in groups], rotation=25, ha="right")
    ax.set(ylabel="Share of promoter CpGs", title="Chromatin state in blood (E062)", ylim=(0, 1))
    ax.legend(loc="center left", bbox_to_anchor=(1.0, 0.5), handlelength=1, handletextpad=0.4, labelspacing=0.25)
    plots.panel_letter(ax, "a")

    handles = {}
    for i, metric in enumerate(("kl_slope", "dispersion")):
        ax = axes[1 + i] if i == 0 else axes[2]
        sel = gaps.filter((pl.col("metric") == metric) & pl.col("group").is_in(["housekeeping", "core_essential"]))
        tissues = sel["tissue"].unique(maintain_order=True).to_list()
        y, rows = 0.0, []
        for tissue in tissues:
            rows.append((y, plots.cohort_label(tissue), True))
            y += 1
            for group in ("housekeeping", "core_essential"):
                sub = sel.filter((pl.col("tissue") == tissue) & (pl.col("group") == group))
                step = 0.8 / max(sub.height, 1)
                for j, r in enumerate(sub.iter_rows(named=True)):
                    kind = kind_of(r["matching"])
                    yy = y - 0.4 + step * (j + 0.5)
                    ax.plot([r["ci_low"], r["ci_high"]], [yy, yy], color=KIND_COLOURS[kind], lw=0.9)
                    handles[kind] = ax.scatter(
                        [r["gap_sd"]], [yy], s=12, color=KIND_COLOURS[kind], marker=KIND_MARKERS[kind], zorder=3, lw=0
                    )
                rows.append((y, SET_LABELS[group], False))
                y += 1
        ax.axvline(0, color=plots.MUTED, lw=0.6)
        ax.set_yticks([r[0] for r in rows], [r[1] for r in rows])
        for tick, (_, _, header) in zip(ax.get_yticklabels(), rows, strict=True):
            if header:
                tick.set_fontweight("bold")
                tick.set_color(plots.INK)
        ax.set_ylim(rows[-1][0] + 0.6, -0.6)
        title = "Relative entropy" if metric == "kl_slope" else "Same donors: dispersion"
        ax.set_title(title)
        ax.set_xlabel("Set minus matched CpGs (SD), 95 % CI", loc="right")
        plots.panel_letter(ax, "bc"[i])

    ax = axes[3]
    shown = {
        "+ own state": lambda m: m.str.starts_with("+ own state (E0") & ~m.str.contains("E030"),
        "+ sorted ATAC": lambda m: m.str.starts_with("+ sorted ATAC"),
        "+ own state + sorted ATAC": lambda m: m == "+ own state + sorted ATAC",
    }
    house = gaps.filter((pl.col("group") == "housekeeping") & (pl.col("metric") == "kl_slope"))
    ticks = house["tissue"].unique(maintain_order=True).to_list()
    for j, (kind, match) in enumerate(shown.items()):
        sub = house.filter(match(pl.col("matching")))
        xs = np.array([ticks.index(t) for t in sub["tissue"]]) + (j - 1) * 0.27
        ax.bar(xs, sub["share_removed"], width=0.27, color=KIND_COLOURS[kind], hatch=("", "///", "...")[j], lw=0)
        ax.errorbar(
            xs,
            sub["share_removed"],
            yerr=[sub["share_removed"] - sub["share_ci_low"], sub["share_ci_high"] - sub["share_removed"]],
            fmt="none",
            ecolor="black",
            lw=0.7,
        )
        for x, v in zip(xs, sub["share_removed"], strict=True):
            ax.text(x, 0.02, f"{100 * v:.0f} %", rotation=90, ha="center", va="bottom", color="white", fontsize=7)
    ax.set_xticks(range(len(ticks)), [plots.cohort_label(t).replace(" (", "\n(") for t in ticks])
    ax.axhline(0.5, color=plots.MUTED, lw=0.6, ls=":")
    ax.axhline(0, color=plots.MUTED, lw=0.6)
    ax.set(ylabel="Share of the housekeeping gap removed", title="Gap removed", ylim=(0, 1.05))
    plots.panel_letter(ax, "d")

    lower.legend(
        list(handles.values()),
        [KIND_LABELS[k] for k in handles],
        loc="outside lower center",
        ncols=3,
        title="CpGs matched on",
        handletextpad=0.2,
        columnspacing=1.2,
    )
    return plots.save(fig, ctx.figure_path("chromatin_match"))
