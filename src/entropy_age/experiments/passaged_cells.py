"""The direct selection test: does the protection gap grow with cell divisions? (roadmap RM5)

Endicott et al. (GSE197512) passaged seven primary human cell lines to replicative senescence and
measured each culture on EPIC at many population doublings (PD); in three lines they also arrested
growth with mitomycin C (MMC) next to dividing controls, and in one they withdrew serum, lowered oxygen
or immortalised with TERT. Divisions and time in culture therefore come apart.

**The two readings.** If essential genes are protected because their promoters are maintained better
(chromatin), each division adds less error there than at matched CpGs, but in the same proportion at
every PD: the *fraction* by which set CpGs deviate less than matched CpGs stays constant as deviation
accumulates. If they are protected because cells that damage an essential gene are outcompeted
(selection), the purge accumulates with divisions: the fraction grows with PD. In MMC-arrested cells
there are no divisions, so selection predicts no change at all, whatever the time in culture.

**The per-sample score** (``docs/PER_PERSON_SCORE.md``). In each experiment (one cell line in one
sub-experiment) the reference is the mean of its samples at the earliest day. For every later sample
and promoter CpG, ``d = |x - m| / sqrt(m (1 - m))`` with ``m`` the reference level. A gene set's
matched gap ``P`` is the stratum-weighted mean of ``d`` over set CpGs minus that over all other CpGs
of the same stratum (island status x reference decile), with weights the set's share per stratum,
exactly the contrast ``compare_groups`` takes over features. ``B`` is the matched background
deviation itself and ``F = P / B`` the relative gap: -0.2 means set CpGs have moved 20 % less than
matched CpGs. Each arm's ``P``, ``B`` and ``F`` are regressed on PD (per 10 PD) and on days (per 10 days).

**Caveat.** Loss of methylation in culture is concentrated in late-replicating, CpG-poor domains;
promoter CpGs replicate early, set CpGs perhaps earlier than matched ones. Matching on island status
and level removes part of this, not all; replication timing is not controlled.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl
from scipy import stats

from entropy_age import plots
from entropy_age.data import reprocessed
from entropy_age.data.annotation import AnnotationLayout
from entropy_age.data.cohorts import layout as cohort_layout
from entropy_age.data.matrix import FeatureMatrix
from entropy_age.experiments.brain_replication import complete_matrix
from entropy_age.experiments.common import Context, write_table
from entropy_age.experiments.tissue_contrast import MAX_MISSING, SET_LABELS, SETS, _features, _matrix
from entropy_age.protection import deviations, matched_scores
from entropy_age.stochasticity import baseline_strata

ARM_COLUMNS = ("oxygen", "agent", "serum", "vector")
COURSES = ("Baseline profiling", "Reduced oxygen", "TERT immortalization")


def noise_floor(x: np.ndarray, groups: list[np.ndarray]) -> np.ndarray:
    """Per-CpG variance of one array: the within-group variance of replicate samples, pooled over groups.

    Replicates are parallel cultures measured on the same day; their spread is array noise plus what
    the cultures diverged since they were split, the floor every deviation from a reference sits on.
    """
    usable = [g for g in groups if g.size >= 2]
    if not usable:
        raise ValueError("no group holds two replicates")
    total = sum(x[g].var(axis=0, ddof=1) * (g.size - 1) for g in usable)
    return total / sum(g.size - 1 for g in usable)


def _replicate_groups(unit: pl.DataFrame) -> tuple[list[np.ndarray], float | None]:
    """Rows of the replicate samples at the earliest day that has any.

    Replicates are samples of one day and one arm, or, where the cohort names it (``culture``, GSE179847),
    the flasks split from one culture and measured on the same day, whatever arm each then joined.
    """
    key = "culture" if "culture" in unit.columns else "arm"
    groups = unit.group_by("days", key, maintain_order=True).agg(pl.col("row")).filter(pl.col("row").list.len() >= 2)
    if groups.height == 0:
        return [], None
    day = groups["days"].min()
    return [np.array(r) for r in groups.filter(pl.col("days") == day)["row"].to_list()], float(day)


def _arm(row: dict) -> str:
    parts = [f"{c}={row[c]}" for c in ARM_COLUMNS if row[c] not in (None, "NA", "Ambient", "Full")]
    return ", ".join(parts) or "standard"


def score_samples(
    samples: pl.DataFrame,
    x: np.ndarray,
    features: list[str],
    probes: pl.DataFrame,
    membership: pl.DataFrame,
    *,
    floor_required: bool = True,
) -> pl.DataFrame:
    """One row per non-reference sample: experiment, arm, PD, days and the scores of every set.

    ``P``, ``B`` and ``F`` use absolute deviations. ``Q``, ``C`` and ``G`` are the same contrasts on
    squared deviations with the noise floor removed: ``(x - m)^2 - v (1 + 1/k)``, scaled by
    ``m (1 - m)``, with ``v`` the per-CpG replicate variance (``noise_floor``) and ``k`` the reference
    samples. Array noise is the same for set and matched CpGs, so in ``F`` it pulls the fraction toward
    zero wherever deviations are small; ``G`` is free of that floor. An experiment without replicates
    uses the floor pooled over the others (``noise_source``). When no experiment has replicates the call
    raises, unless ``floor_required`` is False: then ``Q``, ``C`` and ``G`` are NaN (unknown, never a
    floor of zero) and ``noise_source`` says so.
    """
    island = dict(probes.select("cpg", "cpg_island").iter_rows())
    islands = np.array([bool(island.get(f, False)) for f in features])
    sets = {g: np.isin(features, membership.filter(pl.col("group") == g)["feature"].to_list()) for g in SETS}
    sets = {g: s for g, s in sets.items() if s.sum() >= 2}
    samples = samples.with_row_index("row").with_columns(
        arm=pl.struct(*ARM_COLUMNS).map_elements(_arm, return_dtype=pl.String)
    )
    units = list(samples.group_by("subexperiment", "donor", maintain_order=True))
    floors: dict[tuple, tuple[np.ndarray, str]] = {}
    for key, unit in units:
        groups, day = _replicate_groups(unit)
        if groups:
            floors[key] = (noise_floor(x, groups), f"own replicates, day {day:g}")
    if not floors and floor_required:
        raise ValueError("no experiment has replicate samples to estimate the noise floor from")
    no_floor = np.full(x.shape[1], np.nan)
    pooled = np.mean([v for v, _ in floors.values()], axis=0) if floors else no_floor
    pooled_source = "pooled over experiments" if floors else "none: no replicates in the series, C and Q unknown"
    rows = []
    for key, unit in units:
        subexperiment, donor = key
        first = unit["days"].min()
        ref = unit.filter(pl.col("days") == first)
        later = unit.filter(pl.col("days") > first)
        if later.height == 0:
            continue
        reference = x[ref["row"].to_numpy()].mean(axis=0)
        strata = np.char.add(islands.astype(str), baseline_strata(reference, 10).astype(str))
        d = deviations(x[later["row"].to_numpy()], reference)
        floor, source = floors.get(key, (pooled, pooled_source))
        m = np.clip(reference, 0.01, 0.99)
        sq = ((x[later["row"].to_numpy()] - reference) ** 2 - floor * (1 + 1 / ref.height)) / (m * (1 - m))
        out = later.select("sample", "arm", "doublings", "days").with_columns(
            noise_source=pl.lit(source),
            subexperiment=pl.lit(subexperiment),
            donor=pl.lit(donor),
            doublings_gained=pl.col("doublings") - float(ref["doublings"].mean()),
            reference_samples=pl.lit(ref.height),
        )
        scores = {}
        for group, in_group in sets.items():
            p, b = matched_scores(d, in_group, strata)
            q, c = matched_scores(sq, in_group, strata)
            scores |= {f"P_{group}": p, f"B_{group}": b, f"F_{group}": p / b}
            scores |= {f"Q_{group}": q, f"C_{group}": c, f"G_{group}": q / c}
        rows.append(out.with_columns(**{k: pl.Series(v) for k, v in scores.items()}))
    return pl.concat(rows) if rows else pl.DataFrame()


def _groups(scores: pl.DataFrame) -> list[str]:
    return [g for g in SETS if f"P_{g}" in scores.columns]


def arm_slopes(scores: pl.DataFrame) -> pl.DataFrame:
    """OLS slope of ``P``, ``B`` and ``F`` on PD gained (per 10 PD) and on days (per 10 days), per arm."""
    rows = []
    for (subexperiment, donor, arm), sel in scores.group_by("subexperiment", "donor", "arm", maintain_order=True):
        for axis, column in (("doublings", "doublings_gained"), ("days", "days")):
            t = sel[column].to_numpy() / 10.0
            if sel.height < 3 or np.ptp(t) == 0:
                continue
            for group in _groups(scores):
                for measure in ("P", "B", "F", "Q", "C", "G"):
                    fit = stats.linregress(t, sel[f"{measure}_{group}"].to_numpy())
                    rows.append(
                        {
                            "subexperiment": subexperiment,
                            "donor": donor,
                            "arm": arm,
                            "axis": axis,
                            "group": group,
                            "measure": measure,
                            "samples": sel.height,
                            "slope_per_10": float(fit.slope),
                            "se": float(fit.stderr),
                            "p": float(fit.pvalue),
                            "start": float(fit.intercept),
                            "range": float(np.ptp(t) * 10),
                        }
                    )
    return pl.DataFrame(rows)


def across_lines(slopes: pl.DataFrame) -> pl.DataFrame:
    """The passaged lines (``Baseline profiling``) as replicates: mean slope, t interval, signs."""
    rows = []
    base = slopes.filter((pl.col("subexperiment") == "Baseline profiling") & (pl.col("axis") == "doublings"))
    for (group, measure), sel in base.group_by("group", "measure", maintain_order=True):
        v = sel["slope_per_10"].to_numpy()
        if v.size < 3:
            continue
        mean, se = float(v.mean()), float(v.std(ddof=1) / np.sqrt(v.size))
        half = float(stats.t.ppf(0.975, v.size - 1) * se)
        rows.append(
            {
                "group": group,
                "measure": measure,
                "lines": v.size,
                "mean_slope_per_10_pd": mean,
                "ci_low": mean - half,
                "ci_high": mean + half,
                "negative": int((v < 0).sum()),
                "p_t": float(stats.ttest_1samp(v, 0.0).pvalue),
            }
        )
    return pl.DataFrame(rows).sort("measure", "group") if rows else pl.DataFrame()


def drift_coupling(scores: pl.DataFrame) -> pl.DataFrame:
    """Per arm: ``Q ~ 1 + C + C * (PD gained / 10)``, the gap against the noise-free matched drift.

    ``coupling`` is the gap per unit of matched drift at the reference (``-c`` under chromatin
    protection), ``change_per_10_pd`` how that coupling moves with every 10 doublings: zero when the
    protection is a fixed fraction of drift, negative when it grows with divisions, as selection
    predicts. Fitting ``Q`` on ``C`` avoids dividing by drifts near zero, where ``G = Q / C`` explodes.
    """
    rows = []
    for (subexperiment, donor, arm), sel in scores.group_by("subexperiment", "donor", "arm", maintain_order=True):
        if sel.height < 5:
            continue
        t = sel["doublings_gained"].to_numpy() / 10.0
        for group in _groups(scores):
            c, q = sel[f"C_{group}"].to_numpy(), sel[f"Q_{group}"].to_numpy()
            design = np.column_stack([np.ones_like(c), c, c * t])
            coef, *_ = np.linalg.lstsq(design, q, rcond=None)
            dof = sel.height - 3
            residual = q - design @ coef
            cov = np.linalg.pinv(design.T @ design) * float(residual @ residual) / max(dof, 1)
            se = np.sqrt(np.clip(np.diag(cov), 0, None))
            rows.append(
                {
                    "subexperiment": subexperiment,
                    "donor": donor,
                    "arm": arm,
                    "group": group,
                    "samples": sel.height,
                    "pd_range": float(np.ptp(t) * 10),
                    "coupling": float(coef[1]),
                    "coupling_se": float(se[1]),
                    "change_per_10_pd": float(coef[2]),
                    "change_se": float(se[2]),
                    "p_change": float(2 * stats.t.sf(abs(coef[2] / se[2]), dof)) if se[2] > 0 else float("nan"),
                }
            )
    return pl.DataFrame(rows)


def coupling_across_lines(coupling: pl.DataFrame) -> pl.DataFrame:
    """The passaged lines as replicates: mean change of the coupling per 10 PD, t interval, signs."""
    rows = []
    base = coupling.filter(pl.col("subexperiment") == "Baseline profiling")
    for group, sel in base.group_by("group", maintain_order=True):
        v = sel["change_per_10_pd"].to_numpy()
        if v.size < 3:
            continue
        mean, se = float(v.mean()), float(v.std(ddof=1) / np.sqrt(v.size))
        half = float(stats.t.ppf(0.975, v.size - 1) * se)
        rows.append(
            {
                "group": group[0] if isinstance(group, tuple) else group,
                "lines": v.size,
                "mean_coupling": float(sel["coupling"].mean()),
                "mean_change_per_10_pd": mean,
                "ci_low": mean - half,
                "ci_high": mean + half,
                "negative": int((v < 0).sum()),
                "p_t": float(stats.ttest_1samp(v, 0.0).pvalue),
            }
        )
    return pl.DataFrame(rows).sort("group") if rows else pl.DataFrame()


def arrest_contrast(scores: pl.DataFrame) -> pl.DataFrame:
    """MMC-arrested minus dividing controls at the last day, per line: ``B`` and ``F`` of each set."""
    mmc = scores.filter(pl.col("subexperiment") == "Growth arrest: MMC")
    rows = []
    for donor, sel in mmc.group_by("donor", maintain_order=True):
        last = sel["days"].max()
        at = sel.filter(pl.col("days") == last)
        arrested, control = at.filter(pl.col("arm") == "agent=MMC"), at.filter(pl.col("arm") == "agent=control")
        if arrested.height < 2 or control.height < 2:
            continue
        for group in _groups(scores):
            row = {"donor": donor[0] if isinstance(donor, tuple) else donor, "day": last, "group": group}
            row |= {
                "pd_gained_mmc": float(arrested["doublings_gained"].mean()),
                "pd_gained_control": float(control["doublings_gained"].mean()),
            }
            for measure in ("B", "F", "C", "G"):
                a, c = arrested[f"{measure}_{group}"].to_numpy(), control[f"{measure}_{group}"].to_numpy()
                row |= {
                    f"{measure}_mmc": float(a.mean()),
                    f"{measure}_control": float(c.mean()),
                    f"{measure}_p_welch": float(stats.ttest_ind(a, c, equal_var=False).pvalue),
                }
            rows.append(row)
    return pl.DataFrame(rows)


TITLES = {
    "endicott": "Does the protection grow with divisions? Primary cells to senescence (GSE197512)",
    "sturm": "Does the protection grow with divisions? Fibroblasts over 265 days (GSE179847)",
}


GSE = {"endicott": "GSE197512", "sturm": "GSE179847"}


def run(ctx: Context) -> list[Path]:
    """GSE197512 (Endicott et al.): seven primary lines to senescence, with MMC-arrested arms."""
    return _run(ctx, "endicott", "passaged_cells")


def run_sturm(ctx: Context) -> list[Path]:
    """GSE179847 (Sturm et al. 2022): the replication over five healthy lines, with contact-inhibition arms."""
    return _run(ctx, "sturm", "passaged_cells_sturm")


def run_pipelines(ctx: Context) -> list[Path]:
    """Paired pipeline comparison (roadmap RM41; array-compatibility handoff 2026-11-18): each culture study scored
    from the authors' deposited betas and from betas rebuilt from its IDATs by R SeSAMe, both on exactly the samples
    that passed SeSAMe QC, so a change is the processing's and not the cohort's."""
    out = []
    for cohort, name in (("endicott", "passaged_cells"), ("sturm", "passaged_cells_sturm")):
        if not reprocessed.available(ctx.paths, GSE[cohort]):
            print(f"{name}: no SeSAMe betas for {GSE[cohort]}; skipped", file=sys.stderr)
            continue
        common = _common_complete(ctx, cohort)
        print(f"{name}: {len(common)} CpGs complete in both sources", file=sys.stderr, flush=True)
        out += _run(ctx, cohort, f"{name}_deposited_subset", source="deposited", subset=True, universe=common)
        out += _run(ctx, cohort, f"{name}_sesame", source="sesame", subset=True, universe=common)
    return out


#: The other culture series rebuilt from IDATs (roadmap RM5, RM40), scored like the two above by ``run_others``.
OTHER_SERIES = {
    "GSE268145": "BJ fibroblasts, mortal and hTERT",
    "GSE202554": "fetal astrocytes",
    "GSE226079": "hTERT astrocytes",
    "E-MTAB-15859": "confluent fibroblasts, six months",
}


def other_samples(table: pl.DataFrame) -> pl.DataFrame:
    """``solo_wcgw_culture.cultures`` rows in the shape ``score_samples`` reads.

    The arm label goes into the arm columns (``vector=hTERT``, ``agent=Contact_Inhibition`` for the confluent,
    non-dividing cultures). Where a series records no days (GSE268145), ``days`` carries the doublings so that
    ``score_samples`` takes the earliest doubling as reference; ``days_recorded`` says so and ``run_others`` puts
    the days back to null after scoring, so no day is ever invented."""
    arm = pl.col("arm")
    return table.select(
        "sample",
        "gse",
        "subexperiment",
        "donor",
        pl.col("doublings").cast(pl.Float64),
        pl.coalesce(pl.col("days").cast(pl.Float64), pl.col("doublings").cast(pl.Float64)).alias("days"),
        pl.col("days").is_not_null().alias("days_recorded"),
        pl.lit("NA").alias("oxygen"),
        pl.when(arm == "confluent, arrested").then(pl.lit("Contact_Inhibition")).otherwise(pl.lit("NA")).alias("agent"),
        pl.lit("NA").alias("serum"),
        pl.when(arm == "hTERT").then(pl.lit("hTERT")).otherwise(pl.lit("NA")).alias("vector"),
    )


def run_others(ctx: Context) -> list[Path]:
    """The per-sample scores of ``score_samples`` for the other rebuilt culture series (``OTHER_SERIES``): BJ
    fibroblasts mortal and with hTERT, fetal and hTERT astrocytes, and fibroblasts kept confluent for six months.
    The sample tables are ``solo_wcgw_culture``'s (QC-passing arrays only); betas are the R SeSAMe rebuilds, CpGs
    those measured in every array of a series. A series that is not rebuilt is named and left out, never replaced.
    Output ``passaged_cells_others/sample_scores``, read by ``figures culture_pace``."""
    from entropy_age.experiments import solo_wcgw_culture  # it imports this module

    out = ctx.out_dir("passaged_cells_others")
    missing = [g for g in OTHER_SERIES if not reprocessed.available(ctx.paths, g)]
    for g in missing:
        print(f"passaged_cells_others: no SeSAMe rebuild of {g} ({OTHER_SERIES[g]}); left out", file=sys.stderr)
    table = solo_wcgw_culture.cultures(ctx.paths).filter(pl.col("gse").is_in(list(OTHER_SERIES)))
    if table.height == 0:
        print("passaged_cells_others: none of the other series is available. Nothing was run.", file=sys.stderr)
        return []
    features, probes, membership = _features(ctx.paths, ctx.rng(160_000))  # the stream passaged_cells uses
    frames, sizes = [], []
    for (gse,), s in (
        other_samples(table)
        .sort("gse", "subexperiment", "donor", "days", "sample")
        .group_by("gse", maintain_order=True)
    ):
        betas = reprocessed.by_accession(ctx.paths, gse, {x: x for x in s["sample"].to_list()})
        x, feats = complete_matrix(betas, features, s["sample"].to_list())
        member = membership.filter(pl.col("feature").is_in(feats))
        scored = score_samples(s, x, feats, probes, member, floor_required=False)
        recorded = s.select("sample", "days_recorded")
        scored = scored.join(recorded, on="sample", how="left").with_columns(
            days=pl.when(pl.col("days_recorded")).then(pl.col("days")).otherwise(None),
            noise_source=pl.when(pl.col("days_recorded"))
            .then(pl.col("noise_source"))
            .otherwise(pl.col("noise_source").str.replace(", day ", ", doubling ", literal=True)),
            series=pl.lit(f"{OTHER_SERIES[gse]} ({gse})"),
            gse=pl.lit(gse),
        )
        frames.append(scored)
        sizes.append({"gse": gse, "arrays": s.height, "scored": scored.height, "cpgs": len(feats)})
        print(f"passaged_cells_others: {gse}: {scored.height} arrays scored on {len(feats)} CpGs", file=sys.stderr)
    write_table(pl.concat(frames, how="diagonal"), out / "sample_scores")
    write_table(pl.DataFrame(sizes), out / "sizes")
    return []


def _common_complete(ctx: Context, cohort: str) -> list[str]:
    """CpGs measured, unmasked, in every SeSAMe-passing sample under both sources: the paired universe (no fill)."""
    lay = cohort_layout(cohort, ctx.paths)
    passed = reprocessed.read_qc(ctx.paths, GSE[cohort]).filter(pl.col("passed"))["sample"].to_list()
    samples = [x for x in pl.read_parquet(lay.samples)["sample"].to_list() if x in set(passed)]
    ses = reprocessed.read_betas(ctx.paths, GSE[cohort]).select("probe", *samples).drop_nulls()
    dep = pl.scan_parquet(lay.betas).select("cpg", *samples).drop_nulls().select("cpg").collect()
    return sorted(set(ses["probe"].to_list()) & set(dep["cpg"].to_list()))


def _sesame_matrix(cohort: str, paths, samples: list[str], features: list[str], max_missing: float = MAX_MISSING):
    frame = reprocessed.read_betas(paths, GSE[cohort]).rename({"probe": "cpg"})
    frame = frame.filter(pl.col("cpg").is_in(features)).select("cpg", *samples)
    return FeatureMatrix.from_frame(frame, feature_col="cpg", samples=samples, max_missing=max_missing)


def _run(
    ctx: Context, cohort: str, name: str, source: str = "deposited", subset: bool = False, universe=None
) -> list[Path]:
    lay = cohort_layout(cohort, ctx.paths)
    needed = [lay.betas, AnnotationLayout(ctx.paths).links_450k]
    missing = [str(p) for p in needed if not p.exists()]
    if missing:
        print(
            f"{name}: inputs missing ({', '.join(missing)}); run `entropy-age fetch annotation` and "
            f"`entropy-age fetch cohort {cohort}` first. Nothing was run.",
            file=sys.stderr,
        )
        return []
    plots.apply_style()
    out = ctx.out_dir(name)
    features, probes, membership = _features(ctx.paths, ctx.rng(160_000))
    samples = pl.read_parquet(lay.samples).sort("subexperiment", "donor", "days", "sample")
    if subset:  # only the samples SeSAMe passed, for both sources
        passed = reprocessed.read_qc(ctx.paths, GSE[cohort]).filter(pl.col("passed"))["sample"].to_list()
        dropped = samples.filter(~pl.col("sample").is_in(passed))
        print(f"{name}: {dropped.height} of {samples.height} samples not in the SeSAMe set", file=sys.stderr)
        write_table(dropped, out / "samples_dropped")
        samples = samples.filter(pl.col("sample").is_in(passed))
    if universe is not None:  # the paired comparison: one CpG universe, complete in both sources, nothing filled
        keep = set(universe)
        features = [f for f in features if f in keep]
    if source == "sesame":
        m = _sesame_matrix(cohort, ctx.paths, samples["sample"].to_list(), features, 0.0 if universe else MAX_MISSING)
    elif universe is not None:
        lay_frame = pl.scan_parquet(lay.betas).select("cpg", *samples["sample"].to_list())
        frame = lay_frame.filter(pl.col("cpg").is_in(features)).collect()
        m = FeatureMatrix.from_frame(frame, feature_col="cpg", samples=samples["sample"].to_list(), max_missing=0.0)
    else:
        m = _matrix(cohort, ctx.paths, samples["sample"].to_list(), features)
    membership = membership.filter(pl.col("feature").is_in(m.features))
    scores = score_samples(samples, m.values, m.features, probes, membership)
    write_table(scores, out / "sample_scores")
    slopes = arm_slopes(scores)
    write_table(slopes, out / "arm_slopes")
    lines = across_lines(slopes)
    write_table(lines, out / "across_lines")
    coupling = drift_coupling(scores)
    write_table(coupling, out / "drift_coupling")
    write_table(coupling_across_lines(coupling), out / "coupling_across_lines")
    arrest = arrest_contrast(scores)
    write_table(arrest, out / "mmc_arrest")
    write_table(
        membership.group_by("group", maintain_order=True).agg(
            pl.len().alias("cpgs"), pl.col("gene").n_unique().alias("genes")
        ),
        out / "set_sizes",
    )
    return [_figure(ctx, scores, coupling, arrest, name, TITLES[cohort])]


def _figure(
    ctx: Context, scores: pl.DataFrame, coupling: pl.DataFrame, arrest: pl.DataFrame, name: str, title: str
) -> Path:
    fig, axes = plots.panels(4, ncols=2, size=5.6)
    base = scores.filter(pl.col("subexperiment") == "Baseline profiling")
    donors = base["donor"].unique(maintain_order=True).to_list()
    colors = {d: plots.PALETTE[i % len(plots.PALETTE)] for i, d in enumerate(donors)}
    for ax, measure, title, ylabel in (
        (axes[0], "C_housekeeping", "Drift from the earliest sample", "C, matched CpGs (squared, floor removed)"),
        (axes[1], "G_housekeeping", "Housekeeping gap as a fraction of drift", "G = Q / C"),
    ):
        for donor in donors:
            sel = base.filter(pl.col("donor") == donor).sort("doublings_gained")
            ax.plot(
                sel["doublings_gained"],
                sel[measure],
                "o-",
                ms=2.5,
                lw=0.8,
                color=colors[donor],
                label=donor.replace("_", " "),
            )
        ax.axhline(0, color=plots.MUTED, lw=0.8)
        ax.set(xlabel="Population doublings since the reference", ylabel=ylabel, title=title)
    axes[1].set_ylim(-1.5, 0.8)  # G = Q / C explodes where drift is still near zero, at the first doublings
    axes[0].legend(fontsize=6, loc="upper left")
    plots.label_panel(axes[0], "a")
    plots.label_panel(axes[1], "b")

    ax = axes[2]
    sel = coupling.filter((pl.col("pd_range") >= 10) & (pl.col("group") != "non_essential"))
    keys = sel.select("subexperiment", "donor", "arm").unique(maintain_order=True).rows()
    for j, group in enumerate(("core_essential", "housekeeping")):
        g = sel.filter(pl.col("group") == group)
        for i, key in enumerate(keys):
            r = g.filter((pl.col("subexperiment") == key[0]) & (pl.col("donor") == key[1]) & (pl.col("arm") == key[2]))
            if r.height == 0:
                continue
            y = i + (j - 0.5) * 0.3
            v, se = r["change_per_10_pd"][0], r["change_se"][0]
            ax.plot([v - 1.96 * se, v + 1.96 * se], [y, y], color=plots.PALETTE[j], lw=0.9)
            ax.scatter([v], [y], color=plots.PALETTE[j], s=10, label=SET_LABELS[group] if i == 0 else None)
    ax.axvline(0, color=plots.MUTED, lw=0.8)
    labels = [
        f"{k[1].replace('_', ' ')} · {k[0].split(':')[-1].strip()}" + ("" if k[2] == "standard" else f" · {k[2]}")
        for k in keys
    ]
    ax.set_yticks(range(len(keys)), labels, fontsize=5.5)
    ax.invert_yaxis()
    ax.set(xlabel="Change of the coupling per 10 PD (< 0 = protection grows)", title="Arms spanning 10 PD or more")
    ax.legend(fontsize=6, loc="lower left")
    plots.label_panel(ax, "c")

    ax = axes[3]
    if arrest.height:
        hk = arrest.filter(pl.col("group") == "housekeeping")
        for i, r in enumerate(hk.iter_rows(named=True)):
            ax.bar([i - 0.18], [r["C_mmc"]], width=0.34, color=plots.ACCENT, label="MMC arrested" if i == 0 else None)
            ax.bar(
                [i + 0.18], [r["C_control"]], width=0.34, color=plots.PALETTE[0], label="dividing" if i == 0 else None
            )
        ax.set_xticks(
            range(hk.height),
            [d.replace("_", " ").replace(" cell", "") for d in hk["donor"].to_list()],
            rotation=15,
            ha="right",
            fontsize=6.5,
        )
        ax.legend(fontsize=7)
        ax.set(ylabel="C, matched CpGs, day 25", title="Arrest stops most drift (too little to fit a gap)")
    else:
        ax.text(0.5, 0.5, "no MMC arrest arm in this cohort", ha="center", va="center", transform=ax.transAxes)
        ax.set_axis_off()
    plots.label_panel(ax, "d")
    fig.suptitle(
        title,
        x=0.02,
        ha="left",
        fontsize=12,
        fontweight="bold",
    )
    fig.tight_layout()
    return plots.save(fig, ctx.figure_path(name))
