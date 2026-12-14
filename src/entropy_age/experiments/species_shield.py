"""Do long-lived species shield essential genes more? (roadmap RM10)

The Mammalian Methylation Consortium (GSE223748; ``entropy-age fetch mammals``) measured the same conserved
CpGs, on the mammalian methylation array, in 15,043 samples of 349 species and some 70 tissues, with each
animal's age and each species' maximum lifespan and adult weight. For every species and tissue with at least
``MIN_ANIMALS`` animals spanning a range of ages, the aging gap of each gene set is computed as in
``figures bxd``: entropy and dispersion slopes against age, set promoter probes against probes of the same
CpG-island status and young-reference level decile, in SDs of the metric, with an interval from resampling
the set's genes. The gap in SD does not depend on the unit of age, so species are comparable.

The gaps are then related to longevity across species: ``gap ~ log(max lifespan) + log(adult weight) +
tissue``, so that lifespan is read beyond what body size predicts, and a tissue's general level is held
fixed. Selection, chromatin or anything that protects essential genes more in long-lived species predicts a
negative lifespan coefficient (a stronger shield). Species are not independent (closely related ones share
both lifespan and biology); without a phylogeny this is a first look, and the result is reported per order
as well.

Run as a job: ``entropy-age fetch mammals`` (about 4.5 GB), then ``entropy-age figures species``.
"""

from __future__ import annotations

import gzip
import re
import sys
from pathlib import Path

import numpy as np
import polars as pl
from scipy import stats

from entropy_age import plots
from entropy_age.data.annotation import AnnotationLayout, link_membership
from entropy_age.data.cohorts import _characteristics
from entropy_age.data.mouse import MouseAnnotationLayout, mouse_membership
from entropy_age.experiments.bxd_liver import ols, probes_without_suffix
from entropy_age.experiments.common import Context, chip_terms, dummies, human_annotation, write_table
from entropy_age.experiments.interventions import _sets
from entropy_age.experiments.tissue_contrast import SET_LABELS, SETS
from entropy_age.protection import matched_scores, resampled_gaps
from entropy_age.stochasticity import baseline_strata, drift_metrics

GSE = "GSE223748"
BETAS = f"{GSE}_datBetaNormalized.csv.gz"
MIN_ANIMALS = 15
MIN_AGE_SPAN = 0.15  # of the species' maximum lifespan
N_RESAMPLES = {"paper": 200, "quick": 40}


def layout(paths) -> tuple[Path, Path]:
    base = paths.input / "geo" / GSE
    return base / f"{GSE}_series_matrix.txt.gz", base / BETAS


def read_samples(matrix: Path) -> pl.DataFrame:
    """One row per sample: barcode, species, tissue, age, maximum lifespan and adult weight (numbers or null)."""
    chars = _characteristics(matrix)
    titles, sources, accessions = [], [], []
    with gzip.open(matrix, "rt") as handle:
        for line in handle:
            cells = [c.strip().strip('"') for c in line.rstrip("\n").split("\t")[1:]]
            if line.startswith("!Sample_title"):
                titles = cells
            elif line.startswith("!Sample_source_name_ch1"):
                sources = cells
            elif line.startswith("!Sample_geo_accession"):
                accessions = cells
    meta = pl.DataFrame({"sample": accessions, "title": titles, "tissue": sources})

    def num(col: str) -> pl.Expr:
        return pl.col(col).cast(pl.Float64, strict=False) if col in chars.columns else pl.lit(None, dtype=pl.Float64)

    species = pl.coalesce(*(pl.col(c) for c in ("speciescommonname",) if c in chars.columns))
    frame = chars.select(
        "sample",
        species.alias("species"),
        num("age").alias("age"),
        num("maximumlifespanyears").alias("max_lifespan"),
        num("average_adultweight").alias("adult_weight"),
        (pl.col("intervention") if "intervention" in chars.columns else pl.lit(None, dtype=pl.String)).alias(
            "intervention"
        ),
        (pl.col("experiment") if "experiment" in chars.columns else pl.lit(None, dtype=pl.String)).alias("experiment"),
    )
    return meta.join(frame, on="sample", maintain_order="left").with_columns(
        barcode=pl.col("title").str.extract(r"(\d+_R\d+C\d+)\s*$")
    )


MIN_RESIDUAL_DF = 10  # animals minus chips minus 2, below which a within-chip age slope is not fitted


def group_gap(
    x: np.ndarray, ages: np.ndarray, features: list[str], island: np.ndarray, sets: dict, n: int, rng, covariates=None
):
    """Per set and metric: gap in SD and its gene-resampling interval, strata from the youngest quarter.

    ``gap`` is the unscaled set-minus-matched difference of the metric's age slope (per year), and
    ``background_rate`` the matched look-alikes' own slope: how fast unprotected CpGs drift in this species
    (roadmap RM20: does a long life lower it toward the protected CpGs' floor?).
    """
    metrics = drift_metrics(x, ages, features, covariates=covariates, spearman=False)
    young = ages <= np.quantile(ages, 0.25)
    strata = np.char.add(island.astype(str), baseline_strata(x[young].mean(axis=0), 10).astype(str))
    out = []
    for metric in ("entropy_slope", "dispersion_slope", "kl_slope"):
        v = metrics[metric].to_numpy()
        sd = float(v.std())
        for group, (in_set, genes) in sets.items():
            gap, background = (float(z[0]) for z in matched_scores(v[None, :], in_set, strata))
            draws = resampled_gaps(v[None, :], genes, strata, n, rng)[:, 0]
            out.append(
                {
                    "metric": metric,
                    "group": group,
                    "gap": gap,
                    "background_rate": background,
                    "gap_sd": gap / sd,
                    "ci_low": float(np.quantile(draws, 0.025)) / sd,
                    "ci_high": float(np.quantile(draws, 0.975)) / sd,
                }
            )
    return out


def outcomes(sel: pl.DataFrame) -> dict[str, np.ndarray]:
    """What is regressed on lifespan: the gap in SD, the look-alikes' drift rate (log), and the gap relative to it.

    Catch-up (roadmap RM20) predicts a lower look-alike rate and a shrinking relative gap in long-lived species; a
    shield that removes a fixed share of drift predicts a lower rate and a constant relative gap.
    """
    rate = sel["background_rate"].to_numpy()
    with np.errstate(divide="ignore", invalid="ignore"):
        return {
            "gap_sd": sel["gap_sd"].to_numpy(),
            "log background rate": np.where(rate > 0, np.log(rate), np.nan),
            "relative gap": np.where(rate > 0, sel["gap"].to_numpy() / rate, np.nan),
        }


def _lifespan_fit(sel: pl.DataFrame, y: np.ndarray, metric: str, group: str, outcome: str) -> list[dict]:
    design = np.column_stack(
        [
            np.ones(y.size),
            np.log(sel["max_lifespan"].to_numpy()),
            np.log(sel["adult_weight"].to_numpy()),
            dummies(sel["tissue"].to_numpy()),
        ]
    )
    rows = []
    for term, col in (("log max lifespan", 1), ("log adult weight", 2)):
        coef, se, p = ols(y, design, col)
        rows.append(
            {
                "metric": metric,
                "group": group,
                "outcome": outcome,
                "term": term,
                "coef": coef,
                "se": se,
                "p": p,
                "groups": sel.height,
                "species": sel["species"].n_unique(),
            }
        )
    return rows


def run(ctx: Context) -> list[Path]:
    matrix, betas_path = layout(ctx.paths)
    if not betas_path.exists():
        print(f"species: {betas_path} missing; run `entropy-age fetch mammals` first. Nothing run.", file=sys.stderr)
        return []
    plots.apply_style()
    out = ctx.out_dir("species_shield")
    samples = read_samples(matrix).filter(
        pl.col("age").is_not_null()
        & pl.col("max_lifespan").is_not_null()
        & pl.col("barcode").is_not_null()
        & (pl.col("intervention").is_null() | pl.col("intervention").is_in(["WT", "Control", ""]))
    )
    lay = MouseAnnotationLayout(ctx.paths)
    probes = probes_without_suffix(
        pl.read_parquet(lay.probes).filter(pl.col("promoter") & ~pl.col("chr").is_in(["X", "Y", "MT"]))
    )
    human = human_annotation()
    if human:  # RM43 item 5: the human groups with promoters, islands and gene sets from the human genome
        samples = samples.filter(pl.col("species") == "Human")
        annotation = AnnotationLayout(ctx.paths)
        probes = pl.read_parquet(annotation.probes_450k).filter(pl.col("promoter") & ~pl.col("chr").is_in(["X", "Y"]))
    header = pl.read_csv(betas_path, n_rows=0).columns
    id_col = header[0]
    groups = (
        samples.filter(pl.col("barcode").is_in(header))
        .group_by("species", "tissue", maintain_order=True)
        .agg(
            pl.len().alias("n"),
            pl.col("age").min().alias("lo"),
            pl.col("age").max().alias("hi"),
            pl.col("max_lifespan").first(),
        )
        .filter((pl.col("n") >= MIN_ANIMALS) & ((pl.col("hi") - pl.col("lo")) >= MIN_AGE_SPAN * pl.col("max_lifespan")))
    )
    keep = samples.join(groups.select("species", "tissue"), on=["species", "tissue"], maintain_order="left").filter(
        pl.col("barcode").is_in(header)
    )
    print(f"species: {groups.height} species-tissue groups, {keep.height} samples", file=sys.stderr, flush=True)
    frame = (
        pl.scan_csv(betas_path, null_values=["NA", ""])
        .select([id_col, *keep["barcode"].unique(maintain_order=True).to_list()])
        .filter(pl.col(id_col).is_in(probes["cpg"].implode()))
        .collect()
        .rename({id_col: "cpg"})
    )
    features = frame["cpg"].to_list()
    if human:
        members = link_membership(pl.read_parquet(annotation.links_450k), pl.read_parquet(annotation.gene_sets))
        members = members.filter(pl.col("group").is_in(SETS) & pl.col("feature").is_in(features))
    else:
        members = mouse_membership(probes.filter(pl.col("cpg").is_in(features)), pl.read_parquet(lay.gene_sets)).filter(
            pl.col("group").is_in(SETS)
        )
    island = dict(probes.select("cpg", "cpg_island").iter_rows())
    isl = np.array([bool(island.get(f, False)) for f in features])
    sets = _sets(features, members)
    print(
        f"species: {len(features)} promoter probes, set CpGs { ({g: int(s.sum()) for g, (s, _) in sets.items()}) }",
        file=sys.stderr,
        flush=True,
    )
    rng = ctx.rng(190_000)
    rows = []
    for (species, tissue), sel in keep.group_by("species", "tissue", maintain_order=True):
        x = frame.select(sel["barcode"].to_list()).to_numpy().T.astype(float)
        ok = ~np.isnan(x).any(axis=0)
        if ok.sum() < 0.9 * x.shape[1]:
            print(f"species: {species}, {tissue}: {int((~ok).sum())} probes missing; left out", file=sys.stderr)
            continue
        cols = np.flatnonzero(ok)
        sub_sets = {
            g: (s[cols], [np.searchsorted(cols, gi[np.isin(gi, cols)]) for gi in genes if np.isin(gi, cols).any()])
            for g, (s, genes) in sets.items()
        }
        cov = None
        if chip_terms():  # age within chips only (RM43 item 5): chip intercepts, where enough freedom is left
            chips = sel["barcode"].str.extract(r"^(\d+)_").to_numpy()
            cov = dummies(chips)
            cov = cov[:, np.ptp(cov, axis=0) > 0]
            if sel.height - cov.shape[1] - 2 < MIN_RESIDUAL_DF:
                print(
                    f"species: {species}, {tissue}: too few animals per chip for chip terms; left out", file=sys.stderr
                )
                continue
        gaps = group_gap(
            x[:, cols],
            sel["age"].to_numpy(),
            [features[c] for c in cols],
            isl[cols],
            sub_sets,
            N_RESAMPLES[str(ctx.scale.name)],
            rng,
            cov,
        )
        first = sel.row(0, named=True)
        rows += [
            {
                "species": species,
                "tissue": tissue,
                "animals": sel.height,
                "max_lifespan": first["max_lifespan"],
                "adult_weight": first["adult_weight"],
                "age_min": float(sel["age"].min()),
                "age_max": float(sel["age"].max()),
                **g,
            }
            for g in gaps
        ]
    gaps = pl.DataFrame(rows)
    write_table(gaps, out / "species_gaps")
    if human:  # one species: no lifespan fit and no figure
        return []

    fits = []
    for metric in ("entropy_slope", "dispersion_slope", "kl_slope"):
        for group in SETS:
            sel = gaps.filter((pl.col("metric") == metric) & (pl.col("group") == group)).drop_nulls(["adult_weight"])
            sel = sel.filter(pl.col("adult_weight") > 0)
            if sel.height < 10:
                continue
            for outcome, y_all in outcomes(sel).items():
                ok = np.isfinite(y_all)
                if ok.sum() < 10:
                    continue
                fits += _lifespan_fit(sel.filter(pl.Series(ok)), y_all[ok], metric, group, outcome)
    fits = pl.DataFrame(fits)
    write_table(fits, out / "lifespan_fits")
    return [_figure(ctx, gaps, fits)]


def redraw(ctx: Context) -> list[Path]:
    """Figure 3 again from ``species_gaps`` and ``lifespan_fits``, with nothing recomputed."""
    out = ctx.paths.output / "species_shield"
    return [_figure(ctx, pl.read_parquet(out / "species_gaps.parquet"), pl.read_parquet(out / "lifespan_fits.parquet"))]


METRIC_NAMES = {"kl_slope": "relative entropy", "entropy_slope": "binary entropy", "dispersion_slope": "dispersion"}
#: species marked in panels a and b, each by its own marker rather than a text label per point
MARKED = {"Human": "*", "Naked mole rat": "D", "Mouse": "s"}


def _spaced(name: str) -> str:
    """``CerebralCortex`` as ``cerebral cortex``, the way tissues are written in the text."""
    return re.sub(r"(?<=[a-z])(?=[A-Z])", " ", name).lower().replace("  ", " ")


def _figure(ctx: Context, gaps: pl.DataFrame, fits: pl.DataFrame) -> Path:
    """(a) the housekeeping gap per species within each tissue, (b) all groups, (c) the lifespan coefficients; drawn
    at the page width it prints at."""
    plots.print_style()
    fig, axes = plots.plt.subplots(
        1, 3, figsize=(plots.PAGE, 2.7), layout="constrained", gridspec_kw={"width_ratios": [1.5, 0.85, 1.0]}
    )
    sel = gaps.filter((pl.col("metric") == "kl_slope") & (pl.col("group") == "housekeeping"))
    counts = sel.group_by("tissue", maintain_order=True).len()
    major = counts.filter(pl.col("len") >= 4)["tissue"].to_list()
    sel = sel.with_columns(
        panel_tissue=pl.when(pl.col("tissue").is_in(major)).then(pl.col("tissue")).otherwise(pl.lit("other tissues"))
    )
    order = (
        sel.group_by("panel_tissue")
        .agg(pl.col("gap_sd").median().alias("median"), pl.len().alias("n"), (pl.col("gap_sd") < 0).mean().alias("neg"))
        .sort("median")
    )
    ax = axes[0]
    rng = np.random.default_rng(0)
    for k, r in enumerate(order.iter_rows(named=True)):
        v = sel.filter(pl.col("panel_tissue") == r["panel_tissue"])["gap_sd"].to_numpy()
        ax.scatter(v, k + rng.uniform(-0.18, 0.18, v.size), s=5, color=plots.PALETTE[0], alpha=0.7, lw=0)
        ax.plot([r["median"]] * 2, [k - 0.3, k + 0.3], color="black", lw=1.4)
    ax.axvline(0, color=plots.MUTED, lw=0.6)
    ax.set_yticks(
        range(order.height),
        [
            f"{_spaced(t)} (n {n}, {100 * s:.0f} % < 0)"
            for t, n, s in order.select("panel_tissue", "n", "neg").iter_rows()
        ],
    )
    ax.set(xlabel="Housekeeping gap (SD); one dot per species", title="Within each tissue")
    plots.panel_letter(ax, "a")

    ax = axes[1]
    v = sel["gap_sd"].to_numpy()
    ax.hist(v, bins=30, color=plots.PALETTE[0], alpha=0.8)
    ax.axvline(0, color="black", lw=0.8)
    ax.set(
        xlabel="Housekeeping gap (SD)",
        ylabel="Species-tissue groups",
        title=f"All {v.size} groups",
    )
    ax.text(0.03, 0.97, f"{100 * (v < 0).mean():.0f} %\nbelow 0", transform=ax.transAxes, va="top", color=plots.INK)
    plots.panel_letter(ax, "b")

    ax = axes[2]
    fsel = fits.filter(
        (pl.col("term") == "log max lifespan") & (pl.col("outcome") == "gap_sd") & (pl.col("metric") == "kl_slope")
    )
    labels = []
    for k, r in enumerate(fsel.iter_rows(named=True)):
        ax.errorbar(r["coef"], k, xerr=1.96 * r["se"], fmt="o", ms=3.5, color=plots.PALETTE[SETS.index(r["group"])])
        labels.append(SET_LABELS[r["group"]])
    ax.axvline(0, color=plots.MUTED, lw=0.6)
    ax.set_yticks(range(len(labels)), labels)
    ax.set_ylim(len(labels) - 0.5, -0.5)
    ax.set_title("Lifespan")
    ax.set_xlabel("Gap change per ln(max lifespan)\n(SD, 95 % CI)", loc="right")
    plots.panel_letter(ax, "c")
    return plots.save(fig, ctx.figure_path("species_shield"))


# ----------------------------------------------------------------------------- the fixed-fraction law (run 02)
#: culture arm tables of ``culture_arms``: (gap column, look-alike drift column) per unit of pace
CULTURE_UNITS = {
    "per 10 doublings": ("P_per_10_pd", "B_per_10_pd"),
    "per 100 days": ("P_per_100_days", "B_per_100_days"),
}
MIN_FRACTION_ROWS = 10


def fraction_fit(
    gap: np.ndarray, background: np.ndarray, clusters: np.ndarray, modifiers: dict[str, np.ndarray] | None = None
) -> list[dict]:
    """``gap = c + k * B + sum_m k_m * B * (m - mean m)`` by OLS, with cluster-robust (CR1) SEs over ``clusters``.

    Run 02's law "the shield is a fixed fraction of the local drift" says ``c`` is 0 and ``k`` the same whatever the
    modifier (lifespan, weight, division rate): a modifier's ``k_m`` away from 0 says the fraction moves with it.
    Each modifier is centred, so ``k`` is the fraction at the modifier's mean. One row per term; ``c_share`` on the
    intercept row is ``c`` over the median absolute fitted gap without it (how much of a typical gap the intercept
    is). Fewer than ``MIN_FRACTION_ROWS`` usable rows, fewer than three clusters, or a rank-deficient design give no
    rows.
    """
    modifiers = modifiers or {}
    ok = np.isfinite(gap) & np.isfinite(background)
    for m in modifiers.values():
        ok &= np.isfinite(m)
    y, b, g = gap[ok].astype(float), background[ok].astype(float), np.asarray(clusters)[ok]
    levels = np.unique(g)
    if y.size < MIN_FRACTION_ROWS or levels.size < 3:
        return []
    cols, names = [np.ones(y.size), b], ["c", "k"]
    for name, m in modifiers.items():
        v = m[ok].astype(float)
        cols.append(b * (v - v.mean()))
        names.append(f"k x {name}")
    x = np.column_stack(cols)
    if np.linalg.matrix_rank(x) < x.shape[1]:
        return []
    bread = np.linalg.inv(x.T @ x)
    coef = bread @ x.T @ y
    resid = y - x @ coef
    meat = np.zeros((x.shape[1], x.shape[1]))
    for level in levels:
        s = (x[g == level] * resid[g == level, None]).sum(axis=0)
        meat += np.outer(s, s)
    n, p, n_g = y.size, x.shape[1], levels.size
    cov = bread @ meat @ bread * (n_g / (n_g - 1)) * ((n - 1) / max(n - p, 1))
    se = np.sqrt(np.diag(cov))
    typical = float(np.median(np.abs(x[:, 1:] @ coef[1:])))
    rows = []
    for i, name in enumerate(names):
        t = coef[i] / se[i] if se[i] > 0 else np.nan
        rows.append(
            {
                "term": name,
                "coef": float(coef[i]),
                "se": float(se[i]),
                "p": float(2 * stats.t.sf(abs(t), n_g - 1)) if np.isfinite(t) else np.nan,
                "rows": int(n),
                "clusters": int(n_g),
                "c_share": float(coef[0] / typical) if i == 0 and typical > 0 else np.nan,
            }
        )
    return rows


def species_fraction_rows(gaps: pl.DataFrame) -> list[dict]:
    """``fraction_fit`` over the species-tissue groups of ``species_gaps``, clusters by species: alone, with log
    maximum lifespan, and with log lifespan and log adult weight together."""
    rows = []
    for (metric, group), sel in gaps.group_by("metric", "group", maintain_order=True):
        sel = sel.filter(pl.col("adult_weight").is_not_null() & (pl.col("adult_weight") > 0))
        life, weight = np.log(sel["max_lifespan"].to_numpy()), np.log(sel["adult_weight"].to_numpy())
        for model, mods in (
            ("gap ~ B", {}),
            ("gap ~ B + B x log lifespan", {"log max lifespan": life}),
            ("gap ~ B + B x (log lifespan, log weight)", {"log max lifespan": life, "log adult weight": weight}),
        ):
            fit = fraction_fit(
                sel["gap"].to_numpy(), sel["background_rate"].to_numpy(), sel["species"].to_numpy(), mods
            )
            rows += [
                {"source": "species (mammalian array)", "metric": metric, "group": group, "model": model, **r}
                for r in fit
            ]
    return rows


def culture_fraction_rows(arms: pl.DataFrame) -> list[dict]:
    """``fraction_fit`` over the culture arms of ``culture_arms`` (excluded agents out), clusters by donor: alone and
    with the arm's division rate (doublings per day), per series, source and set, in both paces."""
    rows = []
    arms = arms.filter(~pl.col("excluded"))
    for (series, source, group), sel in arms.group_by("series", "source", "group", maintain_order=True):
        rate = sel["rate_pd_per_day"].to_numpy()
        donor = sel["donor"].to_numpy().astype(str)
        for unit, (p, b) in CULTURE_UNITS.items():
            for model, mods in (("gap ~ B", {}), ("gap ~ B + B x division rate", {"doublings per day": rate})):
                fit = fraction_fit(sel[p].to_numpy(), sel[b].to_numpy(), donor, mods)
                rows += [
                    {"source": f"culture ({series}, {source})", "metric": unit, "group": group, "model": model, **r}
                    for r in fit
                ]
    return rows


def run_fraction(ctx: Context) -> list[Path]:
    """Run 02's refuting test of the fixed-fraction law, from tables earlier runs wrote (seconds): ``species_gaps``
    of ``figures species`` and ``arms`` of ``figures culture_arms``. Writes ``fraction_law/fits``; a missing input is
    said and its part skipped."""
    sources = {
        "species": ctx.paths.output / "species_shield" / "species_gaps.parquet",
        "culture": ctx.paths.output / "culture_arms" / "arms.csv",
    }
    missing = [f"{k} ({p})" for k, p in sources.items() if not p.exists()]
    if missing:
        print(f"fraction_law: missing {', '.join(missing)}; that part is not run", file=sys.stderr)
    rows = []
    if sources["species"].exists():
        rows += species_fraction_rows(pl.read_parquet(sources["species"]))
    if sources["culture"].exists():
        rows += culture_fraction_rows(pl.read_csv(sources["culture"], infer_schema_length=10_000))
    if not rows:
        print("fraction_law: no input table; nothing run", file=sys.stderr)
        return []
    write_table(pl.DataFrame(rows), ctx.out_dir("fraction_law") / "fits")
    return []
