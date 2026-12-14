"""Which part of drift each clock generation reads, tissue by tissue (RESEARCH_PLAN idea 2; Figure 10b in EPIC-Italy
blood, tested here in every rebuilt series group with ages).

Per series group (the groups of ``config/series``; one array per donor): each person's drift at housekeeping look-alike
promoters (B) and shield share (F), scored against a reference fitted on everyone else in the group as
``incident_cancer`` does (``loo_scores``), on the CpGs measured in every array. Each scored clock's acceleration is its
prediction's residual on age within the group. Per group and clock: the correlation of the acceleration with B and
with F, and the clock's generation. Clocks outside their tissue are kept, labelled by ``clock_atlas.valid``.

Arrays are chosen by ``series.selection`` as the gap runner chooses them (QC, configured donor and CpG exclusions,
one array per donor), among arrays present in every input. The mitotic clocks of ``mitotic_clocks`` are scored on
each group's own arrays from the clock track, with coverage judged there; their CpGs and EpiTOC1's are kept out of B
and F. Rows from sensitivity configs (``series.SENSITIVITY``) are flagged and left out of the figure.

Writes ``clock_drift/correlations`` and a figure (per generation, the spread of r with F and with B across tissue
groups). ``entropy-age figures clock_drift`` after the clock panel per series (data/interim/clocks/series/).

``entropy-age figures hypoclock_age`` (``run_hypoclock_age``): HypoClock's loss with age in sorted neurons against
blood, ``clock_drift/hypoclock_age`` and ``hypoclock_age_ratios`` (theory run 03, "division drives the background").
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl

from entropy_age import plots
from entropy_age.data import reprocessed
from entropy_age.data.annotation import AnnotationLayout
from entropy_age.experiments import mitotic_clocks
from entropy_age.experiments.clock_atlas import valid
from entropy_age.experiments.clock_increment import GENERATION
from entropy_age.experiments.common import Context, write_table
from entropy_age.experiments.health_states import loo_scores
from entropy_age.experiments.per_person import _islands, _sets
from entropy_age.experiments.series import SENSITIVITY, selection, specs
from entropy_age.experiments.tissue_contrast import _features

#: drift (B, F) on the standard rebuild; clock scores on the clock track (protocol change 4)
SERIES = Path("data/interim/clocks/series")
CLOCK_SCORES = Path("data/interim/clocks/series_unmasked")
CLOCK_TRACK = "sesame_clock"  # the rebuild the clock scores come from
GROUP = "housekeeping"
MIN_ARRAYS = 25
GENS = ("1st: chronological", "2nd: phenotypic and mortality", "3rd: pace of ageing", "mitotic and stochastic")


def residual(y: np.ndarray, x: np.ndarray) -> np.ndarray:
    return y - np.polyval(np.polyfit(x, y, 1), x)


def run(ctx: Context) -> list[Path]:
    features, _, membership = _features(ctx.paths, ctx.rng(120_000))
    probes = pl.read_parquet(AnnotationLayout(ctx.paths).probes_450k).filter(pl.col("cpg").is_in(features))
    mitotic = mitotic_clocks.load(ctx.paths.root)  # epiTOC2/3, HypoClock, RepliTali, epiCMIT, scored per group here
    if mitotic is None:  # without the coefficient cache the clock CpGs could not be kept out of B and F
        raise FileNotFoundError(
            f"clock_drift: no mitotic coefficients in {mitotic_clocks.DIR}; run scripts/fetch_mitotic_clocks.py"
        )
    # every CpG a mitotic clock reads (EpiTOC1's included) stays out of B and F, so a clock and the drift measures
    # never share a probe (Codex review 2026-11-25: epiTOC and epiCMIT CpGs sat in the matched background)
    clock_cpgs = mitotic_clocks.cpgs(mitotic) if mitotic is not None else set()
    rows, coverage = [], []
    for name, spec in specs().items():
        if spec.get("annotation", "human") != "human":
            continue
        gse = spec["accession"]
        betas_path = ctx.paths.root / SERIES / f"{gse}_cpgs.parquet"
        clocks_path = ctx.paths.root / CLOCK_SCORES / f"{gse}_clocks.csv"
        unmasked = ctx.paths.root / CLOCK_SCORES / f"{gse}_cpgs.parquet"
        if not (betas_path.exists() and clocks_path.exists()):
            continue
        long = pl.read_csv(clocks_path, schema_overrides={"sample": pl.String}).select("sample", "clock", "prediction")
        betas = pl.read_parquet(betas_path).filter(pl.col("cpg").is_in(features) & ~pl.col("cpg").is_in(clock_cpgs))
        mb = None
        available = set(betas.columns) & set(long["sample"].to_list())
        if mitotic is not None and unmasked.exists():
            mb = pl.scan_parquet(unmasked).filter(pl.col("cpg").is_in(clock_cpgs)).collect()
            available &= set(mb.columns)
            # the clock track's own QC as well as the rebuild's (selection applies the latter)
            available &= set(
                reprocessed.read_qc(ctx.paths, gse, sesame_dir=CLOCK_TRACK).filter(pl.col("passed"))["sample"]
            )
        chosen = selection(ctx.paths, name, spec, available)
        if chosen is None:
            continue
        groups, dropped = chosen
        if dropped:
            betas = betas.filter(~pl.col("cpg").is_in(dropped))
        base = long.cast({"prediction": pl.Float64}).pivot(on="clock", index="sample", values="prediction")
        if base.height != long["sample"].n_unique():
            raise ValueError(f"clock_drift: {name}: duplicate sample ids in {clocks_path.name}")
        for label, s in groups.items():
            s = s.drop_nulls("age")
            if s.height < MIN_ARRAYS:
                continue
            samples = s["sample"].to_list()
            scores = base
            if mb is not None:
                extra, cover = mitotic_clocks.score(mb, samples, mitotic)
                coverage += [{"series": name, "group": label, **r} for r in cover.to_dicts()]
                if extra.height:
                    scores = base.join(
                        extra.pivot(on="clock", index="sample", values="prediction"),
                        on="sample",
                        how="left",
                        maintain_order="left",
                    )
            sub = betas.select("cpg", *samples)
            x = sub.select(samples).to_numpy().T.astype(float)
            ok = ~np.isnan(x).any(axis=0)
            kept = [c for c, k in zip(sub["cpg"].to_list(), ok, strict=True) if k]
            sets = _sets(kept, membership)
            if GROUP not in sets:
                continue
            print(
                f"clock_drift: {name} / {label}: {len(samples)} arrays, {len(kept)} CpGs", file=sys.stderr, flush=True
            )
            per = loo_scores(x[:, ok], _islands(kept, probes), sets)
            b, f = per[f"B_{GROUP}"], per[f"F_{GROUP}"]
            age = s["age"].to_numpy().astype(float)
            clk = s.select("sample").join(scores, on="sample", how="left", validate="1:1", maintain_order="left")
            if clk["sample"].to_list() != samples:
                raise ValueError(f"clock_drift: {name} / {label}: clock scores out of the arrays' order")
            for clock in [c for c in clk.columns if c != "sample"]:
                v = clk[clock].to_numpy().astype(float)
                use = np.isfinite(v)  # an array below a clock's own coverage carries no score for that clock
                if use.sum() < MIN_ARRAYS or np.std(v[use]) == 0:
                    continue
                acc = residual(v[use], age[use])
                bu, fu = b[use], f[use]
                rows.append(
                    {
                        "series": name,
                        "group": label,
                        "sensitivity": bool(SENSITIVITY.search(name)),
                        "arrays": len(samples),
                        "scored": int(use.sum()),
                        "cpgs": len(kept),
                        "clock": clock,
                        "generation": GENERATION.get(clock, "other"),
                        "valid": valid(clock, label),
                        "r_B": float(np.corrcoef(acc, bu)[0, 1]) if np.std(bu) > 0 else float("nan"),
                        "r_F": float(np.corrcoef(acc, fu)[0, 1]) if np.std(fu) > 0 else float("nan"),
                    }
                )
    if not rows:
        print("clock_drift: nothing to score", file=sys.stderr)
        return []
    out = ctx.out_dir("clock_drift")
    table = pl.DataFrame(rows)
    write_table(table, out / "correlations", csv_max_rows=10_000)
    if coverage:
        write_table(pl.DataFrame(coverage), out / "mitotic_coverage", csv_max_rows=10_000)
    return [draw(table.filter(~pl.col("sensitivity")), ctx.figure_path("clock_drift"))]


def redraw(ctx: Context) -> list[Path]:
    """Figure 7 again from ``correlations``, with nothing recomputed."""
    table = pl.read_parquet(ctx.paths.output / "clock_drift" / "correlations.parquet")
    return [draw(table.filter(~pl.col("sensitivity")), ctx.figure_path("clock_drift"))]


def draw(table: pl.DataFrame, path: Path) -> Path:
    plots.print_style()  # Figure 7, at the page width it prints at
    fig, axes = plots.plt.subplots(1, 2, figsize=(plots.PAGE, 2.8), sharey=True, layout="constrained")
    d = table.filter(pl.col("generation").is_in(GENS))
    for ax, col, title, letter in (
        (axes[0], "r_F", "With the shield share F", "a"),
        (axes[1], "r_B", "With look-alike drift B", "b"),
    ):
        for i, g in enumerate(GENS):
            v = d.filter(pl.col("generation") == g)[col].drop_nans().to_numpy()
            if v.size:
                ax.scatter(
                    np.full(v.size, i) + np.random.default_rng(i).normal(0, 0.07, v.size),
                    v,
                    s=5,
                    lw=0,
                    alpha=0.5,
                    color=plots.PALETTE[i],
                )
                ax.plot([i - 0.25, i + 0.25], [np.median(v)] * 2, color=plots.INK, lw=1.5)
        ax.axhline(0, color=plots.MUTED, lw=0.6, ls="--")
        names = [g.replace(": ", "\n").replace(" and ", "\nand ").replace(" of ", " of\n") for g in GENS]
        ax.set_xticks(range(len(GENS)), names)
        ax.set_title(title)
        plots.panel_letter(ax, letter)
    axes[0].set_ylabel("r, clock acceleration with the drift measure\n(each dot: one clock in one tissue group)")
    return plots.save(fig, path)


# ------------------------------------------------------------------------ solo-WCGW loss with age, neurons and blood
#: sorted-neuron series of ``config/series`` whose HypoClock loss with age is set against blood
NEURON_SERIES = ("neurons", "neurons_parietal")
AGE_DRAWS = 2000


def age_slope(y: np.ndarray, age: np.ndarray, covariates: np.ndarray | None, rng: np.random.Generator, draws: int):
    """OLS slope of ``y`` per decade of age (covariates held), and the slope of every resample of people."""
    x = np.column_stack([np.ones(age.size), age / 10.0] + ([covariates] if covariates is not None else []))

    def fit(rows: np.ndarray) -> float:
        coef, *_ = np.linalg.lstsq(x[rows], y[rows], rcond=None)
        return float(coef[1])

    every = np.arange(age.size)
    boot = np.array([fit(rng.integers(0, age.size, age.size)) for _ in range(draws)])
    return fit(every), boot


def hypoclock_rows(label: str, tissue: str, source: str, hypo, age, covariates, cov_label, rng, draws):
    """One row: HypoClock (mean beta over its PMD solo-WCGW CpGs) per decade of age; loss is its negative."""
    ok = np.isfinite(hypo) & np.isfinite(age)
    cov = covariates[ok] if covariates is not None else None
    slope, boot = age_slope(hypo[ok], age[ok], cov, rng, draws)
    row = {
        "group": label,
        "tissue": tissue,
        "source": source,
        "covariates": cov_label,
        "arrays": int(ok.sum()),
        "age_min": float(age[ok].min()),
        "age_max": float(age[ok].max()),
        "loss_per_decade": -slope,
        "ci_low": float(np.quantile(-boot, 0.025)),
        "ci_high": float(np.quantile(-boot, 0.975)),
    }
    return row, -boot


def neuron_blood_ratios(rows: list[dict], boots: list[np.ndarray]) -> pl.DataFrame:
    """Every neuron group's loss per decade over every blood group's, with a 95 % interval from the two groups'
    independent resamples (theory run 02, "division drives the background": refuted if neurons lose half as much as
    blood or more). A ratio whose blood loss is not above 0 in 97.5 % of draws gets no interval."""
    out = []
    for i, n in enumerate(rows):
        if n["tissue"] != "neurons":
            continue
        for j, b in enumerate(rows):
            if b["tissue"] != "blood":
                continue
            den = boots[j]
            ratio = boots[i] / np.where(den > 0, den, np.nan)
            defined = np.isfinite(ratio).mean() >= 0.975
            out.append(
                {
                    "neurons": n["group"],
                    "blood": f"{b['group']} ({b['covariates']})",
                    "ratio": n["loss_per_decade"] / b["loss_per_decade"] if b["loss_per_decade"] > 0 else np.nan,
                    "ci_low": float(np.nanquantile(ratio, 0.025)) if defined else np.nan,
                    "ci_high": float(np.nanquantile(ratio, 0.975)) if defined else np.nan,
                }
            )
    return pl.DataFrame(out)


def run_hypoclock_age(ctx: Context) -> list[Path]:
    """``entropy-age figures hypoclock_age``: HypoClock's change with age in sorted neurons (the sorted-neuron series
    groups, clock track) and in blood (EPIC-Italy, the same clock track, with and without its 11 cell fractions; Hannum,
    deposited betas). Writes ``clock_drift/hypoclock_age`` and ``hypoclock_age_ratios``."""
    from entropy_age.data.cohorts import layout as cohort_layout
    from entropy_age.experiments.tissue_contrast import _matrix

    mitotic = mitotic_clocks.load(ctx.paths.root)
    if mitotic is None:
        raise FileNotFoundError(f"hypoclock_age: no mitotic coefficients in {mitotic_clocks.DIR}")
    clock_cpgs = mitotic_clocks.cpgs(mitotic)
    rng = ctx.rng(9400)
    rows, boots = [], []

    def add(label, tissue, source, frame, samples, age, covariates=None, cov_label="none"):
        scores, cover = mitotic_clocks.score(frame, samples, mitotic)
        hypo = scores.filter(pl.col("clock") == "HypoClock")
        if hypo.is_empty():
            print(f"hypoclock_age: {label}: HypoClock fails coverage; left out", file=sys.stderr)
            return
        values = pl.DataFrame({"sample": samples}).join(hypo, on="sample", how="left", maintain_order="left")
        row, boot = hypoclock_rows(
            label,
            tissue,
            source,
            values["prediction"].to_numpy().astype(float),
            age,
            covariates,
            cov_label,
            rng,
            AGE_DRAWS,
        )
        share = cover.filter(pl.col("clock") == "HypoClock")["median_weight_share"][0]
        rows.append(row | {"median_weight_share": share})
        boots.append(boot)

    for name in NEURON_SERIES:
        spec = specs()[name]
        gse = spec["accession"]
        unmasked = ctx.paths.root / CLOCK_SCORES / f"{gse}_cpgs.parquet"
        if not unmasked.exists():
            print(f"hypoclock_age: {unmasked} missing; {name} left out", file=sys.stderr)
            continue
        mb = pl.scan_parquet(unmasked).filter(pl.col("cpg").is_in(clock_cpgs)).collect()
        available = set(mb.columns) & set(
            reprocessed.read_qc(ctx.paths, gse, sesame_dir=CLOCK_TRACK).filter(pl.col("passed"))["sample"]
        )
        chosen = selection(ctx.paths, name, spec, available)
        if chosen is None:
            continue
        for label, s in chosen[0].items():
            s = s.drop_nulls("age")
            add(label, "neurons", f"{gse}, SeSAMe clock track", mb, s["sample"].to_list(), s["age"].to_numpy())

    unmasked = ctx.paths.root / CLOCK_SCORES / "GSE51032_cpgs.parquet"
    people = ctx.paths.output / "incident_cancer_rsesame" / "per_person.parquet"
    if unmasked.exists() and people.exists():
        mb = pl.scan_parquet(unmasked).filter(pl.col("cpg").is_in(clock_cpgs)).collect()
        p = pl.read_parquet(people).with_columns(pl.col("sample").cast(pl.String))
        p = p.filter(pl.col("sample").is_in(mb.columns[1:])).drop_nulls("age")
        fractions = [c for c in p.columns if c.startswith("fraction_")]
        samples, age = p["sample"].to_list(), p["age"].to_numpy()
        source = "GSE51032, SeSAMe clock track"
        add("blood (EPIC-Italy)", "blood", source, mb, samples, age)
        cells = p.select(fractions).to_numpy()
        add("blood (EPIC-Italy)", "blood", source, mb, samples, age, cells, f"{len(fractions)} cell fractions")
    else:
        print("hypoclock_age: EPIC-Italy clock track or per-person table missing; left out", file=sys.stderr)

    lay = cohort_layout("hannum", ctx.paths)
    if lay.betas.exists():
        s = pl.read_parquet(lay.samples).drop_nulls("age").sort("age", "sample")
        m = _matrix("hannum", ctx.paths, s["sample"].to_list(), sorted(clock_cpgs))
        frame = pl.DataFrame({"cpg": m.features}).with_columns(
            [pl.Series(name, m.values[i]) for i, name in enumerate(s["sample"].to_list())]
        )
        add("blood (Hannum)", "blood", "Hannum, deposited betas", frame, s["sample"].to_list(), s["age"].to_numpy())

    if not rows:
        print("hypoclock_age: nothing scored", file=sys.stderr)
        return []
    out = ctx.out_dir("clock_drift")
    write_table(pl.DataFrame(rows), out / "hypoclock_age")
    return [write_table(neuron_blood_ratios(rows, boots), out / "hypoclock_age_ratios")]
