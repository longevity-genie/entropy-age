"""The clock atlas: every scored clock in every rebuilt series group (RESEARCH_PLAN, ideas 1 and 6; Anton, 2026-11-24:
"having so many samples and not computing all possible and legit methylation clocks on them is a crime").

Input: ``data/interim/clocks/series/<GSE>_clocks.csv`` (scripts/clocks_biolearn.py on each rebuilt series; clocks
failing the coverage rule are absent) and the groups of ``config/series`` (ages, donors, one array per donor, as the
gap runs use them). Per group and clock: arrays, the correlation of the prediction with age, the median absolute
error where the clock's output is years, and whether the clock is valid in that tissue (trained on it, or
pan-tissue); a clock outside its tissue is kept as a negative control, never dropped. Per group: the median
correlation between the accelerations (residual on age) of its valid adult clocks, the agreement.

Writes ``clock_atlas/clocks`` and ``clock_atlas/agreement`` and a figure: groups by clock, coloured by the
correlation with age, clocks ordered by generation, invalid cells hatched. ``entropy-age figures clock_atlas``.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import polars as pl
from scipy import stats

from entropy_age import plots
from entropy_age.data import reprocessed
from entropy_age.experiments.clock_increment import GENERATION
from entropy_age.experiments.common import Context, write_table
from entropy_age.experiments.series import groups_of, series_table, specs

#: clock scores from the clock track (protocol change 4: SeSAMe without the design-flag mask)
CLOCKS = Path("data/interim/clocks/series_unmasked")
MIN_ARRAYS = 15
#: clocks trained on blood (or saliva) only; any other kept clock is treated as valid everywhere except where
#: TISSUE_ONLY names its tissue
BLOOD = {
    "Hannum",
    "Lin",
    "PhenoAge",
    "HRSInCHPhenoAge",
    "GrimAgeV1",
    "GrimAgeV2",
    "DunedinPACE",
    "Zhang_10",
    "Weidner",
    "Garagnani",
    "VidalBralo",
    "Bocklandt",
    "YingCausAge",
    "YingDamAge",
    "YingAdaptAge",
}
TISSUE_ONLY = {"DNAmClockCortical": "cortex|brain|amygdala|hippocamp|neuron", "PEDBE": "buccal|cheek"}
PAN = {"Horvathv1", "Horvathv2", "EpiTOC1", "StocH", "epiTOC2", "epiTOC3", "HypoClock", "RepliTali", "epiCMIT"}
BLOOD_WORDS = re.compile(r"blood|pbmc|leukocyte|monocyte|lymphocyte|cd4|cd8|neutrophil", re.I)
YEARS = "Age (Years)"


def valid(clock: str, group: str) -> bool:
    if clock in PAN:
        return True
    if clock in BLOOD:
        return bool(BLOOD_WORDS.search(group))
    if clock in TISSUE_ONLY:
        return bool(re.search(TISSUE_ONLY[clock], group, re.I))
    return False  # trait, gestational and other predictors: negative controls in adult tissue


def residual(y: np.ndarray, x: np.ndarray) -> np.ndarray:
    coef = np.polyfit(x, y, 1)
    return y - np.polyval(coef, x)


def run(ctx: Context) -> list[Path]:
    rows, agreement = [], []
    for name, spec in specs().items():
        if spec.get("annotation", "human") != "human":
            continue
        gse = spec["accession"]
        path = ctx.paths.root / CLOCKS / f"{gse}_clocks.csv"
        table = series_table(ctx.paths, spec)
        if not (path.exists() and table is not None and reprocessed.available(ctx.paths, gse)):
            print(f"clock_atlas: {name}: no clock scores or matrix for {gse}", file=sys.stderr)
            continue
        scores = pl.read_csv(path)
        usable = reprocessed.read_qc(ctx.paths, gse).filter(pl.col("passed"))["sample"].to_list()
        for label, s in groups_of(table, spec, usable, set()).items():
            wide = (
                s.select("sample", "age")
                .join(
                    scores.pivot(on="clock", index="sample", values="prediction"),
                    on="sample",
                    how="inner",
                    maintain_order="left",
                )
                .drop_nulls("age")
            )
            if wide.height < MIN_ARRAYS:
                continue
            age = wide["age"].to_numpy().astype(float)
            output = dict(scores.select("clock", "output").unique(maintain_order=True).iter_rows())
            accs = {}
            for clock in [c for c in wide.columns if c not in ("sample", "age")]:
                pred = wide[clock].to_numpy().astype(float)
                if not np.all(np.isfinite(pred)) or np.std(pred) == 0:
                    continue
                ok = valid(clock, label)
                rows.append(
                    {
                        "series": name,
                        "accession": gse,
                        "group": label,
                        "clock": clock,
                        "generation": GENERATION.get(clock, "other"),
                        "valid": ok,
                        "arrays": wide.height,
                        "age_min": float(age.min()),
                        "age_max": float(age.max()),
                        "r_age": float(np.corrcoef(pred, age)[0, 1]),
                        "median_abs_error": float(np.median(np.abs(pred - age)))
                        if output.get(clock) == YEARS
                        else None,
                    }
                )
                if ok and output.get(clock) == YEARS:
                    accs[clock] = residual(pred, age)
            if len(accs) >= 2:
                r = np.corrcoef(np.column_stack(list(accs.values())), rowvar=False)
                pairs = r[np.triu_indices_from(r, k=1)]
                agreement.append(
                    {
                        "series": name,
                        "group": label,
                        "arrays": wide.height,
                        "clocks": len(accs),
                        "median_pair_r": float(np.median(pairs)),
                        "min_pair_r": float(pairs.min()),
                        "clock_names": ", ".join(accs),
                    }
                )
    if not rows:
        print("clock_atlas: no series with clock scores yet", file=sys.stderr)
        return []
    out = ctx.out_dir("clock_atlas")
    table = pl.DataFrame(rows)
    write_table(table, out / "clocks", csv_max_rows=10_000)
    write_table(pl.DataFrame(agreement), out / "agreement")
    return [draw(table, ctx.figure_path("clock_atlas"))]


#: ``clock_cpgs`` composition names -> clock atlas (biolearn) names; the 16 clocks both tables carry
COMPOSITION_NAMES = {
    "Horvath 2013": "Horvathv1",
    "Horvath skin & blood": "Horvathv2",
    "Hannum": "Hannum",
    "Lin": "Lin",
    "Zhang 10": "Zhang_10",
    "PhenoAge": "PhenoAge",
    "DunedinPACE": "DunedinPACE",
    "Cortical": "DNAmClockCortical",
    "DNAm telomere length": "DNAmTL",
    "epiTOC1": "EpiTOC1",
    "StocH": "StocH",
    "StocP": "StocP",
    "StocZ": "StocZ",
    "CausAge": "YingCausAge",
    "DamAge": "YingDamAge",
    "AdaptAge": "YingAdaptAge",
}
#: a clock "tracks age" in a group when its prediction correlates with age above this (``clock_disagreement``'s guard)
TRACKS_AGE_R = 0.5


def housekeeping_validity(composition: pl.DataFrame, clocks: pl.DataFrame) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Theory run 02, refuting test "validity from active CpGs": does a clock's share of CpGs at housekeeping
    promoters (``clock_cpgs/composition``) go with how widely it is valid across the atlas's groups?

    Per clock: the share of its groups where the atlas counts it valid (``valid``: a rule from its training tissue,
    so the pan-tissue clocks are valid everywhere by construction), and the share where it tracks age empirically
    (r with age above ``TRACKS_AGE_R``), the second read from the data alone. Spearman rank correlations of the
    housekeeping share with each, over the clocks both tables carry, and over the subset trained on age (whose
    empirical tracking is a fair measure; mortality, pace, telomere and mitotic targets need not track age)."""
    per = (
        clocks.group_by("clock", maintain_order=True)
        .agg(
            pl.len().alias("groups"),
            pl.col("valid").mean().alias("valid_share"),
            (pl.col("r_age") > TRACKS_AGE_R).mean().alias("tracks_age_share"),
            pl.col("r_age").median().alias("median_r_age"),
        )
        .sort("clock")
    )
    comp = composition.filter(pl.col("clock").is_in(list(COMPOSITION_NAMES))).select(
        pl.col("clock").replace_strict(COMPOSITION_NAMES).alias("clock"),
        pl.col("clock").alias("composition_name"),
        "kind",
        "share_housekeeping",
    )
    joined = comp.join(per, on="clock", how="inner", maintain_order="left")
    age_trained = joined.filter(pl.col("kind").is_in(["chronological", "stochastic", "causal"]))
    rows = []
    for subset, frame in (("all clocks", joined), ("age-trained clocks", age_trained)):
        for measure in ("valid_share", "tracks_age_share", "median_r_age"):
            x, y = frame["share_housekeeping"].to_numpy(), frame[measure].to_numpy()
            ok = np.isfinite(x) & np.isfinite(y)
            if ok.sum() >= 4 and np.ptp(x[ok]) > 0 and np.ptp(y[ok]) > 0:
                rho, p = stats.spearmanr(x[ok], y[ok])
            else:
                rho, p = float("nan"), float("nan")
            rows.append({"subset": subset, "measure": measure, "clocks": int(ok.sum()), "spearman": rho, "p": p})
    return joined, pl.DataFrame(rows)


def run_housekeeping(ctx: Context) -> list[Path]:
    """``entropy-age figures clock_atlas_housekeeping`` (light: two tracked tables, after ``figures clocks`` and
    ``figures clock_atlas``)."""
    comp_path = ctx.paths.output / "clock_cpgs" / "composition.csv"
    atlas_path = ctx.paths.output / "clock_atlas" / "clocks.csv"
    missing = [str(p) for p in (comp_path, atlas_path) if not p.exists()]
    if missing:
        print(f"clock_atlas_housekeeping: {', '.join(missing)} missing. Nothing was run.", file=sys.stderr)
        return []
    joined, table = housekeeping_validity(pl.read_csv(comp_path), pl.read_csv(atlas_path, infer_schema_length=None))
    out = ctx.out_dir("clock_atlas")
    write_table(joined, out / "housekeeping_validity_clocks")
    return [write_table(table, out / "housekeeping_validity")]


#: what tells a series apart from another of the same tissue and accession, for the figure's row labels
QUALIFIERS = {
    "_450k_no_field_d10": "450k, tumour-field CpGs out (0.10)",
    "_450k_no_field_d20": "450k, tumour-field CpGs out (0.20)",
    "_450k": "450k",
    "_epicv2": "EPICv2",
    "_epic": "EPIC",
    "_mammal40": "mammalian array",
}


def row_label(series: str, accession: str, group: str) -> str:
    """A readable row label: the group, then the accession unless the group names it, then what tells the series
    apart from another of the same accession (platform, CpGs left out)."""
    parts = [] if accession in group else [accession]
    parts += [q for suffix, q in QUALIFIERS.items() if series.endswith(suffix)][:1]
    group = group.replace("_", " ")
    return f"{group} ({', '.join(parts)})" if parts else group


def draw(table: pl.DataFrame, path: Path) -> Path:
    """Groups by clock at the page width it prints (Figure S23): row and column labels 6 pt, title 7.5 pt."""
    gens = [
        "1st: chronological",
        "2nd: phenotypic and mortality",
        "3rd: pace of ageing",
        "mitotic and stochastic",
        "other",
    ]
    clocks = (
        table.group_by("clock", "generation")
        .agg(pl.col("valid").sum().alias("n_valid"))
        .with_columns(rank=pl.col("generation").replace_strict({g: i for i, g in enumerate(gens)}, default=9))
        .sort("rank", "n_valid", "clock", descending=[False, True, False])["clock"]
        .to_list()
    )
    groups = table.select("series", "accession", "group").unique(maintain_order=True).sort("series", "group")
    labels = [row_label(*r) for r in groups.iter_rows()]
    grid = np.full((len(labels), len(clocks)), np.nan)
    invalid = np.zeros_like(grid, dtype=bool)
    index = {(s, g): i for i, (s, _, g) in enumerate(groups.iter_rows())}
    for row in table.iter_rows(named=True):
        i, j = index[(row["series"], row["group"])], clocks.index(row["clock"])
        grid[i, j] = row["r_age"]
        invalid[i, j] = not row["valid"]
    plots.print_style()
    fig, ax = plots.plt.subplots(figsize=(plots.PAGE, 0.1 * len(labels) + 1.9), layout="constrained")
    im = ax.imshow(grid, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    yy, xx = np.nonzero(invalid & np.isfinite(grid))
    ax.scatter(xx, yy, marker="x", s=5, color=plots.INK, lw=0.4)
    ax.set_xticks(range(len(clocks)), clocks, rotation=90, fontsize=6)
    ax.set_yticks(range(len(labels)), labels, fontsize=6)
    ax.tick_params(length=1.5, pad=1)
    fig.suptitle(
        "Each clock's correlation with age in each tissue group (rebuilt raw arrays); ×, outside the clock's tissue",
        x=0.01,
        ha="left",
        fontsize=7.5,
        fontweight="bold",
    )
    bar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01, aspect=40)
    bar.set_label("r with age", fontsize=6.5)
    bar.ax.tick_params(labelsize=6)
    return plots.save(fig, path)


def redraw(ctx: Context) -> list[Path]:
    """Figure S23 again from ``clock_atlas/clocks``, with nothing recomputed."""
    return [draw(pl.read_parquet(ctx.paths.output / "clock_atlas" / "clocks.parquet"), ctx.figure_path("clock_atlas"))]
