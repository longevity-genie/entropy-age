"""Do drift and the shield in blood mark later death? St. Jude Lifetime cohort (roadmap RM28, third cohort)

SJLIFE (GSE314261): blood (PBMC) of about 4,700 childhood-cancer survivors and 340 community controls on the EPIC
array, with age, sex, diagnosis, 19 treatment exposures and, for those who have died, the age at death. GEO gives
no censoring date for the living, so this is a logistic model of having died by the data freeze, with age at the
draw held (older survivors have had longer to die), sex, survivor or control, and the main exposures (chest and
brain radiation, anthracyclines, alkylating agents). Each person's first draw is used.

The breast-cancer result in EPIC-Italy (C12, drift B at unprotected promoters) is the reason to look here first:
B, the shield's share F and the signed shift S per person, against one reference fitted on everyone (with
thousands of people a person's own weight in it is negligible), and published clocks' accelerations, each per SD.
Deaths more than 2 years after the draw are tested separately. No control has died, so models use survivors only.
Each is also fitted with mean methylation of the loaded CpGs and 11 blood-cell fractions held and the measure
centred within its array chip (as in ``incident_cancer``).

``entropy-age figures sjlife`` (as a Slurm job; the 28 GB processed table). With ``ENTROPY_AGE_BETAS=sesame`` the
betas are the R SeSAMe rebuild from raw IDATs (roadmap RM41; output ``sjlife_deaths_rsesame``): arrays by GSM, those
failing detection left out and counted, a person whose first draw failed left out rather than moved to a later
draw (as the deposited run treats a first draw absent from the table). pOOBAH masks single values in a rebuild, so
there a CpG may miss up to ``MAX_MISSING`` of the people and its missing values take the CpG's median, where the
deposited run asks for complete CpGs. Without a rebuild on disk the run refuses and runs nothing.
"""

from __future__ import annotations

import gzip
import sys
from pathlib import Path

import numpy as np
import polars as pl
from scipy import stats

from entropy_age import plots
from entropy_age.data import reprocessed
from entropy_age.data.clocks import ClockLayout, read_clock
from entropy_age.data.cohorts import _characteristics
from entropy_age.experiments.common import Context, dummies, max_missing, write_table
from entropy_age.experiments.incident_cancer import _group_means, logit
from entropy_age.experiments.per_person import _islands, _sets, score_against
from entropy_age.experiments.shield_clocks import linear_score
from entropy_age.experiments.stochastic_component import EPIDISH, deconvolve
from entropy_age.experiments.syndromes import matrix_path
from entropy_age.experiments.tissue_contrast import _features
from entropy_age.protection import fit_reference

GSE = "GSE314261"
TABLE = "GSE314261_SJLIFE_IlluminaEPIC_proccessed.txt.gz"
CLOCKS_USED = ("Horvath 2013", "Hannum", "PhenoAge", "DunedinPACE", "Zhang 2019")
GROUPS = ("core_essential", "housekeeping")
EXPOSURES = (
    "treatment_potential_chest_5",
    "treatment_potential_brain_5",
    "treatment_anthracyclines_5",
    "treatment_alkylating_classic_5",
)
LAG = 2.0
JOINT_WITH = ("DunedinPACE", "PhenoAge")  # the clocks each drift measure is fitted beside
MAX_MISSING = 0.05  # rebuilt betas only: the share of people a CpG may miss (pOOBAH masks single values)


def read_people(matrix: Path) -> pl.DataFrame:
    """One row per sample: accession, barcode, title, age, sex, group, diagnosis, exposures, age at death."""
    chars = _characteristics(matrix)
    barcodes = titles = None
    with gzip.open(matrix, "rt") as handle:
        for line in handle:
            cells = [c.strip().strip('"') for c in line.rstrip("\n").split("\t")[1:]]
            if line.startswith("!Sample_description") and barcodes is None:
                barcodes = cells
            elif line.startswith("!Sample_title"):
                titles = cells
            if barcodes is not None and titles is not None:
                break
    acc = chars["sample"].to_list()
    death = "age at death" if "age at death" in chars.columns else None
    return chars.with_columns(barcode=pl.Series(barcodes[: len(acc)]), title=pl.Series(titles[: len(acc)])).select(
        "sample",
        "barcode",
        "title",
        pl.col("age").cast(pl.Float64, strict=False),
        (pl.col("Sex") == "female").alias("female"),
        (pl.col("group") == "cancer survivor").alias("survivor"),
        pl.col("diagnostic group").fill_null("control").alias("diagnosis"),
        *(pl.col(e).cast(pl.Float64, strict=False).fill_null(0.0) for e in EXPOSURES if e in chars.columns),
        (pl.col(death).cast(pl.Float64, strict=False) if death else pl.lit(None, dtype=pl.Float64)).alias(
            "age_at_death"
        ),
    )


def first_draws(people: pl.DataFrame) -> pl.DataFrame:
    """Each person's earliest draw: titles of repeated draws share the part before ``_``."""
    return (
        people.with_columns(person=pl.col("title").str.split("_").list.first())
        .sort("age")
        .unique(subset="person", keep="first", maintain_order=True)
    )


def stream_header(table: Path) -> list[str]:
    with gzip.open(table, "rt") as handle:
        return handle.readline().rstrip("\n").split(",")


def stream_rows(table: Path, wanted: set[str], columns: list[str]) -> tuple[list[str], np.ndarray]:
    """The rows of ``wanted`` CpGs for ``columns`` (samples x CpGs), reading the gzip line by line."""
    with gzip.open(table, "rt") as handle:
        header = handle.readline().rstrip("\n").split(",")
        index = np.array([header.index(c) for c in columns])
        names, rows = [], []
        for line in handle:
            cpg, _, rest = line.partition(",")
            if cpg.strip('"') not in wanted:
                continue
            cells = np.array(rest.rstrip("\n").split(","), dtype=object)
            values = np.array([float(v) if v not in ("", "NA") else np.nan for v in cells[index - 1]])
            names.append(cpg.strip('"'))
            rows.append(values)
    return names, np.array(rows).T


def rebuilt_rows(paths, wanted: set[str], samples: list[str]) -> tuple[list[str], np.ndarray, list[str]]:
    """The rebuilt betas of ``wanted`` CpGs for the arrays of ``samples`` (GSMs) that pass detection: the CpGs found
    (sorted), people x CpGs, and the samples kept, in the order of ``samples``. Read chunk by chunk, each cut to
    ``wanted`` before it is joined, since the whole rebuild (5,000 arrays x 866,000 probes) does not fit in memory.
    Raises when the series was not rebuilt."""
    if not reprocessed.available(paths, GSE):
        where = reprocessed.series_dir(paths, GSE)
        raise FileNotFoundError(f"{GSE} has no R SeSAMe rebuild in {where}; run scripts/sesame_preprocess.R")
    passed = set(reprocessed.read_qc(paths, GSE).filter(pl.col("passed"))["sample"].to_list())
    ask, frame = set(samples) & passed, None
    for chunk in sorted(reprocessed.series_dir(paths, GSE).glob(f"{GSE}.betas.chunk*.parquet")):
        seen = set(frame.columns) if frame is not None else set()
        cols = [c for c in pl.read_parquet_schema(chunk).names()[1:] if c in ask and c not in seen]
        if not cols:
            continue
        part = pl.scan_parquet(chunk).filter(pl.col("probe").is_in(sorted(wanted))).select("probe", *cols).collect()
        frame = part if frame is None else frame.join(part, on="probe", how="full", coalesce=True)
    kept = [c for c in samples if frame is not None and c in frame.columns]
    if not kept:
        return [], np.empty((0, 0)), []
    frame = frame.sort("probe")
    return frame["probe"].to_list(), frame.select(kept).to_numpy().T.astype(float), kept


def fill_missing(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """``x`` (people x CpGs) with each missing value replaced by its CpG's median, and the mask of CpGs that have a
    measured value at all (the others stay NaN; the caller drops them)."""
    measured = np.isfinite(x).any(axis=0)
    out = x.copy()
    medians = np.nanmedian(x[:, measured], axis=0) if measured.any() else np.empty(0)
    block = out[:, measured]
    gaps = np.isnan(block)
    block[gaps] = np.broadcast_to(medians, block.shape)[gaps]
    out[:, measured] = block
    return out, measured


def reference_scores(x: np.ndarray, island: np.ndarray, sets: dict) -> dict[str, np.ndarray]:
    """Everyone's scores against one reference fitted on everyone (for cohorts of thousands)."""
    member = np.any([s for s, _ in sets.values()], axis=0)
    return score_against(x, fit_reference(x, island, ~member), sets)


def death_rows(people: pl.DataFrame, measures: dict[str, np.ndarray], extra: np.ndarray | None = None) -> list[dict]:
    """Odds ratio of having died per SD, among survivors (no control has died); with ``extra`` (people x
    covariates: mean beta, cell fractions) also adjusted, the measure then centred within its array chip."""
    age = people["age"].to_numpy()
    died = people["age_at_death"].is_not_null().to_numpy()
    years = (people["age_at_death"].fill_null(np.inf) - people["age"]).to_numpy()
    base = [age, people["female"].to_numpy().astype(float)]
    exposures = [people[e].to_numpy() for e in EXPOSURES if e in people.columns]
    survivor = people["survivor"].to_numpy()
    chip = people["barcode"].str.split("_").list.first().to_numpy() if "barcode" in people.columns else None
    rows = []
    for lagged in (False, True):
        keep = survivor & (~died | (years > LAG)) if lagged else survivor
        y = died[keep].astype(float)
        if y.sum() < 20:
            continue
        diag = dummies(people["diagnosis"].to_numpy()[keep])
        for name, v in measures.items():
            z = (v - v.mean()) / v.std(ddof=1)
            for adjusted in (False, True) if extra is not None else (False,):
                zz = z
                if adjusted and chip is not None:
                    zz = z - _group_means(z, chip)
                    zz = zz / zz.std(ddof=1)
                cols = [np.ones(keep.sum()), zz[keep], *(b[keep] for b in base), *(e[keep] for e in exposures)]
                if adjusted:
                    e = extra[keep]
                    cols.append(e[:, e.std(axis=0) > 0])
                design = np.column_stack([*cols, diag[:, diag.std(axis=0) > 0]])
                beta, se = logit(y, design)
                rows.append(
                    {
                        "subset": "survivors",
                        "lag_over_2y": lagged,
                        "adjusted": adjusted,
                        "measure": name,
                        "deaths": int(y.sum()),
                        "alive": int((1 - y).sum()),
                        "odds_ratio": float(np.exp(beta[1])),
                        "low": float(np.exp(beta[1] - 1.96 * se[1])),
                        "high": float(np.exp(beta[1] + 1.96 * se[1])),
                        "p": float(2 * stats.norm.sf(abs(beta[1] / se[1]))),
                    }
                )
    return rows


def joint_rows(
    people: pl.DataFrame, measures: dict[str, np.ndarray], beside: tuple[str, ...] = JOINT_WITH
) -> list[dict]:
    """Each drift measure and one clock in the same model of death among survivors (all deaths): does the measure
    add to the clock? Both are centred within the array chip and scaled to SD 1; age, sex, treatment exposures and
    diagnosis are held. Two rows per model, the measure's and the clock's."""
    survivor = people["survivor"].to_numpy()
    y = people["age_at_death"].is_not_null().to_numpy()[survivor].astype(float)
    chip = people["barcode"].str.split("_").list.first().to_numpy() if "barcode" in people.columns else None

    def scaled(v: np.ndarray) -> np.ndarray:
        z = (v - v.mean()) / v.std(ddof=1)
        if chip is not None:
            z = z - _group_means(z, chip)
            z = z / z.std(ddof=1)
        return z[survivor]

    diag = dummies(people["diagnosis"].to_numpy()[survivor])
    held = [
        people["age"].to_numpy()[survivor],
        people["female"].to_numpy().astype(float)[survivor],
        *(people[e].to_numpy()[survivor] for e in EXPOSURES if e in people.columns),
        diag[:, diag.std(axis=0) > 0],
    ]
    rows = []
    if y.sum() < 20:
        return rows
    for clock in beside:
        if clock not in measures:
            continue
        for name in measures:
            if name in CLOCKS_USED:
                continue
            design = np.column_stack([np.ones(len(y)), scaled(measures[name]), scaled(measures[clock]), *held])
            beta, se = logit(y, design)
            for i, term in ((1, name), (2, clock)):
                rows.append(
                    {
                        "model": f"{name} + {clock}",
                        "term": term,
                        "deaths": int(y.sum()),
                        "alive": int((1 - y).sum()),
                        "odds_ratio": float(np.exp(beta[i])),
                        "low": float(np.exp(beta[i] - 1.96 * se[i])),
                        "high": float(np.exp(beta[i] + 1.96 * se[i])),
                        "p": float(2 * stats.norm.sf(abs(beta[i] / se[i]))),
                    }
                )
    return rows


def run(ctx: Context) -> list[Path]:
    matrix = matrix_path(ctx.paths, GSE)
    table = ctx.paths.input / "geo" / GSE / TABLE
    rebuilt = reprocessed.in_use()
    if rebuilt and not reprocessed.available(ctx.paths, GSE):
        where = reprocessed.series_dir(ctx.paths, GSE)
        print(f"sjlife: ENTROPY_AGE_BETAS=sesame but {GSE} has no rebuild in {where}. Nothing run.", file=sys.stderr)
        return []
    if not matrix.exists() or not (rebuilt or table.exists()):
        print(f"sjlife: {matrix.name} or {TABLE} missing. Nothing run.", file=sys.stderr)
        return []
    plots.apply_style()
    out = ctx.out_dir("sjlife_deaths")
    people = first_draws(read_people(matrix).drop_nulls("age"))
    features, probes, membership = _features(ctx.paths, ctx.rng(140_000))
    lay = ClockLayout(ctx.paths)
    clocks = {c: read_clock(lay.file(c)) for c in CLOCKS_USED if lay.file(c).exists()}
    clock_cpgs = sorted({c for w in clocks.values() for c in w["cpg"].to_list()})
    import rdata

    reference = next(iter(rdata.read_rda(str(ctx.paths.input / EPIDISH)).values()))
    ref_cpgs = [str(c) for c in reference.coords["dim_0"].values]
    wanted = sorted(set(features) | set(clock_cpgs) | set(ref_cpgs))
    first = people.height
    if rebuilt:
        cpgs, x_all, kept = rebuilt_rows(ctx.paths, set(wanted), people["sample"].to_list())
        people = people.filter(pl.col("sample").is_in(kept))
        limit = max_missing(MAX_MISSING)
    else:
        header = stream_header(table)
        people = people.filter(pl.col("barcode").is_in(header))
        cpgs, x_all = stream_rows(table, set(wanted), people["barcode"].to_list())
        limit = 0.0
    if not people.height:
        print(f"sjlife: none of {first} first draws has betas. Nothing run.", file=sys.stderr)
        return []
    print(
        f"sjlife: {'rebuilt' if rebuilt else 'deposited'} betas; {people.height} of {first} first draws have them, "
        f"{people['age_at_death'].is_not_null().sum()} deaths, {len(cpgs)} CpGs",
        file=sys.stderr,
        flush=True,
    )
    missing = np.isnan(x_all).mean(axis=0)
    mean_beta = np.nanmean(x_all, axis=1)
    if rebuilt:  # single values masked by pOOBAH take the CpG's median; a CpG no array measured is dropped
        x_all, measured = fill_missing(x_all)
        cpgs = [c for c, m in zip(cpgs, measured, strict=True) if m]
        x_all, missing = x_all[:, measured], missing[measured]
        print(
            f"sjlife: {int((~measured).sum())} CpGs measured in no array dropped; "
            f"{int(((missing > 0) & (missing <= limit)).sum())} CpGs median-filled, {int((missing > limit).sum())} "
            f"over the {limit:.0%} limit kept out of the scores",
            file=sys.stderr,
        )
    col = {c: j for j, c in enumerate(cpgs)}
    feats = [f for f in features if f in col]
    x = x_all[:, [col[f] for f in feats]]
    ok = missing[[col[f] for f in feats]] <= limit
    kept = [f for f, k in zip(feats, ok, strict=True) if k]
    scores = reference_scores(x[:, ok], _islands(kept, probes), _sets(kept, membership))
    measures = {f"{m} {g}": scores[f"{m}_{g}"] for g in GROUPS for m in ("F", "B", "S") if f"{m}_{g}" in scores}
    age = people["age"].to_numpy()
    dropped = []
    for name, weights in clocks.items():
        present = [c for c in clock_cpgs if c in col]
        score, used = linear_score(x_all[:, [col[c] for c in present]], present, weights)
        if used and np.isfinite(score).all():
            design = np.column_stack([np.ones(age.size), age])
            coef, *_ = np.linalg.lstsq(design, score, rcond=None)
            measures[name] = score - design @ coef
        else:
            dropped.append(name)
    if dropped:
        why = "no CpG, or a missing value"
        print(f"sjlife: {len(dropped)} clocks not scored ({why}): {', '.join(dropped)}", file=sys.stderr)
    keep_ref = [i for i, c in enumerate(ref_cpgs) if c in col]
    xr = x_all[:, [col[ref_cpgs[i]] for i in keep_ref]]
    xr = np.where(np.isnan(xr), np.nanmean(xr, axis=0), xr)
    fractions = deconvolve(xr, reference.values[keep_ref])
    extra = np.column_stack([mean_beta, fractions[:, :-1]])
    print(f"sjlife: {len(keep_ref)} reference CpGs; neutrophils {fractions[:, -2].mean():.2f}", file=sys.stderr)
    result = pl.DataFrame(death_rows(people, measures, extra))
    write_table(result, out / "effects")
    joint = joint_rows(people, measures)
    if joint:
        write_table(pl.DataFrame(joint), out / "joint")
    write_table(people.with_columns(**{k: pl.Series(v) for k, v in measures.items()}), out / "per_person")
    return [_figure(ctx, result)]


def _figure(ctx: Context, table: pl.DataFrame) -> Path:
    fig, axes = plots.panels(2, ncols=2, size=4.2)
    measures = table["measure"].unique(maintain_order=True).to_list()
    for i, adjusted in enumerate((False, True)):
        ax = axes[i]
        for y, m in enumerate(measures):
            for j, lagged in enumerate((False, True)):
                r = table.filter(
                    (pl.col("adjusted") == adjusted) & (pl.col("measure") == m) & (pl.col("lag_over_2y") == lagged)
                )
                if r.height:
                    ax.errorbar(
                        r["odds_ratio"][0],
                        y + 0.25 * j,
                        xerr=[[r["odds_ratio"][0] - r["low"][0]], [r["high"][0] - r["odds_ratio"][0]]],
                        fmt="os"[j],
                        ms=3.5,
                        color=plots.PALETTE[j],
                    )
        ax.axvline(1.0, color=plots.MUTED, lw=0.8)
        ax.set_xscale("log")
        ax.set_yticks(range(len(measures)), measures if i == 0 else [""] * len(measures), fontsize=7.5)
        ax.invert_yaxis()
        n = table["deaths"].max()
        title = "chip, cell mix, mean beta held" if adjusted else "age, sex, treatment, diagnosis held"
        ax.set(xlabel="odds ratio of death per SD (95 % CI)", title=f"{title} ({n} deaths)")
        plots.label_panel(ax, "ab"[i])
    fig.suptitle(
        "SJLIFE: blood drawn before death; circles all deaths, squares over 2 years after the draw",
        x=0.02,
        y=1.04,
        ha="left",
        fontsize=11,
        fontweight="bold",
    )
    return plots.save(fig, ctx.figure_path("sjlife_deaths"))


# ----------------------------------------------------------------------------- replicate arrays (theory run 02)
#: bootstrap draws over replicate pairs, by scale
REPLICATE_BOOT = {"paper": 2000, "quick": 200}
REPLICATE_GROUPS = ("housekeeping", "core_essential")


def same_day_pairs(person: np.ndarray, age: np.ndarray, chip: np.ndarray) -> np.ndarray:
    """(2, n) indices of same-day replicate pairs on different chips: arrays of one person at one age, each extra
    array paired with the first of its person and age in input order (``within_person_split.draw_pairs``)."""
    from entropy_age.experiments.within_person_split import draw_pairs

    _, _, rep = draw_pairs(np.asarray(person), np.asarray(age))
    chip = np.asarray(chip)
    return rep[:, chip[rep[0]] != chip[rep[1]]] if rep.size else rep.reshape(2, 0)


def residual_fit(y: np.ndarray, covariates: list[np.ndarray]) -> np.ndarray:
    """OLS coefficients of ``y`` on an intercept and ``covariates`` (one fit, applied later by ``residual_of``)."""
    design = np.column_stack([np.ones(y.size), *covariates])
    coef, *_ = np.linalg.lstsq(design, y, rcond=None)
    return coef


def residual_of(y: np.ndarray, covariates: list[np.ndarray], coef: np.ndarray) -> np.ndarray:
    return y - np.column_stack([np.ones(y.size), *covariates]) @ coef


def pair_reliability(first: np.ndarray, second: np.ndarray, n_boot: int, rng: np.random.Generator) -> dict:
    """Test-retest reliability over replicate pairs: the Pearson correlation of the two arrays' values across pairs,
    with a percentile interval from resampling pairs. A draw whose correlation is undefined (no spread) is invalid
    and counted in ``valid_draws``, never dropped silently; fewer than 3 pairs give an unknown (NaN) reliability."""
    first, second = np.asarray(first, float), np.asarray(second, float)
    n = first.size
    nan = float("nan")
    if n < 3:
        return {"pairs": n, "reliability": nan, "ci_low": nan, "ci_high": nan, "valid_draws": 0}
    r = float(np.corrcoef(first, second)[0, 1])
    draws = []
    for _ in range(n_boot):
        i = rng.integers(0, n, n)
        a, b = first[i], second[i]
        if a.std() > 0 and b.std() > 0:
            draws.append(np.corrcoef(a, b)[0, 1])
    lo, hi = np.quantile(draws, [0.025, 0.975]) if draws else (nan, nan)
    return {"pairs": n, "reliability": r, "ci_low": float(lo), "ci_high": float(hi), "valid_draws": len(draws)}


def replicate_rows(
    scores: dict[str, np.ndarray], fit_rows: np.ndarray, pairs: np.ndarray, age: np.ndarray, n_boot: int, rng
) -> list[dict]:
    """Per set: reliability over ``pairs`` of P (the set's own deviation, A), B, F and of P residualised on B (and on
    B and age), the residual line fitted once on the arrays ``fit_rows`` (first draws) and applied to every array."""
    rows = []
    for group in REPLICATE_GROUPS:
        if f"P_{group}" not in scores:
            continue
        p, b = scores[f"P_{group}"], scores[f"B_{group}"]
        measures = {"P (A)": p, "B": b, "F": scores[f"F_{group}"]}
        for label, cov in (("P given B", [b]), ("P given B and age", [b, age])):
            coef = residual_fit(p[fit_rows], [c[fit_rows] for c in cov])
            measures[label] = residual_of(p, cov, coef)
        for name, v in measures.items():
            rows.append({"group": group, "measure": name, **pair_reliability(v[pairs[0]], v[pairs[1]], n_boot, rng)})
    return rows


def _link(measure: str, link: str, people: int, estimate: float, se: float, p: float, unit: str) -> dict:
    return {"measure": measure, "link": link, "people": people, "estimate": estimate, "se": se, "p": p, "unit": unit}


def exposure_rows(people: pl.DataFrame, measures: dict[str, np.ndarray]) -> list[dict]:
    """Among survivors, OLS of each measure (per SD) on the four treatment exposures together, age, sex and
    diagnosis: the coefficient of each exposure (SD of the measure per exposure unit)."""
    from entropy_age.experiments.bxd_liver import ols

    survivor = people["survivor"].to_numpy()
    exposures = [e for e in EXPOSURES if e in people.columns]
    diag = dummies(people["diagnosis"].to_numpy()[survivor])
    design = np.column_stack(
        [
            np.ones(int(survivor.sum())),
            *(people[e].to_numpy()[survivor] for e in exposures),
            people["age"].to_numpy()[survivor],
            people["female"].to_numpy().astype(float)[survivor],
            diag[:, diag.std(axis=0) > 0],
        ]
    )
    rows = []
    for name, v in measures.items():
        z = (v - v.mean()) / v.std(ddof=1)
        for j, e in enumerate(exposures, start=1):
            coef, se, p = ols(z[survivor], design, j)
            rows.append(_link(name, e, int(survivor.sum()), coef, se, p, "SD per exposure unit, survivors"))
    return rows


def clock_rows(people: pl.DataFrame, measures: dict[str, np.ndarray], clock: np.ndarray | None, name: str) -> list:
    """OLS of each measure (per SD) on a clock (per SD) with age and sex held, over the arrays where the clock is
    finite; an unknown row (NaN, said in ``unit``) when the clock could not be scored."""
    from entropy_age.experiments.bxd_liver import ols

    nan = float("nan")
    rows = []
    for m, v in measures.items():
        if clock is None or np.isfinite(clock).sum() <= 10:
            rows.append(_link(m, name, 0, nan, nan, nan, "unknown: clock not scored"))
            continue
        ok = np.isfinite(clock)
        z = (v[ok] - v[ok].mean()) / v[ok].std(ddof=1)
        c = (clock[ok] - clock[ok].mean()) / clock[ok].std(ddof=1)
        design = np.column_stack(
            [np.ones(ok.sum()), c, people["age"].to_numpy()[ok], people["female"].to_numpy().astype(float)[ok]]
        )
        coef, se, p = ols(z, design, 1)
        rows.append(_link(m, name, int(ok.sum()), coef, se, p, "SD per SD of the clock, age and sex held, everyone"))
    return rows


def run_replicates(ctx: Context) -> list[Path]:
    """Is the essential promoters' own deviation A (``P``) a person-level trait beyond background drift B?

    Same-day replicate arrays on another chip (blood) are scored against the reference ``run`` uses (fitted on the
    first draws), and the reliability of P, B, F and of P given B is read across the pairs (``replicates.csv``). In
    the first-draw cohort, P given B is related to the treatment exposures, epiTOC2 and death
    (``replicate_links.csv``). Rebuilt betas only (``ENTROPY_AGE_BETAS=sesame``): chips come from the rebuild's QC
    table. ``entropy-age figures sjlife_replicates`` as a Slurm job; the main sjlife tables are not rewritten."""
    from entropy_age.experiments import mitotic_clocks
    from entropy_age.experiments.clock_composition import _chips

    if not reprocessed.in_use() or not reprocessed.available(ctx.paths, GSE):
        print(
            "sjlife_replicates: needs ENTROPY_AGE_BETAS=sesame and the GSE314261 rebuild. Nothing run.", file=sys.stderr
        )
        return []
    matrix = matrix_path(ctx.paths, GSE)
    out = ctx.out_dir("sjlife_deaths")
    everyone = read_people(matrix).drop_nulls("age")
    blood = set(_characteristics(matrix).filter(pl.col("source") == "blood")["sample"].to_list())
    chips = _chips(ctx.paths, GSE)
    arrays = everyone.filter(pl.col("sample").is_in(sorted(blood & set(chips)))).with_columns(
        person=pl.col("title").str.split("_").list.first()
    )
    idx = same_day_pairs(
        arrays["person"].to_numpy(), arrays["age"].to_numpy(), np.array([chips[s] for s in arrays["sample"]])
    )
    names = arrays["sample"].to_list()
    pair_samples = [(names[int(i)], names[int(j)]) for i, j in idx.T]
    people = first_draws(everyone)
    first_samples = people["sample"].to_list()
    extra = sorted({s for pr in pair_samples for s in pr} - set(first_samples))
    features, probes, membership = _features(ctx.paths, ctx.rng(140_000))
    mitotic = mitotic_clocks.load(ctx.paths.root)
    epitoc = mitotic["epiTOC2"]["cpg"].to_list() if mitotic else []
    import rdata

    reference = next(iter(rdata.read_rda(str(ctx.paths.input / EPIDISH)).values()))
    ref_cpgs = [str(c) for c in reference.coords["dim_0"].values]
    cpgs, x_all, kept = rebuilt_rows(ctx.paths, set(features) | set(ref_cpgs) | set(epitoc), first_samples + extra)
    people = people.filter(pl.col("sample").is_in(set(kept)))
    n_first = people.height
    if kept[:n_first] != people["sample"].to_list():
        raise ValueError("sjlife_replicates: rebuilt arrays out of the first draws' order")
    row_of = {s: i for i, s in enumerate(kept)}
    lost = sum(1 for a, b in pair_samples if a not in row_of or b not in row_of)
    pair_samples = [pr for pr in pair_samples if pr[0] in row_of and pr[1] in row_of]
    pairs = np.array([[row_of[a] for a, _ in pair_samples], [row_of[b] for _, b in pair_samples]], dtype=int)
    print(
        f"sjlife_replicates: {n_first} first draws, {len(kept) - n_first} further arrays; {pairs.shape[1]} same-day "
        f"pairs on different chips ({lost} more lost an array to QC); {len(cpgs)} CpGs read",
        file=sys.stderr,
        flush=True,
    )
    limit = max_missing(MAX_MISSING)
    missing = np.isnan(x_all[:n_first]).mean(axis=0)  # the CpG filter of ``run``: judged on first draws only
    mean_beta = np.nanmean(x_all[:n_first], axis=1)
    x_all, measured = fill_missing(x_all)
    cpgs = [c for c, m in zip(cpgs, measured, strict=True) if m]
    x_all, missing = x_all[:, measured], missing[measured]
    col = {c: j for j, c in enumerate(cpgs)}
    feats = [f for f in features if f in col and missing[col[f]] <= limit]
    x = x_all[:, [col[f] for f in feats]]
    sets = _sets(feats, membership)
    member = np.any([s for s, _ in sets.values()], axis=0)
    scores = score_against(x, fit_reference(x[:n_first], _islands(feats, probes), ~member), sets)
    del x
    age_of = dict(zip(arrays["sample"].to_list(), arrays["age"].to_list(), strict=True))
    first_age = dict(zip(people["sample"].to_list(), people["age"].to_list(), strict=True))
    age_all = np.array([first_age.get(s, age_of.get(s)) for s in kept], dtype=float)
    rel = replicate_rows(
        scores, np.arange(n_first), pairs, age_all, REPLICATE_BOOT[str(ctx.scale.name)], ctx.rng(209_300)
    )
    write_table(pl.DataFrame(rel).with_columns(cpgs=pl.lit(len(feats))), out / "replicates")

    # links in the first-draw cohort: P given B against treatment, epiTOC2 and death
    residuals = {}
    for group in REPLICATE_GROUPS:
        if f"P_{group}" in scores:
            p, b = scores[f"P_{group}"][:n_first], scores[f"B_{group}"][:n_first]
            residuals[f"P given B {group}"] = residual_of(p, [b], residual_fit(p, [b]))
    links = exposure_rows(people, residuals)
    clock = None
    if mitotic:
        here = [c for c in epitoc if c in col]
        frame = pl.DataFrame({"cpg": here}).hstack(
            pl.DataFrame(x_all[:n_first, [col[c] for c in here]].T, schema=people["sample"].to_list())
        )
        scored, cover = mitotic_clocks.score(frame, people["sample"].to_list(), mitotic)
        e2 = scored.filter(pl.col("clock") == "epiTOC2")
        if e2.height:
            clock = people.select("sample").join(e2, on="sample", how="left")["prediction"].to_numpy()
        print(f"sjlife_replicates: epiTOC2 {cover.filter(pl.col('clock') == 'epiTOC2').to_dicts()}", file=sys.stderr)
    links += clock_rows(people, residuals, clock, "epiTOC2")
    keep_ref = [i for i, c in enumerate(ref_cpgs) if c in col]
    fractions = deconvolve(x_all[:n_first, [col[ref_cpgs[i]] for i in keep_ref]], reference.values[keep_ref])
    for r in death_rows(people, residuals, np.column_stack([mean_beta, fractions[:, :-1]])):
        link = "death" + (" over 2 y after the draw" if r["lag_over_2y"] else "")
        link += ", chip, cells and mean beta held" if r["adjusted"] else ""
        unit = f"odds ratio per SD (95 % {r['low']:.3f} to {r['high']:.3f}), {r['deaths']} deaths, survivors"
        links.append(_link(r["measure"], link, r["deaths"] + r["alive"], r["odds_ratio"], float("nan"), r["p"], unit))
    write_table(pl.DataFrame(links), out / "replicate_links")
    return []
