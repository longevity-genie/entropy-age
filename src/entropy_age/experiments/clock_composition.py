"""Does the mitotic-clock link to the shield share F survive holding blood-cell fractions? (theory test 4)

``clock_drift`` and ``clock_drift_controls`` find that a mitotic clock's acceleration goes with a stronger shield (more
negative F) in nearly every dividing tissue, but their series groups carry no cell fractions, so composition stayed a
possible shared source (paper, Results; theory T7 against T2 and T6 in ``theory/README.md``). Blood is the tissue
where fractions can be estimated. Here, in four blood cohorts, the link is measured with and without 11 of 12
EpiDISH blood-cell fractions held (cent12CT450k reference, Houseman projection, as ``composition_gaps``,
``incident_cancer`` and ``sjlife_deaths`` estimate them):

- **Hannum** (GSE40279, whole blood, 450k): deposited betas (no raw arrays were deposited).
- **EPIC-Italy** (GSE51032, whole blood, 450k): the SeSAMe rebuild from raw arrays, arrays passing its QC.
- **SJLIFE** (GSE314261, PBMC, EPIC): the SeSAMe rebuild, each person's first draw (``sjlife_deaths.first_draws``).
- **SATSA** (E-MTAB-7309, whole blood, 450k): the rebuild from raw arrays (run R66a), each person's first draw. The
  deposited SATSA tables have cell counts regressed out by the authors, so they cannot be used for this test.

Per cohort, with every mitotic clock CpG (EpiTOC1's included) kept out of the drift CpGs as in ``clock_drift``:
B and F of the housekeeping set per person (``loo_scores`` against everyone else when the cohort has at most
``LOO_MAX`` people, else ``reference_scores`` against one reference on everyone, as ``sjlife_deaths``); a CpG
missing in more than ``MAX_MISSING`` of the people is left out and the rest take the CpG's median
(``sjlife_deaths.fill_missing``); the mitotic clocks of ``mitotic_clocks`` scored on the same betas with its coverage
rule; 12 cell fractions.

Each clock's value, and F or B, are residualised on the same design, then correlated (``partial_r_checked``, as
``clock_drift_controls``; age sits in the design, so the clock enters on its own scale). Six designs (``DESIGNS``),
each with fractions compared with the same design without them:

- ``age, sex``; ``age, sex, 11 cell fractions``; ``age, sex, 11 cell fractions, panel mean beta`` (mean of the
  loaded CpGs, a promoter-heavy panel, not the whole-array mean of ``incident_cancer``);
- ``age, sex, chip``; ``age, sex, chip, 11 cell fractions``; ``age, sex, chip, 11 cell fractions and their squares``
  (a nonlinear composition effect, since B is a mean absolute deviation and F a ratio). Chip (Hannum: plate) is held
  by centring every variable within it.

The EpiDISH marker CpGs are kept out of B and F, so the fractions and the drift measures share no CpG; an array that
measures under ``MIN_REFERENCE`` of the reference CpGs used (those its platform carries and that are missing in at most
``MAX_MISSING`` of the cohort's arrays) is left out. SJLIFE keeps PBMC draws
only (8 arrays of the series are saliva). Every cohort is required: a missing input raises.

Per cohort, clock, measure and design: the partial r with a Fisher interval (``z +/- 1.96 / sqrt(n - rank - 2)``,
rank of the design with its intercept, chips counted), and the change from the design it is compared with, with a
people-bootstrap interval (``BOOT`` resamples; conditional on the scores and fractions, which are not refitted).
Also per cohort: how much of each clock's and of F's variance at given
age and sex the fractions explain (``r2_cells``), and the age-residual correlation of ``clock_drift`` (``r_raw``).

``entropy-age figures clock_composition`` (a Slurm job: SJLIFE's rebuild needs about 40 GB).
Writes ``clock_composition/partial`` and ``clock_composition/fractions_r2`` and a figure.
"""

from __future__ import annotations

import sys
from collections.abc import Callable
from pathlib import Path

import numpy as np
import polars as pl

from entropy_age import plots
from entropy_age.data import reprocessed
from entropy_age.data.annotation import AnnotationLayout
from entropy_age.data.cohorts import layout as cohort_layout
from entropy_age.experiments import mitotic_clocks
from entropy_age.experiments.clock_drift import GROUP, residual
from entropy_age.experiments.clock_drift_controls import MITOTIC, partial_r_checked, scaled_basis
from entropy_age.experiments.common import Context, write_table
from entropy_age.experiments.health_states import loo_scores
from entropy_age.experiments.per_person import _islands, _sets
from entropy_age.experiments.sjlife_deaths import fill_missing, first_draws, reference_scores
from entropy_age.experiments.stochastic_component import EPIDISH, deconvolve
from entropy_age.experiments.syndromes import matrix_path
from entropy_age.experiments.tissue_contrast import _features

LOO_MAX = 1000
MAX_MISSING = 0.05
BOOT = 1000
MEASURES = ("F", "B")
#: design label -> the design its change is measured against (None: a reference design)
DESIGNS = {
    "age, sex": None,
    "age, sex, 11 cell fractions": "age, sex",
    "age, sex, 11 cell fractions, panel mean beta": "age, sex",
    "age, sex, chip": None,
    "age, sex, chip, 11 cell fractions": "age, sex, chip",
    "age, sex, chip, 11 cell fractions and their squares": "age, sex, chip",
}
MIN_REFERENCE = 0.9  # share of the EpiDISH CpGs an array must measure for its fractions to be estimated
SATSA_BETAS = "cohorts/satsa_betas_sesame.parquet"
SATSA_SDRF = "arrayexpress/E-MTAB-7309/E-MTAB-7309.sdrf.txt"


# ----------------------------------------------------------------------------- pure helpers
def fisher_interval(r: float, n: int, rank: int, z: float = 1.959964) -> tuple[float, float]:
    """95 % interval of a partial correlation on ``n`` people whose design (intercept included) has rank ``rank``."""
    df = n - rank - 2
    if not np.isfinite(r) or df <= 0 or abs(r) >= 1:
        return float("nan"), float("nan")
    centre, half = np.arctanh(r), z / np.sqrt(df)
    return float(np.tanh(centre - half)), float(np.tanh(centre + half))


def residualise(v: np.ndarray, design: np.ndarray) -> np.ndarray:
    """``v`` minus its least-squares fit on an intercept and ``design`` (column-scaled basis, as the partial r)."""
    basis, _ = scaled_basis(np.column_stack([np.ones(len(v)), design]))
    return v - basis @ (basis.T @ v)


def boot_change(
    x: np.ndarray, y: np.ndarray, base: np.ndarray, full: np.ndarray, rng: np.random.Generator, draws: int = BOOT
) -> tuple[float, float, int]:
    """People-bootstrap 95 % interval of ``partial r(full) - partial r(base)`` and the number of draws that gave both
    (a draw whose design leaves too few degrees of freedom or explains a vector is skipped and not counted)."""
    out = []
    n = len(x)
    for _ in range(draws):
        i = rng.integers(0, n, n)
        a, _ = partial_r_checked(x[i], y[i], base[i])
        b, _ = partial_r_checked(x[i], y[i], full[i])
        if np.isfinite(a) and np.isfinite(b):
            out.append(b - a)
    if not out:
        return float("nan"), float("nan"), 0
    lo, hi = np.percentile(out, [2.5, 97.5])
    return float(lo), float(hi), len(out)


def centre_within(a: np.ndarray, groups: np.ndarray) -> np.ndarray:
    """``a`` (a vector or people x columns) with each group's mean removed: the same as chip dummies in a linear fit
    (Frisch-Waugh), without hundreds of columns in every bootstrap fit."""
    a = np.asarray(a, dtype=float)
    _, inv = np.unique(groups, return_inverse=True)
    flat = a.reshape(len(a), -1)
    sums = np.zeros((inv.max() + 1, flat.shape[1]))
    np.add.at(sums, inv, flat)
    means = sums / np.bincount(inv)[:, None]
    return (flat - means[inv]).reshape(a.shape)


def r2_on(v: np.ndarray, base: np.ndarray, extra: np.ndarray) -> float:
    """Share of the variance of ``v`` left after ``base`` that ``extra`` explains (partial R squared)."""
    r0 = residualise(v, base)
    r1 = residualise(v, np.column_stack([base, extra]))
    ss = float(r0 @ r0)
    return float(1 - (r1 @ r1) / ss) if ss > 0 else float("nan")


def link_rows(
    cohort: str,
    clocks: dict[str, np.ndarray],
    measures: dict[str, np.ndarray],
    age: np.ndarray,
    female: np.ndarray,
    fractions: np.ndarray,
    mean_beta: np.ndarray,
    chip: np.ndarray,
    rng: np.random.Generator,
    draws: int = BOOT,
) -> list[dict]:
    """Per clock, measure and design of ``DESIGNS``: partial r, its interval, and the change from the design it is
    compared with, with a people-bootstrap interval (conditional on the scores, which are not refitted). ``fractions``
    holds all 12 columns; the last is left out, since they sum to one. Designs with chip hold it by centring every
    variable within its chip (the chips then count in the interval's degrees of freedom)."""
    base = np.column_stack([age, female.astype(float)])
    cells = fractions[:, :-1]
    raw = {
        "age, sex": base,
        "age, sex, 11 cell fractions": np.column_stack([base, cells]),
        "age, sex, 11 cell fractions, panel mean beta": np.column_stack([base, cells, mean_beta]),
        "age, sex, chip": base,
        "age, sex, chip, 11 cell fractions": np.column_stack([base, cells]),
        "age, sex, chip, 11 cell fractions and their squares": np.column_stack([base, cells, cells**2]),
    }
    chips = len(np.unique(chip))
    rows = []
    for clock, v in clocks.items():
        use = np.isfinite(v)
        for m, y in measures.items():
            found: dict[str, tuple[float, np.ndarray, np.ndarray, np.ndarray]] = {}
            for label, versus in DESIGNS.items():
                held = "chip" in label
                cx = centre_within(v[use], chip[use]) if held else v[use]
                cy = centre_within(y[use], chip[use]) if held else y[use]
                d = centre_within(raw[label][use], chip[use]) if held else raw[label][use]
                r, note = partial_r_checked(cx, cy, d, names=(clock, m))
                rank = scaled_basis(np.column_stack([np.ones(len(cx)), d]))[1] + (chips - 1 if held else 0)
                lo, hi = fisher_interval(r, int(use.sum()), rank)
                found[label] = (r, cx, cy, d)
                row = {
                    "cohort": cohort,
                    "clock": clock,
                    "measure": m,
                    "design": label,
                    "versus": versus or "",
                    "n": int(use.sum()),
                    "chips": chips if held else 0,
                    "rank": int(rank),
                    "r": r,
                    "low": lo,
                    "high": hi,
                    "note": note,
                    "r_raw": float(np.corrcoef(residual(v[use], age[use]), y[use])[0, 1]),
                    "change": float("nan"),
                    "change_low": float("nan"),
                    "change_high": float("nan"),
                    "boot_draws": 0,
                }
                if versus is not None:
                    r0, _, _, d0 = found[versus]
                    c_lo, c_hi, k = boot_change(cx, cy, d0, d, rng, draws)
                    row.update(change=r - r0, change_low=c_lo, change_high=c_hi, boot_draws=k)
                rows.append(row)
    return rows


# ----------------------------------------------------------------------------- loading
def _epidish(ctx: Context) -> tuple[list[str], np.ndarray, list[str]]:
    import rdata

    ref = next(iter(rdata.read_rda(str(ctx.paths.input / EPIDISH)).values()))
    return (
        [str(c) for c in ref.coords["dim_0"].values],
        np.asarray(ref.values, float),
        [str(c) for c in ref.coords["dim_1"].values],
    )


def _rebuilt(paths, gse: str, wanted: set[str], samples: list[str]) -> tuple[list[str], np.ndarray, list[str]]:
    """Rebuilt betas (probes in ``wanted``) of the arrays in ``samples`` that pass the rebuild's QC, chunk by chunk
    (as ``sjlife_deaths.rebuilt_rows``, for any series): CpGs (sorted), people x CpGs, samples kept in order. Arrays
    lost to QC and arrays passing QC but absent from every chunk are counted on stderr."""
    if not reprocessed.available(paths, gse):
        raise FileNotFoundError(f"{gse} has no SeSAMe rebuild in {reprocessed.series_dir(paths, gse)}")
    passed = set(reprocessed.read_qc(paths, gse).filter(pl.col("passed"))["sample"].to_list())
    ask, frame = set(samples) & passed, None
    for chunk in sorted(reprocessed.series_dir(paths, gse).glob(f"{gse}.betas.chunk*.parquet")):
        seen = set(frame.columns) if frame is not None else set()
        cols = [c for c in pl.read_parquet_schema(chunk).names()[1:] if c in ask and c not in seen]
        if not cols:
            continue
        part = pl.scan_parquet(chunk).filter(pl.col("probe").is_in(sorted(wanted))).select("probe", *cols).collect()
        frame = part if frame is None else frame.join(part, on="probe", how="full", coalesce=True)
    kept = [c for c in samples if frame is not None and c in frame.columns]
    print(
        f"clock_composition: {gse}: {len(samples)} arrays asked, {len(samples) - len(ask)} failed QC or not rebuilt, "
        f"{len(ask) - len(kept)} passed QC but absent from the chunks, {len(kept)} read",
        file=sys.stderr,
    )
    if not kept:
        return [], np.empty((0, 0)), []
    frame = frame.sort("probe")
    return frame["probe"].to_list(), frame.select(kept).to_numpy().T.astype(float), kept


def _chips(paths, gse: str) -> dict[str, str]:
    qc = reprocessed.read_qc(paths, gse)
    return dict(zip(qc["sample"].to_list(), qc["chip"].cast(pl.String).to_list(), strict=True))


def _from_parquet(path: Path, col: str, wanted: set[str], samples: list[str]) -> tuple[list[str], np.ndarray]:
    frame = pl.scan_parquet(path).filter(pl.col(col).is_in(sorted(wanted))).select(col, *samples).collect().sort(col)
    return frame[col].to_list(), frame.select(samples).to_numpy().T.astype(float)


def hannum(ctx: Context, wanted: set[str]):
    """Deposited betas: GSE40279 deposited no raw arrays, so there is no rebuild to prefer. Chip: the plate."""
    s = pl.read_parquet(cohort_layout("hannum", ctx.paths).samples).drop_nulls("age").sort("age", "sample")
    cpgs, x = _from_parquet(cohort_layout("hannum", ctx.paths).betas, "cpg", wanted, s["sample"].to_list())
    s = s.with_columns(female=pl.col("sex") == "F", chip=pl.col("plate").cast(pl.String))
    return "Hannum (deposited)", s, cpgs, x


def epic_italy(ctx: Context, wanted: set[str]):
    from entropy_age.experiments.incident_cancer import read_people

    s = read_people(matrix_path(ctx.paths, "GSE51032")).drop_nulls("age")
    cpgs, x, kept = _rebuilt(ctx.paths, "GSE51032", wanted, s["sample"].to_list())
    s = s.filter(pl.col("sample").is_in(kept))
    if s["sample"].to_list() != kept:
        raise ValueError("EPIC-Italy: rebuilt arrays out of the people's order")
    chip = _chips(ctx.paths, "GSE51032")
    return "EPIC-Italy (rebuilt)", s.with_columns(chip=pl.Series([chip[v] for v in kept])), cpgs, x


def sjlife(ctx: Context, wanted: set[str]):
    """PBMC draws only: the series holds 8 saliva arrays (Codex review), left out before first draws are taken."""
    from entropy_age.data.cohorts import _characteristics
    from entropy_age.experiments.sjlife_deaths import GSE, read_people

    matrix = matrix_path(ctx.paths, GSE)
    blood = _characteristics(matrix).filter(pl.col("source") == "blood")["sample"]
    people = read_people(matrix).drop_nulls("age")
    print(
        f"clock_composition: SJLIFE: {people.height - people['sample'].is_in(blood.implode()).sum()} non-blood "
        "arrays left out",
        file=sys.stderr,
    )
    s = first_draws(people.filter(pl.col("sample").is_in(blood.implode())))
    cpgs, x, kept = _rebuilt(ctx.paths, GSE, wanted, s["sample"].to_list())
    s = s.filter(pl.col("sample").is_in(kept))
    if s["sample"].to_list() != kept:
        raise ValueError("SJLIFE: rebuilt arrays out of the people's order")
    chip = _chips(ctx.paths, GSE)
    return "SJLIFE (rebuilt, first PBMC draws)", s.with_columns(chip=pl.Series([chip[v] for v in kept])), cpgs, x


def satsa(ctx: Context, wanted: set[str]):
    """The rebuild from raw arrays (R66a); the deposited tables had cell counts regressed out and cannot serve."""
    from entropy_age.experiments.within_person import read_sdrf

    path = ctx.paths.interim / SATSA_BETAS
    if not path.exists():
        raise FileNotFoundError(f"SATSA rebuild {path} missing (run R66a)")
    have = set(pl.read_parquet_schema(path).names())
    s = read_sdrf(ctx.paths.input / SATSA_SDRF).filter(pl.col("sample").is_in(list(have))).drop_nulls("age")
    s = s.sort("age").unique(subset="person", keep="first", maintain_order=True).sort("person", "age")
    cpgs, x = _from_parquet(path, "cpg", wanted, s["sample"].to_list())
    s = s.with_columns(chip=pl.col("sample").str.split("_").list.first())
    return "SATSA (rebuilt, first draws)", s, cpgs, x


COHORTS: dict[str, Callable] = {"hannum": hannum, "epic_italy": epic_italy, "sjlife": sjlife, "satsa": satsa}


# ----------------------------------------------------------------------------- run
def analyse(ctx: Context, label: str, people: pl.DataFrame, cpgs: list[str], x: np.ndarray, setup: dict) -> tuple:
    """(link rows, fraction rows, coverage rows) of one cohort."""
    features, probes, membership, coef, clock_cpgs = (
        setup[k] for k in ("features", "probes", "membership", "coef", "clock_cpgs")
    )
    ref_cpgs, ref, cells = setup["epidish"]
    col = {c: j for j, c in enumerate(cpgs)}
    on_platform = [i for i, c in enumerate(ref_cpgs) if c in col]
    # markers the cohort measures well (missing in at most MAX_MISSING of its arrays): pOOBAH masking in a rebuild
    # sits in particular probes, and filling those with a median would pull every array toward the cohort mean
    marker_rows = [i for i in on_platform if np.isnan(x[:, col[ref_cpgs[i]]]).mean() <= MAX_MISSING]
    ref_cols = [col[ref_cpgs[i]] for i in marker_rows]
    share = np.isfinite(x[:, ref_cols]).sum(axis=1) / len(ref_cols)
    ok = share >= MIN_REFERENCE
    print(
        f"clock_composition: {label}: the platform carries {len(on_platform)} of {len(ref_cpgs)} EpiDISH CpGs, "
        f"{len(marker_rows)} missing in at most {MAX_MISSING:.0%} of arrays are used; "
        f"{int((~ok).sum())} arrays measure under {MIN_REFERENCE:.0%} of those and are left out "
        f"(median share {np.median(share):.3f})",
        file=sys.stderr,
    )
    people, x = people.filter(pl.Series(ok)), x[ok]
    samples = people["sample"].to_list()
    missing = np.isnan(x).mean(axis=0)
    mean_beta = np.nanmean(x, axis=1)
    filled, measured = fill_missing(x)
    markers = set(ref_cpgs)  # the fraction markers stay out of B and F, so fractions and drift share no CpG
    feats = [
        f
        for f in features
        if f in col and f not in clock_cpgs and f not in markers and measured[col[f]] and missing[col[f]] <= MAX_MISSING
    ]
    xf = filled[:, [col[f] for f in feats]]
    island, sets = _islands(feats, probes), _sets(feats, membership)
    how = "leave-one-out" if len(samples) <= LOO_MAX else "one reference"
    print(
        f"clock_composition: {label}: {len(samples)} people, {len(feats)} drift CpGs, {how}",
        file=sys.stderr,
        flush=True,
    )
    per = loo_scores(xf, island, sets) if len(samples) <= LOO_MAX else reference_scores(xf, island, sets)
    measures = {m: per[f"{m}_{GROUP}"] for m in MEASURES}
    # clocks on the betas as loaded (NaN kept: the coverage rule of mitotic_clocks judges them)
    clock_rows = [c for c in sorted(clock_cpgs) if c in col]
    frame = pl.DataFrame({"cpg": clock_rows, **{s: x[i, [col[c] for c in clock_rows]] for i, s in enumerate(samples)}})
    long, cover = mitotic_clocks.score(frame, samples, coef)
    wide = pl.DataFrame({"sample": samples}).join(
        long.pivot(on="clock", index="sample", values="prediction"), on="sample", how="left", maintain_order="left"
    )
    clocks = {c: wide[c].to_numpy().astype(float) for c in MITOTIC if c in wide.columns}
    keep = marker_rows
    fractions = deconvolve(filled[:, [col[ref_cpgs[i]] for i in keep]], ref[keep])
    age, female = people["age"].to_numpy().astype(float), people["female"].to_numpy()
    chip = people["chip"].to_numpy()
    rows = link_rows(label, clocks, measures, age, female, fractions, mean_beta, chip, ctx.rng(4))
    base = np.column_stack([age, female.astype(float)])
    frac_rows = [
        {
            "cohort": label,
            "variable": k,
            "r2_cells": r2_on(v[np.isfinite(v)], base[np.isfinite(v)], fractions[np.isfinite(v), :-1]),
        }
        for k, v in {**measures, **clocks}.items()
    ]
    frac_rows += [
        {"cohort": label, "variable": f"mean {c}", "r2_cells": float(fractions[:, j].mean())}
        for j, c in enumerate(cells)
    ]
    frac_rows.append({"cohort": label, "variable": "reference CpGs", "r2_cells": float(len(keep))})
    cover = cover.with_columns(cohort=pl.lit(label))
    return rows, frac_rows, cover


def run(ctx: Context) -> list[Path]:
    if not (ctx.paths.input / EPIDISH).exists():
        print("clock_composition: run `entropy-age fetch epidish` first; nothing run", file=sys.stderr)
        return []
    coef = mitotic_clocks.load(ctx.paths.root)
    if coef is None:
        raise FileNotFoundError(f"clock_composition: no mitotic coefficients in {mitotic_clocks.DIR}")
    features, _, membership = _features(ctx.paths, ctx.rng(120_000))  # the draw clock_drift makes
    probes = pl.read_parquet(AnnotationLayout(ctx.paths).probes_450k).filter(pl.col("cpg").is_in(features))
    clock_cpgs = mitotic_clocks.cpgs(coef)
    epidish = _epidish(ctx)
    wanted = set(features) | clock_cpgs | set(epidish[0])
    setup = {
        "features": features,
        "probes": probes,
        "membership": membership,
        "coef": coef,
        "clock_cpgs": clock_cpgs,
        "epidish": epidish,
    }
    rows, fracs, covers = [], [], []
    for _name, load in COHORTS.items():  # every cohort is required: a missing input raises, no partial table
        label, people, cpgs, x = load(ctx, wanted)
        r, f, c = analyse(ctx, label, people, cpgs, x, setup)
        rows += r
        fracs += f
        covers.append(c)
    out = ctx.out_dir("clock_composition")
    table = pl.DataFrame(rows)
    write_table(table, out / "partial")
    write_table(pl.DataFrame(fracs), out / "fractions_r2")
    write_table(pl.concat(covers, how="diagonal"), out / "coverage")
    return [draw(table, ctx.figure_path("clock_composition"))]


def draw(table: pl.DataFrame, path: Path) -> Path:
    plots.print_style()
    t = table.filter(pl.col("clock").is_in(["epiTOC2", "HypoClock"]))
    cohorts = t["cohort"].unique(maintain_order=True).to_list()
    fig, axes = plots.plt.subplots(1, 2, figsize=(plots.PAGE, 2.6), sharey=True, layout="constrained")
    for ax, m in zip(axes, MEASURES, strict=True):
        y = 0
        ticks = []
        for cohort in cohorts:
            for clock in ("epiTOC2", "HypoClock"):
                for j, design in enumerate(("age, sex", "age, sex, chip", "age, sex, chip, 11 cell fractions")):
                    r = t.filter(
                        (pl.col("cohort") == cohort)
                        & (pl.col("clock") == clock)
                        & (pl.col("measure") == m)
                        & (pl.col("design") == design)
                    )
                    if r.height and np.isfinite(r["r"][0]):
                        ax.errorbar(
                            r["r"][0],
                            y + 0.25 * j,
                            xerr=[[r["r"][0] - r["low"][0]], [r["high"][0] - r["r"][0]]],
                            fmt="o",
                            ms=3,
                            color=plots.PALETTE[j],
                            label=design if (y == 0) else None,
                        )
                ticks.append((y + 0.25, f"{cohort}\n{clock}"))
                y += 1
        ax.axvline(0, color=plots.MUTED, lw=0.6, ls="--")
        ax.set_yticks([a for a, _ in ticks], [b for _, b in ticks], fontsize=5.5)
        ax.invert_yaxis()
        ax.set(xlabel=f"partial r, clock with {m} (95 % interval)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center", ncol=3, fontsize=6)
    return plots.save(fig, path)
