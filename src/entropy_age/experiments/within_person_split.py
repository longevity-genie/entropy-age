"""Theory test 9: is the shield within a person directed change or divergence? SJLIFE beside SATSA

``within_person`` split the change between a person's consecutive draws into a shared, directed part (the slope
``b`` of the change on the years between draws) and a divergent part (the slope ``q`` of the squared remainder on
the years, above the measurement floor), and found in SATSA's rebuilt arrays that housekeeping promoters change
less than their look-alikes in ``|b|`` (-0.14 SD) and hardly in ``q`` (-0.014 SD). Theory test 9
(``theory/README.md``) asks the same of a second longitudinal cohort: T4 (removal-dominated kinetics) and T5 (the
Polycomb programme) put the shield in directed change; T1 or T2 acting as error correction put it in divergence too.

SJLIFE (GSE314261, rebuilt from IDATs with SeSAMe; PBMC draws only) holds about 370 survivors with two to five draws
on the EPIC array, over a median of about four years. Each per-CpG metric is compared with look-alikes of the same
island status and young-level decile (``tissue_contrast``); below zero the set changes less.

As ``within_person`` (consecutive pairs; kept so the numbers stand beside SATSA's earlier ones):
``directed`` (signed ``b`` per year, above zero a gain), ``abs_directed`` (``|b|``), ``divergence`` (``q``) and
``floor``. Two biases make these unfit to decide where the shield sits (Codex review): ``|b|`` grows with a CpG's
noise, so a less noisy set looks shielded with no directed change at all; and squared residuals of overlapping
pairs regressed on years ignore leverage and the arrays two pairs share, a bias that differs with the noise floor.
So the reading rests on two estimators free of both:

- ``directed_sq``: ``b_A * b_B`` with ``A`` and ``B`` random halves of the people (twin pairs kept together),
  averaged over ``SPLITS`` splits. The halves share no array, so the product is unbiased for the squared true
  directed change whatever the noise.
- ``divergence_span`` and ``floor_span``: one pair per person, first to last draw, and the squared residuals of the
  directed fit regressed on ``(M * M) [1, dt]`` with ``M`` the residual projector, which is unbiased for floor and
  divergence under ``Var(delta_i) = floor + q * dt_i`` with independent spans (twins' spans are taken as
  independent). In a resample a repeated person enters as a weight, since copies share one error.
  ``divergence_span_q2`` and ``slope_var_span`` add a ``dt^2`` term (person-specific slopes) as a sensitivity.

``shares.csv`` puts both on one scale: over ``T`` years (the median span) a CpG's mean-square change has a directed
part ``b^2 T^2`` and a divergent part ``q T``; per group, the raw gaps of the two and the divergent share of their sum.
The rule was set before any number was read: with the total gap's interval below zero, the shield is confined to
directed change when ``divergent - 0.25 * total`` (``SHARE_LIMIT``) has its interval above zero, and shows in
divergence too when that interval lies below zero.

Variants: ``draws`` (one array per person and age; primary); ``with replicates`` (the same pairs plus same-day arrays
on another chip as zero-year pairs; consecutive-pair metrics only); ``chip held`` (each CpG's chip effect, with age
held and each array left out of its own chip's mean, from every blood array of SJLIFE, removed before differencing: a
descriptive sensitivity, since chip also tracks calendar time and the pooled slope uses every array); ``cells QC
pairs`` and ``cells held`` (the pairs whose arrays measure at least 90 % of the usable EpiDISH markers, without and
with the change of 11 fractions in the directed design; a whole-blood reference on PBMC); ``shared CpGs`` (draws, on
the CpGs both cohorts measure; strata and SD units remain each cohort's own, so ``differences.csv`` gives raw
differences too). SATSA (E-MTAB-7309, the rebuild ``satsa_idats`` reads) runs every variant but the SJLIFE-only
replicate and chip ones. EpiDISH marker CpGs stay out of the drift CpGs. Intervals: 200 resamples of people (SATSA:
twin pairs) at paper scale, strata fixed, gaps in SD of the full-sample metric; ``differences.csv``: SJLIFE minus
SATSA from independent resamples.

Only the gap tables are CSV; nothing per person is written. ``entropy-age figures within_person_split`` (as a Slurm
job: every blood array of SJLIFE is read for the chip term).
"""

from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl

from entropy_age import plots
from entropy_age.data import reprocessed
from entropy_age.experiments.common import Context, write_table
from entropy_age.experiments.tissue_contrast import _features, _matched_sd, _with_strata

PAIR_METRICS = ("directed", "abs_directed", "divergence", "floor")
SPAN_METRICS = ("directed_sq", "divergence_span", "floor_span", "divergence_span_q2", "slope_var_span")
METRICS = (*PAIR_METRICS, *SPAN_METRICS)
SHARE_LIMIT = 0.25  # set before any number was read: the divergent share of the mean-square shield (see run)
GROUPS = ("core_essential", "housekeeping")
SPLITS = 20  # random halvings of the people averaged in directed_sq
MIN_REFERENCE = 0.90  # an array must measure this share of the usable EpiDISH markers for the cells variants
MARKER_MISSING = 0.05  # a marker is usable when missing in at most this share of the arrays
MIN_CHIP = 4  # chips with fewer blood arrays get no chip effect
SJLIFE_VARIANTS = ("draws", "with replicates", "chip held", "cells QC pairs", "cells held", "shared CpGs")
SATSA_VARIANTS = ("draws", "cells QC pairs", "cells held", "shared CpGs")


# ----------------------------------------------------------------------------- estimators
def _design(dt: np.ndarray, extra: np.ndarray | None) -> np.ndarray:
    cols = [dt]
    if extra is not None:
        extra = extra[:, np.ptp(extra, axis=0) > 1e-12]
        cols += [extra[:, j] for j in range(extra.shape[1])]
    design = np.column_stack(cols)
    if np.linalg.matrix_rank(design) < design.shape[1]:
        raise ValueError("the directed design is rank deficient (years not estimable beside the covariates)")
    return design


def pair_metrics(dx: np.ndarray, dt: np.ndarray, extra: np.ndarray | None = None) -> dict[str, np.ndarray]:
    """``within_person.pair_metrics`` with no chip change and ``extra`` (pairs x k covariate changes) held."""
    design = _design(dt, extra)
    coef = np.linalg.pinv(design) @ dx
    r2 = (dx - design @ coef) ** 2
    vcoef, *_ = np.linalg.lstsq(np.column_stack([np.ones(dt.size), dt]), r2, rcond=None)
    return {"directed": coef[0], "abs_directed": np.abs(coef[0]), "divergence": vcoef[1], "floor": vcoef[0]}


def split_half_sq(
    dx: np.ndarray, dt: np.ndarray, extra: np.ndarray | None, cluster: np.ndarray, rng: np.random.Generator
) -> np.ndarray:
    """Per CpG, the mean over ``SPLITS`` halvings of the clusters of ``b_A * b_B``: unbiased for ``b^2`` because the
    halves share no person (or twin pair) and so no array."""
    ids = np.unique(cluster)
    out = np.zeros(dx.shape[1])
    for _ in range(SPLITS):
        half = np.isin(cluster, rng.permutation(ids)[: ids.size // 2])
        b = [np.linalg.pinv(_design(dt[m], None if extra is None else extra[m]))[0] @ dx[m] for m in (half, ~half)]
        out += b[0] * b[1]
    return out / SPLITS


def span_variance(
    dx: np.ndarray, dt: np.ndarray, extra: np.ndarray | None = None, weights: np.ndarray | None = None
) -> dict[str, np.ndarray]:
    """Floor and divergence from independent pairs (one per person), leverage-corrected: ``E[r^2] = (M * M) V theta``
    with ``M`` the residual projector of the (weighted) directed fit and ``V = [1, dt]``; and, as a sensitivity for
    person-specific slopes, ``V = [1, dt, dt^2]`` (``divergence_span_q2`` and ``slope_var_span``, the variance of
    personal slopes). ``weights`` count the copies of each distinct row in a resample: copies share one error, so
    they enter as weights and never as separate rows."""
    w = np.ones(dt.size) if weights is None else weights.astype(float)
    design = _design(dt, extra)
    m = np.eye(dt.size) - design @ np.linalg.solve(design.T @ (design * w[:, None]), (design * w[:, None]).T)
    r2 = (m @ dx) ** 2
    mm = m * m
    sw = np.sqrt(w)[:, None]
    out = {}
    for cols, names in (
        ([np.ones(dt.size), dt], ("floor_span", "divergence_span")),
        ([np.ones(dt.size), dt, dt**2], (None, "divergence_span_q2", "slope_var_span")),
    ):
        v = mm @ np.column_stack(cols)
        if np.linalg.matrix_rank(v * sw) < v.shape[1]:
            raise ValueError("floor and divergence are not separately estimable from these spans")
        theta, *_ = np.linalg.lstsq(v * sw, r2 * sw, rcond=None)
        out.update({n: theta[i] for i, n in enumerate(names) if n})
    return out


def draw_pairs(person: np.ndarray, age: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(earlier, later) consecutive pairs over one array per person and age (the first in input order), and the
    arrays left over as same-day replicates of a kept array (their pairs: kept array, replicate)."""
    seen: dict[tuple, int] = {}
    keep, extra_first, extra_second = [], [], []
    for i in range(person.size):
        key = (person[i], age[i])
        if key in seen:
            extra_first.append(seen[key])
            extra_second.append(i)
        else:
            seen[key] = i
            keep.append(i)
    idx = np.array(keep, dtype=int)
    order = idx[np.lexsort((idx, age[idx], person[idx]))]
    same = person[order][1:] == person[order][:-1]
    return order[:-1][same], order[1:][same], np.array([extra_first, extra_second], dtype=int).reshape(2, -1)


def spans(first: np.ndarray, second: np.ndarray, person: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """One pair per person from consecutive pairs (in age order): the first pair's earlier array to the last's later."""
    start, end = {}, {}
    for a, b in zip(first, second, strict=True):
        start.setdefault(person[a], a)
        end[person[a]] = b
    keys = list(start)
    return np.array([start[k] for k in keys], dtype=int), np.array([end[k] for k in keys], dtype=int)


def youngest_arrays(person: np.ndarray, age: np.ndarray) -> np.ndarray:
    """Mask of one array per person: the first (in input order) at the person's youngest age."""
    out = np.zeros(person.size, dtype=bool)
    seen = set()
    for i in np.lexsort((np.arange(person.size), age, person)):
        if person[i] not in seen:
            seen.add(person[i])
            out[i] = True
    return out


def chip_effects(x: np.ndarray, age: np.ndarray, chip: np.ndarray, min_arrays: int = MIN_CHIP) -> np.ndarray:
    """Arrays x CpGs: each array's chip effect with age held, its own array left out of its chip's estimate (so a
    person's own deviation is not subtracted from itself); the age slope is pooled within chips. Zero for chips with
    fewer than ``min_arrays`` arrays. ``x`` must be complete."""
    keys, inv = np.unique(chip, return_inverse=True)
    counts = np.bincount(inv, minlength=keys.size).astype(float)

    def chip_sum(a):
        out = np.zeros((keys.size, *a.shape[1:]))
        np.add.at(out, inv, a)
        return out

    sx, sa = chip_sum(x), chip_sum(age)
    a_c = age - (sa / counts)[inv]
    slope = (a_c @ (x - (sx / counts[:, None])[inv])) / (a_c @ a_c)
    grand = x.mean(axis=0) - slope * age.mean()
    n_other = (counts[inv] - 1)[:, None]
    loo_x = (sx[inv] - x) / np.maximum(n_other, 1)
    loo_a = (sa[inv] - age) / np.maximum(n_other[:, 0], 1)
    effect = loo_x - np.outer(loo_a, slope) - grand
    effect[counts[inv] < min_arrays] = 0.0
    return effect


def fast_gaps(values: np.ndarray, codes: np.ndarray, masks: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    """Per group, the matched difference of every column of ``values`` (CpGs x metrics) over strata holding both the
    group and the rest, weighted by group size: ``compare_groups``' ``matched_diff`` without its p-values. NaN rows
    of a column are left out of that column."""
    out = {}
    for g, mask in masks.items():
        res = np.full(values.shape[1], np.nan)
        for j in range(values.shape[1]):
            ok = np.isfinite(values[:, j])
            v, c, m = values[ok, j], codes[ok], mask[ok].astype(float)
            n = int(codes.max()) + 1
            n_in, n_all = np.bincount(c, m, n), np.bincount(c, minlength=n).astype(float)
            mixed = (n_in > 0) & (n_in < n_all)
            s_in, s_all = np.bincount(c, v * m, n), np.bincount(c, v, n)
            d = s_in[mixed] / n_in[mixed] - (s_all - s_in)[mixed] / (n_all - n_in)[mixed]
            res[j] = (n_in[mixed] * d).sum() / n_in[mixed].sum()
        out[g] = res
    return out


# ----------------------------------------------------------------------------- cohorts
@dataclass
class Cohort:
    label: str
    people: pl.DataFrame  # sample, person, cluster, age, chip; one row per array, in the order of x
    cpgs: list[str]
    x: np.ndarray  # arrays x CpGs, complete
    fractions: np.ndarray  # arrays x 12 cell fractions
    good_cells: np.ndarray  # arrays measuring at least MIN_REFERENCE of the usable markers
    chip_adjusted: np.ndarray | None = None  # x with chip effects removed (SJLIFE only)


def _fractions(xm: np.ndarray, ref: np.ndarray) -> tuple[np.ndarray, np.ndarray, int]:
    from entropy_age.experiments.sjlife_deaths import fill_missing
    from entropy_age.experiments.stochastic_component import deconvolve

    usable = np.isnan(xm).mean(axis=0) <= MARKER_MISSING
    if usable.sum() < 50:
        raise ValueError(f"only {int(usable.sum())} usable EpiDISH markers")
    share = np.isfinite(xm[:, usable]).mean(axis=1)
    filled, _ = fill_missing(xm[:, usable])
    return deconvolve(filled, ref[usable]), share >= MIN_REFERENCE, int(usable.sum())


def _split_columns(frame_cpgs: list[str], x: np.ndarray, features: set[str], markers: list[str]):
    col = {c: j for j, c in enumerate(frame_cpgs)}
    marker_set = set(markers)
    feats = [c for c in frame_cpgs if c in features and c not in marker_set]
    xf = x[:, [col[c] for c in feats]]
    ok = np.isfinite(xf).all(axis=0)
    xm = np.column_stack([x[:, col[m]] if m in col else np.full(x.shape[0], np.nan) for m in markers])
    return [c for c, k in zip(feats, ok, strict=True) if k], xf[:, ok], xm, int((~ok).sum())


def sjlife(ctx: Context, features: list[str], epidish) -> Cohort:
    """PBMC arrays passing the rebuild's QC; people with two or more of them. Every blood array is read so the chip
    effects can be estimated on the whole series."""
    from entropy_age.data.cohorts import _characteristics
    from entropy_age.experiments.clock_composition import _chips, _rebuilt
    from entropy_age.experiments.sjlife_deaths import GSE, fill_missing, read_people
    from entropy_age.experiments.syndromes import matrix_path

    if not reprocessed.available(ctx.paths, GSE):
        raise FileNotFoundError(f"{GSE} has no SeSAMe rebuild; run scripts/sesame_preprocess.R")
    matrix = matrix_path(ctx.paths, GSE)
    blood = _characteristics(matrix).filter(pl.col("source") == "blood")["sample"].implode()
    people = (
        read_people(matrix)
        .drop_nulls("age")
        .filter(pl.col("sample").is_in(blood))
        .with_columns(person=pl.col("title").str.split("_").list.first())
        .select("sample", "person", "age")
    )
    ref_cpgs, ref, _cells = epidish
    cpgs, x, kept = _rebuilt(ctx.paths, GSE, set(features) | set(ref_cpgs), people["sample"].to_list())
    people = people.filter(pl.col("sample").is_in(kept))
    if people["sample"].to_list() != kept:
        raise ValueError("SJLIFE: rebuilt arrays out of the people's order")
    chip = _chips(ctx.paths, GSE)
    people = people.with_columns(chip=pl.Series([chip[s] for s in kept]), cluster=pl.col("person"))
    counts = people.group_by("person").len()
    repeated = people["person"].is_in(counts.filter(pl.col("len") >= 2)["person"].implode()).to_numpy()
    feats, xf, xm, dropped = _split_columns(cpgs, x[repeated], set(features), ref_cpgs)
    col = {c: j for j, c in enumerate(cpgs)}
    full = x[:, [col[c] for c in feats]]
    del x
    filled, _ = fill_missing(full)  # chip effects only: masked single values of other people take the median
    del full
    effects = chip_effects(filled, people["age"].to_numpy(), people["chip"].to_numpy())[repeated]
    del filled
    fractions, good, used = _fractions(xm, ref)
    rep = people.filter(pl.Series(repeated))
    print(
        f"within_person_split: SJLIFE {people.height} blood arrays read; {rep.height} arrays of "
        f"{rep['person'].n_unique()} people with two or more; {len(feats)} complete drift CpGs ({dropped} with a "
        f"masked value left out); {used} markers, {int((~good).sum())} arrays under {MIN_REFERENCE:.0%} of them",
        file=sys.stderr,
        flush=True,
    )
    return Cohort("SJLIFE (rebuilt, PBMC)", rep, feats, xf, fractions, good, xf - effects)


def satsa(ctx: Context, features: list[str], epidish) -> Cohort:
    """SATSA's 450k waves rebuilt from IDATs (E-MTAB-7309), the arrays ``satsa_idats`` reads; twin pairs from the
    SDRF are the resampling clusters."""
    from entropy_age.experiments.within_person import IDAT_BETAS, SDRF, read_sdrf

    path, sdrf = ctx.paths.interim / IDAT_BETAS, ctx.paths.input / SDRF
    if not path.exists() or not sdrf.exists():
        raise FileNotFoundError(f"SATSA rebuild {path} or {sdrf} missing (run R66a)")
    twins = (
        pl.read_csv(sdrf, separator="\t", infer_schema_length=0)
        .select(person=pl.col("Characteristics[individual]"), cluster=pl.col("Characteristics[twin pair]"))
        .unique("person", keep="first")
    )
    have = set(pl.read_parquet_schema(path).names())
    people = read_sdrf(sdrf).filter(pl.col("sample").is_in(list(have))).drop_nulls("age")
    counts = people.group_by("person").len()
    people = (
        people.filter(pl.col("person").is_in(counts.filter(pl.col("len") >= 2)["person"].implode()))
        .join(twins, on="person", how="left", maintain_order="left")
        .with_columns(
            chip=pl.col("sample").str.split("_").list.first(), cluster=pl.col("cluster").fill_null(pl.col("person"))
        )
        .select("sample", "person", "cluster", "age", "chip")
    )
    ref_cpgs, ref, _cells = epidish
    wanted = sorted(set(features) | set(ref_cpgs))
    frame = pl.scan_parquet(path).select("cpg", *people["sample"].to_list()).filter(pl.col("cpg").is_in(wanted))
    frame = frame.collect().sort("cpg")
    x = frame.drop("cpg").to_numpy().T.astype(float)
    feats, xf, xm, dropped = _split_columns(frame["cpg"].to_list(), x, set(features), ref_cpgs)
    fractions, good, used = _fractions(xm, ref)
    print(
        f"within_person_split: SATSA {people.height} arrays of {people['person'].n_unique()} people in "
        f"{people['cluster'].n_unique()} twin pairs, {len(feats)} complete drift CpGs ({dropped} left out); {used} "
        f"markers, {int((~good).sum())} arrays under {MIN_REFERENCE:.0%} of them",
        file=sys.stderr,
        flush=True,
    )
    return Cohort("SATSA (rebuilt, 450k)", people, feats, xf, fractions, good)


# ----------------------------------------------------------------------------- analysis
@dataclass
class Pairs:
    cluster: np.ndarray  # per consecutive pair
    dt: np.ndarray
    dx: np.ndarray  # pairs x CpGs
    extra: np.ndarray | None
    span_cluster: np.ndarray  # per span (one per person)
    span_dt: np.ndarray
    span_dx: np.ndarray
    span_extra: np.ndarray | None


def make_pairs(c: Cohort, variant: str, columns: np.ndarray | None = None) -> Pairs:
    """The consecutive pairs and spans of one variant; ``columns`` restricts the CpGs."""
    person, age = c.people["person"].to_numpy(), c.people["age"].to_numpy()
    cluster = c.people["cluster"].to_numpy()
    first, second, replicates = draw_pairs(person, age)
    x = c.chip_adjusted if variant == "chip held" else c.x
    if columns is not None:
        x = x[:, columns]
    if variant in ("cells QC pairs", "cells held"):
        good = c.good_cells[first] & c.good_cells[second]
        first, second = first[good], second[good]
    s_first, s_second = spans(first, second, person)
    if variant == "with replicates":  # same-day arrays on another chip only
        chip = c.people["chip"].to_numpy()
        other = chip[replicates[0]] != chip[replicates[1]]
        first, second = np.concatenate([first, replicates[0][other]]), np.concatenate([second, replicates[1][other]])

    def change(a, b):
        return (c.fractions[b] - c.fractions[a])[:, :-1] if variant == "cells held" else None  # 12 sum to one

    return Pairs(
        cluster[first], age[second] - age[first], x[second] - x[first], change(first, second),
        cluster[s_first], age[s_second] - age[s_first], x[s_second] - x[s_first], change(s_first, s_second),
    )  # fmt: skip


def all_metrics(p: Pairs, rows: np.ndarray, span_rows: np.ndarray, rng: np.random.Generator) -> dict:
    """Every metric on the given pair and span rows (rows may repeat, as in a resample: copies keep their cluster,
    so a person's copies always fall in the same half of ``directed_sq``)."""
    pick = None if p.extra is None else p.extra[rows]
    m = pair_metrics(p.dx[rows], p.dt[rows], pick)
    m["directed_sq"] = split_half_sq(p.dx[rows], p.dt[rows], pick, p.cluster[rows], rng)
    distinct, counts = np.unique(span_rows, return_counts=True)
    s_pick = None if p.span_extra is None else p.span_extra[distinct]
    m.update(span_variance(p.span_dx[distinct], p.span_dt[distinct], s_pick, counts))
    return m


def _resample(cluster: np.ndarray, span_cluster: np.ndarray, rng: np.random.Generator):
    ids, inv = np.unique(cluster, return_inverse=True)
    members = [np.flatnonzero(inv == i) for i in range(ids.size)]
    s_index = {k: np.flatnonzero(span_cluster == k) for k in ids}
    pick = rng.integers(0, ids.size, ids.size)
    rows = np.concatenate([members[i] for i in pick])
    span_rows = np.concatenate([s_index[ids[i]] for i in pick])
    return rows, span_rows


def analyse(
    ctx: Context, c: Cohort, variants, probes, membership, n_boot: int, shared: list[str], stream: int
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """(gap table with intervals, bootstrap draws) for each variant of one cohort."""
    person, age = c.people["person"].to_numpy(), c.people["age"].to_numpy()
    youngest = youngest_arrays(person, age)  # one array per person: each person counts once in the baseline
    tables, boots = [], []
    for k, variant in enumerate(variants):
        cols = None
        cpgs = c.cpgs
        if variant == "shared CpGs":
            keep = set(shared)
            cols = np.array([j for j, f in enumerate(c.cpgs) if f in keep])
            cpgs = [c.cpgs[j] for j in cols]
        baseline = c.x[youngest].mean(axis=0) if cols is None else c.x[youngest][:, cols].mean(axis=0)
        p = make_pairs(c, variant, cols)
        rng = ctx.rng(stream + k)
        m = all_metrics(p, np.arange(p.dt.size), np.arange(p.span_dt.size), rng)
        frame = _with_strata(pl.DataFrame({"feature": cpgs, "baseline": baseline, **m}), probes)
        t = _matched_sd(frame, membership, METRICS, 0, ctx.seed)
        codes = np.unique(frame["stratum"].to_numpy(), return_inverse=True)[1]
        masks = {
            g: frame["feature"].is_in(membership.filter(pl.col("group") == g)["feature"].implode()).to_numpy()
            for g in t["group"].unique().to_list()
        }
        sd = np.array([float(frame[name].std()) for name in METRICS])
        rows = []
        for b in range(n_boot):
            r, sr = _resample(p.cluster, p.span_cluster, rng)
            mb = all_metrics(p, r, sr, rng)
            gaps = fast_gaps(np.column_stack([mb[name] for name in METRICS]), codes, masks)
            rows += [
                {
                    "group": g,
                    "metric": name,
                    "boot": b,
                    "matched_diff": float(v[j]),
                    "matched_diff_sd": float(v[j] / sd[j]),
                }
                for g, v in gaps.items()
                for j, name in enumerate(METRICS)
            ]
        bt = pl.DataFrame(
            rows,
            schema={
                "group": pl.String,
                "metric": pl.String,
                "boot": pl.Int64,
                "matched_diff": pl.Float64,
                "matched_diff_sd": pl.Float64,
            },
        )
        ci = bt.group_by("group", "metric").agg(
            low=pl.col("matched_diff_sd").quantile(0.025), high=pl.col("matched_diff_sd").quantile(0.975)
        )
        check = fast_gaps(np.column_stack([frame[name].to_numpy() for name in METRICS]), codes, masks)
        for g, v in check.items():  # the resamples' fast path must agree with compare_groups on the full sample
            ref = t.filter(pl.col("group") == g).sort(
                pl.col("metric").replace_strict({n: i for i, n in enumerate(METRICS)})
            )
            if not np.allclose(v, ref["matched_diff"].to_numpy(), rtol=1e-6, atol=1e-15, equal_nan=True):
                raise AssertionError(f"fast_gaps disagrees with compare_groups for {g}")
        t = t.join(ci, on=["group", "metric"], how="left").with_columns(
            cohort=pl.lit(c.label),
            variant=pl.lit(variant),
            pairs=pl.lit(int(p.dt.size)),
            people=pl.lit(int(p.span_dt.size)),
            clusters=pl.lit(int(np.unique(p.cluster).size)),
            zero_year_pairs=pl.lit(int((p.dt == 0).sum())),
            median_years=pl.lit(float(np.median(p.dt))),
            spans=pl.lit(int(p.span_dt.size)),
            median_span_years=pl.lit(float(np.median(p.span_dt))),
            cpgs=pl.lit(len(cpgs)),
        )
        bt = bt.with_columns(
            cohort=pl.lit(c.label), variant=pl.lit(variant), span_years=pl.lit(float(np.median(p.span_dt)))
        )
        if variant == "with replicates":  # the replicates enter the consecutive pairs only
            t, bt = t.filter(pl.col("metric").is_in(PAIR_METRICS)), bt.filter(pl.col("metric").is_in(PAIR_METRICS))
        tables.append(t)
        boots.append(bt)
        print(
            f"within_person_split: {c.label} {variant}: {p.dt.size} pairs ({int((p.dt == 0).sum())} zero-year), "
            f"{p.span_dt.size} spans, median {np.median(p.dt):.2f} and {np.median(p.span_dt):.2f} years, "
            f"{len(cpgs)} CpGs",
            file=sys.stderr,
            flush=True,
        )
    return pl.concat(tables, how="diagonal"), pl.concat(boots)


def differences(boots: pl.DataFrame, table: pl.DataFrame, a: str, b: str, variant: str) -> pl.DataFrame:
    """``a`` minus ``b`` per group and metric from independent resamples, paired by resample index."""
    pick = boots.filter(pl.col("variant") == variant)
    keys = ["group", "metric", "boot"]
    left = pick.filter(pl.col("cohort") == a).select(*keys, x="matched_diff_sd", xr="matched_diff")
    right = pick.filter(pl.col("cohort") == b).select(*keys, y="matched_diff_sd", yr="matched_diff")
    for side in (left, right):
        if side.select(pl.struct(keys).is_duplicated().any()).item():
            raise ValueError("more than one resample row per group, metric and index")
    j = left.join(right, on=keys, how="inner").with_columns(d=pl.col("x") - pl.col("y"), dr=pl.col("xr") - pl.col("yr"))
    point = table.filter(pl.col("variant") == variant).select(
        "cohort", "group", "metric", "matched_diff_sd", "matched_diff"
    )
    if point.select(pl.struct("cohort", "group", "metric").is_duplicated().any()).item():
        raise ValueError("more than one point row per cohort, group and metric")
    pa = point.filter(pl.col("cohort") == a).select("group", "metric", a_sd="matched_diff_sd", a_raw="matched_diff")
    pb = point.filter(pl.col("cohort") == b).select("group", "metric", b_sd="matched_diff_sd", b_raw="matched_diff")
    return (
        j.group_by("group", "metric")
        .agg(
            low=pl.col("d").quantile(0.025),
            high=pl.col("d").quantile(0.975),
            raw_low=pl.col("dr").quantile(0.025),
            raw_high=pl.col("dr").quantile(0.975),
            boots=pl.len(),
        )
        .join(pa, on=["group", "metric"])
        .join(pb, on=["group", "metric"])
        .with_columns(
            difference=pl.col("a_sd") - pl.col("b_sd"),
            raw_difference=pl.col("a_raw") - pl.col("b_raw"),
            contrast=pl.lit(f"{a} minus {b}"),
            variant=pl.lit(variant),
        )
        .drop("a_sd", "b_sd", "a_raw", "b_raw")
        .sort("variant", "group", "metric")
    )


def shares(table: pl.DataFrame, boots: pl.DataFrame) -> pl.DataFrame:
    """The shield on one scale: over ``T`` years (the variant's median span) a CpG's mean-square change has a directed
    part ``b^2 T^2`` and a divergent part ``q T``. Per group, the raw gaps of ``directed_sq`` and ``divergence_span``
    so scaled (set minus look-alikes, beta^2; below zero the set accrues less), their sum, the divergent share and
    ``rule = divergent - SHARE_LIMIT * total``, with intervals from the same resamples. Read before any number was
    seen: there is a shield to place only when the total's interval lies below zero; it is then confined to directed
    change when the rule's interval lies above zero (the divergent gap is less than a quarter of the total), and
    shows in divergence too when the rule's interval lies below zero."""

    def wide(frame: pl.DataFrame, by: list[str]) -> pl.DataFrame:
        f = frame.filter(pl.col("metric").is_in(["directed_sq", "divergence_span"]))
        f = f.pivot(on="metric", index=by, values="matched_diff")
        t = pl.col("span_years")
        return f.with_columns(
            directed_ms=pl.col("directed_sq") * t**2, divergent_ms=pl.col("divergence_span") * t
        ).with_columns(
            total_ms=pl.col("directed_ms") + pl.col("divergent_ms"),
            share=pl.col("divergent_ms") / (pl.col("directed_ms") + pl.col("divergent_ms")),
            rule=pl.col("divergent_ms") - SHARE_LIMIT * (pl.col("directed_ms") + pl.col("divergent_ms")),
        )

    point = wide(table, ["cohort", "variant", "group", "span_years"])
    draws = wide(boots, ["cohort", "variant", "group", "boot", "span_years"])
    ci = draws.group_by("cohort", "variant", "group").agg(
        *(
            e
            for name in ("directed_ms", "divergent_ms", "total_ms", "share", "rule")
            for e in (
                pl.col(name).quantile(0.025).alias(f"{name}_low"),
                pl.col(name).quantile(0.975).alias(f"{name}_high"),
            )
        )
    )
    return point.drop("directed_sq", "divergence_span").join(ci, on=["cohort", "variant", "group"], how="left")


def run(ctx: Context) -> list[Path]:
    from entropy_age.experiments.clock_composition import _epidish

    plots.apply_style()
    out = ctx.out_dir("within_person_split")
    features, probes, membership = _features(ctx.paths, ctx.rng(140_000))
    epidish = _epidish(ctx)
    n_boot = 200 if ctx.scale.name == "paper" else 5
    sat = satsa(ctx, features, epidish)
    sj = sjlife(ctx, features, epidish)
    shared = sorted(set(sat.cpgs) & set(sj.cpgs))
    print(f"within_person_split: {len(shared)} drift CpGs complete in both cohorts", file=sys.stderr, flush=True)
    t1, b1 = analyse(ctx, sat, SATSA_VARIANTS, probes, membership, n_boot, shared, 9_100)
    t2, b2 = analyse(ctx, sj, SJLIFE_VARIANTS, probes, membership, n_boot, shared, 9_200)
    table = pl.concat([t1, t2], how="diagonal")
    boot = pl.concat([b1, b2])
    diff = pl.concat([differences(boot, table, sj.label, sat.label, v) for v in ("draws", "cells held", "shared CpGs")])
    write_table(table, out / "gaps")
    write_table(diff, out / "differences")
    write_table(shares(table.with_columns(span_years=pl.col("median_span_years")), boot), out / "shares")
    boot.write_parquet(out / "bootstrap.parquet")
    return [_figure(ctx, table)]


def _figure(ctx: Context, table: pl.DataFrame) -> Path:
    shown = ("abs_directed", "directed_sq", "divergence", "divergence_span")
    plain = {
        "abs_directed": "|directed| (as SATSA)",
        "directed_sq": "directed², split halves",
        "divergence": "divergence (as SATSA)",
        "divergence_span": "divergence, spans",
    }
    t = table.filter((pl.col("group") == "housekeeping") & pl.col("metric").is_in(shown))
    rows = t.select("cohort", "variant").unique(maintain_order=True).rows()
    fig, axes = plots.panels(len(shown), ncols=len(shown), size=3.0)
    fig.subplots_adjust(wspace=0.35)
    for n, (ax, metric) in enumerate(zip(np.ravel(axes), shown, strict=False)):
        for i, (cohort, variant) in enumerate(rows):
            r = t.filter((pl.col("cohort") == cohort) & (pl.col("variant") == variant) & (pl.col("metric") == metric))
            if not r.height:
                continue
            v, lo, hi = r["matched_diff_sd"][0], r["low"][0], r["high"][0]
            color = plots.PALETTE[0] if cohort.startswith("SATSA") else plots.PALETTE[1]
            if lo is not None and hi is not None and lo <= v <= hi:
                ax.errorbar(v, i, xerr=[[v - lo], [hi - v]], fmt="o", color=color)
            else:
                ax.plot(v, i, "o", color=color)
        ax.axvline(0, color=plots.MUTED, lw=0.8)
        ax.set_yticks(range(len(rows)), [f"{c.split(' ')[0]} {v}" for c, v in rows] if n == 0 else [])
        ax.set_ylim(len(rows) - 0.5, -0.5)
        ax.locator_params(axis="x", nbins=4)
        ax.set(xlabel="housekeeping minus look-alikes (SD)", title=plain[metric])
    fig.suptitle(
        "Within-person change at housekeeping promoters: directed and divergent parts, SATSA and SJLIFE",
        x=0.02,
        y=1.06,
        ha="left",
        fontsize=11,
        fontweight="bold",
    )
    return plots.save(fig, ctx.figure_path("within_person_split"))
