"""Is the shield weaker at late-replicating housekeeping promoters, in renewing tissue only? (theory test 6)

Theory T2 (``theory/README.md``) reads the shield as replication-coupled restoration: errors are made when DNA is
copied, and active, early-replicating promoters are put right after each S phase. Among housekeeping promoters of
the same expression, the late-replicating ones should then be less shielded where cells divide (blood, colon) and
not where they do not (cortex). T1, activity-coupled maintenance, expects no timing effect once expression is held,
in any tissue.

**Tissues.** Hannum whole blood and Jaffe prefrontal cortex (deposited 450k betas, the covariates of
``tissue_contrast``), and GTEx (GSE213478, EPIC) whole blood and transverse colon, with GTEx skeletal muscle as a
mostly post-mitotic tissue on the same platform (the covariates of ``human_tissues``: sex, autolysis, smoking; ages
are decade midpoints). The CpGs are the paper's (``tissue_contrast._features``: every set CpG and a draw of 60,000
other autosomal promoter CpGs); each CpG takes its one gene (``essentiality_gradient.cpg_entrez``; CpGs at several
genes' promoters are left out).

**Timing.** The mean Repli-seq wave signal of BJ and IMR-90 fibroblasts over the CpG's 50 kb
(``solo_wcgw_culture.replication_annotation``; higher there means earlier). Here ``lateness`` is that signal with the
sign turned and divided by its SD over the analysed CpGs, so a coefficient is per SD later. Tertiles of timing over
the same CpGs give ``late minus early`` (mid-tertile CpGs left out of that fit). No blood, gut or brain Repli-seq is
on disk, so fibroblast timing stands in for every tissue.

**Expression.** The gene's log2(median TPM + 1) in the tissue's own GTEx v8 tissue and its breadth (tissues at 1
TPM or more). Expression deciles take their edges from the housekeeping and background CpGs together, so both groups
are held on the same bins. Held: nothing but the matching (``island x decile``); expression deciles as fixed effects
plus breadth (``+ expression decile, breadth``, the primary row); both as continuous terms (``+ expression,
breadth``); and the primary row with the strata also cut by relation to the island (shore, shelf, open sea), probe
design and common-PMD status (``+ expression decile, breadth, context``).

**Fit.** Per CpG, the drift measure (in SD over the analysed CpGs of the full sample; ``sd`` gives the raw scale)
regressed on lateness, with island x young-level decile strata (the published matching) as fixed effects. Within the
housekeeping CpGs the coefficient says how much more a later-replicating housekeeping promoter drifts than an earlier
one of the same island status, young level and expression: above zero, the later one drifts more. That alone is not
a weaker shield, since background drift may rise with lateness as much. The same fit on the background CpGs
(outside every gene set) says whether lateness raises drift at promoters generally. ``housekeeping minus background``
is the lateness x housekeeping
interaction of one fit over both groups (each group with its own strata and covariate slopes): above zero, lateness
raises drift more at housekeeping promoters than at background promoters of the same expression bin. A fit whose
lateness has no variation left after the strata and covariates is unknown (NaN), with no interval.

The primary result, fixed before the numbers of the full run were read: relative entropy (``kl_slope``, the paper's
measure), per SD later, expression decile and breadth held, in each tissue and as ``<tissue> minus cortex (Jaffe)``,
read twice. (a) The housekeeping coefficient, named first: does housekeeping drift rise with lateness against the
published look-alikes? (b) The housekeeping-minus-background interaction, added on review: a positive (a) can come
with an unchanged shield if background drift rises as much, so (b) is the test of a shield that weakens at late
timing. T2 expects both above zero in blood and colon and the contrasts above zero; T1 expects zero everywhere.
``<GTEx tissue> minus skeletal muscle (GTEx)`` is the same-platform contrast.

**Intervals.** Each resample draws donors with replacement (Hannum and Jaffe on their own; GTEx donors once for all
three GTEx tissues, a drawn donor bringing every tissue they gave, so GTEx contrasts keep the donor pairing) and 1 Mb
genomic blocks with replacement (all CpGs of a block together, which keeps genes and the timing domains they share
together; the same block draw in every tissue), and divides by the full sample's SD (roadmap RM9). ``p_boot`` is the
two-sided percentile-bootstrap sign tail, floored at one over the resamples. Fewer donors make per-CpG slopes
noisier and shrink SD-scaled effects, so a second sampling (``sampling``: ``<n> donors per tissue``) draws
``SUBSAMPLE`` donors per tissue without replacement in every resample, scales by that subsample's own SD, and
reports the median and the 2.5 and 97.5 % points over resamples (``human_tissues``' size matching). Resamples:
``ENTROPY_AGE_BOOT`` (200 at paper scale, 100 at quick), spawned workers ``ENTROPY_AGE_WORKERS``. ``entropy-age
figures timing_tissues`` as a Slurm job.

Tables: ``effects`` (every row; parquet), ``effects_main`` (relative entropy only; CSV too), ``tertiles`` (per
tissue the housekeeping CpGs per timing tertile: counts, mean expression, young level, island share, common-PMD share
among CpGs with a PMD call, and the gap against island x decile background CpGs with nothing else held), ``coverage``
(CpGs per tissue and the share timed by one track only).
"""

from __future__ import annotations

import multiprocessing
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl

from entropy_age.data.annotation import PMD_BINS, REPLISEQ_450K, AnnotationLayout
from entropy_age.data.cohorts import layout as cohort_layout
from entropy_age.experiments.common import Context, dummies, write_table
from entropy_age.experiments.essentiality_gradient import GTEX, cpg_entrez, demean, gtex_expression
from entropy_age.experiments.human_tissues import TECHNICAL
from entropy_age.experiments.tissue_contrast import (
    SETS,
    Prepared,
    _features,
    _hannum,
    _jaffe,
    _lifespan_metrics,
    _matrix,
)
from entropy_age.stochasticity import baseline_strata

METRICS = ("kl_slope", "entropy_slope", "dispersion_slope")
HK, BACKGROUND = "housekeeping", "background"
DIFF = f"{HK} minus {BACKGROUND}"
HELD = (
    "island x decile",
    "+ expression decile, breadth",
    "+ expression, breadth",
    "+ expression decile, breadth, context",
)
TIMING = ("per SD later", "late minus early tertile")
CORTEX, MUSCLE = "cortex (Jaffe)", "skeletal muscle (GTEx)"
#: tissue label -> (cohort, GTEx tissue whose median TPM is held, turnover, GTEx methylation tissue or None)
TISSUES: dict[str, tuple[str, str, str, str | None]] = {
    "blood (Hannum)": ("hannum", "Whole Blood", "renewing", None),
    "whole blood (GTEx)": ("gtex", "Whole Blood", "renewing", "whole blood"),
    "colon (GTEx)": ("gtex", "Colon - Transverse", "renewing", "colon"),
    CORTEX: ("jaffe", "Brain - Frontal Cortex (BA9)", "post-mitotic", None),
    MUSCLE: ("gtex", "Muscle - Skeletal", "post-mitotic", "skeletal muscle"),
}
#: contrast label -> (tissue, minus tissue)
CONTRASTS = {
    f"blood (Hannum) minus {CORTEX}": ("blood (Hannum)", CORTEX),
    f"whole blood (GTEx) minus {CORTEX}": ("whole blood (GTEx)", CORTEX),
    f"colon (GTEx) minus {CORTEX}": ("colon (GTEx)", CORTEX),
    f"whole blood (GTEx) minus {MUSCLE}": ("whole blood (GTEx)", MUSCLE),
    f"colon (GTEx) minus {MUSCLE}": ("colon (GTEx)", MUSCLE),
}
N_DECILES = 10
BLOCK = 1_000_000  # bp: the resampled genomic block
SUBSAMPLE = 45  # donors per tissue in the size-matched sampling; GTEx muscle has 47
ALL_DONORS = "all donors"
SIZED = f"{SUBSAMPLE} donors per tissue"
MIN_RESAMPLES = 0.9  # share of resamples that must give a finite estimate before an interval is reported
KEYS = ["sampling", "tissue", "metric", "group", "held", "timing"]


@dataclass(frozen=True, slots=True)
class CpgFrame:
    """The analysed CpGs of one tissue, everything but the drift measures: fixed across resamples."""

    features: np.ndarray  # CpG ids, in the order of the tissue's matrix columns kept
    columns: np.ndarray  # their column in the tissue's matrix
    island: np.ndarray
    lateness: np.ndarray  # per SD over these CpGs; higher = later
    tertile: np.ndarray  # "early", "mid", "late"
    domain: np.ndarray  # "commonPMD", "commonHMD", "neither" or "unknown" (no PMD call)
    context: np.ndarray  # island relation | probe design | domain
    block: np.ndarray  # index into the global list of 1 Mb blocks
    expression: np.ndarray
    breadth: np.ndarray
    group: np.ndarray  # HK, BACKGROUND or "" (other sets)


# ----------------------------------------------------------------------------- the fit
def weighted_slope(y, x, covariates, strata, weights) -> float:
    """Coefficient of ``x`` in ``y ~ x + covariates`` with ``strata`` as fixed effects, rows repeated ``weights``
    times (integer bootstrap weights; 0 drops a row). NaN (unknown) when ``x`` keeps no variation once the strata and
    covariates are removed."""
    keep = weights > 0
    idx = np.repeat(np.flatnonzero(keep), weights[keep].astype(int))
    if idx.size < 3 or np.ptp(x[idx]) <= 1e-12 * max(1.0, float(np.abs(x[idx]).max())):
        return float("nan")
    cov = covariates[idx] if covariates.size else np.empty((idx.size, 0))
    design = demean(np.column_stack([x[idx], cov]), strata[idx])
    xr = design[:, 0]
    if cov.shape[1]:
        others = design[:, 1:]
        b, *_ = np.linalg.lstsq(others, xr, rcond=None)
        xr = xr - others @ b
    raw = x[idx] - x[idx].mean()
    scale = float(raw @ raw)  # the predictor's own spread, so float noise left by demeaning does not count as variation
    if scale <= 0 or float(xr @ xr) <= 1e-8 * scale:
        return float("nan")
    coef, *_ = np.linalg.lstsq(design, demean(y[idx], strata[idx]), rcond=None)
    return float(coef[0])


def deciles(values: np.ndarray, reference: np.ndarray | None = None, n: int = N_DECILES) -> np.ndarray:
    """Quantile bin of every value, edges from ``reference`` (default: the values themselves)."""
    if reference is None:
        return baseline_strata(values, n)
    edges = np.unique(np.quantile(reference[np.isfinite(reference)], np.linspace(0, 1, n + 1)))
    return np.clip(np.searchsorted(edges, values, side="right") - 1, 0, max(len(edges) - 2, 0))


def tertiles(timing: np.ndarray) -> np.ndarray:
    """``early``, ``mid`` or ``late`` by the tertiles of ``timing`` (higher = earlier) over the values given."""
    lo, hi = np.quantile(timing, [1 / 3, 2 / 3])
    return np.where(timing > hi, "early", np.where(timing > lo, "mid", "late")).astype(str)


def _cat(*parts: np.ndarray) -> np.ndarray:
    out = parts[0].astype(str)
    for p in parts[1:]:
        out = np.char.add(np.char.add(out, "|"), p.astype(str))
    return out


def effects(cf: CpgFrame, values: dict[str, np.ndarray], baseline: np.ndarray, weights: np.ndarray) -> list[dict]:
    """Every (metric, group, held, timing) coefficient of one sample; ``values`` are the drift measures in SD,
    ``baseline`` the young level (for the strata), ``weights`` per CpG (its block's draw count)."""
    n = cf.features.size
    base = _cat(cf.island, deciles(baseline))
    pooled = (cf.group == HK) | (cf.group == BACKGROUND)
    expr_dec = deciles(cf.expression, cf.expression[pooled])
    held = {
        HELD[0]: (base, np.empty((n, 0))),
        HELD[1]: (_cat(base, expr_dec), cf.breadth[:, None]),
        HELD[2]: (base, np.column_stack([cf.expression, cf.breadth])),
        HELD[3]: (_cat(base, expr_dec, cf.context), cf.breadth[:, None]),
    }
    is_hk = (cf.group == HK).astype(float)
    rows = []
    for timing in TIMING:
        if timing == TIMING[0]:
            usable, x = np.ones(n, dtype=bool), cf.lateness
        else:
            usable, x = cf.tertile != "mid", (cf.tertile == "late").astype(float)
        for name, (strata, cov) in held.items():
            for metric, y in values.items():
                finite = usable & np.isfinite(y)
                for group in (HK, BACKGROUND):
                    w = np.where(finite & (cf.group == group), weights, 0)
                    est = weighted_slope(y, x, cov, strata, w)
                    rows.append({"metric": metric, "group": group, "held": name, "timing": timing, "estimate": est})
                # the interaction: each group with its own strata and covariate slopes, lateness shared plus x HK
                w = np.where(finite & pooled, weights, 0)
                joint_cov = np.column_stack([x, cov, cov * is_hk[:, None]]) if cov.size else x[:, None]
                est = weighted_slope(y, x * is_hk, joint_cov, _cat(strata, cf.group), w)
                rows.append({"metric": metric, "group": DIFF, "held": name, "timing": timing, "estimate": est})
    return rows


def tertile_rows(cf: CpgFrame, values: dict[str, np.ndarray], baseline: np.ndarray) -> list[dict]:
    """Housekeeping CpGs per timing tertile: counts, balance and the plain gap against background CpGs of the same
    island x decile stratum (nothing else held), in SD."""
    strata = np.unique(_cat(cf.island, deciles(baseline)), return_inverse=True)[1]
    k = int(strata.max()) + 1
    bg = cf.group == BACKGROUND
    rows = []
    for t in ("early", "mid", "late"):
        hk = (cf.group == HK) & (cf.tertile == t)
        called = hk & (cf.domain != "unknown")
        row = {
            "tertile": t,
            "cpgs": int(hk.sum()),
            "blocks": int(np.unique(cf.block[hk]).size),
            "expression": float(cf.expression[hk].mean()) if hk.any() else None,
            "breadth": float(cf.breadth[hk].mean()) if hk.any() else None,
            "young_level": float(baseline[hk].mean()) if hk.any() else None,
            "island_share": float(cf.island[hk].mean()) if hk.any() else None,
            "common_pmd_share": float((cf.domain[called] == "commonPMD").mean()) if called.any() else None,
            "no_pmd_call": int((hk & ~called).sum()),
            "background_cpgs": int((bg & (cf.tertile == t)).sum()),
        }
        for metric, y in values.items():
            ok_bg = bg & np.isfinite(y)
            sums = np.bincount(strata[ok_bg], weights=y[ok_bg], minlength=k)
            counts = np.bincount(strata[ok_bg], minlength=k)
            sel = hk & np.isfinite(y) & (counts[strata] > 0)
            gap = y[sel] - sums[strata[sel]] / np.maximum(counts[strata[sel]], 1)
            row[f"gap_{metric}"] = float(gap.mean()) if sel.any() else None
        rows.append(row)
    return rows


# ----------------------------------------------------------------------------- inputs
def _gtex(paths, features: list[str], tissue: str, label: str) -> Prepared:
    """One GTEx methylation tissue with ``human_tissues``' covariates."""
    t = pl.read_parquet(cohort_layout("gtex", paths).samples).filter(pl.col("tissue") == tissue).sort("donor")
    if t.height == 0:
        raise ValueError(f"timing_tissues: GTEx has no {tissue!r} arrays")
    if t["donor"].n_unique() != t.height:
        raise ValueError(f"timing_tissues: GTEx {tissue!r} has more than one array per donor")
    m = _matrix("gtex", paths, t["sample"].to_list(), features)
    cov = np.column_stack([dummies(t[c].fill_null("NA").to_numpy()) for c in TECHNICAL])
    return Prepared(label, m.values, t["age"].to_numpy(), cov, m.features, t["donor"].to_numpy(), cov)


def cpg_frame(p: Prepared, ann: pl.DataFrame, blocks: list[str], members: dict[str, set[str]], tpm: str) -> CpgFrame:
    """Join timing, gene and expression to ``p``'s CpGs; CpGs without one gene, timing or expression are left out."""
    frame = (
        pl.DataFrame({"cpg": p.features, "column": np.arange(len(p.features))})
        .join(ann, on="cpg", how="inner", maintain_order="left")
        .filter(pl.col("timing").is_finite() & pl.col(tpm).is_finite() & pl.col("breadth").is_not_null())
    )
    timing = frame["timing"].to_numpy().astype(float)
    cpgs = frame["cpg"]
    group = np.where(
        cpgs.is_in(sorted(members[HK])).to_numpy(),
        HK,
        np.where(cpgs.is_in(sorted(members["any set"])).to_numpy(), "", BACKGROUND),
    )
    block_index = {b: i for i, b in enumerate(blocks)}
    domain = frame["domain"].to_numpy().astype(str)
    return CpgFrame(
        features=cpgs.to_numpy(),
        columns=frame["column"].to_numpy(),
        island=frame["cpg_island"].fill_null(False).to_numpy().astype(bool),
        lateness=-(timing - timing.mean()) / timing.std(),
        tertile=tertiles(timing),
        domain=domain,
        context=_cat(frame["island_relation"].fill_null("NA").to_numpy(), frame["probe_type"].to_numpy(), domain),
        block=np.array([block_index[b] for b in frame["block"].to_list()]),
        expression=frame[tpm].to_numpy().astype(float),
        breadth=frame["breadth"].to_numpy().astype(float),
        group=group,
    )


def measures(p: Prepared, cf: CpgFrame, rows: np.ndarray | None, sd: dict[str, float] | None, strict: bool = True):
    """Drift measures of ``cf``'s CpGs from donors ``rows``, in SD (the given ``sd``, or their own spread), the young
    level, and the SDs used. A measure with no spread refuses with ``strict``; otherwise (a resample) it becomes NaN,
    so that resample counts as failed for it alone."""
    m = _lifespan_metrics(p, rows)
    raw = {k: m[k].to_numpy().astype(float)[cf.columns] for k in METRICS}
    if sd is None:
        sd = {k: float(np.nanstd(v)) for k, v in raw.items()}
    size = {k: float(np.nanmax(np.abs(v))) if np.isfinite(v).any() else 0.0 for k, v in raw.items()}
    bad = [k for k, v in sd.items() if not np.isfinite(v) or v <= 1e-12 * size[k] or v <= 0]  # float noise: no spread
    if bad and strict:
        raise ValueError(f"timing_tissues: {p.label}: no spread of {bad}")
    values = {k: np.full(cf.features.size, np.nan) if k in bad else raw[k] / sd[k] for k in METRICS}
    return values, m["baseline"].to_numpy().astype(float)[cf.columns], sd


def donor_rows(donors: np.ndarray, drawn: np.ndarray) -> np.ndarray:
    """Rows of a tissue whose donors are ``donors`` for a cluster draw ``drawn`` (donor ids, repeats allowed): each
    drawn donor's row once per draw; donors the tissue lacks bring nothing."""
    where = {d: i for i, d in enumerate(donors)}
    return np.sort(np.array([where[d] for d in drawn if d in where], dtype=int))


def first_donors(donors: np.ndarray, order: np.ndarray, k: int) -> np.ndarray:
    """Rows of the first ``k`` of a tissue's ``donors`` in the shared random ``order`` of donor ids: the same draw
    for every tissue, so donors two tissues share tend to be drawn in both."""
    rank = {d: i for i, d in enumerate(order)}
    ranked = sorted(range(len(donors)), key=lambda i: rank[donors[i]])
    return np.sort(np.array(ranked[:k], dtype=int))


# ----------------------------------------------------------------------------- bootstrap
_STATE: dict = {}


def _init(state: dict) -> None:
    _STATE.clear()
    _STATE.update(state)


def _boot(seed: int) -> list[dict]:
    """One resample: donors (GTEx jointly), 1 Mb blocks (one draw for all tissues), and a size-matched subsample."""
    rng = np.random.default_rng(seed)
    n_blocks = _STATE["n_blocks"]
    counts = np.bincount(rng.choice(n_blocks, n_blocks), minlength=n_blocks)
    gtex = _STATE["gtex_donors"]
    gtex_draw = rng.choice(gtex, gtex.size, replace=True)
    gtex_order = rng.permutation(gtex)
    out = []
    for label, p in _STATE["prepared"].items():
        cf = _STATE["frames"][label]
        if TISSUES[label][0] == "gtex":
            rows = donor_rows(p.donors, gtex_draw)
        else:
            rows = np.sort(rng.choice(p.x.shape[0], p.x.shape[0], replace=True))
        if rows.size < 10:
            continue
        values, baseline, _ = measures(p, cf, rows, _STATE["sd"][label])
        out += [
            {"sampling": ALL_DONORS, "boot": seed, "tissue": label, **r}
            for r in effects(cf, values, baseline, counts[cf.block])
        ]
        if p.x.shape[0] < SUBSAMPLE:
            continue  # no size-matched rows: they would carry fewer donors than their label says
        if TISSUES[label][0] == "gtex":
            sub = first_donors(p.donors, gtex_order, SUBSAMPLE)
        else:
            sub = np.sort(rng.choice(p.x.shape[0], SUBSAMPLE, replace=False))
        values, baseline, _ = measures(p, cf, sub, None, strict=False)
        out += [
            {"sampling": SIZED, "boot": seed, "tissue": label, **r}
            for r in effects(cf, values, baseline, counts[cf.block])
        ]
    return out


def _parallel(jobs, workers: int, state: dict) -> list[dict]:
    """Spawned workers (a forked polars pool deadlocks: ``tissue_contrast._run_parallel``)."""
    if workers <= 1:
        _init(state)
        return [r for j in jobs for r in _boot(j)]
    ctx = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=workers, mp_context=ctx, initializer=_init, initargs=(state,)) as pool:
        return [r for rows in pool.map(_boot, jobs) for r in rows]


def with_contrasts(frame: pl.DataFrame) -> pl.DataFrame:
    """``frame`` (``tissue``, keys, ``estimate``, maybe ``boot``) plus one row per contrast of :data:`CONTRASTS`,
    subtracted within the same resample."""
    keys = [k for k in KEYS if k != "tissue" and k in frame.columns] + (["boot"] if "boot" in frame.columns else [])
    extra = []
    for name, (a, b) in CONTRASTS.items():
        left = frame.filter(pl.col("tissue") == a).select(*keys, pl.col("estimate").alias("a"))
        right = frame.filter(pl.col("tissue") == b).select(*keys, pl.col("estimate").alias("b"))
        if left.height and right.height:
            extra.append(
                left.join(right, on=keys, how="inner")
                .with_columns(estimate=pl.col("a") - pl.col("b"), tissue=pl.lit(name))
                .select(frame.columns)
            )
    return pl.concat([frame, *extra]) if extra else frame


def summarise(point: pl.DataFrame, boot: pl.DataFrame, n_boot: int) -> pl.DataFrame:
    """Full-sample rows with percentile intervals and the two-sided sign tail over finite resamples; size-matched rows
    take the median of their resamples as the estimate. Interval and p are unknown (null) when the estimate is not
    finite or fewer than ``MIN_RESAMPLES`` of the ``n_boot`` attempted resamples are; a size-matched estimate is then
    unknown too."""
    finite = pl.when(pl.col("estimate").is_finite()).then(pl.col("estimate")).otherwise(None).alias("estimate")
    if not boot.height or n_boot <= 0:
        return point.with_columns(finite, low=None, high=None, p_boot=None, resamples=0)
    stats = (
        boot.group_by(KEYS)
        .agg(
            median=pl.col("estimate").filter(pl.col("estimate").is_finite()).median(),
            low=pl.col("estimate").filter(pl.col("estimate").is_finite()).quantile(0.025),
            high=pl.col("estimate").filter(pl.col("estimate").is_finite()).quantile(0.975),
            below=(pl.col("estimate").filter(pl.col("estimate").is_finite()) <= 0).mean(),
            above=(pl.col("estimate").filter(pl.col("estimate").is_finite()) >= 0).mean(),
            resamples=pl.col("estimate").is_finite().sum(),
        )
        .with_columns(
            p_boot=pl.max_horizontal(
                pl.min_horizontal(2 * pl.min_horizontal("below", "above"), 1.0), 1 / pl.col("resamples")
            )
        )
        .drop("below", "above")
    )
    enough = pl.col("resamples") >= MIN_RESAMPLES * n_boot
    sized = (
        stats.filter(pl.col("sampling") == SIZED)
        .rename({"median": "estimate"})
        .with_columns(estimate=pl.when(enough).then(pl.col("estimate")).otherwise(None))
    )
    full = point.join(stats.drop("median"), on=KEYS, how="left", maintain_order="left")
    out = pl.concat([full, sized], how="diagonal_relaxed")
    ok = enough & pl.col("estimate").is_finite()
    return out.with_columns(
        [pl.when(ok).then(pl.col(c)).otherwise(None).alias(c) for c in ("low", "high", "p_boot")]
    ).with_columns(finite)


def main_rows(summary: pl.DataFrame) -> pl.DataFrame:
    """The relative-entropy rows (the paper's measure), small enough for a tracked CSV."""
    return summary.filter(pl.col("metric") == METRICS[0])


# ----------------------------------------------------------------------------- run
def _settings(ctx: Context) -> tuple[int, int]:
    workers = int(os.environ.get("ENTROPY_AGE_WORKERS", "1"))
    default = 200 if ctx.scale.name == "paper" else 100
    n_boot = int(os.environ.get("ENTROPY_AGE_BOOT", default))
    if n_boot != default:
        print(f"timing_tissues: ENTROPY_AGE_BOOT={n_boot} replaces the default {default} resamples", file=sys.stderr)
    return workers, n_boot


def _single_track(paths, probes: pl.DataFrame) -> set[str]:
    """The CpGs of ``probes`` that only one of the two Repli-seq tracks covers (their timing is that track alone)."""
    import pyBigWig

    covered = []
    for name in REPLISEQ_450K.values():
        bw = pyBigWig.open(str(paths.input / "annotation" / name))
        try:
            chroms = bw.chroms()
            hits = []
            for c, x in zip(probes["chr"].to_list(), probes["pos"].to_list(), strict=True):
                chrom = f"chr{c}"
                if chrom not in chroms:
                    hits.append(False)
                    continue
                lo, hi = max(int(x) - 1 - 25_000, 0), min(int(x) + 25_000, chroms[chrom])
                hits.append(bw.stats(chrom, lo, hi, type="mean")[0] is not None)
            covered.append(np.array(hits))
        finally:
            bw.close()
    return set(probes.filter(pl.Series(covered[0] != covered[1]))["cpg"].to_list())


def run(ctx: Context) -> list[Path]:
    from entropy_age.experiments.solo_wcgw_culture import replication_annotation

    paths = ctx.paths
    lay = AnnotationLayout(paths)
    needed = [
        paths.input / GTEX,
        lay.links_450k,
        lay.probes_450k,
        lay.hgnc,
        lay.gene_sets,
        paths.input / "annotation" / PMD_BINS,
        *(paths.input / "annotation" / n for n in REPLISEQ_450K.values()),
        *(cohort_layout(c, paths).betas for c in ("hannum", "jaffe", "gtex")),
        *(cohort_layout(c, paths).samples for c in ("hannum", "jaffe", "gtex")),
    ]
    missing = [str(n) for n in needed if not n.exists()]
    if missing:
        print(f"timing_tissues: inputs missing ({', '.join(missing)}); nothing run", file=sys.stderr)
        return []
    out = ctx.out_dir("timing_tissues")
    workers, n_boot = _settings(ctx)
    features, probes, membership = _features(paths, ctx.rng(120_000))  # the paper's CpGs (`figures tissues`)
    members = {
        HK: set(membership.filter(pl.col("group") == HK)["feature"].to_list()),
        "any set": set(membership.filter(pl.col("group").is_in(SETS))["feature"].to_list()),
    }
    hgnc = pl.read_parquet(lay.hgnc)
    tpm_columns = sorted({v[1] for v in TISSUES.values()})
    analysed = probes.filter(pl.col("cpg").is_in(features))
    timing = replication_annotation(paths, analysed)
    ann = (
        analysed.select(
            "cpg",
            "cpg_island",
            "island_relation",
            "probe_type",
            block=pl.format("{}:{}", pl.col("chr"), pl.col("pos") // BLOCK),
        )
        .join(timing, on="cpg", how="inner")
        .join(cpg_entrez(pl.read_parquet(lay.links_450k), hgnc), on="cpg", how="inner")
        .join(gtex_expression(paths.input / GTEX, hgnc, tpm_columns), on="entrez", how="inner")
    )
    if ann["probe_type"].null_count():
        raise ValueError("timing_tissues: a CpG has no probe design")
    blocks = sorted(ann["block"].unique().to_list())
    single = _single_track(paths, analysed.filter(pl.col("cpg").is_in(ann["cpg"].implode())))
    print(
        f"timing_tissues: {ann.height} of {len(features)} CpGs with one gene, timing and GTEx expression "
        f"({ann['entrez'].n_unique()} genes, {len(blocks)} blocks; {len(single)} timed by one track only)",
        file=sys.stderr,
        flush=True,
    )
    prepared, frames, sds, point, tert, coverage = {}, {}, {}, [], [], []
    for label, (cohort, tpm, turnover, gtex_tissue) in TISSUES.items():
        if cohort == "hannum":
            p = _hannum(paths, features)
        elif cohort == "jaffe":
            p = _jaffe(paths, features)
        else:
            p = _gtex(paths, features, gtex_tissue, label)
        p = Prepared(p.label, p.x.astype(np.float32), p.ages, p.covariates, p.features, p.donors, p.technical)
        cf = cpg_frame(p, ann, blocks, members, tpm)
        values, baseline, sd = measures(p, cf, None, None)
        prepared[label], frames[label], sds[label] = p, cf, sd
        point += [
            {"sampling": ALL_DONORS, "tissue": label, **r, "sd": sd[r["metric"]]}
            for r in effects(cf, values, baseline, np.ones(cf.features.size))
        ]
        tert += [{"tissue": label, "turnover": turnover, **r} for r in tertile_rows(cf, values, baseline)]
        coverage.append(
            {
                "tissue": label,
                "donors": p.x.shape[0],
                "cpgs": int(cf.features.size),
                "housekeeping": int((cf.group == HK).sum()),
                "background": int((cf.group == BACKGROUND).sum()),
                "single_track_share": float(np.isin(cf.features, sorted(single)).mean()),
            }
        )
        print(f"timing_tissues: {coverage[-1]}", file=sys.stderr, flush=True)
    point = with_contrasts(pl.DataFrame(point).drop("sd")).join(
        pl.DataFrame(point).select("sampling", "tissue", "metric", "group", "held", "timing", "sd"),
        on=KEYS,
        how="left",
        maintain_order="left",
    )
    gtex_donors = np.unique(np.concatenate([p.donors for k, p in prepared.items() if TISSUES[k][0] == "gtex"]))
    rng = ctx.rng(60_066)
    jobs = [int(s) for s in rng.integers(0, 2**31 - 1, size=n_boot)]
    state = {"prepared": prepared, "frames": frames, "sd": sds, "n_blocks": len(blocks), "gtex_donors": gtex_donors}
    boot = with_contrasts(pl.DataFrame(_parallel(jobs, workers, state))) if jobs else pl.DataFrame()
    summary = summarise(point, boot, n_boot)
    turnover = {k: v[2] for k, v in TISSUES.items()}
    summary = summary.with_columns(turnover=pl.col("tissue").replace_strict(turnover, default="contrast"))
    write_table(summary, out / "effects")  # every measure: parquet only (over the CSV limit)
    write_table(main_rows(summary), out / "effects_main")
    write_table(pl.DataFrame(tert), out / "tertiles")
    write_table(pl.DataFrame(coverage), out / "coverage")
    return []
