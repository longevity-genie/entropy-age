"""Is the shield the absence of the Polycomb programme? Look-alikes re-matched within chromatin pools (theory test 2).

Theory T5 (``theory/README.md``) reads part of the essential-promoter gap as a mirror: the island x decile look-alikes
include Polycomb targets, whose directed gain of methylation with age counts as drift, while active promoters lack
that programme. T1 reads the gap as activity-coupled maintenance. The two part on the look-alikes: drawn only from
inactive islands that carry no Polycomb mark, T5 expects the blood gap to shrink far toward zero (cortex, where the
programme is weaker, to change little); T1 expects the gap to stay, since an inactive promoter has no activity to
keep it clean. Look-alikes drawn only from Polycomb-repressed CpGs give the other side.

In Hannum blood and Jaffe cortex (450k, the covariates and drift measures of ``tissue_contrast``), the paper's CpGs
(``tissue_contrast._features``: every set CpG and a draw of 60,000 other promoter CpGs) are the **reference**: their
island x young-level decile strata, their spread (the SD every gap is divided by) and their island x decile gap
(``island x decile``, the published number). Unmethylated inactive islands are rare among promoter CpGs, so the
candidate look-alikes of a pool also include every other autosomal island CpG of the array, wherever it lies; each
takes the stratum its young level falls in among the reference's decile edges. A set CpG's controls are then the
CpGs of its stratum inside one pool, by the Roadmap 15-state chromHMM state at the CpG:

* ``inactive, no Polycomb``: quiescent, heterochromatin, ZNF genes and repeats (no H3K27me3 and no promoter or
  enhancer mark; Roadmap counts ZNF/repeats with H3K36me3 and H3K9me3, so "inactive" means "no TSS or enhancer
  state");
* ``no Polycomb, any state``: every state but the five that carry H3K27me3 (active states included, so a smaller gap
  here is also what T1 expects);
* ``Polycomb only``: Polycomb repressed and weak Polycomb repressed (H3K27me3 without an active mark);
* ``any Polycomb``: those two and the three bivalent states.

A CpG no segment covers joins no pool. Each pool is matched three ways: every stratum with a control
(``<pool>``); only strata with at least ``MIN_CONTROLS`` controls (``<pool>, >=20 per stratum``); and that with the
lowest decile cut into ``FINE`` level bins (``<pool>, >=20, fine level``), since the lowest decile spans most of the
unmethylated range. Beside each, the reference's island x decile gap on exactly the set CpGs and strata that
matching kept (``island x decile | <matching>``), so ``delta_sd`` is a paired change of the controls alone. Rows
carry ``min_controls`` (the fewest controls in a stratum used) and ``abs_level_diff``.

Maps: blood E062 (mononuclear cells) and E030 (neutrophils), and the two together (a control's state must qualify
in both); cortex E073 (dorsolateral prefrontal cortex). Each set is taken whole, and again with its island CpGs
only. Each pool (reference CpGs) is also taken as a "set" against island x decile, and ``composition.csv`` gives
each set's share per pool. Measures: the drift measures of ``tissue_contrast`` and the signed age slope of
methylation (``slope``: above zero, a gain), which says whether a difference is a directed gain.

Gaps are in SD of the measure over the reference CpGs of the full sample; below zero, the set drifts (or gains)
less than its controls. Intervals resample donors (``ENTROPY_AGE_BOOT``, ``ENTROPY_AGE_WORKERS``); a resample
leaves the control CpGs fixed, so an interval does not cover the choice of a few controls (``min_controls`` says
when that matters). ``gaps.parquet`` holds every row; ``gaps_main.csv`` (tracked) relative entropy and the signed
slope without the paired reference rows. ``entropy-age figures polycomb_match`` as a Slurm job (8 workers, 200
resamples: 1 h 15 min, 9.4 GB).
"""

from __future__ import annotations

import dataclasses
import multiprocessing
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import polars as pl

from entropy_age.data.annotation import AnnotationLayout
from entropy_age.data.chromatin import ChromatinLayout, cpg_states, read_segmentation
from entropy_age.data.cohorts import layout as cohort_layout
from entropy_age.experiments.common import Context, write_table
from entropy_age.experiments.level_match import _codes, cpg_table, stratum_gap
from entropy_age.experiments.tissue_contrast import (
    LIFESPAN_METRICS,
    SETS,
    Prepared,
    _features,
    _hannum,
    _jaffe,
    _settings,
)

COARSE = "island x decile"
COLUMNS = (*LIFESPAN_METRICS, "slope")
NO_STATE = "none"
POLYCOMB_ONLY = frozenset({"13_ReprPC", "14_ReprPCWk"})
BIVALENT = frozenset({"10_TssBiv", "11_BivFlnk", "12_EnhBiv"})
POLYCOMB = POLYCOMB_ONLY | BIVALENT
INACTIVE = frozenset({"8_ZNF/Rpts", "9_Het", "15_Quies"})
INACTIVE_NO_PC, NO_PC, PC_ONLY, ANY_PC = (
    "inactive, no Polycomb",
    "no Polycomb, any state",
    "Polycomb only",
    "any Polycomb",
)
POOLS = (INACTIVE_NO_PC, NO_PC, PC_ONLY, ANY_PC)
MIN_CONTROLS = 20
FINE = 5
#: matching suffix -> (strata kind, minimum controls per stratum)
RULES = {"": ("decile", 1), f", >={MIN_CONTROLS} per stratum": ("decile", MIN_CONTROLS)}
RULES[f", >={MIN_CONTROLS}, fine level"] = ("fine", MIN_CONTROLS)
#: tissue label -> the maps whose states are columns of its table; a tuple of two is a joint map (both must qualify)
MAPS = {
    "blood (Hannum)": {"E062": ("E062",), "E030": ("E030",), "E062+E030": ("E062", "E030")},
    "cortex (Jaffe)": {"E073": ("E073",)},
}
SET_SCOPES = ("all set CpGs", "island set CpGs")
KEYS = ["tissue", "scope", "matching", "group", "metric"]
MIN_VALID_SHARE = 0.5
MAIN_METRICS = ("kl_slope", "slope")


def pool_mask(states: np.ndarray, pool: str) -> np.ndarray:
    """True for CpGs whose state (one map) puts them in ``pool``; a CpG with no state is in none."""
    known = states != NO_STATE
    if pool == INACTIVE_NO_PC:
        return np.isin(states, list(INACTIVE))
    if pool == NO_PC:
        return known & ~np.isin(states, list(POLYCOMB))
    if pool == PC_ONLY:
        return np.isin(states, list(POLYCOMB_ONLY))
    if pool == ANY_PC:
        return np.isin(states, list(POLYCOMB))
    raise ValueError(f"polycomb_match: unknown pool {pool!r}")


def joint_mask(frame: pl.DataFrame, maps: tuple[str, ...], pool: str) -> np.ndarray:
    """``pool_mask`` in every map of ``maps`` (columns ``state_<map>`` of ``frame``)."""
    return np.logical_and.reduce([pool_mask(frame[f"state_{m}"].to_numpy().astype(str), pool) for m in maps])


def _bins(values: np.ndarray, reference: np.ndarray, n: int) -> np.ndarray:
    """Quantile bin (0..n-1) of every value, the edges taken from ``reference`` only (``baseline_strata``'s rule)."""
    edges = np.unique(np.quantile(reference, np.linspace(0, 1, n + 1)))
    return np.clip(np.searchsorted(edges, values, side="right") - 1, 0, max(len(edges) - 2, 0))


def level_strata(frame: pl.DataFrame, reference: np.ndarray, fine: int = 0) -> np.ndarray:
    """Island x young-level decile with the decile edges of the ``reference`` CpGs; with ``fine`` the lowest decile
    is cut into that many bins, again by the reference CpGs in it."""
    level = frame["baseline"].to_numpy()
    decile = _bins(level, level[reference], 10)
    sub = np.zeros(level.size, dtype=int)
    if fine:
        low = decile == 0
        sub[low] = _bins(level[low], level[low & reference], fine)
    return _codes([frame["cpg_island"].cast(pl.String).to_numpy(), decile.astype(str), sub.astype(str)])


def gaps(frame: pl.DataFrame, membership: pl.DataFrame, maps: dict[str, tuple[str, ...]]) -> list[dict]:
    """Unscaled gaps of one sample's CpG table (``cpg_table`` plus ``reference`` and ``state_<map>`` columns): per
    map, set scope, set, pool and rule, the set against its stratum's controls inside the pool and, on the same set
    CpGs and strata, against the reference's controls; the reference's island x decile gap; each pool as a set."""
    frame = frame.filter(pl.all_horizontal(pl.col(c).is_finite() for c in (*COLUMNS, "baseline")))
    ref = frame["reference"].to_numpy()
    codes = {"decile": level_strata(frame, ref), "fine": level_strata(frame, ref, FINE)}
    island = frame["cpg_island"].to_numpy()
    rows = []

    def add(scope, matching, reference, group, in_group, controls, strata) -> None:
        keep = in_group | controls
        found = stratum_gap(frame.filter(pl.Series(keep)), in_group[keep], strata[keep], COLUMNS)
        n_ctrl = np.bincount(strata[controls], minlength=int(strata.max()) + 1)
        used = np.unique(strata[in_group])
        used = used[n_ctrl[used] > 0]
        rows.append(
            {
                "scope": scope,
                "matching": matching,
                "reference": reference,
                "group": group,
                "n": int(in_group.sum()),
                "n_pool": int(controls.sum()),
                "min_controls": int(n_ctrl[used].min()) if used.size else 0,
            }
            | found
        )

    for name, parts in maps.items():
        masks = {pool: joint_mask(frame, parts, pool) for pool in POOLS}
        for group in SETS:
            members = membership.filter(pl.col("group") == group)["feature"].unique().implode()
            in_set = frame["feature"].is_in(members).to_numpy() & ref
            for scope in SET_SCOPES:
                in_group = in_set & island if scope == "island set CpGs" else in_set
                label = f"{name} | {scope}"
                add(label, COARSE, COARSE, group, in_group, ref & ~in_set, codes["decile"])
                for pool in POOLS:
                    controls = masks[pool] & ~in_set
                    for suffix, (kind, least) in RULES.items():
                        strata = codes[kind]
                        n_ctrl = np.bincount(strata[controls], minlength=int(strata.max()) + 1)
                        kept = in_group & (n_ctrl[strata] >= least)
                        matching = f"{pool}{suffix}"
                        twin = f"{COARSE} | {matching}"
                        add(label, matching, twin, group, kept, controls, strata)
                        add(label, twin, twin, group, kept, ref & ~in_set, strata)
        for pool in POOLS:
            add(f"{name} | pools as sets", COARSE, COARSE, pool, masks[pool] & ref, ref & ~masks[pool], codes["decile"])
    return rows


def composition(frame: pl.DataFrame, membership: pl.DataFrame, maps: dict[str, tuple[str, ...]]) -> pl.DataFrame:
    """Per map and set (and every reference CpG, and every candidate), the share of CpGs in each pool and with no
    state; null shares for a group with no CpG."""
    ref = frame["reference"].to_numpy()
    groups = {
        g: frame["feature"].is_in(membership.filter(pl.col("group") == g)["feature"].unique().implode()).to_numpy()
        & ref
        for g in SETS
    }
    groups["every reference CpG"] = ref
    groups["every candidate CpG"] = np.ones(frame.height, dtype=bool)
    rows = []
    for name, parts in maps.items():
        masks = {pool: joint_mask(frame, parts, pool) for pool in POOLS}
        unknown = np.logical_or.reduce([frame[f"state_{m}"].to_numpy().astype(str) == NO_STATE for m in parts])
        for group, mask in groups.items():
            n = int(mask.sum())

            def share(m: np.ndarray, n: int = n, mask: np.ndarray = mask) -> float | None:
                return float((m & mask).sum() / n) if n else None

            rows.append(
                {"map": name, "group": group, "cpgs": n}
                | {pool: share(masks[pool]) for pool in POOLS}
                | {"no_state": share(unknown)}
            )
    return pl.DataFrame(rows, schema_overrides={p: pl.Float64 for p in (*POOLS, "no_state")})


def long_form(rows: list[dict]) -> pl.DataFrame:
    keys = ["scope", "matching", "reference", "group", "n", "n_pool", "min_controls", "n_matched", "abs_level_diff"]
    return pl.DataFrame(rows).unpivot(index=keys, on=list(COLUMNS), variable_name="metric", value_name="matched_diff")


def _with_delta(frame: pl.DataFrame) -> pl.DataFrame:
    """``delta_sd``: the gap minus its ``reference`` row's gap (same scope, set, measure and resample)."""
    on = [k for k in KEYS if k != "matching"] + (["boot"] if "boot" in frame.columns else [])
    base = frame.select(*on, pl.col("matching").alias("reference"), pl.col("gap_sd").alias("reference_sd"))
    return frame.join(base, on=[*on, "reference"], how="left", maintain_order="left").with_columns(
        delta_sd=pl.col("gap_sd") - pl.col("reference_sd")
    )


def _finite_quantile(col: str, q: float) -> pl.Expr:
    return pl.col(col).filter(pl.col(col).is_finite()).quantile(q)


def summarise(point: pl.DataFrame, boot: pl.DataFrame, spread: pl.DataFrame) -> pl.DataFrame:
    """Point gaps in SD of the measure over the reference CpGs, with 95 % donor-resample intervals of the gap and of
    its paired change against its reference row; an interval only when at least half the resamples are finite."""
    scaled = pl.col("matched_diff") / pl.col("sd")
    on = ["tissue", "metric"]
    point = _with_delta(point.join(spread, on=on, how="left", maintain_order="left").with_columns(gap_sd=scaled))
    if not boot.height:
        return point.sort(KEYS)
    b = _with_delta(boot.join(spread, on=on, how="left", maintain_order="left").with_columns(gap_sd=scaled))
    ci = b.group_by(KEYS, maintain_order=True).agg(
        n_boot=pl.len(),
        n_valid=pl.col("gap_sd").is_finite().sum(),
        gap_lo=_finite_quantile("gap_sd", 0.025),
        gap_hi=_finite_quantile("gap_sd", 0.975),
        delta_lo=_finite_quantile("delta_sd", 0.025),
        delta_hi=_finite_quantile("delta_sd", 0.975),
    )
    thin = pl.col("n_valid") < MIN_VALID_SHARE * pl.col("n_boot")
    ci = ci.with_columns(
        [pl.when(thin).then(None).otherwise(pl.col(c)).alias(c) for c in ci.columns if c.endswith(("_lo", "_hi"))]
    )
    return point.join(ci, on=KEYS, how="left", maintain_order="left").sort(KEYS)


def main_rows(summary: pl.DataFrame) -> pl.DataFrame:
    """The tracked summary: relative entropy and the signed slope, without the paired reference rows (their gaps
    are each pool row's ``reference_sd``)."""
    return summary.filter(pl.col("metric").is_in(MAIN_METRICS) & ~pl.col("matching").str.starts_with(f"{COARSE} |"))


def state_columns(features: list[str], probes: pl.DataFrame, paths, epigenomes) -> pl.DataFrame:
    """``feature`` and ``state_<epigenome>`` for every feature (``none`` where no segment covers it)."""
    frame = pl.DataFrame({"cpg": features}).join(
        probes.select("cpg", "chr", "pos"), on="cpg", how="left", maintain_order="left"
    )
    layout = ChromatinLayout(paths)
    out = {"feature": features}
    for e in epigenomes:
        out[f"state_{e}"] = cpg_states(frame, read_segmentation(layout.segmentation(e))).fill_null(NO_STATE)
    return pl.DataFrame(out)


def with_states(frame: pl.DataFrame, states: pl.DataFrame, reference: set[str]) -> pl.DataFrame:
    """``frame`` with the state columns joined by feature and ``reference`` (the feature is one of the paper's)."""
    out = frame.join(states, on="feature", how="left", maintain_order="left")
    out = out.with_columns(pl.col(c).fill_null(NO_STATE) for c in states.columns if c.startswith("state_"))
    return out.with_columns(reference=pl.col("feature").is_in(sorted(reference)))


def sample_rows(p: Prepared, probes, membership, states, reference, rows: np.ndarray) -> pl.DataFrame:
    table = with_states(cpg_table(p, probes, rows), states, reference)
    return long_form(gaps(table, membership, MAPS[p.label])).with_columns(tissue=pl.lit(p.label))


# ----------------------------------------------------------------------------- bootstrap
_STATE: dict = {}


def _init(state: dict) -> None:
    _STATE.clear()
    _STATE.update(state)


def _boot(job: tuple[str, int]) -> list[dict]:
    key, seed = job
    p = _STATE["prepared"][key]
    draw = np.sort(np.random.default_rng(seed).choice(p.x.shape[0], size=p.x.shape[0], replace=True))
    s = _STATE
    rows = sample_rows(p, s["probes"], s["membership"], s["states"][key], s["reference"], draw)
    return rows.with_columns(boot=pl.lit(seed)).to_dicts()


def _parallel(jobs, workers: int, state: dict) -> list[dict]:
    """Spawned workers (a forked polars pool deadlocks: ``tissue_contrast._run_parallel``)."""
    if workers <= 1:
        _init(state)
        return [r for j in jobs for r in _boot(j)]
    ctx = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=workers, mp_context=ctx, initializer=_init, initargs=(state,)) as pool:
        return [r for rows in pool.map(_boot, jobs) for r in rows]


def run(ctx: Context) -> list[Path]:
    layout = ChromatinLayout(ctx.paths)
    needed = sorted({e for maps in MAPS.values() for parts in maps.values() for e in parts})
    missing = [str(layout.segmentation(e)) for e in needed if not layout.segmentation(e).exists()]
    if missing:
        print(
            f"polycomb_match: run `entropy-age fetch chromatin` first ({', '.join(missing)}); nothing run",
            file=sys.stderr,
        )
        return []
    out = ctx.out_dir("polycomb_match")
    workers, n_boot = _settings(ctx)
    features, _, membership = _features(ctx.paths, ctx.rng(120_000))  # the background draw of `figures tissues`
    reference = set(features)
    probes = pl.read_parquet(AnnotationLayout(ctx.paths).probes_450k).filter(~pl.col("chr").is_in(["X", "Y"]))
    if "pos" not in probes.columns:
        raise ValueError("the 450k probe table has no positions: rerun `entropy-age fetch annotation`")
    islands = set(probes.filter(pl.col("cpg_island"))["cpg"].to_list())
    candidates = sorted(reference | islands)
    prepared, states, point, spread, shares = {}, {}, [], [], []
    for key, name, loader in (("blood", "hannum", _hannum), ("cortex", "jaffe", _jaffe)):
        p = loader(ctx.paths, candidates)
        p = dataclasses.replace(p, x=p.x.astype(np.float32))
        prepared[key] = p
        maps = MAPS[p.label]
        states[key] = state_columns(p.features, probes, ctx.paths, sorted({e for v in maps.values() for e in v}))
        table = with_states(cpg_table(p, probes, np.arange(p.x.shape[0])), states[key], reference)
        rows = long_form(gaps(table, membership, maps)).with_columns(tissue=pl.lit(p.label))
        point.append(rows.with_columns(processing=pl.lit(cohort_layout(name, ctx.paths).processing)))
        ref_rows = table.filter(pl.col("reference"))
        for m in COLUMNS:
            v = ref_rows[m].filter(ref_rows[m].is_finite())
            spread.append({"tissue": p.label, "metric": m, "sd": float(v.std()) if v.len() > 1 else None})
        finite = table.filter(pl.all_horizontal(pl.col(c).is_finite() for c in (*COLUMNS, "baseline")))
        shares.append(composition(finite, membership, maps).with_columns(tissue=pl.lit(p.label)))
        print(
            f"polycomb_match: {p.label}, {p.x.shape[0]} donors, {table.height} CpGs, {ref_rows.height} reference",
            file=sys.stderr,
            flush=True,
        )
    point, spread = pl.concat(point), pl.DataFrame(spread)
    bad = spread.filter(pl.col("sd").is_null() | ~pl.col("sd").is_finite() | (pl.col("sd") <= 0))
    if bad.height:
        raise ValueError(f"polycomb_match: no spread of a drift measure: {bad.to_dicts()}")
    rng = ctx.rng(60_022)
    jobs = [(key, int(s)) for key in prepared for s in rng.integers(0, 2**31 - 1, size=n_boot)]
    state = {
        "prepared": prepared,
        "probes": probes,
        "membership": membership,
        "states": states,
        "reference": reference,
    }
    boot = pl.DataFrame(_parallel(jobs, workers, state)) if jobs else pl.DataFrame()
    summary = summarise(point, boot, spread)
    write_table(summary, out / "gaps")  # every measure and row: parquet only (over the CSV limit)
    write_table(main_rows(summary), out / "gaps_main")
    write_table(pl.concat(shares).select("tissue", pl.exclude("tissue")), out / "composition")
    return []
