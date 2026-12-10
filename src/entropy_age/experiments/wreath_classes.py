"""The shield against CpGs of the same Wreath methylation class (an outside control for the matching).

The paper matches each promoter CpG of an essential or housekeeping gene to CpGs of the same island status and decile
of the young level. Wreath (Mao, Chen et al. 2026, Nat Genet, doi:10.1038/s41588-026-02807-4) clusters the genome's
100-bp bins on their methylation across 296 WGBS profiles of over 90 tissues and cell types; two of its classes are
promoter classes, C41 "consistently hypomethylated" and C17 "variably hypomethylated", and promoters holding both are
enriched for ubiquitously expressed, constrained genes (its Fig. 2c). The classes come from tissue means with no ages,
so they are independent of every drift measure here. Three questions, in Hannum blood and Jaffe cortex (450k, the
features, covariates and drift measures of ``tissue_contrast``):

* **Is the shield a class under another name?** Each set's gap with the class added to the strata (island x decile x
  class; a CpG in a bin Wreath does not label forms the class ``none``), beside the paper's island x decile, and the
  paired change between the two in every donor resample.
* **Does the shield hold inside a promoter class?** The same gap with set and controls both inside C41, and both
  inside C17 (island x decile recomputed there).
* **Do the classes drift differently?** C41 and C17 CpGs as the "set", against island x decile matched CpGs.

Gaps are in SD of the drift measure over all CpGs of the full sample (one divisor for every row and resample); below
zero, the set drifts less than its matched CpGs. Intervals resample donors (``ENTROPY_AGE_BOOT``,
``ENTROPY_AGE_WORKERS``). ``composition.csv`` gives each set's share of CpGs per class.

Inputs it does not download: ``data/input/wreath/Methylation_Sequence_Clusters.tsv`` (wreath.princeton.edu,
``Methylation_Clusters.tar.gz``; Princeton's licence allows internal non-commercial academic use, so the labels and
the probe table made from them stay in the ignored data folders and only the aggregate tables are tracked) and the
hg38 450k manifest ``data/input/annotation/zhou/HM450.hg38.manifest.tsv.gz``. Without either the figure refuses.
A probe's bin is the one holding its cytosine, taking the file's ``bin_start``/``bin_end`` as 1-based inclusive
(its bins are 100 bp apart and 99 apart end to start); were they 0-based, the 1 % of CpGs on a bin's edge would move.

``entropy-age figures wreath_classes`` as a Slurm job.
"""

from __future__ import annotations

import dataclasses
import multiprocessing
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import polars as pl

from entropy_age.data.cohorts import layout as cohort_layout
from entropy_age.experiments.common import Context, write_table
from entropy_age.experiments.level_match import _codes, cpg_table, strata, stratum_gap
from entropy_age.experiments.tissue_contrast import (
    LIFESPAN_METRICS,
    SETS,
    Prepared,
    _features,
    _hannum,
    _jaffe,
    _settings,
)

LABELS = "Methylation_Sequence_Clusters.tsv"
MANIFEST = "HM450.hg38.manifest.tsv.gz"
BIN = 100
OFFSET = 51  # every bin of the label file starts at 51 modulo 100
PROMOTER_CLASSES = {41: "C41", 17: "C17"}
NONE = -1  # a CpG whose bin carries no class
COARSE, WITH_CLASS = "island x decile", "island x decile x class"
MIN_VALID_SHARE = 0.5
KEYS = ["tissue", "scope", "matching", "group", "metric"]


def bin_start(pos: pl.Expr) -> pl.Expr:
    """Start of the 100-bp bin holding the 1-based position ``pos``."""
    return ((pos - OFFSET) // BIN) * BIN + OFFSET


def probe_classes(manifest: pl.DataFrame, bins: pl.DataFrame) -> pl.DataFrame:
    """``cpg`` and ``wreath_class`` for every probe of ``manifest`` (``Probe_ID``, ``CpG_chrm``, ``CpG_beg`` 0-based),
    ``NONE`` where its bin is not in ``bins`` (``chrom``, ``bin_start``, ``methylation_class``). Refuses a label file
    off the 51-modulo-100 grid, since the bin of a position would then be wrong."""
    off = bins.filter(pl.col("bin_start") % BIN != OFFSET).height
    if off:
        raise ValueError(f"wreath_classes: {off} bins do not start at {OFFSET} modulo {BIN}")
    probes = manifest.drop_nulls(["CpG_chrm", "CpG_beg"]).select(
        pl.col("Probe_ID").alias("cpg"),
        pl.col("CpG_chrm").alias("chrom"),
        bin_start(pl.col("CpG_beg").cast(pl.Int64) + 1).alias("bin_start"),
    )
    labelled = probes.join(
        bins.select("chrom", pl.col("bin_start").cast(pl.Int64), "methylation_class"),
        on=["chrom", "bin_start"],
        how="left",
        maintain_order="left",
    )
    return labelled.select("cpg", pl.col("methylation_class").fill_null(NONE).cast(pl.Int64).alias("wreath_class"))


def load_classes(paths) -> pl.DataFrame | None:
    """The probe table, made once into ``data/interim/wreath/`` (ignored); None when an input is missing."""
    labels = paths.input / "wreath" / LABELS
    manifest = paths.input / "annotation" / "zhou" / MANIFEST
    cache = paths.interim / "wreath" / "hm450_classes.parquet"
    if cache.exists():
        return pl.read_parquet(cache)
    missing = [str(p) for p in (labels, manifest) if not p.exists()]
    if missing:
        print(f"wreath_classes: missing {', '.join(missing)}; nothing run", file=sys.stderr, flush=True)
        return None
    bins = pl.read_csv(labels, separator="\t", schema_overrides={"chrom": pl.String})
    table = probe_classes(pl.read_csv(manifest, separator="\t", null_values="NA", infer_schema_length=0), bins)
    cache.parent.mkdir(parents=True, exist_ok=True)
    table.write_parquet(cache)
    return table


def with_class(frame: pl.DataFrame, classes: pl.DataFrame) -> pl.DataFrame:
    return frame.join(classes.rename({"cpg": "feature"}), on="feature", how="left", maintain_order="left").with_columns(
        pl.col("wreath_class").fill_null(NONE)
    )


def gaps(frame: pl.DataFrame, membership: pl.DataFrame) -> list[dict]:
    """Unscaled gaps of one sample's CpG table (``cpg_table`` plus ``wreath_class``): every set under both matchings
    and inside each promoter class, and each promoter class as a set."""
    frame = frame.filter(pl.all_horizontal(pl.col(c).is_finite() for c in (*LIFESPAN_METRICS, "baseline")))
    klass = frame["wreath_class"].to_numpy()
    rows = []

    def add(scope: str, group: str, f: pl.DataFrame, in_group: np.ndarray, plans: dict[str, np.ndarray]) -> None:
        for name, codes in plans.items():
            found = stratum_gap(f, in_group, codes, LIFESPAN_METRICS)
            rows.append({"scope": scope, "matching": name, "group": group, "n": int(in_group.sum())} | found)

    coarse = strata(frame, by_type=False)
    both = {COARSE: coarse, WITH_CLASS: _codes([coarse.astype(str), klass.astype(str)])}
    for group in SETS:
        members = membership.filter(pl.col("group") == group)["feature"].unique().implode()
        add("all CpGs", group, frame, frame["feature"].is_in(members).to_numpy(), both)
        for number, label in PROMOTER_CLASSES.items():
            f = frame.filter(pl.col("wreath_class") == number)
            add(f"inside {label}", group, f, f["feature"].is_in(members).to_numpy(), {COARSE: strata(f, by_type=False)})
    for number, label in PROMOTER_CLASSES.items():
        add("all CpGs", label, frame, klass == number, {COARSE: coarse})
    return rows


def long_form(rows: list[dict]) -> pl.DataFrame:
    keys = ["scope", "matching", "group", "n", "n_matched", "abs_level_diff"]
    return pl.DataFrame(rows).unpivot(
        index=keys, on=list(LIFESPAN_METRICS), variable_name="metric", value_name="matched_diff"
    )


def composition(frame: pl.DataFrame, membership: pl.DataFrame) -> pl.DataFrame:
    """Per set, and over every CpG of the table, the share of CpGs in C41, in C17, in another class and in none."""
    groups = {
        g: frame["feature"].is_in(membership.filter(pl.col("group") == g)["feature"].unique().implode()) for g in SETS
    }
    groups["every CpG"] = pl.Series([True] * frame.height)
    klass, rows = frame["wreath_class"], []
    for name, mask in groups.items():
        k = klass.filter(mask)
        n = max(k.len(), 1)
        rows.append(
            {
                "group": name,
                "cpgs": k.len(),
                **{label: float((k == number).sum() / n) for number, label in PROMOTER_CLASSES.items()},
                "other_class": float(((k != NONE) & ~k.is_in(list(PROMOTER_CLASSES))).sum() / n),
                "no_class": float((k == NONE).sum() / n),
            }
        )
    return pl.DataFrame(rows)


def sample_rows(p: Prepared, probes, membership, classes, rows: np.ndarray) -> pl.DataFrame:
    table = with_class(cpg_table(p, probes, rows), classes)
    return long_form(gaps(table, membership)).with_columns(tissue=pl.lit(p.label))


# ----------------------------------------------------------------------------- bootstrap
_STATE: dict = {}


def _init(state: dict) -> None:
    _STATE.clear()
    _STATE.update(state)


def _boot(job: tuple[str, int]) -> list[dict]:
    key, seed = job
    p = _STATE["prepared"][key]
    draw = np.sort(np.random.default_rng(seed).choice(p.x.shape[0], size=p.x.shape[0], replace=True))
    rows = sample_rows(p, _STATE["probes"], _STATE["membership"], _STATE["classes"], draw)
    return rows.with_columns(boot=pl.lit(seed)).to_dicts()


def _parallel(jobs, workers: int, state: dict) -> list[dict]:
    """Spawned workers (a forked polars pool deadlocks: ``tissue_contrast._run_parallel``)."""
    if workers <= 1:
        _init(state)
        return [r for j in jobs for r in _boot(j)]
    ctx = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=workers, mp_context=ctx, initializer=_init, initargs=(state,)) as pool:
        return [r for rows in pool.map(_boot, jobs) for r in rows]


def _with_delta(frame: pl.DataFrame) -> pl.DataFrame:
    """``delta_sd``: the gap minus the same sample's island x decile gap of that scope, set and measure."""
    on = [k for k in KEYS if k != "matching"] + (["boot"] if "boot" in frame.columns else [])
    base = frame.filter(pl.col("matching") == COARSE).select(*on, pl.col("gap_sd").alias("coarse_sd"))
    return frame.join(base, on=on, how="left", maintain_order="left").with_columns(
        delta_sd=pl.col("gap_sd") - pl.col("coarse_sd")
    )


def _finite_quantile(col: str, q: float) -> pl.Expr:
    return pl.col(col).filter(pl.col(col).is_finite()).quantile(q)


def summarise(point: pl.DataFrame, boot: pl.DataFrame, spread: pl.DataFrame) -> pl.DataFrame:
    """Point gaps in SD of the measure over all CpGs, with 95 % donor-resample intervals of the gap and of its paired
    change against island x decile; an interval only when at least half the resamples are finite."""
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


def run(ctx: Context) -> list[Path]:
    classes = load_classes(ctx.paths)
    if classes is None:
        return []
    out = ctx.out_dir("wreath_classes")
    workers, n_boot = _settings(ctx)
    features, probes, membership = _features(ctx.paths, ctx.rng(120_000))  # the background draw of `figures tissues`
    prepared, point, spread, shares = {}, [], [], []
    for key, name, loader in (("blood", "hannum", _hannum), ("cortex", "jaffe", _jaffe)):
        p = loader(ctx.paths, features)
        p = dataclasses.replace(p, x=p.x.astype(np.float32))
        prepared[key] = p
        everyone = np.arange(p.x.shape[0])
        table = with_class(cpg_table(p, probes, everyone), classes)
        rows = long_form(gaps(table, membership)).with_columns(tissue=pl.lit(p.label))
        point.append(rows.with_columns(processing=pl.lit(cohort_layout(name, ctx.paths).processing)))
        for m in LIFESPAN_METRICS:
            v = table[m].filter(table[m].is_finite())
            spread.append({"tissue": p.label, "metric": m, "sd": float(v.std()) if v.len() > 1 else None})
        shares.append(composition(table, membership).with_columns(tissue=pl.lit(p.label)))
        print(f"wreath_classes: {p.label}, {p.x.shape[0]} donors, {table.height} CpGs", file=sys.stderr, flush=True)
    point, spread = pl.concat(point), pl.DataFrame(spread)
    bad = spread.filter(pl.col("sd").is_null() | ~pl.col("sd").is_finite() | (pl.col("sd") <= 0))
    if bad.height:  # the divisor of every gap: refuse rather than divide by nothing
        raise ValueError(f"wreath_classes: no spread of a drift measure: {bad.to_dicts()}")
    rng = ctx.rng(60_021)
    jobs = [(key, int(s)) for key in prepared for s in rng.integers(0, 2**31 - 1, size=n_boot)]
    state = {"prepared": prepared, "probes": probes, "membership": membership, "classes": classes}
    boot = pl.DataFrame(_parallel(jobs, workers, state)) if jobs else pl.DataFrame()
    write_table(summarise(point, boot, spread), out / "gaps")
    write_table(pl.concat(shares).select("tissue", pl.exclude("tissue")), out / "composition")
    return []
