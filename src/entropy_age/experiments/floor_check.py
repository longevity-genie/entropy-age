"""The shield away from the 0 % floor (roadmap RM38 item 1; a simulated referee's concern on round v0.1).

Essential island promoters sit near 0 % methylation, where a CpG cannot drift down and its spread is bounded. The
matching strata (island x young-level decile) hold the level, but the lowest decile still spans 0-3 % in blood, so
part of the gap could be the floor. This reruns the shield's matched gap (``tissue_contrast``'s features,
covariates, metrics and ``_matched_sd``) on CpGs whose young level is inside a band away from both bounds:
10-90 % and, stricter, 20-80 %. R59 did the same for the species array. Hannum blood and Jaffe cortex; a donor
bootstrap gives the intervals.

``floor_check_gtex`` runs the same bands on GTEx colon and lung (theory/README.md run 02, "the shield is a resting
level at zero": refuted by a renewing tissue whose 20-80 % gap is below -0.05 SD with a donor interval excluding
zero), with ``gtex_tissues``' covariates; output ``data/output/floor_check_gtex``.

``entropy-age figures floor_check`` and ``floor_check_gtex`` as Slurm jobs.
"""

from __future__ import annotations

import dataclasses
import sys
from pathlib import Path

import numpy as np
import polars as pl

from entropy_age.experiments.common import Context, rescale, write_table
from entropy_age.experiments.tissue_contrast import (
    LIFESPAN_METRICS,
    Prepared,
    _features,
    _hannum,
    _jaffe,
    _lifespan_metrics,
    _matched_sd,
    _settings,
    _with_strata,
)

BANDS = {"all levels": (0.0, 1.0), "10-90 %": (0.10, 0.90), "20-80 %": (0.20, 0.80)}
N_BOOT_MAX = 100
#: GTEx tissues of the resting-level test: renewing colon, and lung, slow in ``gtex_tissues`` but renewing in the test
GTEX_TISSUES = ("colon", "lung")


def in_band(metrics: pl.DataFrame, band: tuple[float, float]) -> pl.DataFrame:
    lo, hi = band
    return metrics.filter(pl.col("baseline").is_between(lo, hi))


def gaps(p: Prepared, rows: np.ndarray, probes, membership, permutations: int, seed: int) -> pl.DataFrame:
    cov = None if p.covariates is None else p.covariates[rows]
    q = dataclasses.replace(p, x=p.x[rows], ages=p.ages[rows], covariates=cov, donors=p.donors[rows])
    m = _lifespan_metrics(q)
    out = []
    for name, band in BANDS.items():
        t = _matched_sd(_with_strata(in_band(m, band), probes), membership, LIFESPAN_METRICS, permutations, seed)
        out.append(t.with_columns(band=pl.lit(name)))
    return pl.concat(out, how="diagonal")


def run(ctx: Context) -> list[Path]:
    features, probes, membership = _features(ctx.paths, ctx.rng(140_000))
    cohorts = (loader(ctx.paths, features) for loader in (_hannum, _jaffe))
    return band_table(ctx, "floor_check", cohorts, probes, membership, ctx.rng(38_001))


def run_gtex(ctx: Context) -> list[Path]:
    """``figures floor_check_gtex``: the same bands in GTEx's renewing colon and lung (theory/README.md run 02, the
    resting-level test), deposited EPIC betas with ``gtex_tissues``' technical covariates (sex, autolysis, smoking);
    GTEx has no rebuild."""
    from entropy_age.experiments.human_tissues import _gtex_tissues, _missing

    if _missing(ctx, "floor_check_gtex", "gtex"):
        return []
    features, probes, membership = _features(ctx.paths, ctx.rng(140_000))
    members = set(membership["feature"].to_list())
    loaded = _gtex_tissues(ctx.paths, features, members, GTEX_TISSUES, {"covariates": None})
    cohorts = (dataclasses.replace(p, label=f"{t} (GTEx)") for (t, _), p in loaded.items())
    return band_table(ctx, "floor_check_gtex", cohorts, probes, membership, ctx.rng(38_002))


def band_table(ctx: Context, name: str, cohorts, probes, membership, rng: np.random.Generator) -> list[Path]:
    """Point gaps per band of every cohort and their donor-bootstrap intervals on the full sample's SD."""
    out = ctx.out_dir(name)
    _, n_boot = _settings(ctx)
    n_boot = min(n_boot, N_BOOT_MAX)
    point, boot = [], []
    for p in cohorts:
        p = dataclasses.replace(p, x=p.x.astype(np.float32))
        idx = np.arange(p.x.shape[0])
        point.append(gaps(p, idx, probes, membership, 1000, 1).with_columns(tissue=pl.lit(p.label)))
        for b in range(n_boot):
            draw = np.sort(rng.choice(idx, size=idx.size, replace=True))
            t = gaps(p, draw, probes, membership, 0, b)
            boot.append(t.select("band", "metric", "group", "matched_diff").with_columns(tissue=pl.lit(p.label)))
        print(f"{name}: {p.label}, {idx.size} donors, {n_boot} resamples", file=sys.stderr, flush=True)
    point = pl.concat(point, how="diagonal")
    keys = ["tissue", "band", "metric", "group"]
    if boot:
        ci = (
            rescale(pl.concat(boot), point, keys)  # every resample on the full sample's sd (RM9; audit 2026-11-18)
            .group_by(keys, maintain_order=True)
            .agg(lo=pl.col("matched_diff_sd").quantile(0.025), hi=pl.col("matched_diff_sd").quantile(0.975))
        )
        point = point.join(ci, on=keys, how="left", maintain_order="left")
    write_table(point.sort(keys), out / "gaps_by_band")
    return []
