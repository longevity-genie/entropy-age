"""Which tissues age fastest, and is the order shared across species and layers? (roadmap RM25, idea 5 of BEYOND_SHIELD)

From docs/BEYOND_SHIELD.md (idea 5), asked by antonkulaga (2026-11-12) for questions beyond the shield, and widened
under D7 (2026-12-14). Reads result tables earlier runs wrote; computes nothing new from raw data. A tissue's pace is
the median per-feature age slope of the features outside the gene sets, in two kinds:

- ``abs_slope``: how far features move in mean with age (directed change);
- ``dispersion_slope``: how much more variable they become between individuals (noise).

Eight sources, each a table of an earlier figure:

- methylation: GTEx EPIC (``gtex_tissues``, human), Huang's mouse tissues (``mouse_tissues``), and the Mammalian
  Methylation Consortium array (``species_pace``) for human, mouse and rat, one platform in all three, where the
  directed pace is the same median absolute slope and the noise pace the same median dispersion slope over the
  look-alike CpGs;
- RNA: GTEx v10 (``rna_gtex``) and the mouse and rat atlases (``rna_rodents``).

Tissue names of every source are mapped onto one vocabulary (``SHARED_NAMES``; the GTEx methylation names) and each
source's order is compared with every other's over the tissues they share (at least ``MIN_SHARED``), by Spearman
correlation with a permutation p-value (exact up to ``EXACT_UP_TO`` tissues) and a Benjamini-Hochberg q over all pairs
and both kinds. Units differ (per year in people and
in the consortium, per month in the rodent atlases), so only orders are compared. Mouse RRBS (``mouse_rrbs_tissues``)
keeps per-set scores, not a background pace, and is not a source.

``entropy-age figures tissue_pace`` (seconds; needs the tables of gtex_tissues, mouse_tissues, rna_gtex,
rna_rodents and species_pace).
"""

from __future__ import annotations

import itertools
import sys
from pathlib import Path

import numpy as np
import polars as pl
from scipy.stats import false_discovery_control, rankdata, spearmanr

from entropy_age import plots
from entropy_age.experiments.common import Context, write_table

KINDS = ("abs_slope", "dispersion_slope")
MIN_SHARED = 4
EXACT_UP_TO = 8  # 8! = 40,320 orders; above that, PERMUTATIONS random ones
PERMUTATIONS = 20_000
#: GTEx RNA tissue names -> the methylation tables' names (also read by ``meth_expr_spread``)
GTEX_RNA = {
    "Whole Blood": "whole blood",
    "Colon - Transverse": "colon",
    "Testis": "testis",
    "Kidney - Cortex": "kidney",
    "Prostate": "prostate",
    "Ovary": "ovary",
    "Lung": "lung",
    "Breast - Mammary Tissue": "breast",
    "Muscle - Skeletal": "skeletal muscle",
}
#: per source: its tissue names -> the shared vocabulary; a tissue not named here keeps its own name (``shared``).
#: Where a source has several samples of one organ, one is chosen: GTEx left ventricle for heart, visceral fat for
#: adipose (the rodents' gonadal fat is visceral), non-exposed skin, the cortex sample for cortex.
SHARED_NAMES: dict[str, dict[str, str]] = {
    "human methylation (GTEx)": {t: t for t in GTEX_RNA.values()},
    "human RNA (GTEx)": GTEX_RNA
    | {
        "Liver": "liver",
        "Spleen": "spleen",
        "Heart - Left Ventricle": "heart",
        "Skin - Not Sun Exposed (Suprapubic)": "skin",
        "Adipose - Visceral (Omentum)": "adipose",
        "Brain - Cerebellum": "cerebellum",
        "Brain - Cortex": "cortex",
        "Brain - Hippocampus": "hippocampus",
        "Brain - Hypothalamus": "hypothalamus",
        "Pituitary": "pituitary",
        "Thyroid": "thyroid",
        "Adrenal Gland": "adrenal",
        "Small Intestine - Terminal Ileum": "ileum",
    },
    "mouse methylation (Huang)": {
        "white blood cells": "whole blood",
        "colon": "colon",
        "kidney": "kidney",
        "skeletal muscle": "skeletal muscle",
        "liver": "liver",
        "spleen": "spleen",
        "heart": "heart",
        "adipose": "adipose",
        "frontal cortex": "cortex",
        "hippocampus": "hippocampus",
        "hypothalamus": "hypothalamus",
    },
}
_RODENT_RNA = {
    "colon": "colon",
    "kidney": "kidney",
    "liver": "liver",
    "spleen": "spleen",
    "left ventricle": "heart",
    "skin": "skin",
    "gWAT": "adipose",
    "cerebellum": "cerebellum",
    "cortex": "cortex",
    "hippocampus": "hippocampus",
    "hypothalamus": "hypothalamus",
    "pituitary gland": "pituitary",
    "thyroid gland": "thyroid",
    "adrenal gland": "adrenal",
    "ileum": "ileum",
    "bone marrow": "bone marrow",
    "lymph node": "lymph node",
}
_MAMMAL = {
    "Blood": "whole blood",
    "Kidney": "kidney",
    "Liver": "liver",
    "Lung": "lung",
    "Muscle": "skeletal muscle",
    "Spleen": "spleen",
    "Heart": "heart",
    "Skin": "skin",
    "Adipose": "adipose",
    "Cerebellum": "cerebellum",
    "CerebralCortex": "cortex",
    "NeoCerebralCortex": "cortex",
    "Hippocampus": "hippocampus",
    "Hypothalamus": "hypothalamus",
    "Pituitary": "pituitary",
    "Ovaries": "ovary",
    "BoneMarrow": "bone marrow",
    "LymphNode": "lymph node",
}
SHARED_NAMES |= {"mouse RNA (atlas)": _RODENT_RNA, "rat RNA (atlas)": _RODENT_RNA}
SHARED_NAMES |= {f"{s} methylation (mammal array)": _MAMMAL for s in ("human", "mouse", "rat")}
#: point-estimate tables: source -> (output folder, filters)
POINT_SOURCES = {
    "human methylation (GTEx)": ("gtex_tissues", {"adjustment": "covariates"}),
    "mouse methylation (Huang)": ("mouse_tissues", {"measure": "aging"}),
    "human RNA (GTEx)": ("rna_gtex", {"adjustment": "covariates"}),
    "mouse RNA (atlas)": ("rna_rodents", {"adjustment": "covariates", "species": "mouse"}),
    "rat RNA (atlas)": ("rna_rodents", {"adjustment": "covariates", "species": "rat"}),
}
#: the consortium's per-species paces (``species_pace``): source -> species
MAMMAL_SOURCES = {f"{s.lower()} methylation (mammal array)": s for s in ("Human", "Mouse", "Rat")}
SOURCES = tuple(SHARED_NAMES)


def paces(table: pl.DataFrame, where: dict[str, str]) -> pl.DataFrame:
    """``tissue``, ``kind``, ``pace``: the median slope of features outside the sets, per tissue and kind."""
    t = table.filter(pl.col("metric").is_in(KINDS) & (pl.col("group") == "housekeeping"))
    for column, value in where.items():
        t = t.filter(pl.col(column) == value)
    return t.select("tissue", pl.col("metric").alias("kind"), pl.col("median_rest").alias("pace"))


def mammal_paces(table: pl.DataFrame, species: str) -> pl.DataFrame:
    """The consortium's per-year directed and noise paces of one species, in ``paces``' shape."""
    t = table.filter(pl.col("species") == species)
    return pl.concat(
        [
            t.select("tissue", pl.lit(kind).alias("kind"), pl.col(column).alias("pace"))
            for kind, column in (("abs_slope", "directed_year"), ("dispersion_slope", "noise_year"))
        ]
    )


def shared(frame: pl.DataFrame, mapping: dict[str, str]) -> pl.DataFrame:
    """``frame`` on the shared vocabulary; two of its tissues on one name is an error.

    A tissue ``mapping`` does not name keeps its own name, so it meets only a source that uses the same name:
    the two rodent atlases share all their tissues, and the consortium's species theirs, without a mapping.
    """
    out = frame.with_columns(pl.col("tissue").replace(mapping))
    twice = out.group_by("tissue", "kind").len().filter(pl.col("len") > 1)
    if twice.height:
        raise ValueError(f"two tissues map to {sorted(set(twice['tissue'].to_list()))}: pick one per shared name")
    return out


def permutation_p(x: np.ndarray, y: np.ndarray, rng: np.random.Generator) -> float:
    """Two-sided p of Spearman's rho against every reordering of ``y`` (exact up to ``EXACT_UP_TO``), else sampled."""
    rx, ry = rankdata(x), rankdata(y)
    if np.ptp(rx) == 0 or np.ptp(ry) == 0:
        return float("nan")  # one order is all ties: unknown, not significant
    observed = abs(np.corrcoef(rx, ry)[0, 1]) - 1e-12
    if rx.size <= EXACT_UP_TO:
        orders = np.array(list(itertools.permutations(range(rx.size))))
        null = np.abs(np.array([np.corrcoef(rx, ry[o])[0, 1] for o in orders]))
        return float(np.mean(null >= observed))
    null = np.abs(np.array([np.corrcoef(rx, rng.permutation(ry))[0, 1] for _ in range(PERMUTATIONS)]))
    return float((1 + np.sum(null >= observed)) / (1 + PERMUTATIONS))


def agreement(a: pl.DataFrame, b: pl.DataFrame, rng: np.random.Generator | None = None) -> list[dict]:
    """Per kind: Spearman correlation of the two tissue orders over the shared tissues, with a permutation p."""
    rng = rng if rng is not None else np.random.default_rng(0)
    rows = []
    for kind in KINDS:
        j = (
            a.filter(pl.col("kind") == kind)
            .join(b.filter(pl.col("kind") == kind), on="tissue", suffix="_b", maintain_order="left")
            .drop_nulls(["pace", "pace_b"])
            .sort("tissue")
        )
        if j.height < MIN_SHARED:
            continue
        x, y = j["pace"].to_numpy(), j["pace_b"].to_numpy()
        rho, p = spearmanr(x, y)
        rows.append(
            {
                "kind": kind,
                "tissues": j.height,
                "rho": float(rho),
                "p": float(p),
                "p_permutation": permutation_p(x, y, rng),
                "shared": ", ".join(j["tissue"].to_list()),
            }
        )
    return rows


def ranks(frame: pl.DataFrame) -> pl.DataFrame:
    """Each tissue's rank within its source and kind, 1 = fastest."""
    return frame.with_columns(
        rank=pl.col("pace").rank(method="min", descending=True).over("source", "kind").cast(pl.Int64),
        of=pl.col("pace").count().over("source", "kind").cast(pl.Int64),
    ).sort("source", "kind", "rank", "tissue")


def _read(ctx: Context) -> dict[str, pl.DataFrame] | None:
    tables = {}
    for name, (folder, where) in POINT_SOURCES.items():
        path = ctx.paths.output / folder / "point_estimates.parquet"
        if not path.exists():
            print(f"tissue_pace: {path} missing; run `figures {folder}` first. Nothing run.", file=sys.stderr)
            return None
        tables[name] = paces(pl.read_parquet(path), where)
    path = ctx.paths.output / "species_pace" / "paces.parquet"
    if not path.exists():
        print(f"tissue_pace: {path} missing; run `figures species_pace` first. Nothing run.", file=sys.stderr)
        return None
    mammal = pl.read_parquet(path)
    tables |= {name: mammal_paces(mammal, species) for name, species in MAMMAL_SOURCES.items()}
    return {name: tables[name] for name in SOURCES}


def run(ctx: Context) -> list[Path]:
    tables = _read(ctx)
    if tables is None:
        return []
    plots.apply_style()
    out = ctx.out_dir("tissue_pace")
    aligned = {name: shared(t, SHARED_NAMES[name]) for name, t in tables.items()}
    rng = ctx.rng(250_000)
    rows = [
        {"a": a, "b": b, **r}
        for a, b in itertools.combinations(SOURCES, 2)
        for r in agreement(aligned[a], aligned[b], rng)
    ]
    if not rows:
        print(f"tissue_pace: no two sources share {MIN_SHARED} tissues. Nothing written.", file=sys.stderr)
        return []
    table = pl.DataFrame(rows).sort("kind", "a", "b")
    known = table["p_permutation"].is_not_nan()
    q = np.full(table.height, np.nan)
    q[known.to_numpy()] = false_discovery_control(table.filter(known)["p_permutation"].to_numpy(), method="bh")
    table = table.with_columns(p_bh=pl.Series(q).fill_nan(None))
    write_table(table, out / "agreement")
    write_table(pl.concat([t.with_columns(source=pl.lit(n)) for n, t in tables.items()]), out / "paces")
    write_table(ranks(pl.concat([t.with_columns(source=pl.lit(n)) for n, t in aligned.items()])), out / "ranks")
    return [_figure(ctx, table)]


def _figure(ctx: Context, table: pl.DataFrame) -> Path:
    """One matrix of the eight sources: directed change below the diagonal, noise above it.

    Each cell is the pair's Spearman rho (colour) with its shared tissues; a star marks a permutation p below 0.05
    (none passes the false discovery rate, see ``p_bh``); an empty cell has fewer than ``MIN_SHARED`` tissues.
    """
    plots.print_style()
    index = {name: i for i, name in enumerate(SOURCES)}
    rho = np.full((len(SOURCES), len(SOURCES)), np.nan)
    fig, ax = plots.plt.subplots(figsize=(plots.PAGE, 0.75 * plots.PAGE))
    for r in table.iter_rows(named=True):
        i, j = index[r["a"]], index[r["b"]]
        lo, hi = (max(i, j), min(i, j)) if r["kind"] == "abs_slope" else (min(i, j), max(i, j))
        rho[lo, hi] = r["rho"]
        star = "*" if r["p_permutation"] < 0.05 else ""
        ax.text(hi, lo, f"{r['rho']:+.2f}{star}\n{r['tissues']}", ha="center", va="center", fontsize=5.5)
    image = ax.imshow(rho, cmap="RdBu_r", vmin=-1, vmax=1)
    ax.plot([-0.5, len(SOURCES) - 0.5], [-0.5, len(SOURCES) - 0.5], color=plots.MUTED, lw=0.6)
    ax.set_xticks(range(len(SOURCES)), SOURCES, rotation=40, ha="right", fontsize=6)
    ax.set_yticks(range(len(SOURCES)), SOURCES, fontsize=6)
    ax.set_title("Tissue orders compared: directed change below the diagonal, noise above", loc="left", fontsize=7.5)
    fig.colorbar(image, ax=ax, shrink=0.7, label="Spearman rho (label: rho, shared tissues; * p < 0.05)")
    fig.tight_layout()
    return plots.save(fig, ctx.figure_path("tissue_pace"))
