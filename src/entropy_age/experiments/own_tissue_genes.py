"""Tissue-specific, highly expressed genes: shielded in their own tissue, not where silent? (theory test 10)

Theory T1 (``theory/README.md``) reads the shield as activity-coupled maintenance: the machinery of an active promoter
keeps it clean, in whatever tissue it is active. A gene expressed highly in one tissue and barely in others should then
drift less than its look-alikes in that tissue only, in step with its expression there. T3 (purifying selection among
dividing cells) expects a weak shield at such genes, which cells can lose without losing fitness. T7 (artefacts of
bulk tissue) expects them to look less shielded than housekeeping genes, since their promoters differ between the
cell types a bulk sample mixes.

**Tissues and donors.** GTEx methylation (GSE213478, EPIC, the deposited values; raw arrays are controlled) of lung,
transverse colon, ovary and prostate, with ``human_tissues``' covariates (sex, autolysis, smoking; ages are decade
midpoints), through ``timing_tissues._gtex``. Expression comes from GTEx v10 RNA-seq of the same donors and the same
tissue (``data.gtex_rna``; one RNA sample per donor): per gene the median log2(CPM + 1) over those donors
(``rna_gtex.log_cpm``). Transverse colon is matched to the RNA of transverse colon only, which 98 of the 224 colon
donors have; sigmoid colon is mostly muscularis and is not used as colon expression. Drift is measured on every
methylation donor of a tissue (``all donors``, primary) and, as a check, on the donors with same-tissue RNA only
(``RNA donors``).

**Genes.** A gene is specific to tissue T when its expression in T is at least ``HIGH`` (log2(CPM + 1) of 4, about 15
CPM) and at least ``FOLD`` (2 in log2, four-fold) above its expression in each of the three other tissues
(``specific_sets``); a ``strict`` version asks for 5 and eight-fold. Genes of the paper's three sets (by symbol through
HGNC, and the genes of the sets' CpGs) are left out of these sets. CpGs are the autosomal promoter CpGs of the 450k
annotation measured in all four tissues and linked to exactly one gene (``essentiality_gradient.cpg_entrez``), with that
gene's expression known; set membership of a CpG is the paper's (``link_membership``: RefSeq, then symbol), and a CpG of
any set is never a tissue-specific or background CpG. Look-alikes (``background``) are the remaining CpGs of genes
in no tissue-specific set.

**Gaps.** Per CpG the drift measure (``kl_slope``, relative entropy, the paper's measure; binary entropy and dispersion
too) in SD over the tissue's analysed CpGs. A set's gap in a tissue is the mean over its CpGs of the CpG's value minus
the mean of the background CpGs of its stratum; below zero, the set drifts less than its look-alikes. Strata are the
published matching (island x young-level decile, ``island x level``) and, as in ``mesa_expression``, that matching with
the decile of the gene's own expression in the tissue added (``+ own expression decile``, deciles over the analysed
CpGs of that tissue).

**Contrasts** (fixed before the numbers were read). Primary: ``own minus elsewhere``, the gap of each tissue's specific
genes in their own tissue minus the mean of their gaps in the three other tissues, per tissue and averaged over the
four (``all four``), under ``island x level``; below zero, tissue-specific genes are more shielded where they are
expressed. ``own minus other sets`` compares, inside one tissue, its own specific genes with the other tissues' specific
genes (the same arrays, so donor numbers cancel); its average over the four tissues equals the primary average.
``own minus housekeeping``: the own-tissue gap of the specific genes minus the housekeeping gap in that tissue; T3 and
T7 expect it above zero. ``gradient``: in step with expression, the slope of a CpG's value minus its stratum's
background mean (``island x level``) on the gene's log2(CPM + 1) in each tissue, across the four tissues with each CpG
as a fixed effect (only a CpG's own differences between tissues count), for the specific genes and for the background
promoters; below zero, a promoter drifts less (against its look-alikes) in the tissues where its gene is expressed
more. Under ``+ own expression decile`` T1 expects the own-tissue advantage to shrink toward zero.

**Intervals.** Each resample draws GTEx donors with replacement once for the four tissues (a drawn donor brings every
tissue they gave, so contrasts between tissues keep the donor pairing) and, within each set, genes with replacement
(all CpGs of a gene together; one draw for all tissues), and divides by the full sample's SD. ``p_boot`` is the
two-sided percentile sign tail, floored at one over the resamples. Resamples: ``ENTROPY_AGE_BOOT`` (200 at paper
scale, 100 at quick), spawned workers ``ENTROPY_AGE_WORKERS``. Needs ``ENTROPY_AGE_GTEX_RNA`` and
``ENTROPY_AGE_GTEX_ATTRIBUTES`` (``data.gtex_rna``); without them it refuses and runs nothing.

Tables: ``effects`` (every row, CSV too), ``sets`` (per set and tissue: genes, CpGs, mean expression, young level,
island share), ``donors`` (per tissue: methylation donors and those with RNA).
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

from entropy_age.data.annotation import AnnotationLayout, link_membership, symbol_ensembl
from entropy_age.data.cohorts import layout as cohort_layout
from entropy_age.data.gtex_rna import GtexRnaMissing, GtexRnaSource, read_counts, read_genes, read_samples
from entropy_age.experiments.common import Context, write_table
from entropy_age.experiments.essentiality_gradient import cpg_entrez
from entropy_age.experiments.rna_gtex import log_cpm
from entropy_age.experiments.timing_tissues import _gtex, deciles, donor_rows
from entropy_age.experiments.tissue_contrast import SETS, Prepared, _lifespan_metrics
from entropy_age.stochasticity import baseline_strata

#: methylation tissue (GTEx methylation label) -> GTEx RNA tissue of the same site
TISSUES = {"lung": "Lung", "colon": "Colon - Transverse", "ovary": "Ovary", "prostate": "Prostate"}
METRICS = ("kl_slope", "entropy_slope", "dispersion_slope")
HIGH, FOLD = 4.0, 2.0  # log2(CPM + 1) in the own tissue; log2 margin over each other tissue
STRICT = (5.0, 3.0)
HK, BACKGROUND = "housekeeping", "background"
MATCHINGS = ("island x level", "+ own expression decile")
ALL_DONORS, RNA_DONORS = "all donors", "RNA donors"
ALL_FOUR = "all four"
MIN_RESAMPLES = 0.9
KEYS = ["sampling", "metric", "matching", "kind", "set", "tissue"]


def specific(tissue: str, strict: bool = False) -> str:
    return f"{tissue}-specific{' strict' if strict else ''}"


# ----------------------------------------------------------------------------- genes
def specific_sets(expr: pl.DataFrame, tissues: list[str], high: float, fold: float, exclude: set[int]) -> dict:
    """Per tissue the ``entrez`` ids expressed at ``high`` or more there and ``fold`` or more above every other tissue
    (columns of ``expr`` named by tissue, log2 scale), genes in ``exclude`` left out. Genes with an unknown value in any
    of the tissues are left out."""
    values = expr.select(tissues).to_numpy().astype(float)
    ok = np.isfinite(values).all(axis=1) & ~expr["entrez"].is_in(sorted(exclude)).to_numpy()
    out = {}
    for j, t in enumerate(tissues):
        others = np.delete(values, j, axis=1).max(axis=1)
        sel = ok & (values[:, j] >= high) & (values[:, j] - others >= fold)
        out[t] = set(expr["entrez"].filter(pl.Series(sel)).to_list())
    return out


def same_donor_expression(source: GtexRnaSource, meth: pl.DataFrame, hgnc: pl.DataFrame) -> tuple[pl.DataFrame, dict]:
    """``entrez`` and per methylation tissue the median log2(CPM + 1) over its donors' RNA of the same tissue (one
    sample per donor), with the RNA donors per tissue."""
    samples = read_samples(source)
    genes = read_genes(source)
    columns, donors = {}, {}
    for tissue, rna in TISSUES.items():
        have = meth.filter(pl.col("tissue") == tissue)["donor"].unique().to_list()
        t = (
            samples.filter((pl.col("tissue") == rna) & pl.col("donor").is_in(have))
            .sort("donor", "sample")
            .unique(subset="donor", keep="first", maintain_order=True)
        )
        if t.height < 20:
            raise ValueError(f"own_tissue_genes: only {t.height} {rna!r} RNA samples among the {tissue} donors")
        values, _ = log_cpm(read_counts(source, t["sample"].to_list()))
        columns[tissue] = np.median(values, axis=0)
        donors[tissue] = set(t["donor"].to_list())
    frame = pl.DataFrame({"ensembl": genes, **columns})
    ids = hgnc.select("ensembl", "entrez").drop_nulls()
    expr = (
        frame.join(ids, on="ensembl", how="inner")
        .group_by("entrez")
        .agg(*[pl.col(t).max() for t in TISSUES])  # an entrez id on several Ensembl genes: the expressed one
        .sort("entrez")
    )
    return expr, donors


# ----------------------------------------------------------------------------- per tissue
@dataclass(frozen=True, slots=True)
class CpgFrame:
    """The analysed CpGs, in the same order in every tissue."""

    features: list[str]
    entrez: np.ndarray
    island: np.ndarray
    group: np.ndarray  # a tissue-specific set name, HK, BACKGROUND or "" (other sets)
    strict: np.ndarray  # in a strict tissue-specific set
    expression: dict[str, np.ndarray]  # tissue -> log2(CPM + 1) of the CpG's gene


def set_masks(cf: CpgFrame) -> dict[str, np.ndarray]:
    masks = {}
    for t in TISSUES:
        masks[specific(t)] = cf.group == specific(t)
        masks[specific(t, True)] = (cf.group == specific(t)) & cf.strict
    masks[HK] = cf.group == HK
    return masks


def residuals(y: np.ndarray, strata: np.ndarray, background: np.ndarray) -> np.ndarray:
    """``y`` minus the mean of the finite background values of its stratum; NaN where that stratum has none."""
    _, inv = np.unique(strata, return_inverse=True)
    ok = background & np.isfinite(y)
    k = inv.max() + 1
    sums = np.bincount(inv[ok], weights=y[ok], minlength=k)
    counts = np.bincount(inv[ok], minlength=k)
    mean = np.where(counts > 0, sums / np.maximum(counts, 1), np.nan)
    return y - mean[inv]


def weighted_mean(values: np.ndarray, mask: np.ndarray, weights: np.ndarray) -> float:
    sel = mask & np.isfinite(values) & (weights > 0)
    if not sel.any():
        return float("nan")
    return float(np.sum(values[sel] * weights[sel]) / np.sum(weights[sel]))


def tissue_gaps(cf: CpgFrame, tissue: str, values: dict, baseline: np.ndarray, weights: np.ndarray):
    """Gap rows of one tissue for every metric, matching and set, and the ``island x level`` residuals (for the
    gradient)."""
    base = np.char.add(np.char.add(cf.island.astype(int).astype(str), ":"), baseline_strata(baseline).astype(str))
    expr = cf.expression[tissue]
    strata = {MATCHINGS[0]: base, MATCHINGS[1]: np.char.add(np.char.add(base, "|"), deciles(expr, expr).astype(str))}
    bg = cf.group == BACKGROUND
    masks = set_masks(cf)
    rows, resid = [], {}
    for metric, y in values.items():
        for matching, s in strata.items():
            r = residuals(y, s, bg)
            if matching == MATCHINGS[0]:
                resid[metric] = r
            for name, mask in masks.items():
                est = weighted_mean(r, mask, weights)
                rows.append(
                    {
                        "metric": metric,
                        "matching": matching,
                        "kind": "gap",
                        "set": name,
                        "tissue": tissue,
                        "estimate": est,
                    }
                )
    return rows, resid


def within_cpg_slope(r: np.ndarray, e: np.ndarray, weights: np.ndarray) -> float:
    """Slope of ``r`` on ``e`` (CpGs x tissues) with each CpG as a fixed effect, rows weighted by ``weights`` (per
    CpG); CpGs with a non-finite value in any tissue are left out. NaN when ``e`` has no within-CpG variation."""
    ok = np.isfinite(r).all(axis=1) & np.isfinite(e).all(axis=1) & (weights > 0)
    if not ok.any():
        return float("nan")
    rc = r[ok] - r[ok].mean(axis=1, keepdims=True)
    ec = e[ok] - e[ok].mean(axis=1, keepdims=True)
    w = weights[ok][:, None]
    den = float(np.sum(w * ec * ec))
    if den <= 1e-12:
        return float("nan")
    return float(np.sum(w * ec * rc) / den)


def gradient_rows(cf: CpgFrame, resid: dict[str, dict[str, np.ndarray]], weights: np.ndarray) -> list[dict]:
    """The within-CpG expression gradient across the four tissues, for the specific genes (all four sets together),
    their strict subset and the background promoters."""
    tissues = list(TISSUES)
    e = np.column_stack([cf.expression[t] for t in tissues])
    is_specific = np.isin(cf.group, [specific(t) for t in tissues])
    groups = {
        "tissue-specific": is_specific,
        "tissue-specific strict": is_specific & cf.strict,
        BACKGROUND: cf.group == BACKGROUND,
    }
    rows = []
    for metric in METRICS:
        r = np.column_stack([resid[t][metric] for t in tissues])
        for name, mask in groups.items():
            est = within_cpg_slope(r, e, np.where(mask, weights, 0))
            rows.append(
                {
                    "metric": metric,
                    "matching": MATCHINGS[0],
                    "kind": "gradient",
                    "set": name,
                    "tissue": ALL_FOUR,
                    "estimate": est,
                }
            )
    return rows


def contrasts(gaps: pl.DataFrame) -> pl.DataFrame:
    """Contrast rows from gap rows (``metric``, ``matching``, ``set``, ``tissue``, ``estimate``, any extra key such as
    ``sampling`` or ``boot``), each within the same extra keys."""
    extra = [c for c in gaps.columns if c not in ("metric", "matching", "kind", "set", "tissue", "estimate")]
    keys = [*extra, "metric", "matching"]
    g = gaps.filter(pl.col("kind") == "gap")
    rows = []
    tissues = list(TISSUES)
    for key_values, part in g.group_by(keys, maintain_order=True):
        key = dict(zip(keys, key_values, strict=True))
        val = {(s, t): e for s, t, e in part.select("set", "tissue", "estimate").iter_rows()}
        for strict in (False, True):
            label = " strict" if strict else ""
            own_else, own_other, own_hk = [], [], []
            for t in tissues:
                own = val.get((specific(t, strict), t), np.nan)
                elsewhere = np.mean([val.get((specific(t, strict), m), np.nan) for m in tissues if m != t])
                others = np.mean([val.get((specific(s, strict), t), np.nan) for s in tissues if s != t])
                hk = val.get((HK, t), np.nan)
                own_else.append(own - elsewhere)
                own_other.append(own - others)
                own_hk.append(own - hk)
                for kind, est in (
                    ("own minus elsewhere", own_else[-1]),
                    ("own minus other sets", own_other[-1]),
                    ("own minus housekeeping", own_hk[-1]),
                    ("own", own),
                    ("elsewhere", elsewhere),
                ):
                    rows.append(
                        {**key, "kind": kind, "set": f"tissue-specific{label}", "tissue": t, "estimate": float(est)}
                    )
            for kind, ests in (
                ("own minus elsewhere", own_else),
                ("own minus other sets", own_other),
                ("own minus housekeeping", own_hk),
            ):
                rows.append(
                    {
                        **key,
                        "kind": kind,
                        "set": f"tissue-specific{label}",
                        "tissue": ALL_FOUR,
                        "estimate": float(np.mean(ests)),
                    }
                )
    return pl.DataFrame(rows, schema_overrides={"estimate": pl.Float64}) if rows else pl.DataFrame()


def sample_rows(cf: CpgFrame, prepared: dict, rows_of: dict, sd: dict, weights: np.ndarray) -> list[dict]:
    """Gap, contrast and gradient rows of one sample (``rows_of``: tissue -> donor rows, None for all)."""
    gaps, resid = [], {}
    for tissue, p in prepared.items():
        values, baseline = measures(p, rows_of[tissue], sd[tissue])
        g, r = tissue_gaps(cf, tissue, values, baseline, weights)
        gaps += g
        resid[tissue] = r
    frame = pl.DataFrame(gaps, schema_overrides={"estimate": pl.Float64})
    out = frame.to_dicts() + contrasts(frame).to_dicts()
    return out + gradient_rows(cf, resid, weights)


def measures(p: Prepared, rows: np.ndarray | None, sd: dict[str, float]) -> tuple[dict, np.ndarray]:
    """Drift measures in SD (the full sample's), and the young level."""
    m = _lifespan_metrics(p, rows)
    values = {k: m[k].to_numpy().astype(float) / sd[k] for k in METRICS}
    return values, m["baseline"].to_numpy().astype(float)


def own_sd(p: Prepared, rows: np.ndarray | None) -> dict[str, float]:
    m = _lifespan_metrics(p, rows)
    sd = {k: float(np.nanstd(m[k].to_numpy().astype(float))) for k in METRICS}
    bad = [k for k, v in sd.items() if not np.isfinite(v) or v <= 0]
    if bad:
        raise ValueError(f"own_tissue_genes: {p.label}: no spread of {bad}")
    return sd


# ----------------------------------------------------------------------------- bootstrap
_STATE: dict = {}


def _init(state: dict) -> None:
    _STATE.clear()
    _STATE.update(state)


def gene_weights(rng: np.random.Generator, cf: CpgFrame) -> np.ndarray:
    """Per CpG the number of times its gene was drawn, genes drawn with replacement within each set; background and
    other CpGs keep weight 1."""
    w = np.ones(len(cf.features))
    for name in [specific(t) for t in TISSUES] + [HK]:
        mask = cf.group == name
        genes = np.unique(cf.entrez[mask])
        if genes.size == 0:
            continue
        drawn = np.bincount(np.searchsorted(genes, rng.choice(genes, genes.size)), minlength=genes.size)
        w[mask] = drawn[np.searchsorted(genes, cf.entrez[mask])]
    return w


def _boot(seed: int) -> list[dict]:
    rng = np.random.default_rng(seed)
    cf, prepared = _STATE["frame"], _STATE["prepared"]
    draw = rng.choice(_STATE["donors"], _STATE["donors"].size, replace=True)
    weights = gene_weights(rng, cf)
    out = []
    for sampling, subsets in _STATE["samplings"].items():
        rows_of = {}
        for tissue, p in prepared.items():
            keep = subsets[tissue]
            rows_of[tissue] = keep[donor_rows(p.donors[keep], draw)]
        if any(r.size < 10 for r in rows_of.values()):
            continue
        out += [
            {"sampling": sampling, "boot": seed, **r}
            for r in sample_rows(cf, prepared, rows_of, _STATE["sd"][sampling], weights)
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


def summarise(point: pl.DataFrame, boot: pl.DataFrame, n_boot: int) -> pl.DataFrame:
    """Full-sample rows with percentile intervals and the two-sided sign tail over finite resamples; interval and p
    are unknown (null) when fewer than ``MIN_RESAMPLES`` of the resamples are finite or the estimate is not."""
    if not boot.height or n_boot <= 0:
        return point.with_columns(low=None, high=None, p_boot=None, resamples=0)
    fin = pl.col("estimate").filter(pl.col("estimate").is_finite())
    stats = (
        boot.group_by(KEYS)
        .agg(
            low=fin.quantile(0.025),
            high=fin.quantile(0.975),
            below=(fin <= 0).mean(),
            above=(fin >= 0).mean(),
            resamples=pl.col("estimate").is_finite().sum(),
        )
        .with_columns(
            p_boot=pl.max_horizontal(
                pl.min_horizontal(2 * pl.min_horizontal("below", "above"), 1.0), 1 / pl.col("resamples")
            )
        )
        .drop("below", "above")
    )
    out = point.join(stats, on=KEYS, how="left", maintain_order="left")
    ok = (pl.col("resamples") >= MIN_RESAMPLES * n_boot) & pl.col("estimate").is_finite()
    return out.with_columns([pl.when(ok).then(pl.col(c)).otherwise(None).alias(c) for c in ("low", "high", "p_boot")])


# ----------------------------------------------------------------------------- run
def _settings(ctx: Context) -> tuple[int, int]:
    workers = int(os.environ.get("ENTROPY_AGE_WORKERS", "1"))
    default = 200 if ctx.scale.name == "paper" else 100
    n_boot = int(os.environ.get("ENTROPY_AGE_BOOT", default))
    if n_boot != default:
        print(f"own_tissue_genes: ENTROPY_AGE_BOOT={n_boot} replaces the default {default} resamples", file=sys.stderr)
    return workers, n_boot


def build_frame(
    features: list[str],
    ann: pl.DataFrame,
    expr: pl.DataFrame,
    sets: dict,
    strict_sets: dict,
    members: dict[str, set[str]],
) -> CpgFrame:
    """The analysed CpGs: ``features`` with one gene (``ann``: cpg, entrez, cpg_island) whose expression is known in
    every tissue. ``members`` holds CpG ids (the paper's membership, ``link_membership``): ``HK`` and ``any set``. A
    CpG in any of the paper's sets is never put in a tissue-specific set or the background."""
    frame = (
        pl.DataFrame({"cpg": features})
        .join(ann, on="cpg", how="inner", maintain_order="left")
        .join(expr, on="entrez", how="inner", maintain_order="left")
        .filter(pl.all_horizontal([pl.col(t).is_finite() for t in TISSUES]))
    )
    entrez = frame["entrez"].to_numpy()
    cpgs = frame["cpg"]
    in_set = cpgs.is_in(sorted(members["any set"])).to_numpy()
    group = np.full(entrez.size, BACKGROUND, dtype=object)
    for t, genes in sets.items():
        group[np.isin(entrez, sorted(genes))] = specific(t)
    group[in_set] = ""
    group[cpgs.is_in(sorted(members[HK])).to_numpy()] = HK
    strict = np.isin(entrez, sorted(set().union(*strict_sets.values()))) & ~in_set
    return CpgFrame(
        features=frame["cpg"].to_list(),
        entrez=entrez,
        island=frame["cpg_island"].fill_null(False).to_numpy().astype(bool),
        group=group.astype(str),
        strict=strict,
        expression={t: frame[t].to_numpy().astype(float) for t in TISSUES},
    )


def set_table(cf: CpgFrame, baseline: dict[str, np.ndarray]) -> pl.DataFrame:
    rows = []
    for name, mask in {**set_masks(cf), BACKGROUND: cf.group == BACKGROUND}.items():
        for tissue in TISSUES:
            rows.append(
                {
                    "set": name,
                    "tissue": tissue,
                    "genes": int(np.unique(cf.entrez[mask]).size),
                    "cpgs": int(mask.sum()),
                    "island_share": float(cf.island[mask].mean()) if mask.any() else None,
                    "expression": float(np.mean(cf.expression[tissue][mask])) if mask.any() else None,
                    "young_level": float(np.nanmean(baseline[tissue][mask])) if mask.any() else None,
                }
            )
    return pl.DataFrame(rows)


def run(ctx: Context) -> list[Path]:
    paths = ctx.paths
    lay = AnnotationLayout(paths)
    try:
        source = GtexRnaSource.from_environment()
    except GtexRnaMissing as error:
        print(f"own_tissue_genes: {error}. Nothing was run.", file=sys.stderr)
        return []
    needed = [
        lay.links_450k,
        lay.probes_450k,
        lay.hgnc,
        lay.gene_sets,
        *(cohort_layout("gtex", paths).betas, cohort_layout("gtex", paths).samples),
    ]
    missing = [str(n) for n in needed if not n.exists()]
    if missing:
        print(f"own_tissue_genes: inputs missing ({', '.join(missing)}); nothing run", file=sys.stderr)
        return []
    out = ctx.out_dir("own_tissue_genes")
    workers, n_boot = _settings(ctx)
    hgnc = pl.read_parquet(lay.hgnc)
    meth = pl.read_parquet(cohort_layout("gtex", paths).samples)
    expr, rna_donors = same_donor_expression(source, meth, hgnc)
    gene_sets = pl.read_parquet(lay.gene_sets)
    links = pl.read_parquet(lay.links_450k)
    membership = link_membership(links, gene_sets).filter(pl.col("group").is_in(SETS))
    members = {
        HK: set(membership.filter(pl.col("group") == HK)["feature"].to_list()),
        "any set": set(membership["feature"].to_list()),
    }
    probes = pl.read_parquet(lay.probes_450k).filter(pl.col("promoter") & ~pl.col("chr").is_in(["X", "Y"]))
    ann = cpg_entrez(links, hgnc).join(probes.select("cpg", "cpg_island"), on="cpg", how="inner")
    # genes of the paper's sets, left out of the tissue-specific sets: by symbol, and the genes of member CpGs
    set_genes = set(
        symbol_ensembl(gene_sets.filter(pl.col("gene_set").is_in(SETS))["symbol"].drop_nulls().to_list(), hgnc)
        .join(hgnc.select("ensembl", "entrez").drop_nulls(), on="ensembl", how="inner")["entrez"]
        .to_list()
    ) | set(ann.filter(pl.col("cpg").is_in(sorted(members["any set"])))["entrez"].to_list())
    coding = set(hgnc.filter(pl.col("protein_coding"))["entrez"].drop_nulls().to_list())
    expr_coding = expr.filter(pl.col("entrez").is_in(sorted(coding)))
    sets = specific_sets(expr_coding, list(TISSUES), HIGH, FOLD, set_genes)
    strict_sets = specific_sets(expr_coding, list(TISSUES), *STRICT, set_genes)
    features = sorted(ann["cpg"].to_list())
    prepared = {}
    for tissue in TISSUES:
        p = _gtex(paths, features, tissue, tissue)
        prepared[tissue] = Prepared(
            p.label, p.x.astype(np.float32), p.ages, p.covariates, p.features, p.donors, p.technical
        )
    common = set.intersection(*(set(p.features) for p in prepared.values()))
    cf = build_frame([f for f in features if f in common], ann, expr, sets, strict_sets, members)
    for tissue, p in prepared.items():  # every tissue's columns in the frame's CpG order
        col = {f: i for i, f in enumerate(p.features)}
        idx = np.array([col[f] for f in cf.features])
        prepared[tissue] = Prepared(
            p.label, np.ascontiguousarray(p.x[:, idx]), p.ages, p.covariates, cf.features, p.donors, p.technical
        )
    print(
        f"own_tissue_genes: {len(cf.features)} CpGs measured in all four tissues with one gene and its expression; "
        + ", ".join(f"{k} {int((cf.group == k).sum())}" for k in [*(specific(t) for t in TISSUES), HK, BACKGROUND]),
        file=sys.stderr,
        flush=True,
    )
    samplings = {
        ALL_DONORS: {t: np.arange(p.x.shape[0]) for t, p in prepared.items()},
        RNA_DONORS: {t: np.flatnonzero(np.isin(p.donors, sorted(rna_donors[t]))) for t, p in prepared.items()},
    }
    donor_table = pl.DataFrame(
        [
            {
                "tissue": t,
                "rna_tissue": TISSUES[t],
                "methylation_donors": int(p.x.shape[0]),
                "with_rna": int(samplings[RNA_DONORS][t].size),
                "genes_specific": len(sets[t]),
                "genes_specific_strict": len(strict_sets[t]),
            }
            for t, p in prepared.items()
        ]
    )
    sd = {s: {t: own_sd(prepared[t], rows) for t, rows in sub.items()} for s, sub in samplings.items()}
    ones = np.ones(len(cf.features))
    point = []
    baselines = {}
    for sampling, sub in samplings.items():
        point += [{"sampling": sampling, **r} for r in sample_rows(cf, prepared, sub, sd[sampling], ones)]
    for tissue, p in prepared.items():
        baselines[tissue] = _lifespan_metrics(p, None)["baseline"].to_numpy().astype(float)
    point = pl.DataFrame(point, schema_overrides={"estimate": pl.Float64})
    donors = np.unique(np.concatenate([p.donors for p in prepared.values()]))
    rng = ctx.rng(100_010)
    jobs = [int(s) for s in rng.integers(0, 2**31 - 1, size=n_boot)]
    state = {"frame": cf, "prepared": prepared, "donors": donors, "samplings": samplings, "sd": sd}
    boot = (
        pl.DataFrame(_parallel(jobs, workers, state), schema_overrides={"estimate": pl.Float64})
        if jobs
        else (pl.DataFrame())
    )
    summary = summarise(point, boot, n_boot)
    write_table(summary, out / "effects")
    write_table(set_table(cf, baselines), out / "sets")
    write_table(donor_table, out / "donors")
    for t in TISSUES:
        genes = hgnc.filter(pl.col("entrez").is_in(sorted(sets[t]))).select("symbol", "entrez")
        write_table(genes.with_columns(strict=pl.col("entrez").is_in(sorted(strict_sets[t]))), out / f"genes_{t}")
    return []
