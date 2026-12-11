"""Theory test 8: is the read-level epiallele-entropy gap present in post-mitotic cell types (``theory/README.md``)?

``read_entropy`` finds that in the 101 sorted cell-type samples of the GSE186458 atlas (whole-genome bisulfite reads)
the Shannon entropy of 4-CpG epialleles rises less with age in essential-gene promoter windows than in matched
windows (housekeeping -0.17 SD over all 27 cell-type groups). Theories T2 (restoration after each replication) and T3
(selection among dividing cells) need divisions for the gap, so they predict it absent in cells that no longer
divide; T1 (activity-coupled maintenance in place) and T4 (removal-dominated kinetics) predict it in both.

The atlas has 3 to 10 samples per cell type, too few for an age slope per type, so cell types are pooled by class
and each slope holds the cell-type group as a fixed effect (``read_entropy.fe_age_slopes``): only age differences
within a cell type count. Classes (``CLASSES``):

- **post-mitotic**: neurons, cardiomyocytes, pancreatic alpha, beta and delta cells, adipocytes;
- **renewing**: epithelia of colon, stomach (antrum, body, fundus) and palatine tonsil, and the three sorted T-cell
  types (central memory CD4, effector memory CD4, effector CD8).

The other atlas groups (slowly renewing or mixed: hepatocytes, oligodendrocytes, endothelia, breast, prostate and
lung epithelia, pancreatic acinar and duct cells, colon endocrine cells, heart fibroblasts) belong to neither class.

Per class, everything else is ``read_entropy``'s sorted-cell analysis restricted to the class's samples: the same
windows (``WIDTH`` CpGs from each 450k promoter probe), the same measures, the same matching (CpG-island status x
young-level decile), the same within-group young reference for relative entropy. Variants (``variant``):

- **raw**: intervals from resampling samples within cell-type groups (sample-level), and again from resampling
  putative donors (``read_entropy.putative_donors``: age, sex, lab and organ; islet alpha, beta and delta cells of a
  donor, the three stomach sites of a donor and the three T-cell types of a donor each fall together);
- **rarefied to 10**: every sample-window cut to 10 fragments (``DRAWS`` independent draws at paper scale), so
  plug-in entropy carries the same small-sample bias in both classes (neurons are read deeper than most types);
- **shared windows**: raw, on the windows that carry a Shannon-entropy slope in both classes, so that the class
  difference compares one window panel.

``classes`` holds the per-class rows (both sides of each contrast, the gap, the gap in SD of the class's own slopes,
and ``gap_share``: the gap over the matched side's slope, the part of the matched windows' drift the set lacks, only
where the matched slope's interval excludes zero). ``differences`` holds post-mitotic minus renewing, per variant, in
raw units (bits per CpG per year for entropy) and in SD units, with intervals from the two classes' independent
resamples. ``leave_one_block_out`` gives each class's point estimate without each block of groups that share donors
(``block_of``: the three islet types, the three stomach sites and the three T-cell types each form one block; every
other group is its own), with the samples, groups and putative donors left; its sample floor is
``LEAVE_OUT_MIN_SAMPLES``, since two of the renewing leave-outs keep 17 samples. ``class_samples`` lists the samples,
groups and putative donors of each class.

Limits: few donors per class (the islet and T-cell groups come from three donors each), ages differ between classes
(cardiomyocytes 54-83, stomach and tonsil mostly under 45), and the classes differ in lab, sorting and depth; age is
only ever compared within a cell type.

Run as ``entropy-age figures read_entropy_classes``; reads the count cache ``read_entropy`` wrote.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl

from entropy_age import plots
from entropy_age.experiments.common import Context, write_table
from entropy_age.experiments.read_entropy import (
    DRAWS,
    MEASURES,
    MIN_READS,
    SETS,
    _load_counts,
    _variant,
    putative_donors,
    rarefy,
    read_samples,
)
from entropy_age.experiments.read_level import GSE, INDEX, SOURCES, probe_windows
from entropy_age.experiments.tissue_contrast import _features

CLASSES: dict[str, tuple[str, ...]] = {
    "post-mitotic": (
        "Neuronal|Brain",
        "Cardiomyocyte|Heart",
        "Alpha|Pancreas",
        "Beta|Pancreas",
        "Delta|Pancreas",
        "Adipocytes|Abdominal Subcut.",
    ),
    "renewing": (
        "Epithelium|Colon",
        "Epithelium|Gastric antrum",
        "Epithelium|Gastric body",
        "Epithelium|Gastric fundus",
        "Epithelium|Tonsil palatine",
        "T central memory CD4|Blood",
        "T effector memory CD4|Blood",
        "T effector cell CD8|Blood",
    ),
}
#: groups that share donors are left out together (a group named in no block is its own block)
BLOCKS: dict[str, tuple[str, ...]] = {
    "islet (alpha, beta, delta)": ("Alpha|Pancreas", "Beta|Pancreas", "Delta|Pancreas"),
    "stomach (antrum, body, fundus)": (
        "Epithelium|Gastric antrum",
        "Epithelium|Gastric body",
        "Epithelium|Gastric fundus",
    ),
    "T cells (three types)": (
        "T central memory CD4|Blood",
        "T effector memory CD4|Blood",
        "T effector cell CD8|Blood",
    ),
}
RAREFY_DEPTH = 10
#: the leave-outs' sample floor: leaving out the stomach or the T-cell block leaves 17 renewing samples, under
#: ``read_entropy.MIN_SAMPLES``; the 3/4-observed rule of ``fe_age_slopes`` still applies
LEAVE_OUT_MIN_SAMPLES = 12
SAMPLE_LEVEL = "samples within cell-type groups (sample-level)"
DONOR_LEVEL = "putative-donor clusters (age, sex, lab, organ)"


def class_of(groups: np.ndarray, classes: dict[str, tuple[str, ...]] = CLASSES) -> np.ndarray:
    """The class of each cell-type group ('' for a group in no class). Refuses a class group that is absent or a
    group named in two classes: a misspelt group would otherwise drop out of its class silently."""
    groups = np.asarray(groups).astype(str)
    named = [g for gs in classes.values() for g in gs]
    if len(named) != len(set(named)):
        raise ValueError("a cell-type group is named in two classes")
    missing = sorted(set(named) - set(groups.tolist()))
    if missing:
        raise ValueError(f"class groups absent from the samples: {missing}")
    lookup = {g: c for c, gs in classes.items() for g in gs}
    return np.array([lookup.get(g, "") for g in groups])


def block_of(groups: np.ndarray, blocks: dict[str, tuple[str, ...]] = BLOCKS) -> np.ndarray:
    """The donor-sharing block of each group: its ``blocks`` name, or the group itself."""
    lookup = {g: b for b, gs in blocks.items() for g in gs}
    return np.array([lookup.get(g, g) for g in np.asarray(groups).astype(str)])


def boot_difference(a: np.ndarray, b: np.ndarray) -> tuple[float, float, int]:
    """95 % percentile interval of ``a - b`` over resamples where both are finite (independent resamples of two
    classes, paired by index), and the usable count; NaN bounds with fewer than half usable."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < max(1, a.size / 2):
        return float("nan"), float("nan"), int(ok.sum())
    lo, hi = np.quantile(a[ok] - b[ok], [0.025, 0.975])
    return float(lo), float(hi), int(ok.sum())


def gap_share(point: tuple, boots: np.ndarray) -> tuple[float, float, float]:
    """Gap over the matched side's slope (point, 95 % interval), from (set, matched, gap, gap_sd) points and
    resamples; NaN unless the matched slope's own interval excludes zero (a ratio over a slope that may be zero
    means nothing)."""
    boots = np.asarray(boots, dtype=float).reshape(-1, 4)
    m = boots[:, 1]
    ok = np.isfinite(m) & np.isfinite(boots[:, 2])
    if ok.sum() < max(1, boots.shape[0] / 2):
        return float("nan"), float("nan"), float("nan")
    m_lo, m_hi = np.quantile(m[ok], [0.025, 0.975])
    if not (m_lo > 0 or m_hi < 0) or point[1] == 0:
        return float("nan"), float("nan"), float("nan")
    ratio = boots[ok, 2] / np.where(m[ok] == 0, np.nan, m[ok])
    if not np.isfinite(ratio).all():  # a resample with a zero matched slope: the ratio's interval is undefined
        return float("nan"), float("nan"), float("nan")
    lo, hi = np.quantile(ratio, [0.025, 0.975])
    return float(point[2] / point[1]), float(lo), float(hi)


def _class_setup(samples: pl.DataFrame, counts: np.ndarray, name: str):
    keep = samples["class"].to_numpy() == name
    sub = samples.filter(pl.col("class") == name)
    group = sub["group"].to_numpy()
    donors = putative_donors(sub)
    rows_of = [np.flatnonzero(group == g) for g in np.unique(group)]
    clusters = [np.flatnonzero(donors == d) for d in np.unique(donors)]

    def within_groups(rng):
        return np.concatenate([rng.choice(r, r.size, replace=True) for r in rows_of])

    def whole_clusters(rng):
        return np.concatenate([clusters[i] for i in rng.integers(0, len(clusters), len(clusters))])

    return sub, counts[keep], group, donors, within_groups, whole_clusters


def run(ctx: Context) -> list[Path]:
    folder = ctx.paths.input / "geo" / GSE / SOURCES["sorted cells"]
    if not (ctx.paths.interim / INDEX).exists() or not folder.exists():
        print("read_entropy_classes: CpG index or GSE186458 atlas files missing. Nothing run.", file=sys.stderr)
        return []
    plots.apply_style()
    out = ctx.out_dir("read_entropy_classes")
    features, probes, membership = _features(ctx.paths, ctx.rng(140_000))  # read_entropy's stream: same windows
    windows = probe_windows(ctx.paths, features)
    samples = read_samples(folder).sort("age", "sample")
    samples = samples.with_columns(pl.Series("class", class_of(samples["group"].to_numpy())))
    samples = samples.filter(pl.col("class") != "")
    starts = windows["start"].to_numpy()
    counts = _load_counts(ctx, samples, starts)
    feature_all = windows["cpg"].to_numpy()
    island = (
        pl.DataFrame({"feature": feature_all})
        .join(
            probes.select(pl.col("cpg").alias("feature"), "cpg_island"), on="feature", how="left", maintain_order="left"
        )["cpg_island"]
        .fill_null(False)
        .to_numpy()
    )
    members = {
        s: np.isin(feature_all, membership.filter(pl.col("group") == s)["feature"].to_numpy())
        for s in SETS
        if s in membership["group"].unique()
    }
    n_boot = 200 if ctx.scale.name == "paper" else 20
    n_draws = DRAWS if ctx.scale.name == "paper" else 3
    names = list(CLASSES)

    results: dict[tuple[str, str], dict] = {}
    rows, logo, listing = [], [], []
    setups = {c: _class_setup(samples, counts, c) for c in names}
    for k, c in enumerate(names):
        sub, cc, group, donors, within_groups, whole_clusters = setups[c]
        print(
            f"read_entropy_classes: {c}: {sub.height} samples, {np.unique(group).size} groups, "
            f"{np.unique(donors).size} putative donors",
            file=sys.stderr,
            flush=True,
        )
        listing += [
            {"class": c, "sample": s, "group": g, "age": a, "female": f, "putative_donor": d}
            for s, g, a, f, d in zip(sub["sample"], group, sub["age"], sub["female"], donors, strict=True)
        ]
        common = {
            "tag": c, "age": sub["age"].to_numpy(), "female": sub["female"].to_numpy(), "group": group,
            "island": island, "members": members, "n_boot": n_boot,
        }  # fmt: skip
        seed = 186_458 + 100 * k
        results[(c, "raw")] = _variant(
            **common, label="raw", resampling=SAMPLE_LEVEL, counts=cc, min_reads=MIN_READS, draw=within_groups,
            rng=ctx.rng(seed),
        )  # fmt: skip
        results[(c, "donors")] = _variant(
            **common, label="raw", resampling=DONOR_LEVEL, counts=cc, min_reads=MIN_READS, draw=whole_clusters,
            rng=ctx.rng(seed + 1),
        )  # fmt: skip
        rare = [
            rarefy(cc, RAREFY_DEPTH, ctx.rng(seed + 10 + 1000 * d)).astype(np.uint8) for d in range(n_draws)
        ]  # fmt: skip
        results[(c, "rarefied")] = _variant(
            **common, label=f"rarefied to {RAREFY_DEPTH}", resampling=SAMPLE_LEVEL, counts=rare,
            min_reads=RAREFY_DEPTH, draw=within_groups, rng=ctx.rng(seed + 2), skip=("log_depth",),
        )  # fmt: skip
        del rare
        block = block_of(group)
        for g in np.unique(block):
            kept = block != g
            w = _variant(
                **(common | {"age": common["age"][kept], "female": common["female"][kept], "group": group[kept]}),
                label=f"without {g}", resampling="none", counts=cc[kept], min_reads=MIN_READS,
                draw=within_groups, rng=ctx.rng(seed), point_only=True, min_samples=LEAVE_OUT_MIN_SAMPLES,
            )  # fmt: skip
            left = {"class": c, "left_out": str(g), "groups_left": int(np.unique(group[kept]).size),
                    "putative_donors_left": int(np.unique(donors[kept]).size)}  # fmt: skip
            logo += [r | left for r in w["rows"]]

    # windows with a Shannon-entropy slope in both classes: one panel for the class difference
    shared = np.zeros(feature_all.size, dtype=bool)
    shared[:] = True
    for c in names:
        r = results[(c, "raw")]
        has = np.zeros(feature_all.size, dtype=bool)
        has[r["cols0"][r["keep0"]["entropy"]]] = True
        shared &= has
    for k, c in enumerate(names):
        sub, cc, group, donors, within_groups, _ = setups[c]
        common = {
            "tag": c, "age": sub["age"].to_numpy(), "female": sub["female"].to_numpy(), "group": group,
            "island": island, "members": members, "n_boot": n_boot,
        }  # fmt: skip
        results[(c, "shared")] = _variant(
            **common, label="raw, shared windows", resampling=SAMPLE_LEVEL, counts=cc, min_reads=MIN_READS,
            draw=within_groups, rng=ctx.rng(186_458 + 100 * k + 3), window_mask=shared,
        )  # fmt: skip

    for (c, _), r in results.items():
        for row in r["rows"]:
            share, s_lo, s_hi = gap_share(r["point"][(row["measure"], row["group"])],
                                          r["boots"][(row["measure"], row["group"])])  # fmt: skip
            rows.append(
                {"class": c, "groups": int(np.unique(setups[c][2]).size),
                 "putative_donors": int(np.unique(setups[c][3]).size)}
                | row | {"gap_share": share, "gap_share_lo": s_lo, "gap_share_hi": s_hi}
            )  # fmt: skip
    table = pl.DataFrame(rows).drop("source")
    diffs = []
    a, b = names
    for v in ("raw", "donors", "rarefied", "shared"):
        ra, rb = results[(a, v)], results[(b, v)]
        for key in ra["point"]:
            if key not in rb["point"] or key[0] not in (*MEASURES, "log_depth", "eligible"):
                continue
            pa, pb = ra["point"][key], rb["point"][key]
            ba, bb = ra["boots"][key], rb["boots"][key]
            lo, hi, n_ok = boot_difference(ba[:, 2], bb[:, 2]) if ba.size and bb.size else (np.nan, np.nan, 0)
            lo_sd, hi_sd, _ = boot_difference(ba[:, 3], bb[:, 3]) if ba.size and bb.size else (np.nan, np.nan, 0)
            diffs.append(
                {
                    "variant": ra["rows"][0]["variant"],
                    "resampling": ra["rows"][0]["resampling"],
                    "measure": key[0],
                    "group": key[1],
                    f"gap_{a}": pa[2],
                    "gap_renewing": pb[2],
                    "difference": pa[2] - pb[2],
                    "difference_lo": lo,
                    "difference_hi": hi,
                    f"gap_sd_{a}": pa[3],
                    "gap_sd_renewing": pb[3],
                    "difference_sd": pa[3] - pb[3],
                    "difference_sd_lo": lo_sd,
                    "difference_sd_hi": hi_sd,
                    "boots_usable": n_ok,
                }
            )
    write_table(table, out / "classes")
    write_table(pl.DataFrame(diffs), out / "differences")
    write_table(pl.DataFrame(logo).drop("source"), out / "leave_one_block_out")
    write_table(pl.DataFrame(listing), out / "class_samples")
    return [_figure(ctx, table)]


def _figure(ctx: Context, table: pl.DataFrame) -> Path:
    fig, axes = plots.panels(2, ncols=2, size=4.4)
    axes = np.ravel(axes)
    t = table.filter((pl.col("measure") == "entropy") & (pl.col("group") == "housekeeping"))
    for ax, (cols, xlabel) in zip(
        axes,
        (
            (("gap_sd", "gap_sd_lo", "gap_sd_hi"), "Shannon-entropy age slope, housekeeping minus matched (SD)"),
            (("gap", "gap_lo", "gap_hi"), "the same gap in bits per CpG per year"),
        ),
        strict=True,
    ):
        labels = []
        for i, row in enumerate(t.iter_rows(named=True)):
            v, lo, hi = (row[c] for c in cols)
            color = plots.PALETTE[list(CLASSES).index(row["class"])]
            ax.errorbar([v], [i], xerr=[[max(v - lo, 0)], [max(hi - v, 0)]], fmt="o", ms=4, color=color, capsize=2)
            donors = " (donor clusters)" if row["resampling"].startswith("putative") else ""
            labels.append(f"{row['class']}: {row['variant']}{donors}")
        ax.set_yticks(range(len(labels)), labels if ax is axes[0] else [""] * len(labels), fontsize=7)
        ax.axvline(0, color=plots.MUTED, lw=0.8)
        ax.invert_yaxis()
        ax.set(xlabel=xlabel)
    plots.label_panel(axes[0], "a")
    plots.label_panel(axes[1], "b")
    fig.suptitle(
        "Epiallele-entropy gap by cell-type class (GSE186458 sorted cells; below 0: housekeeping windows gain less "
        "entropy with age; 95 % bootstrap)",
        x=0.02,
        y=1.02,
        ha="left",
        fontsize=10,
        fontweight="bold",
    )
    return plots.save(fig, ctx.figure_path("read_entropy_classes"))
