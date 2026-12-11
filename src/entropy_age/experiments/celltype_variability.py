"""Does the shield survive matching on between-cell-type variability? (theory test 7)

Theory T7 (``theory/README.md``) reads part of the essential-promoter gap as compositional: a promoter unmethylated
in every cell type cannot move when the cell mix of a bulk sample shifts with age, while look-alikes of the same
island status and young level may differ between cell types and so "drift" as the mix changes. If that is the
source, adding each CpG's between-cell-type variability to the matching should shrink the gap in bulk tissue
(Hannum blood, Jaffe cortex) much more than in a sorted cell type (MESA CD14+ monocytes), where the mix barely
moves. The other theories expect the gap to stay in both. The monocytes are the lower-mixture comparator: they are
CD14+ sorted, with residual contamination scores held, and their subtypes (classical, intermediate, non-classical)
are not measured; their fit uses the deposited normalised values and ``mesa_expression``'s covariates (R122), with
no chip term. Variability also goes with promoter activity (an active
promoter is unmethylated everywhere), so a shrink in every cohort alike says activity, and only the excess shrink in
bulk tissue over monocytes, or a shrink beyond the chromatin state, speaks for composition.

**Variability.** From the Loyfer et al. 2023 sorted atlas (GSE186458; ``EXPECTED_SAMPLES`` samples, 101 of 27
cell-type and tissue groups in ``atlas/`` and 18 of six blood cell types in ``blood_refs/``, ``EXPECTED_GROUPS``
groups), the epiallele counts that ``read_entropy`` already summarised per window (``WIDTH`` = 4 consecutive CpGs
from each 450k promoter probe's CpG, hg38; its cache in ``data/interim/read_entropy_counts``). Per group the
probe's own CpG (the window's first position, on every read covering the window) is pooled over the group's samples'
reads, needing ``MIN_READS`` reads; a CpG's variability is the SD (ddof 0) of the group means across the groups of a
panel, computed when at least ``MIN_GROUP_SHARE`` of the panel's groups are measured. Panels: ``all types`` (33
groups, the matching variable of the test), ``blood types`` (the nine groups labelled Blood) and ``brain types``
(neurons and oligodendrocytes, the atlas's only two; their SD is |difference| / 2). The mean over the window's four
CpGs gives a second variability (``window``), used once as a check.

**Gaps.** The CpGs are the set CpGs and the background draw of ``read_entropy`` and ``mesa_expression``
(``tissue_contrast._features`` on stream 140,000), so every cohort and the atlas share one CpG list. Drift measures
are ``tissue_contrast``'s per-CpG partial age slopes (covariates as in ``figures tissues`` and ``mesa_expression``;
Jaffe also without the neuron fraction, since holding it already removes part of the cell mix); relative entropy
(``kl_slope``) is the headline. A CpG enters when its drift measures are finite and its all-types variability is
measured; the paper's matching is also given on every measured CpG (``island x level, every measured CpG``) to show
what that filter does. Variability bins use fixed edges, the quantiles of the atlas over all its windows, so every
cohort cuts at the same values; a CpG with no value on a secondary panel forms the class ``none``. Matchings, each a
stable id in ``matching``:

* ``island x level``: the paper's (young-level deciles of the cohort);
* ``+ variability quintile``, ``+ variability decile``: all-types variability added;
* ``+ own-panel variability quintile``: the tissue's own panel instead (``panel`` says which);
* ``+ window variability quintile``: the four-CpG window mean's variability instead;
* ``+ variability quintile, fine level``: with the young level in 20 bins, against the floor;
* ``+ chromatin state``, ``+ chromatin state + variability quintile``: the Roadmap 15-state chromHMM state of the
  tissue (E062 blood mononuclear cells for blood and monocytes, E073 prefrontal cortex for cortex), alone and with
  variability; the second is also paired with the state alone on its own CpGs, so ``beyond state`` rows say what
  variability removes once activity is matched;
* ``inside the lowest variability quintile``: set and controls both there (a scope).

A finer matching can drop the set CpGs whose stratum holds no control, so every row is paired with its twin, the
coarser matching on exactly the set CpGs the row used (a dropped set CpG leaves both; it never becomes a control):
``reference`` names the twin, ``delta_sd`` is the gap minus the twin's and ``share_removed`` 1 - gap / twin. ``n``
counts the set CpGs that contribute. ``celltype_sd`` (point only) is each set's all-types variability against its
matched controls under the same matching.

Gaps are in SD of the measure over the analysed CpGs of the full sample; below zero, the set drifts less than its
controls. Intervals resample donors (``ENTROPY_AGE_BOOT``, ``ENTROPY_AGE_WORKERS``), refitting every slope with the
strata and divisor of the full sample; a resample whose refit fails counts as invalid, never as missing. A share's
interval is given only when the twin's interval stays below zero (a shield to remove) and at least half the
resamples give a finite share. ``contrast.csv``: each bulk cohort's share removed and paired change minus the
monocytes', resample index i of one against index i of the other (independent cohorts). ``composition.csv`` gives
each set's variability distribution and its share in each fixed quintile; ``edges.csv`` the bin edges.

Inputs it does not download: the read_entropy count cache (or the PAT files, which ``read_entropy``'s loader then
counts), ``data/interim/annotation/cpg_index_hg38.parquet``, the Roadmap segmentations (``entropy-age fetch
chromatin``), Hannum, Jaffe and GSE56046. Without the full atlas or the segmentations it refuses; a missing cohort is
said and skipped, and the contrast table is then removed rather than left from an earlier run. ``entropy-age figures
celltype_variability`` as a Slurm job.
"""

from __future__ import annotations

import dataclasses
import multiprocessing
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import polars as pl

from entropy_age.data.chromatin import ChromatinLayout
from entropy_age.experiments.common import Context, write_table
from entropy_age.experiments.per_person import _sets
from entropy_age.experiments.polycomb_match import state_columns
from entropy_age.experiments.read_entropy import _load_counts, _ones, read_samples
from entropy_age.experiments.read_level import GSE, INDEX, WIDTH, probe_windows
from entropy_age.experiments.sorted_cells import covariates, normalized_path, read_betas, read_people
from entropy_age.experiments.syndromes import matrix_path
from entropy_age.experiments.tissue_contrast import (
    LIFESPAN_METRICS,
    Prepared,
    _features,
    _hannum,
    _jaffe,
    _lifespan_metrics,
    _settings,
)
from entropy_age.protection import matched_scores
from entropy_age.stochasticity import baseline_strata

MIN_READS = 10
MIN_GROUP_SHARE = 0.75
ATLAS_DIRS = ("atlas", "blood_refs")
EXPECTED_SAMPLES, EXPECTED_GROUPS = 119, 33
ALL, BLOOD, BRAIN = "all types", "blood types", "brain types"
PANEL_SUFFIX = {BLOOD: "|Blood", BRAIN: "|Brain"}
HANNUM, JAFFE = "blood (Hannum)", "cortex (Jaffe)"
JAFFE_MIX = "cortex (Jaffe), neuron fraction not held"
MONOCYTES = "CD14+ monocytes (MESA)"
#: cohort -> (its own variability panel, its chromatin map)
OWN = {HANNUM: (BLOOD, "E062"), JAFFE: (BRAIN, "E073"), JAFFE_MIX: (BRAIN, "E073"), MONOCYTES: (BLOOD, "E062")}
BULK = (HANNUM, JAFFE, JAFFE_MIX)
COARSE = "island x level"
EVERY = "island x level, every measured CpG"
QUINTILE, DECILE = "+ variability quintile", "+ variability decile"
OWN_Q, WINDOW_Q = "+ own-panel variability quintile", "+ window variability quintile"
FINE_LEVEL = 20
FINE_Q = "+ variability quintile, fine level"
FINE_TWIN = f"island x {FINE_LEVEL} level bins | {FINE_Q}"
STATE, STATE_Q = "+ chromatin state", "+ chromatin state + variability quintile"
LOWEST = "inside the lowest variability quintile"
COMMON_COARSE = "island x level, CpGs common to all cohorts"
COMMON_Q = "+ variability quintile, CpGs common to all cohorts"
NONE = "none"
KEYS = ["tissue", "matching", "reference", "group", "metric"]
MIN_VALID_SHARE = 0.5


# ----------------------------------------------------------------------------- variability
def group_means(
    counts: np.ndarray, groups: np.ndarray, min_reads: int = MIN_READS
) -> tuple[list[str], np.ndarray, np.ndarray]:
    """Group names (sorted) and their (groups, windows) methylation pooled over each group's samples' reads
    (``counts``: samples x windows x 2^WIDTH epiallele counts, most significant bit the first CpG): of the window's
    first CpG (the probe's) and of the window's four CpGs. NaN below ``min_reads`` pooled reads."""
    if counts.shape[-1] != 2**WIDTH:
        raise ValueError(f"celltype_variability: counts of {counts.shape[-1]} epialleles, expected {2**WIDTH}")
    names = sorted(set(groups.tolist()))
    ones = _ones(WIDTH)
    first = (np.arange(2**WIDTH) >> (WIDTH - 1)) & 1
    anchor = np.full((len(names), counts.shape[1]), np.nan)
    window = anchor.copy()
    for i, g in enumerate(names):
        pooled = counts[groups == g].sum(axis=0, dtype=np.int64)
        reads = pooled.sum(axis=1)
        ok = reads >= min_reads
        with np.errstate(divide="ignore", invalid="ignore"):
            anchor[i] = np.where(ok, (pooled @ first) / reads, np.nan)
            window[i] = np.where(ok, (pooled @ ones) / (reads * WIDTH), np.nan)
    return names, anchor, window


def variability(means: np.ndarray, min_share: float = MIN_GROUP_SHARE) -> np.ndarray:
    """Per window, the SD (ddof 0) of the group means across the groups measured there; NaN where fewer than
    ``min_share`` of the groups (and fewer than two) are measured."""
    n = np.isfinite(means).sum(axis=0)
    need = max(2, int(np.ceil(min_share * means.shape[0])))
    sd = np.full(means.shape[1], np.nan)
    enough = n >= need
    if enough.any():
        sd[enough] = np.nanstd(means[:, enough], axis=0)
    return sd


def panel_rows(names: list[str], panel: str) -> np.ndarray:
    """Rows of ``names`` (``cell type|tissue``) in ``panel``."""
    if panel == ALL:
        return np.ones(len(names), dtype=bool)
    return np.array([n.endswith(PANEL_SUFFIX[panel]) for n in names])


def atlas_variability(names: list[str], means: np.ndarray) -> dict[str, np.ndarray]:
    return {panel: variability(means[panel_rows(names, panel)]) for panel in (ALL, BLOOD, BRAIN)}


def edges(reference: np.ndarray, n: int) -> np.ndarray:
    """Quantile edges (n bins) of the finite values of ``reference``; none when it has no finite value."""
    finite = reference[np.isfinite(reference)]
    return np.unique(np.quantile(finite, np.linspace(0, 1, n + 1))) if finite.size else np.array([])


def fixed_bins(values: np.ndarray, cuts: np.ndarray) -> np.ndarray:
    """Bin label of every value by the fixed ``cuts`` (``edges``); ``NONE`` where the value is not finite."""
    out = np.full(values.shape, NONE, dtype=object)
    ok = np.isfinite(values) if len(cuts) else np.zeros(values.shape, dtype=bool)
    out[ok] = np.clip(np.searchsorted(cuts, values[ok], side="right") - 1, 0, max(len(cuts) - 2, 0)).astype(str)
    return out.astype(str)


# ----------------------------------------------------------------------------- matching plans
@dataclasses.dataclass(frozen=True)
class Plan:
    """One gap: ``in_set`` against the other CpGs of the mask ``cpgs`` within ``strata`` (both over ``cpgs``)."""

    matching: str
    reference: str
    group: str
    cpgs: np.ndarray
    in_set: np.ndarray
    strata: np.ndarray

    def __post_init__(self) -> None:
        # string strata cost ~160 bytes per CpG and plan; every bootstrap worker holds all plans (R203's first job
        # ran out of 100 GB), so they are kept as the integer codes ``matched_scores`` reduces them to anyway
        codes = np.unique(self.strata, return_inverse=True)[1].astype(np.int32) if self.strata.size else self.strata
        object.__setattr__(self, "strata", codes)


def _join(*parts: np.ndarray) -> np.ndarray:
    out = np.asarray(parts[0]).astype(str)
    for p in parts[1:]:
        out = np.char.add(np.char.add(out, "|"), np.asarray(p).astype(str))
    return out


def supported(in_set: np.ndarray, strata: np.ndarray, pool: np.ndarray) -> np.ndarray:
    """Set CpGs (within ``pool``) whose stratum holds at least one non-set CpG of ``pool``."""
    if not strata.size:
        return np.zeros(0, dtype=bool)
    _, inv = np.unique(strata, return_inverse=True)
    has_ctrl = np.bincount(inv, weights=(pool & ~in_set).astype(float), minlength=inv.max() + 1) > 0
    return in_set & pool & has_ctrl[inv]


def paired(name, twin, group, in_set, pool, strata, twin_strata) -> list[Plan]:
    """A matching inside ``pool`` and its twin on the same contributing set CpGs: set CpGs without a control under
    ``strata`` leave both rows (they are dropped from the pool, never counted as controls)."""
    kept = supported(in_set, strata, pool)
    kept = supported(kept, twin_strata, pool & ~(in_set & ~kept))  # the twin must hold each kept CpG too
    keep = pool & ~(in_set & ~kept)
    return [
        Plan(name, twin, group, keep, kept[keep], strata[keep]),
        Plan(twin, twin, group, keep, kept[keep], twin_strata[keep]),
    ]


def plans(
    island: np.ndarray,
    level: np.ndarray,
    var_bins: dict[str, np.ndarray],
    state: np.ndarray,
    has_var: np.ndarray,
    sets: dict[str, np.ndarray],
    common: np.ndarray | None = None,
) -> list[Plan]:
    """Every gap of one cohort over its analysed CpGs. ``var_bins``: ``quintile``, ``decile``, ``own`` and ``window``
    fixed-bin labels; ``has_var``: the CpGs with an all-types variability (every row but ``EVERY`` lives there)."""
    coarse = _join(island, baseline_strata(level, 10))
    fine = _join(island, baseline_strata(level, FINE_LEVEL))
    by_state = _join(coarse, state)
    finer = {
        QUINTILE: _join(coarse, var_bins["quintile"]),
        DECILE: _join(coarse, var_bins["decile"]),
        OWN_Q: _join(coarse, var_bins["own"]),
        WINDOW_Q: _join(coarse, var_bins["window"]),
        STATE: by_state,
        STATE_Q: _join(by_state, var_bins["quintile"]),
    }
    unmeasured = {OWN_Q: "own", WINDOW_Q: "window"}
    finer = {k: v for k, v in finer.items() if k not in unmeasured or (var_bins[unmeasured[k]] != NONE).any()}
    everyone = np.ones(island.size, dtype=bool)
    lowest = has_var & (var_bins["quintile"] == "0")
    out = []
    for group, in_set in sets.items():
        out.append(Plan(EVERY, EVERY, group, everyone, in_set, coarse))
        s = in_set[has_var]
        out.append(Plan(COARSE, COARSE, group, has_var, s, coarse[has_var]))
        for name, strata in finer.items():
            out += paired(name, f"{COARSE} | {name}", group, in_set, has_var, strata, coarse)
        out += paired(STATE_Q, f"{STATE} | {STATE_Q}", group, in_set, has_var, finer[STATE_Q], by_state)
        out += paired(FINE_Q, FINE_TWIN, group, in_set, has_var, _join(fine, var_bins["quintile"]), fine)
        if common is not None:  # the main matching again on the CpGs every cohort analyses
            s = in_set[common]
            out.append(Plan(COMMON_COARSE, COMMON_COARSE, group, common, s, coarse[common]))
            out += paired(COMMON_Q, f"{COMMON_COARSE} | {COMMON_Q}", group, in_set, common, finer[QUINTILE], coarse)
        # the scope: support is decided inside the lowest quintile, the twin uses those set CpGs on the whole pool
        kept = supported(in_set, coarse, lowest)
        twin = f"{COARSE} | {LOWEST}"
        out.append(Plan(LOWEST, twin, group, lowest, kept[lowest], coarse[lowest]))
        pool = has_var & ~(in_set & ~kept)
        out.append(Plan(twin, twin, group, pool, kept[pool], coarse[pool]))
    return out


def plan_gaps(values: dict[str, np.ndarray], plan_list: list[Plan]) -> list[dict]:
    """Unscaled gap of every plan and measure (NaN when a measure is missing or no stratum holds both sides); ``n``
    the contributing set CpGs."""
    rows = []
    for p in plan_list:
        n = int(supported(p.in_set, p.strata, np.ones(p.in_set.size, dtype=bool)).sum())
        base = {"matching": p.matching, "reference": p.reference, "group": p.group, "n": n}
        for metric, v in values.items():
            gap = float("nan")
            if v is not None and n:
                gap = float(matched_scores(v[p.cpgs][None, :], p.in_set, p.strata)[0][0])
            rows.append(base | {"metric": metric, "matched_diff": gap})
    return rows


def composition(var_all: np.ndarray, quintile: np.ndarray, sets: dict) -> list[dict]:
    """Per set and for the CpGs in no set: count, mean and quartiles of the all-types variability, and the share of
    CpGs in each fixed quintile."""
    member = np.any(list(sets.values()), axis=0) if sets else np.zeros(var_all.size, dtype=bool)
    rows = []
    for name, mask in [*sets.items(), ("no set", ~member)]:
        v = var_all[mask]
        rows.append(
            {
                "group": name,
                "cpgs": int(mask.sum()),
                "mean_sd": float(v.mean()) if v.size else None,
                "q25": float(np.quantile(v, 0.25)) if v.size else None,
                "median": float(np.median(v)) if v.size else None,
                "q75": float(np.quantile(v, 0.75)) if v.size else None,
                **{f"quintile_{k + 1}": float((quintile[mask] == str(k)).mean()) if v.size else None for k in range(5)},
            }
        )
    return rows


# ----------------------------------------------------------------------------- summaries
def _quantile(col: str, q: float) -> pl.Expr:
    return pl.col(col).filter(pl.col(col).is_finite()).quantile(q)


def _scaled(frame: pl.DataFrame, spread: pl.DataFrame) -> pl.DataFrame:
    """``gap_sd`` and, against the row's twin (same draw), ``reference_sd``, ``delta_sd`` and ``share_removed``."""
    f = frame.join(spread, on=["tissue", "metric"], how="left").with_columns(
        gap_sd=pl.col("matched_diff") / pl.col("sd")
    )
    on = ["tissue", "group", "metric"] + (["draw"] if "draw" in f.columns else [])
    twin = f.select(*on, pl.col("matching").alias("reference"), pl.col("gap_sd").alias("reference_sd")).unique(
        subset=[*on, "reference"], keep="first"
    )
    return f.join(twin, on=[*on, "reference"], how="left", maintain_order="left").with_columns(
        delta_sd=pl.col("gap_sd") - pl.col("reference_sd"),
        share_removed=1 - pl.col("gap_sd") / pl.col("reference_sd"),
    )


def summarise(point: pl.DataFrame, boot: pl.DataFrame, spread: pl.DataFrame) -> pl.DataFrame:
    """Point gaps in SD of the measure over the analysed CpGs with 95 % donor-resample intervals of the gap, of its
    change against its twin and of the share removed. An interval needs at least half the requested resamples
    finite; a share interval also needs the twin's interval below zero."""
    point = _scaled(point, spread)
    if not boot.height:
        return point.sort(KEYS)
    b = _scaled(boot, spread)
    ci = b.group_by(KEYS, maintain_order=True).agg(
        n_boot=pl.len(),
        n_valid=pl.col("gap_sd").is_finite().sum(),
        n_valid_share=pl.col("share_removed").is_finite().sum(),
        gap_lo=_quantile("gap_sd", 0.025),
        gap_hi=_quantile("gap_sd", 0.975),
        delta_lo=_quantile("delta_sd", 0.025),
        delta_hi=_quantile("delta_sd", 0.975),
        share_lo=_quantile("share_removed", 0.025),
        share_hi=_quantile("share_removed", 0.975),
    )
    thin = pl.col("n_valid") < MIN_VALID_SHARE * pl.col("n_boot")
    ci = ci.with_columns(
        [pl.when(thin).then(None).otherwise(pl.col(c)).alias(c) for c in ci.columns if c.endswith(("_lo", "_hi"))]
    )
    twin_ci = ci.select(
        "tissue", "group", "metric", pl.col("matching").alias("reference"), pl.col("gap_hi").alias("reference_hi")
    ).unique(subset=["tissue", "group", "metric", "reference"], keep="first")
    ci = ci.join(twin_ci, on=["tissue", "group", "metric", "reference"], how="left")
    no_share = (
        (pl.col("n_valid_share") < MIN_VALID_SHARE * pl.col("n_boot"))
        | pl.col("reference_hi").is_null()
        | (pl.col("reference_hi") >= 0)
    )
    ci = ci.with_columns([pl.when(no_share).then(None).otherwise(pl.col(c)).alias(c) for c in ("share_lo", "share_hi")])
    return point.join(ci, on=KEYS, how="left", maintain_order="left").sort(KEYS)


def contrast(
    point: pl.DataFrame, boot: pl.DataFrame, spread: pl.DataFrame, summary: pl.DataFrame, against: str = MONOCYTES
) -> pl.DataFrame:
    """Per bulk cohort, set, matching (each with its twin, coarse twins themselves left out) and measure: its share
    removed and paired change minus the monocytes' (above zero, the matching removes more of the bulk gap), with
    intervals pairing resample index i of one cohort with index i of the other. The share's interval needs both
    twins' intervals (from ``summary``) below zero; valid pairs are counted for the share and the change apart.
    ``bulk_panel`` and ``mono_panel`` name each side's own panel (they differ for cortex, so its own-panel row
    compares a brain-panel matching with a blood-panel one)."""
    keys = ["matching", "reference", "group", "metric"]

    def prep(frame: pl.DataFrame) -> pl.DataFrame:
        f = _scaled(frame, spread)
        return f.filter((pl.col("matching") != pl.col("reference")) & pl.col("metric").is_in(list(LIFESPAN_METRICS)))

    def diffs(f: pl.DataFrame, on: list[str]) -> pl.DataFrame:
        mono = f.filter(pl.col("tissue") == against).select(
            *on, pl.col("share_removed").alias("mono_share"), pl.col("delta_sd").alias("mono_delta")
        )
        return (
            f.filter(pl.col("tissue").is_in(list(BULK)))
            .join(mono, on=on, how="inner")
            .with_columns(
                share_diff=pl.col("share_removed") - pl.col("mono_share"),
                delta_diff=pl.col("delta_sd") - pl.col("mono_delta"),
            )
        )

    out = diffs(prep(point), keys).select(
        "tissue", *keys, "share_removed", "mono_share", "share_diff", "delta_sd", "mono_delta", "delta_diff"
    )
    out = out.with_columns(
        bulk_panel=pl.col("tissue").replace_strict({k: v[0] for k, v in OWN.items()}, default=None),
        mono_panel=pl.lit(OWN[against][0]),
    )
    if not boot.height:
        return out.sort("tissue", *keys)
    bb = diffs(prep(boot), [*keys, "draw"])
    ci = bb.group_by("tissue", *keys).agg(
        n_pairs=pl.len(),
        n_valid_share=pl.col("share_diff").is_finite().sum(),
        n_valid_delta=pl.col("delta_diff").is_finite().sum(),
        share_diff_lo=_quantile("share_diff", 0.025),
        share_diff_hi=_quantile("share_diff", 0.975),
        delta_diff_lo=_quantile("delta_diff", 0.025),
        delta_diff_hi=_quantile("delta_diff", 0.975),
    )
    twins = summary.filter(pl.col("matching") == pl.col("reference")).select(
        "tissue", "group", "metric", pl.col("matching").alias("reference"), pl.col("gap_hi").alias("twin_hi")
    )
    mono_twin = twins.filter(pl.col("tissue") == against).drop("tissue").rename({"twin_hi": "mono_twin_hi"})
    ci = ci.join(twins, on=["tissue", "group", "metric", "reference"], how="left").join(
        mono_twin, on=["group", "metric", "reference"], how="left"
    )
    no_shield = pl.any_horizontal(pl.col(c).is_null() | (pl.col(c) >= 0) for c in ("twin_hi", "mono_twin_hi"))
    thin_share = (pl.col("n_valid_share") < MIN_VALID_SHARE * pl.col("n_pairs")) | no_shield
    thin_delta = pl.col("n_valid_delta") < MIN_VALID_SHARE * pl.col("n_pairs")
    ci = ci.with_columns(
        *(pl.when(thin_share).then(None).otherwise(pl.col(c)).alias(c) for c in ("share_diff_lo", "share_diff_hi")),
        *(pl.when(thin_delta).then(None).otherwise(pl.col(c)).alias(c) for c in ("delta_diff_lo", "delta_diff_hi")),
    )
    return out.join(ci, on=["tissue", *keys], how="left").sort("tissue", *keys)


# ----------------------------------------------------------------------------- cohorts
def _mesa(paths, features) -> Prepared | None:
    gse = "GSE56046"
    needed = [normalized_path(paths, gse), matrix_path(paths, gse)]
    if not all(p.exists() for p in needed):
        print(f"celltype_variability: MESA missing {[str(p) for p in needed if not p.exists()]}", file=sys.stderr)
        return None
    people = read_people(matrix_path(paths, gse)).drop_nulls("age").sort("age", "id")
    ids = people["id"].to_list()
    x = read_betas(normalized_path(paths, gse), features, ids)
    ok = ~np.isnan(x).any(axis=0)
    feats = [f for f, k in zip(features, ok, strict=True) if k]
    cov = covariates(people)
    return Prepared(MONOCYTES, x[:, ok], people["age"].to_numpy(), cov, feats, np.array(ids), cov)


def _without_neuron_fraction(p: Prepared) -> Prepared:
    """Jaffe with its last covariate (the neuron fraction, ``tissue_contrast._jaffe``) taken out."""
    cov = p.covariates[:, :-1]
    return dataclasses.replace(p, label=JAFFE_MIX, covariates=cov, technical=cov)


@dataclasses.dataclass
class Cohort:
    prepared: Prepared
    cpgs: np.ndarray  # columns of prepared.x analysed
    plans: list[Plan]


def age_estimable(p: Prepared, rows: np.ndarray) -> bool:
    """Whether age keeps variance once the draw's covariates (those that vary, as ``_lifespan_metrics`` keeps them)
    and an intercept are held: otherwise its slope is not identified, however finite the fit looks."""
    age = p.ages[rows].astype(float)
    design = [np.ones(rows.size)]
    if p.covariates is not None:
        cov = p.covariates[rows]
        design.append(cov[:, np.ptp(cov, axis=0) > 1e-12])
    d = np.column_stack(design)
    resid = age - d @ np.linalg.lstsq(d, age, rcond=None)[0]
    return bool(resid.var() > 1e-8 * max(age.var(), 1e-12))


def _values(p: Prepared, cpgs: np.ndarray, rows: np.ndarray | None = None) -> dict[str, np.ndarray | None]:
    """The drift measures of the analysed CpGs, ``None`` for a measure whose refit failed (not finite everywhere,
    age not estimable, or the fit raised): an invalid draw, counted as such, never a missing one."""
    rows = np.arange(p.x.shape[0]) if rows is None else rows
    try:
        if not age_estimable(p, rows):
            return dict.fromkeys(LIFESPAN_METRICS)
        m = _lifespan_metrics(p, rows)
    except (np.linalg.LinAlgError, ValueError):
        return dict.fromkeys(LIFESPAN_METRICS)
    out = {k: m[k].to_numpy()[cpgs] for k in LIFESPAN_METRICS}
    return {k: (v if np.isfinite(v).all() else None) for k, v in out.items()}


# ----------------------------------------------------------------------------- bootstrap
_STATE: dict = {}


def _init(state: dict) -> None:
    _STATE.clear()
    _STATE.update(state)


def _boot(job: tuple[str, int, int]) -> list[dict]:
    key, draw, seed = job
    c: Cohort = _STATE["cohorts"][key]
    n = c.prepared.x.shape[0]
    rows = np.sort(np.random.default_rng(seed).choice(n, size=n, replace=True))
    return [r | {"tissue": key, "draw": draw} for r in plan_gaps(_values(c.prepared, c.cpgs, rows), c.plans)]


def _parallel(jobs, workers: int, state: dict) -> list[dict]:
    """Spawned workers (a forked polars pool deadlocks: ``tissue_contrast._run_parallel``)."""
    if workers <= 1:
        _init(state)
        return [r for j in jobs for r in _boot(j)]
    ctx = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=workers, mp_context=ctx, initializer=_init, initargs=(state,)) as pool:
        return [r for rows in pool.map(_boot, jobs) for r in rows]


def _atlas(ctx: Context, folder: Path, windows: pl.DataFrame):
    samples = pl.concat([read_samples(folder / d) for d in ATLAS_DIRS])
    groups = samples["group"].n_unique()
    if samples.height != EXPECTED_SAMPLES or groups != EXPECTED_GROUPS:
        raise ValueError(
            f"celltype_variability: the atlas has {samples.height} samples in {groups} groups with ages and PAT files; "
            f"expected {EXPECTED_SAMPLES} in {EXPECTED_GROUPS}. Refusing to compute variability on a partial atlas."
        )
    counts = _load_counts(ctx, samples, windows["start"].to_numpy())
    names, anchor, window = group_means(counts, samples["group"].to_numpy())
    return samples, names, anchor, window


def run(ctx: Context) -> list[Path]:
    folder = ctx.paths.input / "geo" / GSE
    layout = ChromatinLayout(ctx.paths)
    maps = sorted({m for _, m in OWN.values()})
    missing = [str(p) for p in (ctx.paths.interim / INDEX, *(folder / d for d in ATLAS_DIRS)) if not p.exists()]
    missing += [str(layout.segmentation(m)) for m in maps if not layout.segmentation(m).exists()]
    out = ctx.out_dir("celltype_variability")
    for suffix in (".csv", ".parquet"):  # never leave an earlier run's contrast beside this run's tables
        (out / f"contrast{suffix}").unlink(missing_ok=True)
    if missing:
        print(f"celltype_variability: missing {', '.join(missing)}; nothing run", file=sys.stderr)
        return []
    workers, n_boot = _settings(ctx)
    features, probes, membership = _features(ctx.paths, ctx.rng(140_000))  # read_entropy's and MESA's CpG list
    windows = probe_windows(ctx.paths, features)
    samples, names, anchor, window = _atlas(ctx, folder, windows)
    panels = atlas_variability(names, anchor)
    if not np.isfinite(panels[ALL]).any():
        raise ValueError("celltype_variability: no window has an all-types variability; refusing")
    window_all = variability(window)
    cuts = {
        "quintile": edges(panels[ALL], 5),
        "decile": edges(panels[ALL], 10),
        BLOOD: edges(panels[BLOOD], 5),
        BRAIN: edges(panels[BRAIN], 5),
        "window": edges(window_all, 5),
    }
    write_table(
        pl.DataFrame([{"bins": k, "edge": i, "value": float(v)} for k, c in cuts.items() for i, v in enumerate(c)]),
        out / "edges",
    )
    var_table = windows.select("cpg").with_columns(
        sd_all=pl.Series(panels[ALL]),
        sd_blood=pl.Series(panels[BLOOD]),
        sd_brain=pl.Series(panels[BRAIN]),
        sd_all_window=pl.Series(window_all),
        n_groups=pl.Series(np.isfinite(anchor).sum(axis=0)),
    )
    write_table(var_table, out / "variability")
    print(
        f"celltype_variability: atlas {samples.height} samples in {len(names)} groups, {windows.height} windows; "
        + ", ".join(f"{k} measured at {int(np.isfinite(v).sum())}" for k, v in panels.items())
        + f", window mean at {int(np.isfinite(window_all).sum())}",
        file=sys.stderr,
        flush=True,
    )
    lookup = {
        k: dict(zip(var_table["cpg"].to_list(), var_table[c].to_list(), strict=True))
        for k, c in ((ALL, "sd_all"), (BLOOD, "sd_blood"), (BRAIN, "sd_brain"), ("window", "sd_all_window"))
    }
    island_of = dict(probes.select("cpg", "cpg_island").iter_rows())

    loaded: list[Prepared] = []
    for name, loader in (("hannum", _hannum), ("jaffe", _jaffe), ("mesa", _mesa)):
        try:
            p = loader(ctx.paths, features)
        except FileNotFoundError as err:
            print(f"celltype_variability: {name} not on disk ({err}); skipped", file=sys.stderr)
            p = None
        if p is None:
            continue
        p = dataclasses.replace(p, x=p.x.astype(np.float32))
        loaded.append(p)
        if p.label == JAFFE:
            loaded.append(_without_neuron_fraction(p))

    # first pass: each cohort's analysed CpGs, so the CpGs common to all of them are known before matching
    fitted = []
    for p in loaded:
        if not age_estimable(p, np.arange(p.x.shape[0])):
            print(f"celltype_variability: {p.label}: age is carried whole by the covariates; skipped", file=sys.stderr)
            continue
        metrics = _lifespan_metrics(p)
        feats = metrics["feature"].to_list()
        finite = np.all([np.isfinite(metrics[m].to_numpy()) for m in (*LIFESPAN_METRICS, "baseline")], axis=0)
        cpgs = np.flatnonzero(finite)
        if not cpgs.size:
            print(f"celltype_variability: {p.label}: no CpG with finite drift measures; skipped", file=sys.stderr)
            continue
        sub = [feats[j] for j in cpgs]
        var = {k: np.array([v.get(f, np.nan) for f in sub], dtype=float) for k, v in lookup.items()}
        fitted.append((p, metrics, feats, cpgs, sub, var))
    common_cpgs = (
        set.intersection(*(set(np.array(sub)[np.isfinite(var[ALL])]) for _, _, _, _, sub, var in fitted))
        if fitted
        else set()
    )

    cohorts, point, spread, shares, count_rows = {}, [], [], [], []
    for p, metrics, feats, cpgs, sub, var in fitted:
        panel, epigenome = OWN[p.label]
        has_var = np.isfinite(var[ALL])
        common = np.array([f in common_cpgs for f in sub])
        bins = {
            "quintile": fixed_bins(var[ALL], cuts["quintile"]),
            "decile": fixed_bins(var[ALL], cuts["decile"]),
            "own": fixed_bins(var[panel], cuts[panel]),
            "window": fixed_bins(var["window"], cuts["window"]),
        }
        state = state_columns(sub, probes, ctx.paths, [epigenome])[f"state_{epigenome}"].to_numpy().astype(str)
        island = np.array([bool(island_of.get(f, False)) for f in sub])
        level = metrics["baseline"].to_numpy()[cpgs]
        sets = {g: s for g, (s, _) in _sets(sub, membership.filter(pl.col("feature").is_in(sub))).items()}
        plan_list = plans(island, level, bins, state, has_var, sets, common)
        values = {m: metrics[m].to_numpy()[cpgs] for m in LIFESPAN_METRICS}
        celltype = np.where(has_var, var[ALL], 0.0)  # a CpG with no value sits only in rows that do not use it
        rows = plan_gaps(values, plan_list) + [
            r for r in plan_gaps({"celltype_sd": celltype}, plan_list) if r["matching"] != EVERY
        ]
        point.append(pl.DataFrame(rows).with_columns(tissue=pl.lit(p.label)))
        for m, v in values.items():
            spread.append({"tissue": p.label, "metric": m, "sd": float(v[has_var].std())})
        spread.append({"tissue": p.label, "metric": "celltype_sd", "sd": float(var[ALL][has_var].std())})
        shares.append(
            pl.DataFrame(
                composition(var[ALL][has_var], bins["quintile"][has_var], {g: s[has_var] for g, s in sets.items()})
            ).with_columns(tissue=pl.lit(p.label))
        )
        count_rows.append(
            {
                "tissue": p.label,
                "donors": p.x.shape[0],
                "cpgs_measured": len(feats),
                "cpgs_finite": int(cpgs.size),
                "cpgs_with_variability": int(has_var.sum()),
                "cpgs_common": int(common.sum()),
                "own_panel": panel,
                "chromatin_map": epigenome,
                "no_state": int((state == "none").sum()),
                **{f"set_{g}": int(s.sum()) for g, s in sets.items()},
                **{f"set_{g}_with_variability": int((s & has_var).sum()) for g, s in sets.items()},
            }
        )
        cohorts[p.label] = Cohort(p, cpgs, plan_list)
        print(
            f"celltype_variability: {p.label}, {p.x.shape[0]} donors, {int(has_var.sum())} of {cpgs.size} CpGs "
            "with a variability",
            file=sys.stderr,
            flush=True,
        )
    if not cohorts:
        print(
            "celltype_variability: no cohort on disk; nothing run (any earlier contrast table removed)", file=sys.stderr
        )
        return []
    point, spread = pl.concat(point), pl.DataFrame(spread)
    bad = spread.filter(~pl.col("sd").is_finite() | (pl.col("sd") <= 0))
    if bad.height:
        raise ValueError(f"celltype_variability: no spread of a measure: {bad.to_dicts()}")
    seeds = ctx.rng(60_027).integers(0, 2**31 - 1, size=(len(OWN), n_boot))
    jobs = [(key, i, int(seeds[k, i])) for k, key in enumerate(OWN) if key in cohorts for i in range(n_boot)]
    boot = pl.DataFrame(_parallel(jobs, workers, {"cohorts": cohorts})) if jobs else pl.DataFrame()
    summary = summarise(point, boot, spread)
    write_table(summary, out / "gaps")
    write_table(summary.filter(pl.col("metric").is_in(["kl_slope", "celltype_sd"])), out / "gaps_main")
    if MONOCYTES in cohorts and any(b in cohorts for b in BULK):
        write_table(contrast(point, boot, spread, summary), out / "contrast")
    else:
        print("celltype_variability: no monocytes or no bulk cohort, so no contrast table", file=sys.stderr)
    write_table(pl.concat(shares).select("tissue", pl.exclude("tissue")), out / "composition")
    write_table(pl.DataFrame(count_rows), out / "counts")
    return []
