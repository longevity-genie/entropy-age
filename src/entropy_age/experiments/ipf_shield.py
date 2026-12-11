"""Theory test 5: why is the shield weaker in lungs with idiopathic pulmonary fibrosis (``theory/README.md``)?

In GSE175458 (EPIC, rebuilt from IDATs) the housekeeping gap of the age slope of relative entropy is -0.08 SD in 344
IPF lungs against -0.25 in 143 lungs without lung disease (``series_lung_smoking``, ``series_lung_healthy``). Three
readings are told apart here:

(a) **a directed gain at housekeeping promoters** (theory T4): the signed shift ``S`` (``per_person.score_against``:
    the matched gap of ``(x - m) / sqrt(m (1 - m))`` against a reference level ``m``; above 0 when set CpGs gained
    methylation relative to look-alike CpGs) is above 0 in IPF lungs scored against the disease-free lungs;
(b) **more spread**: the dispersion gap ``P`` (absolute deviations, the same matching) is higher in IPF. Scored
    against the controls, an IPF lung's ``P`` also carries the group's mean shift, so spread is asked a second way:
    each group scored leave-one-out against its own members (``within`` rows), where a shift common to the group
    cancels;
(c) **a cell-mix change** (theory T7): the IPF minus control difference shrinks when composition is held.

No lung cell-type reference is on disk, so composition is held by **reference-free components**: the leading principal
components (``array_components``, nothing protected) of the ``TOP_VARIABLE`` CpGs most variable among the
disease-free lungs, chosen among autosomal CpGs outside every gene set and outside the matched background the scores
use (so the components are not built from the CpGs a score compares against, and are not chosen for varying with
diagnosis). They are OLS covariates of the person-level contrasts and extra covariates of every CpG's age slope in
the gap fits (computed within each group there). The per-person convention, five components of the controls'
background CpGs fitted in the reference and removed before scoring (``fit_reference(components=5)``), is run beside
it. Components can carry the disease, or age, themselves: a difference that shrinks with them is necessary for T7,
not proof of it; the share of IPF status and of age they explain is written in ``components``.

Controls are scored leave-one-out against the other disease-free lungs, IPF lungs against all of them
(``scores_vs_controls``). Contrasts: OLS of each measure on IPF with age, sex and collection centre (and chip), effect
with a 95 % interval from heteroskedasticity-consistent (HC3) errors; again in the three centres that sent both kinds
of lung in numbers (LTRC sent 1 control and is left out of that subset; with centre held, the all-centre estimate
already rests on the mixed centres). Gaps: the series' matched gap (island x young-level decile, band "all", the
``brain_replication.group_gaps`` matching) on the CpGs complete within each group, in SD of the group's own slopes
(as the series runner), in raw slope units, and in SD of the controls' slopes (IPF ages spread half as wide as the
controls', which makes IPF slopes noisier and inflates its own SD); intervals from resampling donors (strata and SD
of the full sample, as ``series.donor_intervals``), the IPF minus control difference from independent resamples. An
age-matched control group (the controls within the IPF age range) is added. Replication of (c) in tumour-adjacent
lung (GSE314841 450k and EPIC, TCGA-LUAD and -LUSC normals): does holding components restore the gap there? Those
series have no disease-free lungs of their own, so (a) and (b) are asked only in GSE175458.

Limits: cross-sectional; centre is partly confounded with diagnosis (110 of 143 controls from one donor-lung
programme); components are not refitted in the donor resamples.

Writes ``ipf_shield/{contrasts,gaps,gap_differences,components}``. Run as ``entropy-age figures ipf_shield``.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl
from scipy import stats

from entropy_age.data import reprocessed
from entropy_age.data.annotation import AnnotationLayout
from entropy_age.experiments.brain_replication import complete_matrix
from entropy_age.experiments.common import Context, dummies, write_table
from entropy_age.experiments.per_person import _islands, _sets, score_against
from entropy_age.experiments.series import age_identifiable, selection, specs
from entropy_age.experiments.tissue_contrast import _features
from entropy_age.protection import fit_reference, matched_scores
from entropy_age.stochasticity import baseline_strata, drift_metrics

SERIES = "lung_smoking"
CASE, CONTROL = "ipf", "normal"
CONTROL_LABEL, CASE_LABEL = "lung, no lung disease", "lung, pulmonary fibrosis"
MATCHED_LABEL = "lung, no lung disease, IPF age range"
REPLICATION = ("lung_450k", "lung_epic", "tcga_luad_adjacent", "tcga_lusc_adjacent")
REPORTED = ("housekeeping", "core_essential")
MEASURES = ("S", "P", "B", "F", "K")
WITHIN_MEASURES = ("P", "B", "F", "K")
GAP_METRICS = ("kl_slope", "dispersion_slope")
REF_COMPONENTS = (0, 5)
ARRAY_COMPONENTS = (0, 5, 10)
TOP_VARIABLE = 10_000
SHARED_CENTRES = ("National Jewish", "Pittsburgh Lung Donor Core", "UCSF")
N_BOOT = {"paper": 200, "quick": 10}


# ---------------------------------------------------------------- pure helpers


def top_variable(x: np.ndarray, n: int) -> np.ndarray:
    """Column indices of the ``n`` columns of ``x`` with the largest variance (in index order)."""
    v = np.nanvar(x, axis=0)
    n = min(n, x.shape[1])
    return np.sort(np.argsort(-v, kind="stable")[:n])


def array_components(x: np.ndarray, k: int) -> np.ndarray:
    """The first ``k`` principal-component scores (rows of ``x``) of its standardised columns; nothing protected."""
    if k == 0:
        return np.zeros((x.shape[0], 0))
    z = x - x.mean(axis=0)
    sd = z.std(axis=0)
    z = z / np.where(sd > 0, sd, 1.0)
    u, s, _ = np.linalg.svd(z, full_matrices=False)
    return u[:, :k] * s[:k]


def scores_vs_controls(
    x: np.ndarray, control: np.ndarray, island: np.ndarray, sets: dict, *, components: int = 0
) -> dict[str, np.ndarray]:
    """Every array's ``score_against`` scores with the ``control`` arrays as reference: a control against the other
    controls (leave one out), any other array against all controls. With every array a control, this is each array
    scored leave-one-out against the rest of its group."""
    control = np.asarray(control, dtype=bool)
    member = np.any([s for s, _ in sets.values()], axis=0)
    out: dict[str, np.ndarray] = {}
    cases = np.flatnonzero(~control)
    if cases.size:
        ref_all = fit_reference(x[control], island, ~member, components=components)
        for key, v in score_against(x[cases], ref_all, sets).items():
            out.setdefault(key, np.full(x.shape[0], np.nan))[cases] = v
    idx = np.flatnonzero(control)
    for i in idx:
        others = idx[idx != i]
        ref = fit_reference(x[others], island, ~member, components=components)
        for key, v in score_against(x[i : i + 1], ref, sets).items():
            out.setdefault(key, np.full(x.shape[0], np.nan))[i] = v[0]
    return out


def contrast(y: np.ndarray, case: np.ndarray, nuisance: np.ndarray) -> dict:
    """OLS coefficient of ``case`` on ``y`` beside ``nuisance`` (an intercept added): effect, classical SE, and a 95 %
    interval and p from HC3 errors. Aliased nuisance columns are dropped; when ``case`` itself is not estimable beside
    the nuisance every value is NaN."""
    nuisance = nuisance.reshape(y.size, -1)
    base = np.column_stack([np.ones(y.size), nuisance[:, np.ptp(nuisance, axis=0) > 1e-12]])
    keep = [0]
    for j in range(1, base.shape[1]):
        if np.linalg.matrix_rank(base[:, keep + [j]]) == len(keep) + 1:
            keep.append(j)
    base = base[:, keep]
    design = np.column_stack([base[:, :1], case.astype(float), base[:, 1:]])
    nan = {k: float("nan") for k in ("effect", "ci_low", "ci_high", "se", "se_hc3", "p")}
    if np.linalg.matrix_rank(design) <= base.shape[1] or y.size - design.shape[1] < 2:
        return nan | {"dof": 0}
    bread = np.linalg.inv(design.T @ design)
    coef = bread @ design.T @ y
    resid = y - design @ coef
    dof = y.size - design.shape[1]
    se = float(np.sqrt(resid @ resid / dof * bread[1, 1]))
    h = np.einsum("ij,jk,ik->i", design, bread, design)
    w = (resid / np.clip(1 - h, 1e-12, None)) ** 2
    se_hc3 = float(np.sqrt((bread @ (design.T * w) @ design @ bread)[1, 1]))
    q = float(stats.t.ppf(0.975, dof))
    effect = float(coef[1])
    return {
        "effect": effect,
        "ci_low": effect - q * se_hc3,
        "ci_high": effect + q * se_hc3,
        "se": se,
        "se_hc3": se_hc3,
        "p": float(2 * stats.t.sf(abs(effect / se_hc3), dof)),
        "dof": int(dof),
    }


def r2_on(y: np.ndarray, design: np.ndarray) -> float:
    """Share of the variance of ``y`` explained by ``design`` (with an intercept)."""
    d = np.column_stack([np.ones(y.size), design])
    coef, *_ = np.linalg.lstsq(d, y, rcond=None)
    total = float(((y - y.mean()) ** 2).sum())
    return float(1 - ((y - d @ coef) ** 2).sum() / total) if total > 0 else float("nan")


def gap_plan(x, ages, cov, island, sets) -> tuple[dict, dict]:
    """Raw gaps (metric, set) of band "all" in slope units, and the plan the donor resamples reuse (strata and the
    full sample's SD of each metric's slopes)."""
    full = drift_metrics(x, ages, covariates=cov if cov.shape[1] else None, spearman=False)
    baseline = full["baseline"].to_numpy()
    strata = np.char.add(np.char.add(island.astype(str), "|"), baseline_strata(baseline, 10).astype(str))
    sd = {m: float(np.std(full[m].to_numpy())) for m in GAP_METRICS}
    raw = {
        (m, g): float(matched_scores(full[m].to_numpy()[None, :], in_set, strata)[0][0])
        for m in GAP_METRICS
        for g, (in_set, _) in sets.items()
    }
    return raw, {"strata": strata, "sd": sd}


def gap_draws(x, ages, cov, sets, plan: dict, n: int, rng: np.random.Generator) -> dict[tuple[str, str], np.ndarray]:
    """``n`` donor resamples of every raw gap (slope units), strata from the full sample; NaN where age is not
    identifiable."""
    out = {(m, g): np.full(n, np.nan) for m in GAP_METRICS for g in sets}
    for b in range(n):
        rows = rng.integers(0, ages.size, ages.size)
        c = cov[rows]
        c = c[:, np.ptp(c, axis=0) > 1e-12] if c.shape[1] else c
        if not age_identifiable(ages[rows], c, distinct=np.unique(rows).size):
            continue
        boot = drift_metrics(x[rows], ages[rows], covariates=c if c.shape[1] else None, spearman=False)
        for m in GAP_METRICS:
            values = boot[m].to_numpy()[None, :]
            for g, (in_set, _) in sets.items():
                out[(m, g)][b] = float(matched_scores(values, in_set, plan["strata"])[0][0])
    return out


def interval(draws: np.ndarray) -> tuple[float, float]:
    """2.5th and 97.5th percentiles of the finite draws (NaN when fewer than half are finite or fewer than 10)."""
    d = np.asarray(draws, float)
    f = d[np.isfinite(d)]
    if f.size < max(10, d.size / 2):
        return float("nan"), float("nan")
    return float(np.quantile(f, 0.025)), float(np.quantile(f, 0.975))


# ---------------------------------------------------------------- data


def _held(s: pl.DataFrame, columns: list[str]) -> np.ndarray:
    parts = [dummies(s["sex"].cast(pl.String).fill_null("NA").to_numpy())]
    parts += [dummies(s[c].cast(pl.String).fill_null("NA").to_numpy()) for c in columns]
    m = np.column_stack(parts)
    return m[:, np.ptp(m, axis=0) > 1e-12] if m.shape[1] else m


def _load(ctx: Context, name: str, groups_override: dict | None = None):
    spec = dict(specs()[name])
    if groups_override is not None:
        spec["groups"] = groups_override
    chosen = selection(ctx.paths, name, spec)
    if chosen is None:
        print(f"ipf_shield: {name}: no rebuild or sample table; skipped", file=sys.stderr)
        return None
    groups, dropped = chosen
    gse = spec["accession"]
    samples = sorted({v for s in groups.values() for v in s["sample"].to_list()})
    betas = reprocessed.by_accession(ctx.paths, gse, {v: v for v in samples})
    if dropped:
        betas = betas.filter(~pl.col("cpg").is_in(list(dropped)))
    chip_of = dict(reprocessed.read_qc(ctx.paths, gse).select("sample", "chip").iter_rows())
    return spec, groups, betas, chip_of


def _variable_block(
    betas: pl.DataFrame, samples: list[str], chooser: np.ndarray, exclude: set[str], autosomal: set[str]
) -> np.ndarray:
    """Samples x the ``TOP_VARIABLE`` CpGs most variable among the rows ``chooser`` marks (autosomal, complete, not in
    ``exclude``)."""
    keep = [c for c in betas["cpg"].to_list() if c in autosomal and c not in exclude]
    x, _ = complete_matrix(betas, keep, samples)
    return x[:, top_variable(x[chooser], TOP_VARIABLE)]


def _group_gap_rows(series, label, x, ages, held, block, island, sets, n_boot, rng, store, comp_rows) -> list[dict]:
    rows = []
    for k in ARRAY_COMPONENTS:
        comps = array_components(block, k)
        if k:
            comp_rows.append(
                {
                    "series": series,
                    "use": f"age-slope gaps within {label}",
                    "components": k,
                    "r2_ipf_on_components": float("nan"),
                    "r2_age_on_components": r2_on(ages, comps),
                }
            )
        cov = np.column_stack([held, comps])
        cov = cov[:, np.ptp(cov, axis=0) > 1e-12] if cov.shape[1] else cov
        if not age_identifiable(ages, cov):
            print(f"ipf_shield: {series} / {label} / {k}: age not identifiable; skipped", file=sys.stderr)
            continue
        raw, plan = gap_plan(x, ages, cov, island, sets)
        draws = gap_draws(x, ages, cov, sets, plan, n_boot, rng)
        for (m, g), v in raw.items():
            if g not in REPORTED:
                continue
            store[(series, label, k, m, g)] = (v, draws[(m, g)], plan["sd"][m])
            lo, hi = interval(draws[(m, g)])
            sd = plan["sd"][m]
            rows.append(
                {
                    "series": series,
                    "group": label,
                    "donors": int(ages.size),
                    "cpgs": int(x.shape[1]),
                    "components": k,
                    "metric": m,
                    "set": g,
                    "gap_sd": v / sd,
                    "ci_low": lo / sd,
                    "ci_high": hi / sd,
                    "gap_raw": v,
                    "raw_ci_low": lo,
                    "raw_ci_high": hi,
                    "slope_sd": sd,
                    "resamples": int(np.isfinite(draws[(m, g)]).sum()),
                }
            )
        print(f"ipf_shield: gaps {series} / {label} / {k} components done", file=sys.stderr, flush=True)
    return rows


def _contrast_row(where, ref_k, scored_against, dname, k, g, measure, v, case, mask, nuisance) -> dict:
    m = mask & np.isfinite(v)
    r = contrast(v[m], case[m], nuisance[m])
    sd = float(np.std(v[m & ~case], ddof=1))
    return {
        "series": SERIES,
        "scored_against": scored_against,
        "centres": where,
        "reference_components": ref_k,
        "covariates": dname,
        "array_components": k,
        "set": g,
        "measure": measure,
        "controls": int((m & ~case).sum()),
        "cases": int((m & case).sum()),
        "ipf_mean": float(np.mean(v[m & case])),
        "control_mean": float(np.mean(v[m & ~case])),
        **r,
        "effect_per_control_sd": r["effect"] / sd if sd > 0 else float("nan"),
    }


def run(ctx: Context) -> list[Path]:
    n_boot = N_BOOT[str(ctx.scale.name)]
    rng = ctx.rng(197_500)
    features, _, membership = _features(ctx.paths, ctx.rng(120_000))
    annotation = AnnotationLayout(ctx.paths)
    probes = pl.read_parquet(annotation.probes_450k).filter(~pl.col("chr").is_in(["X", "Y"]))
    autosomal = set(probes["cpg"].to_list())
    scored = set(features)  # set CpGs and the matched background: never used to build components
    contrasts, gaps, comp_rows = [], [], []
    store: dict = {}

    loaded = _load(ctx, SERIES, {"lung": {"tissue": "lung", "dx": [CONTROL, CASE]}})
    if loaded is None:
        print("ipf_shield: GSE175458 is not rebuilt; nothing run", file=sys.stderr)
        return []
    _, groups, betas, chip_of = loaded
    s = groups["lung"].filter(pl.col("sample").is_in(betas.columns)).drop_nulls("age").sort("age", "sample")
    samples = s["sample"].to_list()
    case = (s["dx"] == CASE).to_numpy()
    ages = s["age"].to_numpy().astype(float)
    centre = s["center"].cast(pl.String).fill_null("NA").to_numpy()
    chips = np.array([str(chip_of.get(v) or "NA") for v in samples])
    held = _held(s, ["center"])
    block = _variable_block(betas, samples, ~case, scored, autosomal)
    x, feats = complete_matrix(betas, features, samples)
    island = _islands(feats, probes)
    sets = _sets(feats, membership)
    print(f"ipf_shield: {s.height} lungs ({int(case.sum())} IPF), {len(feats)} CpGs", file=sys.stderr, flush=True)

    # ---- (a) and (b): person-level scores, IPF minus control
    pcs = {k: array_components(block, k) for k in ARRAY_COMPONENTS}
    for k in ARRAY_COMPONENTS[1:]:
        comp_rows.append(
            {
                "series": SERIES,
                "use": "person contrast (all arrays; CpGs chosen among controls)",
                "components": k,
                "r2_ipf_on_components": r2_on(case.astype(float), pcs[k]),
                "r2_age_on_components": r2_on(ages, pcs[k]),
            }
        )
    everyone = np.ones(case.size, bool)
    shared = np.isin(centre, SHARED_CENTRES)
    base = np.column_stack([ages, held])
    designs = {
        ("all centres", "age, sex, centre", 0): (everyone, base),
        ("all centres", "age, sex, centre, chip", 0): (everyone, np.column_stack([base, dummies(chips)])),
        ("shared centres", "age, sex, centre", 0): (shared, base),
        ("shared centres", "age, sex, centre + 5 array components", 5): (shared, np.column_stack([base, pcs[5]])),
    }
    for k in ARRAY_COMPONENTS[1:]:
        designs[("all centres", f"age, sex, centre + {k} array components", k)] = (
            everyone,
            np.column_stack([base, pcs[k]]),
        )
    for ref_k in REF_COMPONENTS:
        vs_controls = scores_vs_controls(x, ~case, island, sets, components=ref_k)
        within = {}
        for grp in (case, ~case):  # each group scored leave-one-out against its own members
            part = scores_vs_controls(x[grp], np.ones(int(grp.sum()), bool), island, sets, components=ref_k)
            for key, v in part.items():
                within.setdefault(key, np.full(case.size, np.nan))[grp] = v
        for (where, dname, k), (mask, nuisance) in designs.items():
            for g in REPORTED:
                for measure in MEASURES:
                    contrasts.append(
                        _contrast_row(
                            where,
                            ref_k,
                            "controls",
                            dname,
                            k,
                            g,
                            measure,
                            vs_controls[f"{measure}_{g}"],
                            case,
                            mask,
                            nuisance,
                        )
                    )
                for measure in WITHIN_MEASURES:
                    contrasts.append(
                        _contrast_row(
                            where,
                            ref_k,
                            "own group",
                            dname,
                            k,
                            g,
                            measure,
                            within[f"{measure}_{g}"],
                            case,
                            mask,
                            nuisance,
                        )
                    )
        # does S grow with age faster in IPF? (age x IPF interaction beside age, IPF, sex, centre)
        for g in REPORTED:
            inter = (ages - ages.mean()) * case
            contrasts.append(
                {
                    "series": SERIES,
                    "scored_against": "controls",
                    "centres": "all centres",
                    "reference_components": ref_k,
                    "covariates": "age x IPF interaction (age, IPF, sex, centre)",
                    "array_components": 0,
                    "set": g,
                    "measure": "S per year, IPF minus control",
                    "controls": int((~case).sum()),
                    "cases": int(case.sum()),
                    "ipf_mean": float("nan"),
                    "control_mean": float("nan"),
                    **contrast(vs_controls[f"S_{g}"], inter, np.column_stack([case, ages, held])),
                    "effect_per_control_sd": float("nan"),
                }
            )
        print(f"ipf_shield: person scores, {ref_k} reference components done", file=sys.stderr, flush=True)

    # ---- (c): age-slope gaps per group, with array components held
    lo_age, hi_age = float(ages[case].min()), float(ages[case].max())
    matched = ~case & (ages >= lo_age) & (ages <= hi_age)
    for label, mask in ((CONTROL_LABEL, ~case), (CASE_LABEL, case), (MATCHED_LABEL, matched)):
        sub = s.filter(pl.Series(mask))
        gx, gfeats = complete_matrix(betas, features, sub["sample"].to_list())
        gaps += _group_gap_rows(
            SERIES,
            label,
            gx,
            ages[mask],
            _held(sub, ["center"]),
            block[mask],
            _islands(gfeats, probes),
            _sets(gfeats, membership),
            n_boot,
            rng,
            store,
            comp_rows,
        )
    del x, betas
    for name in REPLICATION:
        loaded = _load(ctx, name)
        if loaded is None:
            continue
        rspec, rgroups, rbetas, _ = loaded
        for label, rs in rgroups.items():
            rs = rs.filter(pl.col("sample").is_in(rbetas.columns)).drop_nulls("age").sort("age", "sample")
            rsamples = rs["sample"].to_list()
            rx, rfeats = complete_matrix(rbetas, features, rsamples)
            rblock = _variable_block(rbetas, rsamples, np.ones(len(rsamples), bool), scored, autosomal)
            gaps += _group_gap_rows(
                name,
                label,
                rx,
                rs["age"].to_numpy().astype(float),
                _held(rs, rspec.get("hold", [])),
                rblock,
                _islands(rfeats, probes),
                _sets(rfeats, membership),
                n_boot,
                rng,
                store,
                comp_rows,
            )

    differences = []
    for control_label in (CONTROL_LABEL, MATCHED_LABEL):
        for k in ARRAY_COMPONENTS:
            for m in GAP_METRICS:
                for g in REPORTED:
                    key_c = (SERIES, control_label, k, m, g)
                    key_d = (SERIES, CASE_LABEL, k, m, g)
                    if key_c not in store or key_d not in store:
                        continue
                    (vc, dc, sdc), (vd, dd, sdd) = store[key_c], store[key_d]
                    lo, hi = interval(dd / sdd - dc / sdc)
                    rlo, rhi = interval(dd - dc)
                    differences.append(
                        {
                            "control_group": control_label,
                            "components": k,
                            "metric": m,
                            "set": g,
                            "ipf_gap_sd": vd / sdd,
                            "control_gap_sd": vc / sdc,
                            "ipf_minus_control_sd": vd / sdd - vc / sdc,
                            "ci_low": lo,
                            "ci_high": hi,
                            "ipf_gap_in_control_sd": vd / sdc,
                            "ipf_minus_control_raw": vd - vc,
                            "raw_ci_low": rlo,
                            "raw_ci_high": rhi,
                            "ipf_slope_sd": sdd,
                            "control_slope_sd": sdc,
                        }
                    )
    out = ctx.out_dir("ipf_shield")
    for table, rows in (
        ("contrasts", contrasts),
        ("gaps", gaps),
        ("gap_differences", differences),
        ("components", comp_rows),
    ):
        if rows:
            write_table(pl.DataFrame(rows), out / table)
    return []
