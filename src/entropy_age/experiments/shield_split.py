"""Theory test 1: the per-person shield share F split into its numerator and its denominator (theory/README.md).

Per person, ``F = P / B = (A - B) / B``: ``A`` is the housekeeping (or core-essential) promoter CpGs' own
stratum-weighted deviation from the reference, ``B`` the same for their look-alikes and ``P = A - B`` the matched
gap. F is more negative when the shield is stronger; A and B are higher with more drift. Theory T6 reads F's
person-level links (more deaths in SJLIFE with a stronger shield, mitotic clocks calling people with a stronger
shield older) as B's alone. T2 and T3 predict that the numerator is lower in people with more divisions at a given
B; T1 that neither death nor division history moves the numerator. At a given B, A and P carry the same
information (``P = A - B``), so "the numerator at fixed B" is one number whichever of the two is named.

**SJLIFE** (GSE314261, ``sjlife_deaths``' cohort, first draws, deposited betas or the R SeSAMe rebuild under
``ENTROPY_AGE_BETAS=sesame``): the drift CpGs, reference and covariates of ``sjlife_deaths`` with one change: every
CpG a mitotic clock reads (``mitotic_clocks.cpgs``, EpiTOC1's included) is kept out of A and B, as ``clock_drift``
does, since 91 of epiTOC2's 163 CpGs are in the matched background. epiTOC2 (``mitotic_clocks.score``, its 90 %
coverage rule) is scored on the same betas before any median fill; where it fails that rule (the deposited table
measures 141 of its 163 CpGs, 83 % of its weight) no epiTOC2 row is written and ``coverage`` says why. DunedinPACE
and the adjustments' mean beta (over ``sjlife_deaths``' own CpGs) as in ``sjlife_deaths``.

- ``death``: logistic models of having died by the data freeze among survivors (all deaths), each measure centred
  within its array chip and scaled to SD 1, age, sex, the four exposures and diagnosis held (``joint_rows``'
  design): A, B, P and F alone; A and B together; A, B and DunedinPACE together; and each also with mean beta and
  11 blood-cell fractions held (``adjusted``). One row per term, odds ratio per SD (above 1: more deaths).
- ``epitoc2``: partial correlations with epiTOC2 over everyone scored (survivors and controls), age, sex, survivor
  status and chip held (``adjusted`` adds mean beta and the cell fractions): A, B, P and F each, A at a given B and
  B at a given A. Above 0: a higher value goes with more estimated stem-cell divisions.
- ``b_checks``: where B's link to death comes from, per set: B alone and beside DunedinPACE and beside PhenoAge
  (accelerations; GrimAge has no local coefficients), with no adjustment, cell fractions only, mean beta only and
  both, the chip once centred as above and once conditioned on (``clogit``: conditional logistic regression with the
  chip as stratum, which holds each chip's own death rate); then B alone within each treatment group (alkylating
  agents, anthracyclines, chest and brain radiation, exposed and not), chip centred, unadjusted and adjusted.
- ``exposures``: among survivors, each exposure's partial correlation with A at a given B and with B, age, sex,
  chip and the other exposures held.

**EPIC-Italy** (GSE51032, rebuilt arrays only, so only under ``ENTROPY_AGE_BETAS=sesame``): A and B rescored with
``incident_cancer``'s leave-one-out reference on the same drift CpGs less the mitotic clocks' CpGs, epiTOC2 from the
clock track (``data/interim/clocks/GSE51032_cpgs_unmasked.parquet``, the betas ``clock_drift`` scores clocks on),
and the ``epitoc2`` rows with age, sex and chip held (``adjusted``: mean beta and cell fractions). Without the
clock track the cohort is skipped with a printed reason.

``entropy-age figures shield_split`` (a Slurm job: it streams SJLIFE's 28 GB table). Writes ``death``,
``epitoc2``, ``exposures`` and ``coverage`` (epiTOC2's coverage per cohort), small tracked CSVs, and the per-person
parts (parquet only, never committed).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl
from scipy import optimize, stats

from entropy_age.data import reprocessed
from entropy_age.data.clocks import ClockLayout, read_clock
from entropy_age.experiments import mitotic_clocks
from entropy_age.experiments.common import Context, dummies, max_missing, write_table
from entropy_age.experiments.incident_cancer import _group_means, logit
from entropy_age.experiments.per_person import _islands, _sets
from entropy_age.experiments.shield_clocks import linear_score, residual
from entropy_age.experiments.sjlife_deaths import (
    CLOCKS_USED as SJLIFE_CLOCKS,
)
from entropy_age.experiments.sjlife_deaths import (
    EXPOSURES,
    GSE,
    MAX_MISSING,
    TABLE,
    fill_missing,
    first_draws,
    read_people,
    rebuilt_rows,
    reference_scores,
    stream_header,
    stream_rows,
)
from entropy_age.experiments.stochastic_component import EPIDISH, deconvolve
from entropy_age.experiments.syndromes import matrix_path
from entropy_age.experiments.tissue_contrast import _features

GROUPS = ("housekeeping", "core_essential")
CLOCK = "epiTOC2"
BESIDE = "DunedinPACE"
SECOND = "PhenoAge"  # the other mortality clock scored on SJLIFE (GrimAge has no local coefficients)
EPIC_ITALY = "GSE51032"
EPIC_ITALY_CLOCK_TRACK = Path("clocks/GSE51032_cpgs_unmasked.parquet")  # under the interim folder


def parts(p: np.ndarray, b: np.ndarray) -> dict[str, np.ndarray]:
    """``A`` (the set's own deviation), ``B``, ``P = A - B`` and ``F = P / B`` from the matched gap and background.
    Raises when a B is not a positive finite number (F would be undefined, and one infinite F would blank a whole
    chip-scaled vector)."""
    bad = ~(np.isfinite(b) & (b > 0)) | ~np.isfinite(p)
    if bad.any():
        raise ValueError(f"{int(bad.sum())} people with B not positive and finite, or P not finite")
    return {"A": p + b, "B": b, "P": p, "F": p / b}


def chip_scaled(v: np.ndarray, chip: np.ndarray | None) -> np.ndarray:
    """``v`` scaled to SD 1, centred within its chip and scaled again (``joint_rows``' scaling)."""
    z = (v - v.mean()) / v.std(ddof=1)
    if chip is not None:
        z = z - _group_means(z, chip)
        z = z / z.std(ddof=1)
    return z


def _chip(people: pl.DataFrame) -> np.ndarray | None:
    if "chip" in people.columns:
        return people["chip"].cast(pl.String).to_numpy()
    if "barcode" in people.columns:
        return people["barcode"].str.split("_").list.first().to_numpy()
    return None


def death_models(people: pl.DataFrame, terms: dict[str, np.ndarray], extra: np.ndarray | None = None) -> list[dict]:
    """One logistic model of death among survivors (all deaths) with every term of ``terms`` in it, each centred within
    its chip and scaled to SD 1; age, sex, exposures and diagnosis held, and ``extra`` (people x covariates) when
    given. One row per term: odds ratio per SD, interval, p."""
    survivor = people["survivor"].to_numpy().astype(bool)
    y = people["age_at_death"].is_not_null().to_numpy()[survivor].astype(float)
    chip = _chip(people)
    diag = dummies(people["diagnosis"].to_numpy()[survivor])
    held = [
        people["age"].to_numpy()[survivor],
        people["female"].to_numpy().astype(float)[survivor],
        *(people[e].to_numpy()[survivor] for e in EXPOSURES if e in people.columns),
        diag[:, diag.std(axis=0) > 0],
    ]
    if extra is not None:
        e = extra[survivor]
        held.append(e[:, e.std(axis=0) > 0])
    names = list(terms)
    design = np.column_stack([np.ones(len(y)), *(chip_scaled(terms[n], chip)[survivor] for n in names), *held])
    beta, se = logit(y, design)
    model = " + ".join(names)
    return [
        {
            "model": model,
            "adjusted": extra is not None,
            "term": name,
            "deaths": int(y.sum()),
            "alive": int((1 - y).sum()),
            "odds_ratio": float(np.exp(beta[i])),
            "low": float(np.exp(beta[i] - 1.96 * se[i])),
            "high": float(np.exp(beta[i] + 1.96 * se[i])),
            "p": float(2 * stats.norm.sf(abs(beta[i] / se[i]))),
        }
        for i, name in enumerate(names, start=1)
    ]


def _sym_poly(w: np.ndarray, d: int) -> np.ndarray:
    """Elementary symmetric polynomials e_0..e_d of each row of ``w`` (groups x members)."""
    e = np.zeros((w.shape[0], d + 1))
    e[:, 0] = 1.0
    for j in range(w.shape[1]):
        e[:, 1:] = e[:, 1:] + w[:, j : j + 1] * e[:, :-1]
    return e


MIN_DEATHS = 20  # fewer deaths in a fit and it is not made (as ``death_rows``)


def informative(y: np.ndarray, strata: np.ndarray) -> np.ndarray:
    """Mask of people in strata holding both outcomes (the only ones a conditional likelihood reads)."""
    out = np.zeros(y.size, dtype=bool)
    for g in np.unique(strata):
        idx = strata == g
        d = y[idx].sum()
        out[idx] = 0 < d < idx.sum()
    return out


def separable(column: np.ndarray, y: np.ndarray) -> bool:
    """A binary covariate whose deaths, or whose survivors, all sit on one value: its coefficient has no finite
    estimate. A covariate with more than two values is never flagged here."""
    values = np.unique(column)
    if values.size > 2:
        return False
    if values.size < 2:
        return True
    hi = column == values[1]
    return not (((y == 1) & hi).any() and ((y == 1) & ~hi).any() and ((y == 0) & hi).any() and ((y == 0) & ~hi).any())


def conditionally_separable(column: np.ndarray, y: np.ndarray, strata: np.ndarray) -> bool:
    """A covariate with no finite conditional estimate: in every stratum with both outcomes the cases already hold
    the largest (or every one the smallest) sum of its values the stratum allows, or it is constant within each."""
    at_max = at_min = constant = True
    for g in np.unique(strata):
        idx = strata == g
        d = int(y[idx].sum())
        if not 0 < d < idx.sum():
            continue
        values = np.sort(column[idx])
        observed = column[idx][y[idx] == 1].sum()
        lo, hi = values[:d].sum(), values[-d:].sum()
        if hi - lo > 1e-12 * max(1.0, float(np.abs(values).max())):
            constant = False
            tol = 1e-9 * (hi - lo)  # relative to the stratum's own range, so a shift of the column changes nothing
            at_max &= bool(abs(observed - hi) <= tol)
            at_min &= bool(abs(observed - lo) <= tol)
    return constant or at_max or at_min


def clogit(y: np.ndarray, x: np.ndarray, strata: np.ndarray) -> tuple[np.ndarray, np.ndarray, int, bool]:
    """Conditional logistic regression with one stratum per value of ``strata`` (no intercept: each stratum's own
    baseline is conditioned away, so a chip's death rate cannot enter). Coefficients, SEs (inverse of the numerical
    Hessian of the exact log-likelihood), the number of people in strata with both outcomes (the others carry no
    information) and whether the optimiser converged. Raises when no stratum has both outcomes."""
    groups: dict[tuple[int, int], tuple[list, list]] = {}
    for g in np.unique(strata):
        idx = np.flatnonzero(strata == g)
        d = int(y[idx].sum())
        if 0 < d < idx.size:
            xs, cases = groups.setdefault((idx.size, d), ([], []))
            xs.append(x[idx])
            cases.append(x[idx][y[idx] == 1].sum(axis=0))
    if not groups:
        raise ValueError("no stratum holds both outcomes")
    blocks = [(np.array(xs), np.array(cases), d) for (_, d), (xs, cases) in groups.items()]
    used = sum(b[0].shape[0] * b[0].shape[1] for b in blocks)

    def nll_grad(beta: np.ndarray) -> tuple[float, np.ndarray]:
        ll, grad = 0.0, np.zeros_like(beta)
        for xs, cases, d in blocks:
            eta = xs @ beta  # groups x members
            m = eta.max(axis=1, keepdims=True)
            w = np.exp(eta - m)
            e = _sym_poly(w, d)
            if not (e[:, d] > 0).all():  # underflow at extreme logits: no usable likelihood at this beta
                return np.inf, np.full_like(beta, np.nan)
            ll += float((cases @ beta).sum() - (np.log(e[:, d]) + d * m[:, 0]).sum())
            # P(member i among the cases) = w_i e_{d-1}(w without i) / e_d(w)
            prob = np.zeros_like(w)
            for i in range(w.shape[1]):
                rest = _sym_poly(np.delete(w, i, axis=1), d - 1)[:, d - 1]
                prob[:, i] = w[:, i] * rest / e[:, d]
            grad += cases.sum(axis=0) - np.einsum("gi,gip->p", prob, xs)
        return -ll, -grad

    fit = optimize.minimize(nll_grad, np.zeros(x.shape[1]), jac=True, method="BFGS", options={"gtol": 1e-7})
    beta, h = fit.x, 1e-4
    hess = np.zeros((beta.size, beta.size))
    for j in range(beta.size):
        step = np.zeros_like(beta)
        step[j] = h
        hess[:, j] = (nll_grad(beta + step)[1] - nll_grad(beta - step)[1]) / (2 * h)
    hess = (hess + hess.T) / 2
    if not np.isfinite(hess).all():  # a probe met an underflowed likelihood: no usable curvature
        return beta, np.full_like(beta, np.nan), used, False
    # converged: the score is near zero at the estimate (BFGS may stop on precision loss at an optimum), the
    # curvature is positive definite (a flat or separating direction is not) and no coefficient runs off
    small = bool(np.abs(nll_grad(beta)[1]).max() < 1e-3 * max(1.0, used / 1000))
    eig = np.linalg.eigvalsh(hess)
    definite = bool(eig.min() > 1e-8 * max(1.0, eig.max()))
    se = np.sqrt(np.diag(np.linalg.pinv(hess)))
    ok = small and definite and np.isfinite(se).all() and (se > 0).all() and np.abs(beta).max() < 15
    return beta, se, used, bool(ok)


def death_fit(
    people: pl.DataFrame,
    terms: dict[str, np.ndarray],
    extra: np.ndarray | None = None,
    *,
    chip_mode: str = "centred",
    subset: np.ndarray | None = None,
) -> list[dict]:
    """``death_models`` with two choices: ``chip_mode`` ``centred`` (each term centred within its chip, as
    ``joint_rows``) or ``conditional`` (conditional logistic regression with the chip as stratum, so a chip's own
    death rate is held whatever the terms do), and ``subset`` (a mask over ``people``, within survivors). In both
    modes a term is scaled by the SD of its within-chip deviations over everyone, so the odds ratios of the two modes
    are per the same unit. Covariates constant among the people a fit reads are dropped, and so are binary ones that
    separate deaths (no finite estimate), counted in ``dropped``. A fit with under ``MIN_DEATHS`` deaths is not made
    (no rows); ``converged`` says whether the fit converged with finite standard errors."""
    keep = people["survivor"].to_numpy().astype(bool)
    if subset is not None:
        keep = keep & subset
    y = people["age_at_death"].is_not_null().to_numpy()[keep].astype(float)
    chip = _chip(people)
    if chip_mode not in ("centred", "conditional") or (chip_mode == "conditional" and chip is None):
        raise ValueError(f"chip_mode {chip_mode!r} needs a chip per person")
    diag = dummies(people["diagnosis"].to_numpy()[keep])
    held = np.column_stack(
        [
            people["age"].to_numpy()[keep],
            people["female"].to_numpy().astype(float)[keep],
            *(people[e].to_numpy()[keep] for e in EXPOSURES if e in people.columns),
            diag,
            *([] if extra is None else [extra[keep]]),
        ]
    )
    names = list(terms)
    reads = np.ones(y.size, dtype=bool) if chip_mode == "centred" else informative(y, chip[keep])
    if y[reads].sum() < MIN_DEATHS or (1 - y[reads]).sum() < MIN_DEATHS:  # deaths the likelihood actually reads
        return []
    spread = held[reads].std(axis=0)
    usable = spread > 1e-9 * (np.abs(held[reads]).mean(axis=0) + 1e-12)
    usable &= np.array([not separable(held[reads, j], y[reads]) for j in range(held.shape[1])])
    if chip_mode == "conditional":
        strata = chip[keep][reads]
        usable &= np.array(
            [not conditionally_separable(held[reads, j], y[reads], strata) for j in range(held.shape[1])]
        )
    dropped = int((~usable).sum())
    held = held[:, usable]
    for n in names:
        centred = terms[n] - (_group_means(terms[n], chip) if chip is not None else terms[n].mean())
        if not centred.std() > 1e-9 * max(terms[n].std(), np.abs(terms[n]).max(), 1e-300):
            raise ValueError(f"{n} does not vary within chips; it has no within-chip unit")
    z = [chip_scaled(terms[n], chip)[keep] for n in names]  # per SD of within-chip deviation in both modes
    held = (held - held.mean(axis=0)) / held.std(axis=0)  # SD units, so the run-off rule below means one thing
    if chip_mode == "centred":
        design = np.column_stack([np.ones(len(y)), *z, held])
        beta, se = logit(y, design)
        finite = np.isfinite(se).all() and (se > 0).all() and np.isfinite(beta).all()
        full = np.linalg.matrix_rank(design) == design.shape[1]  # an unidentified coefficient is no result
        first, used = 1, int(len(y))
        converged = bool(finite and full and np.abs(beta[1:]).max() < 15)
    else:
        x = np.column_stack([*z, held])
        beta, se, used, converged = clogit(y, x, chip[keep])
        reads_x = x[informative(y, chip[keep])]
        full = np.linalg.matrix_rank(reads_x - reads_x.mean(axis=0)) == x.shape[1]
        strata = chip[keep][informative(y, chip[keep])]
        y_reads = y[informative(y, chip[keep])]
        free = not any(conditionally_separable(zz[informative(y, chip[keep])], y_reads, strata) for zz in z)
        converged = bool(converged and full and free)
        first = 0
    return [
        {
            "model": " + ".join(names),
            "term": name,
            "chip": chip_mode,
            "deaths": int(y.sum()),
            "alive": int((1 - y).sum()),
            "informative": used,
            "dropped": dropped,
            "converged": converged,
            "odds_ratio": float(np.exp(beta[first + i])),
            "low": float(np.exp(beta[first + i] - 1.96 * se[first + i])),
            "high": float(np.exp(beta[first + i] + 1.96 * se[first + i])),
            "p": float(2 * stats.norm.sf(abs(beta[first + i] / se[first + i]))),
        }
        for i, name in enumerate(names)
    ]


#: the adjustments of ``b_checks``: which columns of ``extra`` (mean beta first, then the cell fractions) enter
ADJUSTMENTS = {"none": None, "cells": slice(1, None), "mean beta": slice(0, 1), "cells and mean beta": slice(0, None)}
#: treatment groups of ``b_checks``: the exposure column and its plain name (exposed means a value above 0)
GROUPS_TREATED = {
    "treatment_alkylating_classic_5": "alkylating agents",
    "treatment_anthracyclines_5": "anthracyclines",
    "treatment_potential_chest_5": "chest radiation",
    "treatment_potential_brain_5": "brain radiation",
}


def b_checks(people: pl.DataFrame, b: np.ndarray, extra: np.ndarray, clocks: dict[str, np.ndarray]) -> list[dict]:
    """Where B's link to death comes from: every adjustment of ``ADJUSTMENTS`` with the chip centred and conditioned
    on, B alone and beside each clock of ``clocks``; then B alone within each treatment group of ``GROUPS_TREATED``
    (exposed and not), chip centred, with no adjustment and with cells and mean beta. When ``people`` carries
    ``source``, the first block is repeated on blood draws alone (``group`` ``blood draws only``): a person whose first
    draw is not blood is left out, with no later draw put in its place, and B keeps the reference fitted on all."""
    rows = []
    subsets = {"all survivors": None}
    if "source" in people.columns:
        subsets["blood draws only"] = (people["source"] == "blood").to_numpy()
    for group, mask in subsets.items():
        for label, cols in ADJUSTMENTS.items():
            e = None if cols is None else extra[:, cols]
            for chip_mode in ("centred", "conditional"):
                for beside in (None, *clocks):
                    terms = {"B": b} | ({} if beside is None else {beside: clocks[beside]})
                    for r in death_fit(people, terms, e, chip_mode=chip_mode, subset=mask):
                        rows.append({"adjustment": label, "group": group, **r})
    for column, name in GROUPS_TREATED.items():
        if column not in people.columns:
            continue
        exposed = people[column].to_numpy() > 0
        for label in ("none", "cells and mean beta"):
            cols = ADJUSTMENTS[label]
            e = None if cols is None else extra[:, cols]
            for flag, mask in ((f"{name}: yes", exposed), (f"{name}: no", ~exposed)):
                for r in death_fit(people, {"B": b}, e, subset=mask):
                    rows.append({"adjustment": label, "group": flag, **r})
    return rows


def partial(a: np.ndarray, b: np.ndarray, design: np.ndarray) -> dict:
    """Correlation of ``a`` and ``b`` after both are residualised on ``design`` (which carries its intercept): r,
    a Fisher 95 % interval, two-sided p, n and the residual degrees of freedom."""
    ra, rb = residual(a, design), residual(b, design)
    n, k = a.size, int(np.linalg.matrix_rank(design))
    df = n - k - 1
    if df < 10:
        raise ValueError(f"{df} residual degrees of freedom; at least 10 needed")
    r = float(np.corrcoef(ra, rb)[0, 1])
    t = r * np.sqrt(df / max(1e-12, 1 - r**2))
    half = 1.96 / np.sqrt(max(1, df - 2))
    z = np.arctanh(np.clip(r, -0.999999, 0.999999))
    return {
        "r": r,
        "low": float(np.tanh(z - half)),
        "high": float(np.tanh(z + half)),
        "p": float(2 * stats.t.sf(abs(t), df)),
        "n": int(n),
        "df": int(df),
    }


def clock_links(clock: np.ndarray, split: dict[str, np.ndarray], design: np.ndarray) -> list[dict]:
    """The clock's partial correlation with each part (``design`` held), then with A at a given B and B at a given A.
    Rows with a non-finite clock or part are left out (counted in ``n``)."""
    ok = np.isfinite(clock) & np.all([np.isfinite(v) for v in split.values()], axis=0)
    d = design[ok]
    rows = [{"term": name, "given": "", **partial(clock[ok], v[ok], d)} for name, v in split.items()]
    for name, other in (("A", "B"), ("B", "A")):
        rows.append(
            {
                "term": name,
                "given": other,
                **partial(clock[ok], split[name][ok], np.column_stack([d, split[other][ok]])),
            }
        )
    return rows


def exposure_links(people: pl.DataFrame, split: dict[str, np.ndarray], design: np.ndarray) -> list[dict]:
    """Among survivors, each exposure's partial correlation with A at a given B and with B, ``design`` (rows of
    ``people``) and the other exposures held."""
    survivor = people["survivor"].to_numpy().astype(bool)
    present = [e for e in EXPOSURES if e in people.columns]
    rows = []
    for e in present:
        others = [people[o].to_numpy()[survivor] for o in present if o != e]
        d = np.column_stack([design[survivor], *others])
        x = people[e].to_numpy()[survivor]
        rows.append(
            {
                "exposure": e,
                "term": "A",
                "given": "B",
                **partial(split["A"][survivor], x, np.column_stack([d, split["B"][survivor]])),
            }
        )
        rows.append({"exposure": e, "term": "B", "given": "", **partial(split["B"][survivor], x, d)})
    return rows


def _design(age: np.ndarray, female: np.ndarray, chip: np.ndarray | None, *more: np.ndarray) -> np.ndarray:
    cols = [np.ones(age.size), age, female.astype(float), *more]
    if chip is not None:
        cols.append(dummies(chip))
    return np.column_stack(cols)


def _epitoc2(betas: pl.DataFrame, samples: list[str], coef: dict[str, pl.DataFrame]) -> tuple[np.ndarray | None, dict]:
    """epiTOC2 per sample (NaN where an array measures under the coverage rule's share) and its coverage row; ``None``
    for the scores when the clock fails coverage on these arrays (the caller then writes no epiTOC2 rows and says
    so: unknown, never a null result)."""
    scores, cover = mitotic_clocks.score(betas, samples, coef)
    row = cover.filter(pl.col("clock") == CLOCK).row(0, named=True)
    if not row["passed"]:
        print(f"shield_split: {CLOCK} fails coverage here, not scored: {row}", file=sys.stderr, flush=True)
        return None, row
    s = dict(scores.filter(pl.col("clock") == CLOCK).select("sample", "prediction").iter_rows())
    return np.array([s.get(x, np.nan) for x in samples], dtype=float), row


# ----------------------------------------------------------------------------- SJLIFE
def _sjlife(ctx: Context, coef: dict[str, pl.DataFrame]) -> dict | None:
    matrix = matrix_path(ctx.paths, GSE)
    table = ctx.paths.input / "geo" / GSE / TABLE
    rebuilt = reprocessed.in_use()
    if rebuilt and not reprocessed.available(ctx.paths, GSE):
        print(f"shield_split: {GSE} has no rebuild; SJLIFE not run.", file=sys.stderr)
        return None
    if not matrix.exists() or not (rebuilt or table.exists()):
        print(f"shield_split: {matrix.name} or {TABLE} missing; SJLIFE not run.", file=sys.stderr)
        return None
    people = first_draws(read_people(matrix).drop_nulls("age"))
    from entropy_age.data.cohorts import _characteristics

    source = _characteristics(matrix).select("sample", "source")  # 8 arrays of the series are saliva
    people = people.join(source, on="sample", how="left", maintain_order="left")
    if people["source"].is_null().any():
        raise ValueError(f"shield_split: {people['source'].is_null().sum()} first draws without a source")
    features, probes, membership = _features(ctx.paths, ctx.rng(140_000))  # sjlife_deaths' stream: the same CpGs
    mitotic = mitotic_clocks.cpgs(coef)
    out_of_drift = sorted(set(features) & mitotic)
    features = [f for f in features if f not in mitotic]
    lay = ClockLayout(ctx.paths)
    if not lay.file(BESIDE).exists():
        raise FileNotFoundError(f"shield_split: no {BESIDE} coefficients at {lay.file(BESIDE)}")
    pace = read_clock(lay.file(BESIDE))
    import rdata

    reference = next(iter(rdata.read_rda(str(ctx.paths.input / EPIDISH)).values()))
    ref_cpgs = [str(c) for c in reference.coords["dim_0"].values]
    e2 = coef[CLOCK]["cpg"].to_list()
    # mean beta over sjlife_deaths' own CpGs (every drift CpG, its age clocks', EpiDISH's), so the adjusted models
    # hold the same covariate; the mitotic CpGs are read for that and for epiTOC2 but kept out of A and B
    age_clocks = {c: read_clock(lay.file(c)) for c in SJLIFE_CLOCKS if lay.file(c).exists()}
    mean_cpgs = set(features) | set(out_of_drift) | {c for w in age_clocks.values() for c in w["cpg"].to_list()}
    mean_cpgs |= set(ref_cpgs)
    wanted = sorted(mean_cpgs | set(pace["cpg"].to_list()) | set(e2))
    if rebuilt:
        cpgs, x_all, kept = rebuilt_rows(ctx.paths, set(wanted), people["sample"].to_list())
        people = people.filter(pl.col("sample").is_in(kept))
        limit = max_missing(MAX_MISSING)
    else:
        header = stream_header(table)
        people = people.filter(pl.col("barcode").is_in(header))
        cpgs, x_all = stream_rows(table, set(wanted), people["barcode"].to_list())
        limit = 0.0
    ids = people["sample"].to_list()
    col = {c: j for j, c in enumerate(cpgs)}
    have = [c for c in e2 if c in col]  # epiTOC2 on the betas before any fill (its own rule fills a gap)
    frame = pl.DataFrame(
        {"cpg": pl.Series(have, dtype=pl.String), **{s: x_all[i, [col[c] for c in have]] for i, s in enumerate(ids)}}
    )
    clock, cover = _epitoc2(frame, ids, coef)
    missing = np.isnan(x_all).mean(axis=0)
    mean_beta = np.nanmean(x_all[:, [col[c] for c in cpgs if c in mean_cpgs]], axis=1)
    if rebuilt:
        x_all, measured = fill_missing(x_all)
        cpgs = [c for c, m in zip(cpgs, measured, strict=True) if m]
        x_all, missing = x_all[:, measured], missing[measured]
        col = {c: j for j, c in enumerate(cpgs)}
    feats = [f for f in features if f in col]
    ok = missing[[col[f] for f in feats]] <= limit
    kept = [f for f, k in zip(feats, ok, strict=True) if k]
    x = x_all[:, [col[f] for f in kept]]
    scores = reference_scores(x, _islands(kept, probes), _sets(kept, membership))
    present = [c for c in pace["cpg"].to_list() if c in col]
    score, used = linear_score(x_all[:, [col[c] for c in present]], present, pace)
    age = people["age"].to_numpy()
    if not used or not np.isfinite(score).all():
        raise ValueError(f"shield_split: {BESIDE} not scored on SJLIFE")
    pace_acc = residual(score, np.column_stack([np.ones(age.size), age]))
    pheno = age_clocks.get(SECOND)
    if pheno is None:
        raise FileNotFoundError(f"shield_split: no {SECOND} coefficients")
    present = [c for c in pheno["cpg"].to_list() if c in col]
    score, used = linear_score(x_all[:, [col[c] for c in present]], present, pheno)
    if not used or not np.isfinite(score).all():
        raise ValueError(f"shield_split: {SECOND} not scored on SJLIFE")
    pheno_acc = residual(score, np.column_stack([np.ones(age.size), age]))
    keep_ref = [i for i, c in enumerate(ref_cpgs) if c in col]
    xr = x_all[:, [col[ref_cpgs[i]] for i in keep_ref]]
    xr = np.where(np.isnan(xr), np.nanmean(xr, axis=0), xr)
    fractions = deconvolve(xr, reference.values[keep_ref])
    extra = np.column_stack([mean_beta, fractions[:, :-1]])
    print(
        f"shield_split: SJLIFE {'rebuilt' if rebuilt else 'deposited'} betas, {people.height} first draws, "
        f"{people['age_at_death'].is_not_null().sum()} deaths, {len(kept)} drift CpGs "
        f"({len(out_of_drift)} mitotic-clock CpGs kept out), {CLOCK} on {cover['cpgs_used']} CpGs "
        f"(median weight share {cover['median_weight_share']:.3f}, passed {cover['passed']})",
        file=sys.stderr,
        flush=True,
    )
    return {
        "people": people,
        "scores": scores,
        "clock": clock,
        "coverage": cover,
        "pace": pace_acc,
        "pheno": pheno_acc,
        "extra": extra,
        "label": f"SJLIFE ({'rebuilt' if rebuilt else 'deposited'} betas)",
        "drift_cpgs": len(kept),
        "out_of_drift": len(out_of_drift),
    }


def sjlife_tables(s: dict) -> tuple[list[dict], list[dict], list[dict], list[dict]]:
    people, scores, extra = s["people"], s["scores"], s["extra"]
    chip = _chip(people)
    death, links, expo, checks = [], [], [], []
    for g in GROUPS:
        if f"P_{g}" not in scores:
            continue
        split = parts(scores[f"P_{g}"], scores[f"B_{g}"])
        models = [*({k: split[k]} for k in ("A", "B", "P", "F")), {"A": split["A"], "B": split["B"]}]
        models += [{"A": split["A"], "B": split["B"], BESIDE: s["pace"]}, {"F": split["F"], BESIDE: s["pace"]}]
        for adjusted in (None, extra):
            for m in models:
                death += [{"cohort": s["label"], "set": g, **r} for r in death_models(people, m, adjusted)]
        base = _design(people["age"].to_numpy(), people["female"].to_numpy(), chip, people["survivor"].to_numpy())
        for adjusted, design in ((False, base), (True, np.column_stack([base, extra]))):
            if s["clock"] is None:
                continue
            links += [
                {"cohort": s["label"], "set": g, "clock": CLOCK, "adjusted": adjusted, **r}
                for r in clock_links(s["clock"], split, design)
            ]
        base_s = _design(people["age"].to_numpy(), people["female"].to_numpy(), chip)
        expo += [{"cohort": s["label"], "set": g, **r} for r in exposure_links(people, split, base_s)]
        clocks = {BESIDE: s["pace"], SECOND: s["pheno"]}
        checks += [{"cohort": s["label"], "set": g, **r} for r in b_checks(people, split["B"], extra, clocks)]
    return death, links, expo, checks


# ----------------------------------------------------------------------------- EPIC-Italy
def _epic_italy(ctx: Context, coef: dict[str, pl.DataFrame], coverage: list[dict]) -> list[dict]:
    from entropy_age.experiments.health_states import loo_scores
    from entropy_age.experiments.incident_cancer import _adjustments, chips
    from entropy_age.experiments.incident_cancer import read_people as cancer_people
    from entropy_age.experiments.syndromes import read_betas, usable

    track = ctx.paths.interim / EPIC_ITALY_CLOCK_TRACK
    matrix = matrix_path(ctx.paths, EPIC_ITALY)
    if not reprocessed.in_use():
        print(
            "shield_split: EPIC-Italy runs on rebuilt arrays only (ENTROPY_AGE_BETAS=sesame); skipped.", file=sys.stderr
        )
        return []
    if not (track.exists() and matrix.exists()):
        print(f"shield_split: {track} or {matrix.name} missing; EPIC-Italy skipped.", file=sys.stderr)
        return []
    people = cancer_people(matrix).drop_nulls("age")
    people = people.filter(pl.col("sample").is_in(usable(matrix, people["sample"].to_list())))
    clock_samples = set(pl.read_parquet_schema(track).names()[1:])
    people = people.filter(pl.col("sample").is_in(sorted(clock_samples)))
    ids = people["sample"].to_list()
    features, probes, membership = _features(ctx.paths, ctx.rng(140_000))  # incident_cancer's stream
    mitotic = mitotic_clocks.cpgs(coef)
    features = [f for f in features if f not in mitotic]
    import rdata

    ref_cpgs = [
        str(c) for c in next(iter(rdata.read_rda(str(ctx.paths.input / EPIDISH)).values())).coords["dim_0"].values
    ]
    wanted = sorted(set(features) | set(ref_cpgs))
    x_all = read_betas(matrix, wanted, ids)
    col = {f: j for j, f in enumerate(wanted)}
    x = x_all[:, [col[f] for f in features]]
    ok = np.isnan(x).mean(axis=0) == 0
    kept = [f for f, k in zip(features, ok, strict=True) if k]
    scores = loo_scores(x[:, ok], _islands(kept, probes), _sets(kept, membership))
    betas = pl.scan_parquet(track).filter(pl.col("cpg").is_in(coef[CLOCK]["cpg"].implode())).select("cpg", *ids)
    clock, cover = _epitoc2(betas.collect(), ids, coef)
    coverage.append({"cohort": "EPIC-Italy (rebuilt arrays)", **cover})
    if clock is None:
        return []
    extra = _adjustments(ctx, matrix, people, x_all, wanted)
    chip_of = chips(matrix)
    chip = np.array([chip_of[s] for s in ids])
    print(
        f"shield_split: EPIC-Italy {len(ids)} people, {len(kept)} drift CpGs, {CLOCK} median weight share "
        f"{cover['median_weight_share']:.3f}",
        file=sys.stderr,
        flush=True,
    )
    base = _design(people["age"].to_numpy(), people["female"].to_numpy(), chip)
    rows = []
    for g in GROUPS:
        if f"P_{g}" not in scores:
            continue
        split = parts(scores[f"P_{g}"], scores[f"B_{g}"])
        for adjusted, design in ((False, base), (True, np.column_stack([base, extra]))):
            rows += [
                {"cohort": "EPIC-Italy (rebuilt arrays)", "set": g, "clock": CLOCK, "adjusted": adjusted, **r}
                for r in clock_links(clock, split, design)
            ]
    return rows


def run(ctx: Context) -> list[Path]:
    coef = mitotic_clocks.load(ctx.paths.root)
    if coef is None:
        raise FileNotFoundError(f"shield_split: no mitotic coefficients in {mitotic_clocks.DIR}")
    out = ctx.out_dir("shield_split")
    links: list[dict] = []
    coverage: list[dict] = []
    s = _sjlife(ctx, coef)
    if s is not None:
        coverage.append({"cohort": s["label"], **s["coverage"]})
        death, sj_links, expo, checks = sjlife_tables(s)
        links += sj_links
        write_table(pl.DataFrame(death), out / "death")
        write_table(pl.DataFrame(checks), out / "b_checks")
        write_table(pl.DataFrame(expo), out / "exposures")
        per = s["people"].select("sample", "age", "survivor", "age_at_death")
        cols = {f"{BESIDE} acceleration": s["pace"], f"{SECOND} acceleration": s["pheno"]}
        if s["clock"] is not None:
            cols[CLOCK] = s["clock"]
        for g in GROUPS:
            if f"P_{g}" in s["scores"]:
                cols |= {f"{k} {g}": v for k, v in parts(s["scores"][f"P_{g}"], s["scores"][f"B_{g}"]).items()}
        per.with_columns(**{k: pl.Series(v) for k, v in cols.items()}).write_parquet(out / "per_person.parquet")
    links += _epic_italy(ctx, coef, coverage)
    if coverage:
        write_table(pl.DataFrame(coverage), out / "coverage")
    (out / "epitoc2.csv").unlink(missing_ok=True)  # an earlier run's rows must not stand for this one's
    (out / "epitoc2.parquet").unlink(missing_ok=True)
    if links:
        write_table(pl.DataFrame(links), out / "epitoc2")
    return []
