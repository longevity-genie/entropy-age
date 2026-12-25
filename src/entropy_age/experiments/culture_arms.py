"""Theory test 12: drift per day and per doubling under Sturm's agents and the two series' oxygen arms.

T2 (replication-coupled restoration, ``theory/README.md``) says drift and the shield both accrue per division. Its
predictions for culture arms that change how fast cells divide:

1. **Agents.** An agent that slows division lowers drift per day in proportion and leaves drift per doubling, and the
   gap per doubling, unchanged; an arm that stops dividing stops drifting. If drift were made by time alone, drift per
   day would not follow the division rate and drift per doubling would rise as division slows.
2. **Oxygen.** Ambient (about 21 %) against 3 % oxygen raises look-alike drift per doubling and leaves the shield
   share unchanged.

Every number comes from the per-sample scores ``passaged_cells`` wrote, each against its experiment's earliest day
(experiment = one line in one sub-experiment): look-alike drift ``B`` (mean absolute deviation, scaled), the
set-minus-look-alike gap ``P`` (below 0 = the set drifts less), and their squared, noise-floor-free versions ``C`` and
``Q``. ``C`` grows linearly with time under a random walk, ``B`` more like its square root, so ``C`` and ``Q`` are the
signed sensitivity for every slope. Rebuilt arrays (R SeSAMe) are primary; the deposited betas on the same samples are
the check.

What is estimated:

- **Per arm** (sub-experiment x line x arm, at least ``MIN_SAMPLES`` samples): ordinary least squares slopes of
  doublings on days (the division rate), of each score on days (per 100 days) and, where the arm gains at least
  ``MIN_PD`` doublings, on doublings (per 10). The **share** is the gap per doubling over the look-alike drift per
  doubling (``P`` slope / ``B`` slope, and ``Q`` / ``C``): minus the fraction of look-alike drift the set lacks. It is
  left undefined where the look-alike slope is under ``MIN_T`` standard errors above zero.
- **Arrest within an experiment** (primary for "no drift without division"): contact-inhibited (Sturm) and
  mitomycin-arrested (Endicott) arms against the dividing arm of the same experiment and oxygen, on the days both
  cover; drift per day in the arrested arm as a fraction of the dividing arm's, beside the same fraction for the
  division rate. Under T2 the two fractions agree.
- **Agents, within an experiment**: among dividing arms, with one intercept per experiment so only arms sharing a
  reference are compared, the elasticity of drift per day on the division rate (T2: 1; time alone: 0; drift per
  doubling then has elasticity one less, so it is not reported separately) and, per halving of the rate, the change of
  ``C`` per doubling, of the gap per doubling and of the share (T2: 0 each). Every such contrast is an association:
  agents can act on methylation by other routes than growth. Fewer than ``MIN_UNITS`` experiments with two dividing
  arms leaves them undefined.
- **Agents, joint**: R89's sample-level fit (``culture_rates.joint_rates``, each score on doublings and days with one
  intercept per experiment) on the arms kept here; T2 puts the per-day term at 0.
- **Across all arms**, descriptive only (it mixes lines, references and windows): drift per day = c0 + c1 x rate.
- **Oxygen pairs**: arms of one experiment whose labels differ only in oxygen, fitted on the doublings (per-doubling
  measures) or days (per-day measures) both arms cover; ambient minus 3 %, summarised per agent.

"Unchanged" is called only when the interval sits within a margin fixed before the run: the share within +/-0.10, the
gap per doubling within +/-25 % of the dividing arms' mean gap per doubling. Intervals: lines (cell donors) resampled
with replacement for the across-arm and joint fits (nine Sturm lines, so leave-one-line-out ranges are given too);
samples resampled within each arm for the arrest and oxygen contrasts (time points are not independent cultures, so
those intervals are narrow at best).

Arms left out of the agent fits, chosen from what the agents are, after a first per-arm table had been looked at and
before any fit was run: 5-azacytidine (a DNMT inhibitor that removes methylation directly) and contact inhibition
followed by regrowth (two schedules in one arm). Both stay in the per-arm table. Endicott's TERT arms are kept out of
its agent fits (immortalisation, not an agent of growth rate).

``entropy-age figures culture_arms`` (after ``figures passage_pipelines``); a few minutes on one core.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl

from entropy_age import plots
from entropy_age.experiments.common import Context, write_table
from entropy_age.experiments.culture_rates import joint_rates

#: (series, source) -> the ``passaged_cells`` output folder with its ``sample_scores``; rebuilt first (primary).
SOURCES = {
    ("Sturm", "rebuilt"): "passaged_cells_sturm_sesame",
    ("Endicott", "rebuilt"): "passaged_cells_sesame",
    ("Sturm", "deposited"): "passaged_cells_sturm_deposited_subset",
    ("Endicott", "deposited"): "passaged_cells_deposited_subset",
}
GROUPS = ("housekeeping", "core_essential")
SCORES = ("B", "P", "C", "Q")
MIN_SAMPLES = 4  # an arm needs this many non-reference samples for a slope
MIN_PD = 5.0  # an arm gains at least this many doublings before a slope on doublings is taken
MIN_T = 2.0  # the look-alike slope per doubling must be this many SE above 0 before a share is taken
MIN_UNITS = 3  # within-experiment fits need this many experiments with two dividing arms
DIVIDING = 0.05  # doublings per day above which an arm counts as dividing (contact-inhibited arms sit near 0.005)
EXCLUDED = ("5-azacytidine", "Contact_Inhibition_Regrowth")  # see the module docstring
ARREST = ("Contact_Inhibition", "MMC")
LOW_OXYGEN = ("3%", "Low 3% O2")
SHARE_MARGIN = 0.10
GAP_MARGIN = 0.25
DRAWS = 2000


# ----------------------------------------------------------------------------- labels
def _parts(arm: str) -> dict[str, str]:
    if arm == "standard":
        return {}
    return dict(p.split("=", 1) for p in arm.split(", "))


def oxygen_of(arm: str) -> str:
    """``3%`` or ``ambient``; an oxygen value this module does not know is refused, never read as ambient."""
    value = _parts(arm).get("oxygen")
    if value is None:
        return "ambient"
    if value in LOW_OXYGEN:
        return "3%"
    raise ValueError(f"unknown oxygen value {value!r} in arm {arm!r}")


def agent_of(arm: str) -> str:
    return _parts(arm).get("agent", "control")


def without_oxygen(arm: str) -> str:
    """The arm label with its oxygen part removed: two arms that differ only in oxygen share it."""
    rest = [f"{k}={v}" for k, v in _parts(arm).items() if k != "oxygen"]
    return ", ".join(rest) or "standard"


# ----------------------------------------------------------------------------- per arm
def _fit(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """OLS slope and its standard error; NaN where the slope is not estimable."""
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if x.size < 3 or np.ptp(x) == 0:
        return float("nan"), float("nan")
    xc = x - x.mean()
    slope = float(xc @ (y - y.mean()) / (xc @ xc))
    resid = y - y.mean() - slope * xc
    return slope, float(np.sqrt(resid @ resid / (x.size - 2) / (xc @ xc)))


def arm_measures(sel: pl.DataFrame, group: str) -> dict[str, float]:
    """Slopes of one arm: division rate, each score per 100 days and per 10 doublings, and the two shares."""
    days, pd_ = sel["days"].to_numpy(), sel["doublings_gained"].to_numpy()
    spans_pd = np.ptp(pd_) >= MIN_PD
    nan = float("nan")
    out = {"rate_pd_per_day": _fit(days, pd_)[0]}
    per_pd = {}
    for s in SCORES:
        y = sel[f"{s}_{group}"].to_numpy()
        out[f"{s}_per_100_days"] = 100 * _fit(days, y)[0]
        per_pd[s] = _fit(pd_, y) if spans_pd else (nan, nan)
        out[f"{s}_per_10_pd"] = 10 * per_pd[s][0]
    for gap, drift in (("P", "B"), ("Q", "C")):
        b, se = per_pd[drift]
        strong = np.isfinite(b) and np.isfinite(se) and se > 0 and b > MIN_T * se
        out[f"share_{gap}{drift}"] = per_pd[gap][0] / b if strong else nan
    return out


def arm_table(scores: pl.DataFrame, group: str) -> pl.DataFrame:
    """One row per arm with at least ``MIN_SAMPLES`` samples over more than one day."""
    rows = []
    for (sub, donor, arm), sel in scores.group_by("subexperiment", "donor", "arm", maintain_order=True):
        if sel.height < MIN_SAMPLES or np.ptp(sel["days"].to_numpy()) == 0:
            continue
        agent = agent_of(arm)
        rows.append(
            {
                "subexperiment": sub,
                "donor": donor,
                "arm": arm,
                "agent": agent,
                "oxygen": oxygen_of(arm),
                "group": group,
                "samples": sel.height,
                "days_span": float(np.ptp(sel["days"].to_numpy())),
                "pd_span": float(np.ptp(sel["doublings_gained"].to_numpy())),
                "excluded": excluded(agent),
                **arm_measures(sel, group),
            }
        )
    return pl.DataFrame(rows)


# ----------------------------------------------------------------------------- agents across arms
def excluded(agent: str) -> bool:
    """The one exclusion rule of the agent fits (module docstring), shared by the arm table and the joint fit."""
    return any(agent.startswith(e) for e in EXCLUDED)


def _original(unit: str) -> str:
    """The experiment a bootstrap copy came from (copies carry ``#i``)."""
    return "|".join(part.split("#", 1)[0] for part in unit.split("|"))


def _within(units: np.ndarray, x: np.ndarray, y: np.ndarray) -> tuple[float, int, int]:
    """Slope of ``y`` on ``x`` with one intercept per unit; also how many distinct experiments and arms carry it.

    A bootstrap copy of an experiment counts once toward ``MIN_UNITS``: copies add weight, never identification."""
    ok = np.isfinite(x) & np.isfinite(y)
    units, x, y = units[ok], x[ok].astype(float), y[ok].astype(float)
    xs, ys = x.copy(), y.copy()
    carrying, arms = set(), 0
    for u in np.unique(units):
        m = units == u
        xs[m] -= xs[m].mean()
        ys[m] -= ys[m].mean()
        if m.sum() >= 2 and np.ptp(x[m]) > 0:
            carrying.add(_original(str(u)))
            arms += int(m.sum())
    den = xs @ xs
    if len(carrying) < MIN_UNITS or den <= 0:
        return float("nan"), len(carrying), arms
    return float(xs @ ys / den), len(carrying), arms


def rate_effects(arms: pl.DataFrame) -> dict[str, float]:
    """The agent summaries on one set of arms (see the module docstring)."""
    usable = arms.filter(~pl.col("excluded") & pl.col("rate_pd_per_day").is_finite())
    out: dict[str, float] = {"arms": float(usable.height)}
    rate = usable["rate_pd_per_day"].to_numpy()
    dividing = rate > DIVIDING
    out["median_dividing_rate"] = float(np.median(rate[dividing])) if dividing.any() else float("nan")
    for s in ("B", "C"):  # descriptive: drift per day = c0 + c1 * rate over every arm, arrested ones included
        y = usable[f"{s}_per_100_days"].to_numpy()
        ok = np.isfinite(y)
        slope, _ = _fit(rate[ok], y[ok])
        c0 = float(np.mean(y[ok]) - slope * np.mean(rate[ok])) if np.isfinite(slope) else float("nan")
        out[f"across_{s}_per_100_days_at_rate_0"] = c0
        out[f"across_{s}_per_10_pd_from_rate"] = slope / 10  # (per 100 days) per (PD per day) = per 100 PD
    div = usable.filter(pl.col("rate_pd_per_day") > DIVIDING)
    units = (div["subexperiment"] + "|" + div["donor"]).to_numpy()
    lr = np.log(div["rate_pd_per_day"].to_numpy())
    for s in ("C", "B"):  # C, linear in accumulated drift, is the test (T2: 1); B, concave, is descriptive
        per_day = div[f"{s}_per_100_days"].to_numpy()
        positive = np.isfinite(per_day) & (per_day > 0)
        with np.errstate(divide="ignore", invalid="ignore"):
            e, n_units, n_arms = _within(units[positive], lr[positive], np.log(per_day[positive]))
        out |= {f"elasticity_{s}_per_day": e, f"elasticity_{s}_units": float(n_units)}
        out |= {f"elasticity_{s}_arms": float(n_arms), f"elasticity_{s}_log_filter_removed": float((~positive).sum())}
    halving = lr / np.log(2)
    for name, col in (
        ("C_per_10_pd_per_doubled_rate", "C_per_10_pd"),
        ("C_per_100_days_per_doubled_rate", "C_per_100_days"),
        ("P_per_10_pd_per_doubled_rate", "P_per_10_pd"),
        ("Q_per_10_pd_per_doubled_rate", "Q_per_10_pd"),
        ("share_PB_per_doubled_rate", "share_PB"),
        ("share_QC_per_doubled_rate", "share_QC"),
    ):
        out[name], n_units, _ = _within(units, halving, div[col].to_numpy())
        out[f"{name}_units"] = float(n_units)
    gap = div["P_per_10_pd"].to_numpy()
    out["mean_P_per_10_pd_dividing"] = float(np.nanmean(gap)) if np.isfinite(gap).any() else float("nan")
    return out


def _resample_lines(frame: pl.DataFrame, rng: np.random.Generator) -> pl.DataFrame:
    """Lines drawn with replacement; a line drawn twice enters as two lines, so its experiments stay apart."""
    parts = frame.partition_by("donor", as_dict=True)
    keys = sorted(parts)
    pick = rng.integers(0, len(keys), len(keys))
    return pl.concat(
        [
            parts[keys[k]].with_columns(
                subexperiment=pl.col("subexperiment") + f"#{i}", donor=pl.col("donor") + f"#{i}"
            )
            for i, k in enumerate(pick)
        ]
    )


def _ci(d: np.ndarray, point: float = 0.0) -> tuple[float, float, int]:
    """95 % percentile interval of the finite draws; none when the point is undefined or under 20 draws are valid."""
    ok = np.isfinite(d)
    if not np.isfinite(point) or ok.sum() < 20:
        return float("nan"), float("nan"), int(ok.sum())
    return float(np.quantile(d[ok], 0.025)), float(np.quantile(d[ok], 0.975)), int(ok.sum())


def verdict(low: float, high: float, margin: float) -> str:
    """``within margin`` when the interval sits inside +/-margin, ``outside`` when it excludes the band, else
    ``undecided``; ``not estimable`` without an interval."""
    if not (np.isfinite(low) and np.isfinite(high) and np.isfinite(margin)):
        return "not estimable"
    if -margin <= low and high <= margin:
        return "within margin"
    if high < -margin or low > margin:
        return "outside margin"
    return "undecided"


def agent_effects(arms: pl.DataFrame, rng: np.random.Generator, draws: int = DRAWS) -> pl.DataFrame:
    """``rate_effects`` with 95 % intervals from resampling lines, the range over leave-one-line-out fits, and the
    equivalence verdicts for the share and the gap per doubling."""
    point = rate_effects(arms)
    boot = [rate_effects(_resample_lines(arms, rng)) for _ in range(draws)]
    lines = arms["donor"].unique().sort().to_list()
    loo = [rate_effects(arms.filter(pl.col("donor") != line)) for line in lines]
    gap_margin = GAP_MARGIN * abs(point["mean_P_per_10_pd_dividing"])
    margins = {
        "share_PB_per_doubled_rate": SHARE_MARGIN,
        "share_QC_per_doubled_rate": SHARE_MARGIN,
        "P_per_10_pd_per_doubled_rate": gap_margin,
    }
    rows = []
    for k, v in point.items():
        lo, hi, valid = _ci(np.array([d[k] for d in boot], dtype=float), v)
        finite = [d[k] for d in loo if np.isfinite(d[k])]
        margin = margins.get(k, float("nan"))
        rows.append(
            {
                "quantity": k,
                "estimate": v,
                "ci_low": lo,
                "ci_high": hi,
                "valid_draws": valid,
                "loo_low": float(min(finite)) if finite else float("nan"),
                "loo_high": float(max(finite)) if finite else float("nan"),
                "loo_defined": len(finite),
                "lines": len(lines),
                "margin": margin,
                "verdict": verdict(lo, hi, margin) if k in margins else "",
            }
        )
    return pl.DataFrame(rows)


def _identified(frame: pl.DataFrame, y: str) -> bool:
    """``joint_rates``' design on the rows it fits (doublings, days, one intercept per experiment) has full column
    rank and residual degrees of freedom, so neither the per-doubling nor the per-day term is aliased."""
    frame = frame.drop_nulls(["doublings", "days", y]).filter(
        pl.col("doublings").is_finite() & pl.col("days").is_finite() & pl.col(y).is_finite()
    )
    if frame.height < 10:
        return False
    units = (frame["subexperiment"] + "|" + frame["donor"]).to_numpy()
    design = np.column_stack(
        [
            frame["doublings"].to_numpy(),
            frame["days"].to_numpy(),
            *((units == u).astype(float) for u in np.unique(units)),
        ]
    )
    return bool(np.linalg.matrix_rank(design) == design.shape[1] and frame.height > design.shape[1])


def joint_effects(scores: pl.DataFrame, group: str, rng: np.random.Generator, draws: int = DRAWS) -> pl.DataFrame:
    """R89's joint fit (each score on doublings and days, one intercept per experiment) on the arms the agent fits
    keep: the same exclusion rule and the same per-arm sample floor."""
    sizes = scores.group_by("subexperiment", "donor", "arm").agg(pl.len().alias("n"))
    kept = (
        scores.join(sizes, on=["subexperiment", "donor", "arm"])
        .filter(pl.col("n") >= MIN_SAMPLES)
        .filter(~pl.col("arm").map_elements(lambda a: excluded(agent_of(a)), return_dtype=pl.Boolean))
        .drop("n")
        .filter(pl.col("doublings").is_finite() & pl.col("days").is_finite())
    )
    rows = []
    for s in SCORES:
        y = f"{s}_{group}"
        point = joint_rates(kept, y) if _identified(kept, y) else None
        if point is None:
            continue
        boot = []
        for _ in range(draws):
            sample = _resample_lines(kept, rng)
            r = joint_rates(sample, y) if _identified(sample, y) else None
            boot.append(r)
        for k, scale in (("per_10_doublings", 1.0), ("per_10_days", 10.0)):
            b = np.array([r[k] * scale if r is not None else np.nan for r in boot], dtype=float)
            lo, hi, valid = _ci(b, point[k])
            rows.append(
                {
                    "score": s,
                    "term": "per_10_pd" if k == "per_10_doublings" else "per_100_days",
                    "estimate": point[k] * scale,
                    "ols_se": point[f"{k}_se"] * scale,
                    "ci_low": lo,
                    "ci_high": hi,
                    "valid_draws": valid,
                    "samples": point["samples"],
                    "experiments": point["experiments"],
                    "r_doublings_days": point["r_doublings_days"],
                }
            )
    return pl.DataFrame(rows)


# ----------------------------------------------------------------------------- arms against arms
def _shared(a: pl.DataFrame, b: pl.DataFrame, column: str) -> tuple[pl.DataFrame, pl.DataFrame, float, float]:
    """Both arms cut to the range both cover on ``column`` (both ends)."""
    lo = max(a[column].min(), b[column].min())
    hi = min(a[column].max(), b[column].max())
    keep = pl.col(column).is_between(lo, hi)
    return a.filter(keep), b.filter(keep), float(lo), float(hi)


PER_DOUBLING = ("_per_10_pd", "share_")


def _per_doubling(key: str) -> bool:
    return key.endswith(PER_DOUBLING[0]) or key.startswith(PER_DOUBLING[1])


def _paired(
    first: pl.DataFrame, second: pl.DataFrame, group: str, rng: np.random.Generator, draws: int, *, full_days=False
) -> tuple[dict, dict, dict[str, np.ndarray], dict]:
    """Per-day measures on the days both arms cover (or, with ``full_days``, each arm's own span), per-doubling ones
    on the doublings both cover; draws of ``first - second`` (and of ``first / second`` for the per-day drift and
    the rate) with samples resampled within each arm. Each window is used only if both arms keep ``MIN_SAMPLES``."""
    if full_days:
        day_a, day_b = first, second
        day_lo, day_hi = float("nan"), float("nan")
    else:
        day_a, day_b, day_lo, day_hi = _shared(first, second, "days")
    pd_a, pd_b, pd_lo, pd_hi = _shared(first, second, "doublings_gained")
    use_day = day_a.height >= MIN_SAMPLES and day_b.height >= MIN_SAMPLES
    use_pd = pd_a.height >= MIN_SAMPLES and pd_b.height >= MIN_SAMPLES
    info = {
        "day_window": "each arm's own span" if full_days else f"{day_lo:g}-{day_hi:g}",
        "samples_day_window": f"{day_a.height}/{day_b.height}",
        "pd_window": f"{pd_lo:.1f}-{pd_hi:.1f}",
        "samples_pd_window": f"{pd_a.height}/{pd_b.height}",
    }
    if not (use_day or use_pd):
        return {}, {}, {}, info

    def measures(da, db, pa, pb):
        nan_row = {k: float("nan") for k in arm_measures(first, group)}
        x, y = (arm_measures(da, group), arm_measures(db, group)) if use_day else (dict(nan_row), dict(nan_row))
        xp, yp = (arm_measures(pa, group), arm_measures(pb, group)) if use_pd else (nan_row, nan_row)
        for k in x:
            if _per_doubling(k):
                x[k], y[k] = xp[k], yp[k]
        return x, y

    def pick(f):
        return f[rng.integers(0, f.height, f.height)]

    a, b = measures(day_a, day_b, pd_a, pd_b)
    ratios = ("B_per_100_days", "C_per_100_days", "rate_pd_per_day")
    boot: dict[str, list[float]] = {k: [] for k in a} | {f"{k}_ratio": [] for k in ratios}
    boot["excess_C_per_100_days"] = []
    for _ in range(draws):
        x, y = measures(pick(day_a), pick(day_b), pick(pd_a), pick(pd_b))
        for k in a:
            boot[k].append(x[k] - y[k])
        for k in ratios:
            boot[f"{k}_ratio"].append(x[k] / y[k] if y[k] > 0 else np.nan)
        frac = x["rate_pd_per_day"] / y["rate_pd_per_day"] if y["rate_pd_per_day"] > 0 else np.nan
        boot["excess_C_per_100_days"].append(x["C_per_100_days"] - frac * y["C_per_100_days"])
    return a, b, {k: np.array(v, dtype=float) for k, v in boot.items()}, info


FRACTIONS = {"rate_pd_per_day": "doublings_gained", "B_per_100_days": "B", "C_per_100_days": "C"}


def arrest_contrasts(
    scores: pl.DataFrame, group: str, rng: np.random.Generator, draws: int = DRAWS
) -> tuple[pl.DataFrame, dict[tuple, dict[str, np.ndarray]]]:
    """Arrested against the dividing arm of the same experiment and oxygen; one row per arrested arm, with the reason
    when no contrast is possible. ``window`` is ``shared days`` when both arms keep ``MIN_SAMPLES`` on the days both
    cover (the primary contrast) and ``own spans`` otherwise: each arm's slope over its own days against the shared
    reference, descriptive only, since a concave drift makes a slope depend on its window. Each fraction needs its own
    denominator (the dividing arm's slope of that measure on days) ``MIN_T`` standard errors above zero."""
    rows, kept = [], {}
    for (sub, donor), unit in scores.group_by("subexperiment", "donor", maintain_order=True):
        for arm in unit["arm"].unique(maintain_order=True).to_list():
            if agent_of(arm) not in ARREST:
                continue
            partner = arm.replace(f"agent={agent_of(arm)}", "agent=control")
            stop, go = unit.filter(pl.col("arm") == arm), unit.filter(pl.col("arm") == partner)
            row = {"subexperiment": sub, "donor": donor, "arrested_arm": arm, "dividing_arm": partner, "group": group}
            row |= {"samples_arrested": stop.height, "samples_dividing": go.height}
            if stop.height < MIN_SAMPLES or go.height < MIN_SAMPLES:
                rows.append(row | {"window": "", "reason": "no dividing arm with enough samples in this experiment"})
                continue
            day_a, day_b, _, _ = _shared(stop, go, "days")
            full = day_a.height < MIN_SAMPLES or day_b.height < MIN_SAMPLES
            a, b, boot, info = _paired(stop, go, group, rng, draws, full_days=full)
            row |= info | {"window": "own spans" if full else "shared days"}
            if not a:
                rows.append(row | {"reason": "no window with enough samples"})
                continue
            days_used = go if full else day_b
            row["reason"] = ""
            for k in ("rate_pd_per_day", "B_per_100_days", "C_per_100_days", "P_per_100_days", "Q_per_100_days"):
                row |= {f"{k}_arrested": a[k], f"{k}_dividing": b[k]}
            for k, column in FRACTIONS.items():
                y = days_used[column if column == "doublings_gained" else f"{column}_{group}"].to_numpy()
                slope, se = _fit(days_used["days"].to_numpy(), y)
                identified = bool(np.isfinite(se) and se > 0 and slope > MIN_T * se)
                ratio = a[k] / b[k] if identified else float("nan")
                lo, hi, valid = _ci(boot[f"{k}_ratio"], ratio)
                row |= {f"{k}_fraction": ratio, f"{k}_fraction_ci_low": lo, f"{k}_fraction_ci_high": hi}
                row |= {f"{k}_fraction_valid_draws": valid}
            frac = a["rate_pd_per_day"] / b["rate_pd_per_day"] if b["rate_pd_per_day"] > 0 else float("nan")
            excess = a["C_per_100_days"] - frac * b["C_per_100_days"]
            lo, hi, _ = _ci(boot["excess_C_per_100_days"], excess)
            row |= {"excess_C_per_100_days": excess, "excess_ci_low": lo, "excess_ci_high": hi}
            rows.append(row)
            kept[(sub, donor, arm)] = boot
    return pl.DataFrame(rows), kept


def arrest_summary(contrasts: pl.DataFrame, boots: dict) -> pl.DataFrame:
    """Per window kind (shared days primary, own spans descriptive) and measure: the mean over the contrasts whose
    point estimate is defined, with an interval from draws in which every one of those contrasts is defined (the set
    is held fixed; ``valid_draws`` says how many survive). Measures: the arrested arm's fraction of its dividing
    arm's rate and drift per day, and the excess drift (arrested drift per day minus the dividing arm's times the rate
    fraction; T2: 0)."""
    if contrasts.height == 0 or "window" not in contrasts.columns:
        return pl.DataFrame()
    rows = []
    usable = contrasts.filter(pl.col("reason") == "")
    for window, sel in usable.group_by("window", maintain_order=True):
        for k, draw_key in (
            ("rate_pd_per_day_fraction", "rate_pd_per_day_ratio"),
            ("B_per_100_days_fraction", "B_per_100_days_ratio"),
            ("C_per_100_days_fraction", "C_per_100_days_ratio"),
            ("excess_C_per_100_days", "excess_C_per_100_days"),
        ):
            defined = sel.filter(pl.col(k).is_finite())
            if defined.height == 0:
                continue
            keys = [(r["subexperiment"], r["donor"], r["arrested_arm"]) for r in defined.iter_rows(named=True)]
            per = np.vstack([boots[key][draw_key] for key in keys])
            complete = np.isfinite(per).all(axis=0)
            means = np.where(complete, per.mean(axis=0), np.nan)
            point = float(defined[k].mean())
            lo, hi, valid = _ci(means, point)
            rows.append(
                {
                    "window": window[0] if isinstance(window, tuple) else window,
                    "measure": k,
                    "contrasts": defined.height,
                    "mean": point,
                    "min": float(defined[k].min()),
                    "max": float(defined[k].max()),
                    "ci_low": lo,
                    "ci_high": hi,
                    "valid_draws": valid,
                }
            )
    return pl.DataFrame(rows)


OXYGEN_MEASURES = (
    "rate_pd_per_day",
    "B_per_100_days",
    "C_per_100_days",
    "B_per_10_pd",
    "C_per_10_pd",
    "P_per_10_pd",
    "Q_per_10_pd",
    "share_PB",
    "share_QC",
)


def oxygen_pairs(
    scores: pl.DataFrame, group: str, rng: np.random.Generator, draws: int = DRAWS
) -> tuple[pl.DataFrame, dict[tuple, dict[str, np.ndarray]]]:
    """Arms of one experiment whose labels differ only in oxygen: ambient minus 3 %, on shared windows."""
    frame = scores.with_columns(
        oxygen=pl.col("arm").map_elements(oxygen_of, return_dtype=pl.String),
        pair=pl.col("arm").map_elements(without_oxygen, return_dtype=pl.String),
    )
    rows, kept = [], {}
    for (sub, donor, pair), sel in frame.group_by("subexperiment", "donor", "pair", maintain_order=True):
        amb, low = sel.filter(pl.col("oxygen") == "ambient"), sel.filter(pl.col("oxygen") == "3%")
        if amb.height < MIN_SAMPLES or low.height < MIN_SAMPLES:
            continue
        a, b, boot, info = _paired(amb, low, group, rng, draws)
        row = {"subexperiment": sub, "donor": donor, "pair": pair, "agent": agent_of(pair), "group": group}
        row |= {"samples_ambient": amb.height, "samples_3pct": low.height} | info
        if not a:
            rows.append(row | {"reason": "no shared window with enough samples"})
            continue
        for k in OXYGEN_MEASURES:
            lo, hi, _ = _ci(boot[k], a[k] - b[k])
            row |= {f"{k}_ambient": a[k], f"{k}_3pct": b[k], f"{k}_diff": a[k] - b[k]}
            row |= {f"{k}_diff_ci_low": lo, f"{k}_diff_ci_high": hi}
        for k in ("share_PB", "share_QC"):
            row[f"{k}_verdict"] = verdict(row[f"{k}_diff_ci_low"], row[f"{k}_diff_ci_high"], SHARE_MARGIN)
        rows.append(row | {"reason": ""})
        kept[(sub, donor, pair)] = boot
    return pl.DataFrame(rows), kept


def oxygen_summary(pairs: pl.DataFrame, boots: dict) -> pl.DataFrame:
    """Per agent: the mean ambient-minus-3 % difference over the pairs that define it, its interval, and how many
    pairs are above 0; the shares carry the equivalence verdict."""
    rows = []
    usable = pairs.filter(pl.col("reason") == "")
    for agent, sel in usable.group_by("agent", maintain_order=True):
        keys = [(r["subexperiment"], r["donor"], r["pair"]) for r in sel.iter_rows(named=True)]
        for k in OXYGEN_MEASURES:
            d = sel[f"{k}_diff"].to_numpy()
            ok = np.isfinite(d)
            if not ok.any():
                continue
            per = np.vstack([boots[key][k] for key, good in zip(keys, ok, strict=True) if good])
            point = float(d[ok].mean())
            lo, hi, valid = _ci(per.mean(axis=0), point)
            rows.append(
                {
                    "agent": agent[0] if isinstance(agent, tuple) else agent,
                    "measure": k,
                    "pairs": int(ok.sum()),
                    "mean_diff": point,
                    "ci_low": lo,
                    "ci_high": hi,
                    "valid_draws": valid,
                    "above_zero": int((d[ok] > 0).sum()),
                    "mean_3pct": float(sel[f"{k}_3pct"].to_numpy()[ok].mean()),
                    "verdict": verdict(lo, hi, SHARE_MARGIN) if k.startswith("share") else "",
                }
            )
    return pl.DataFrame(rows)


# ----------------------------------------------------------------------------- run
def run(ctx: Context) -> list[Path]:
    out = ctx.out_dir("culture_arms")
    primary = [p for (series, source), p in SOURCES.items() if source == "rebuilt"]
    missing = [p for p in primary if not (ctx.paths.output / p / "sample_scores.parquet").exists()]
    if missing:
        print(
            f"culture_arms: rebuilt per-sample scores missing ({', '.join(missing)}); run "
            "`entropy-age figures passage_pipelines` first. Nothing was run.",
            file=sys.stderr,
        )
        return []
    tables: dict[str, list[pl.DataFrame]] = {
        k: [] for k in ("arms", "agents", "joint", "arrest", "arrest_s", "oxy", "oxy_s")
    }
    for i, ((series, source), folder) in enumerate(SOURCES.items()):
        path = ctx.paths.output / folder / "sample_scores.parquet"
        if not path.exists():
            print(
                f"culture_arms: {folder}/sample_scores.parquet missing; the {source} check of {series} is NOT run",
                file=sys.stderr,
            )
            continue
        scores = pl.read_parquet(path)
        if series == "Endicott":  # immortalisation is not an agent of growth rate
            scores = scores.filter(pl.col("subexperiment") != "TERT immortalization")
        for j, group in enumerate(GROUPS):
            tag = {"series": pl.lit(series), "source": pl.lit(source), "group": pl.lit(group)}
            stream = 1000 + 10 * i + j
            arms = arm_table(scores, group).with_columns(series=pl.lit(series), source=pl.lit(source))
            tables["arms"].append(arms)
            tables["agents"].append(agent_effects(arms, ctx.rng(stream)).with_columns(**tag))
            tables["joint"].append(joint_effects(scores, group, ctx.rng(stream + 100)).with_columns(**tag))
            contrasts, boots = arrest_contrasts(scores, group, ctx.rng(stream + 200))
            if contrasts.height:
                tables["arrest"].append(contrasts.with_columns(series=pl.lit(series), source=pl.lit(source)))
                tables["arrest_s"].append(arrest_summary(contrasts, boots).with_columns(**tag))
            pairs, boots = oxygen_pairs(scores, group, ctx.rng(stream + 300))
            if pairs.height:
                tables["oxy"].append(pairs.with_columns(series=pl.lit(series), source=pl.lit(source)))
                tables["oxy_s"].append(oxygen_summary(pairs, boots).with_columns(**tag))
            print(f"culture_arms: {series} {source} {group} done", file=sys.stderr, flush=True)
    names = {
        "arms": "arms",
        "agents": "agent_effects",
        "joint": "joint_rates",
        "arrest": "arrest_contrasts",
        "arrest_s": "arrest_summary",
        "oxy": "oxygen_pairs",
        "oxy_s": "oxygen_summary",
    }
    frames = {k: pl.concat(v, how="diagonal") if v else pl.DataFrame() for k, v in tables.items()}
    for k, name in names.items():
        write_table(frames[k], out / name)
    return [_figure(ctx, frames["arms"], frames["arrest"], frames["oxy"])]


def _figure(ctx: Context, arms: pl.DataFrame, arrest: pl.DataFrame, pairs: pl.DataFrame) -> Path:
    plots.apply_style()
    fig, axes = plots.panels(4, ncols=2, size=4.6)
    a = arms.filter(
        (pl.col("series") == "Sturm") & (pl.col("source") == "rebuilt") & (pl.col("group") == "housekeeping")
    )
    keep, out_ = a.filter(~pl.col("excluded")), a.filter(pl.col("excluded"))
    for ax, y, label, title in (
        (axes[0], "C_per_100_days", "Look-alike drift C per 100 days", "Sturm arms (rebuilt): drift per day"),
        (axes[1], "P_per_10_pd", "Gap P per 10 doublings (< 0 = set drifts less)", "Housekeeping gap per doubling"),
    ):
        ax.scatter(keep["rate_pd_per_day"], keep[y], s=12, color=plots.PALETTE[0], label="arms in the fits")
        ax.scatter(out_["rate_pd_per_day"], out_[y], s=12, color=plots.MUTED, marker="x", label="5-aza, regrowth")
        ax.set(xlabel="Division rate (doublings per day)", ylabel=label)
        ax.set_title(title, fontsize=9)
        ax.axhline(0, color=plots.MUTED, lw=0.6)
    axes[0].legend(fontsize=6)
    ax = axes[2]
    r = (
        arrest.filter(
            (pl.col("source") == "rebuilt")
            & (pl.col("group") == "housekeeping")
            & pl.col("C_per_100_days_fraction").is_finite()
        )
        if arrest.height and "C_per_100_days_fraction" in arrest.columns
        else pl.DataFrame()
    )
    for i, row in enumerate(r.iter_rows(named=True)):
        lo, hi = row["C_per_100_days_fraction_ci_low"], row["C_per_100_days_fraction_ci_high"]
        if lo is not None and hi is not None and np.isfinite(lo) and np.isfinite(hi):
            ax.plot([lo, hi], [i, i], color=plots.PALETTE[0], lw=0.9)
        ax.scatter(
            [row["C_per_100_days_fraction"]],
            [i],
            s=12,
            color=plots.PALETTE[0],
            label="drift C per day" if i == 0 else None,
        )
        ax.scatter(
            [row["rate_pd_per_day_fraction"] if row["rate_pd_per_day_fraction"] is not None else np.nan],
            [i],
            marker="s",
            s=14,
            color=plots.ACCENT,
            label="division rate" if i == 0 else None,
        )
    ax.set_yticks(
        range(r.height),
        [
            f"{x['series']} {x['donor'][:12]} {x['arrested_arm'].replace('agent=', '')[:22]}, {x['window']}"
            for x in r.iter_rows(named=True)
        ],
        fontsize=5.5,
    )
    ax.axvline(0, color=plots.MUTED, lw=0.6)
    ax.set(xlabel="Arrested arm as a fraction of its dividing arm")
    ax.set_title("Arrest within an experiment (rebuilt)", fontsize=9)
    ax.legend(fontsize=6)
    ax = axes[3]
    p = (
        pairs.filter(
            (pl.col("source") == "rebuilt")
            & (pl.col("group") == "housekeeping")
            & pl.col("C_per_10_pd_diff").is_finite()
        )
        if pairs.height
        else pairs
    )
    for i, row in enumerate(p.iter_rows(named=True)):
        ax.plot(
            [0, 1],
            [row["C_per_10_pd_3pct"], row["C_per_10_pd_ambient"]],
            "o-",
            ms=3,
            lw=0.9,
            color=plots.PALETTE[i % len(plots.PALETTE)],
            label=f"{row['series']} {row['donor'][:12]} {row['agent']}",
        )
    ax.set_xticks([0, 1], ["3 % oxygen", "ambient"])
    ax.set(ylabel="Look-alike drift C per 10 doublings")
    ax.set_title("Oxygen pairs (rebuilt)", fontsize=9)
    ax.legend(fontsize=5.5)
    for ax, letter in zip(axes, "abcd", strict=True):
        plots.label_panel(ax, letter)
    fig.suptitle(
        "Drift per day and per doubling under agents and oxygen",
        x=0.02,
        ha="left",
        fontsize=11,
        fontweight="bold",
    )
    fig.tight_layout()
    return plots.save(fig, ctx.figure_path("culture_arms"))


# ----------------------------------------------------------------------------- one model across series (culture_pace)
#: Rebuilt per-sample scores read by ``run_pace``: the two series above and ``passage_others``' four.
PACE_SOURCES = {
    "Sturm dermal fibroblasts (GSE179847)": "passaged_cells_sturm_sesame",
    "Endicott primary cells (GSE197512)": "passaged_cells_sesame",
}
OTHERS = "passaged_cells_others"
PACE_SCORES = ("C", "Q", "B", "P")
TERMS = ("per_10_pd", "per_100_days")
TERT_COURSE = "TERT immortalization"
ENDICOTT_GSE = "GSE197512"
COUNTS = ("samples", "experiments", "lines")
MIN_LINES_CI = 5  # a series with fewer lines gets per-series estimates without a resampling interval
UNDEFINED_SHARE = 0.975  # a ratio's interval needs its denominator above 0 in this share of draws


def pace_samples(frames: dict[str, pl.DataFrame]) -> pl.DataFrame:
    """Every series' per-sample scores in one frame, with ``series`` and the arms the agent fits keep: excluded
    agents out (``excluded``), arms under ``MIN_SAMPLES`` samples out, Endicott's TERT course out (it is the
    mortal-against-immortal contrast, not a growth-rate arm). ``days`` stays null where a series records none."""
    parts = []
    for series, f in frames.items():
        if "series" not in f.columns:
            f = f.with_columns(series=pl.lit(series))
        parts.append(f)
    s = pl.concat(parts, how="diagonal_relaxed").filter(pl.col("subexperiment") != TERT_COURSE)
    s = s.filter(~pl.col("arm").map_elements(lambda a: excluded(agent_of(a)), return_dtype=pl.Boolean))
    n = pl.len().over("series", "subexperiment", "donor", "arm")
    return s.filter(n >= MIN_SAMPLES)


def _demean(values: np.ndarray, units: np.ndarray) -> np.ndarray:
    """Columns of ``values`` less their mean within each unit (one intercept per unit, by Frisch-Waugh)."""
    out = values.astype(float).copy()
    for u in np.unique(units):
        m = units == u
        out[m] -= out[m].mean(axis=0)
    return out


def pace_fit(
    frame: pl.DataFrame, y: str, *, by_series: bool = False, days: bool = True, covariates: tuple[str, ...] = ()
) -> dict[str, float]:
    """``y`` on doublings (per 10) and days (per 100), one intercept per experiment (series x sub-experiment x
    line). Shared slopes, or with ``by_series`` one pair per series (keys ``series|term``). With ``days`` False the
    fit is on doublings alone (the total per-doubling slope, defined also where days are not recorded). A slope a
    series' data cannot identify (no spread left within its experiments, as doublings in confluent cultures, or a
    column aliased with another) is NaN, never 0; rows with a null are left out. ``covariates`` enter as further
    shared slopes, per unit of the column (keys ``all|<column>``): a clock on doublings at fixed look-alike drift."""
    need = ["doublings_gained", y] + (["days"] if days else []) + list(covariates)
    f = frame.drop_nulls(need).filter(pl.all_horizontal(pl.col(c).is_finite() for c in need))
    nan = float("nan")
    if f.height < 10:
        return {}
    units = (f["series"] + "|" + f["subexperiment"] + "|" + f["donor"]).to_numpy()
    groups = sorted(set(f["series"].to_list())) if by_series else ["all"]
    series = f["series"].to_numpy()
    cols, names = [], []
    for g in groups:
        mask = np.ones(f.height) if g == "all" else (series == g).astype(float)
        cols.append(mask * f["doublings_gained"].to_numpy() / 10)
        names.append(f"{g}|per_10_pd")
        if days:
            cols.append(mask * f["days"].to_numpy() / 100)
            names.append(f"{g}|per_100_days")
    for c in covariates:
        cols.append(f[c].to_numpy().astype(float))
        names.append(f"all|{c}")
    x = _demean(np.column_stack(cols), units)
    v = _demean(f[y].to_numpy()[:, None], units)[:, 0]
    scale = np.abs(np.column_stack(cols)).max(axis=0)
    live = np.array([np.ptp(x[:, j]) > 1e-9 * max(s, 1.0) for j, s in enumerate(scale)])
    out = {n: nan for n in names}
    if not live.any():
        return out
    xl = x[:, live]
    if np.linalg.matrix_rank(xl) < xl.shape[1] or f.height - len(set(units)) <= xl.shape[1]:
        return out
    coef, *_ = np.linalg.lstsq(xl, v, rcond=None)
    for n, c in zip([n for n, k in zip(names, live, strict=True) if k], coef, strict=True):
        out[n] = float(c)
    out["samples"] = float(f.height)
    out["experiments"] = float(len(set(units)))
    out["lines"] = float(f.select(pl.concat_str("series", "donor")).n_unique())
    return out


def pd_left_share(frame: pl.DataFrame) -> float:
    """The share of the doublings' within-experiment variance that days do not explain (1 - R^2 of doublings on
    days, both less their experiment means): near 0, a series splits drift into a per-doubling and a per-day part
    only through the curvature of its growth, and the split is not to be trusted; NaN without days or doublings."""
    f = frame.drop_nulls(["days", "doublings_gained"])
    if f.height < 3:
        return float("nan")
    keys = [c for c in ("series", "subexperiment", "donor") if c in f.columns]
    units = f.select(pl.concat_str(keys, separator="|")).to_series().to_numpy()
    z = _demean(f.select("doublings_gained", "days").to_numpy(), units)
    pd_, days = z[:, 0], z[:, 1]
    if pd_ @ pd_ <= 0:
        return float("nan")
    if days @ days <= 0:
        return 1.0
    fitted = days * (days @ pd_) / (days @ days)
    return float(1 - (fitted @ fitted) / (pd_ @ pd_))


def _resample_within_series(frame: pl.DataFrame, rng: np.random.Generator) -> pl.DataFrame:
    """Lines drawn with replacement inside each series (``_resample_lines`` per series), so every draw keeps every
    series and its weight in lines."""
    return pl.concat(
        [_resample_lines(part, rng) for _, part in frame.group_by("series", maintain_order=True)], how="diagonal"
    )


def median_rates(frame: pl.DataFrame) -> dict[str, float]:
    """Per series, the median division rate (doublings per day, OLS within an arm) over its dividing arms
    (rate above ``DIVIDING``); NaN for a series without days or without a dividing arm."""
    out = {}
    for (series,), s in frame.group_by("series", maintain_order=True):
        rates = []
        for _, arm in s.drop_nulls("days").group_by("subexperiment", "donor", "arm"):
            r, _ = _fit(arm["days"].to_numpy(), arm["doublings_gained"].to_numpy())
            if np.isfinite(r) and r > DIVIDING:
                rates.append(r)
        out[series] = float(np.median(rates)) if rates else float("nan")
    return out


def pace_quantities(frame: pl.DataFrame, group: str, rates: dict[str, float]) -> dict[str, float]:
    """Everything ``pace_effects`` reports, from one frame: per score, the shared and per-series slopes, the
    doublings-only slopes; the share of look-alike drift per 100 days that accrues without division at each series'
    median rate (``floor_share``: per-day term over the drift per 100 days the shared fit predicts at that rate, a
    model-implied value, given only for a series whose own scores entered that fit, else NaN); and
    the shield's share of each component (gap over look-alike drift, per doubling and per day; below 0 = the set
    lacks that fraction)."""
    out: dict[str, float] = {}
    for s in PACE_SCORES:
        y = f"{s}_{group}"
        if y not in frame.columns:
            continue
        shared = pace_fit(frame, y)
        out |= {f"shared|{s}|{k.split('|')[1]}": v for k, v in shared.items() if "|" in k}
        out |= {f"shared|{s}|{k}": v for k, v in shared.items() if "|" not in k}
        out |= {f"series|{s}|{k}": v for k, v in pace_fit(frame, y, by_series=True).items() if "|" in k}
        out |= {f"pd_only|{s}|{k}": v for k, v in pace_fit(frame, y, by_series=True, days=False).items() if "|" in k}
    for drift, gap in (("C", "Q"), ("B", "P")):
        pd_, day = out.get(f"shared|{drift}|per_10_pd", np.nan), out.get(f"shared|{drift}|per_100_days", np.nan)
        col = f"{drift}_{group}"
        fitted = (
            set(frame.filter(pl.col(col).is_finite() & pl.col("days").is_not_null())["series"].to_list())
            if col in frame.columns
            else set()
        )
        for series, r in rates.items():
            if series not in fitted:
                out[f"floor_share|{drift}|{series}"] = np.nan
                continue
            total = day + 10 * r * pd_  # drift per 100 days at r doublings a day: 100 r / 10 lots of 10 doublings
            out[f"floor_share|{drift}|{series}"] = day / total if np.isfinite(total) and total > 0 else np.nan
        for term in TERMS:
            den = out.get(f"shared|{drift}|{term}", np.nan)
            num = out.get(f"shared|{gap}|{term}", np.nan)
            out[f"shield_share|{gap}/{drift}|{term}"] = num / den if np.isfinite(den) and den > 0 else np.nan
    return out


def pace_effects(frame: pl.DataFrame, group: str, rng: np.random.Generator, draws: int = DRAWS) -> pl.DataFrame:
    """``pace_quantities`` with 95 % intervals from resampling lines within each series, and for the shared terms
    the range over fits that leave one series out. The median rates stay those of the data (a property of the
    series, not of the fit)."""
    rates = median_rates(frame)
    lines = {n: f["donor"].n_unique() for (n,), f in frame.group_by("series")}
    point = pace_quantities(frame, group, rates)
    boot = [pace_quantities(_resample_within_series(frame, rng), group, rates) for _ in range(draws)]
    names = sorted(set(frame["series"].to_list()))
    loso = {n: pace_quantities(frame.filter(pl.col("series") != n), group, rates) for n in names}
    rows = []
    for k, v in point.items():
        model, score, rest = k.split("|", 2)
        series = rest.split("|")[0] if model in ("series", "pd_only") else rest if model == "floor_share" else ""
        n_lines = lines.get(series, 0) if series else sum(lines.values())
        row = {"model": model, "score": score, "key": rest, "group": group, "estimate": v, "lines": n_lines}
        if rest in COUNTS:  # sizes of the fit, not estimates: no interval
            rows.append(row)
            continue
        if series and n_lines < MIN_LINES_CI:  # a handful of distinct resamples: no honest interval
            rows.append(row | {"ci_low": np.nan, "ci_high": np.nan, "valid_draws": 0, "note": "too few lines"})
            continue
        d = np.array([b.get(k, np.nan) for b in boot], dtype=float)
        lo, hi, valid = _ci(d, v)
        row |= {"ci_low": lo, "ci_high": hi, "valid_draws": valid}
        if model in ("shield_share", "floor_share") and valid < UNDEFINED_SHARE * len(boot):
            row |= {"ci_low": np.nan, "ci_high": np.nan, "note": "denominator not above 0 in too many draws"}
        if model == "shared":
            left = [loso[n].get(k, np.nan) for n in names]
            finite = [x for x in left if np.isfinite(x)]
            row |= {"loso_low": min(finite) if finite else np.nan, "loso_high": max(finite) if finite else np.nan}
        rows.append(row)
    rate_rows = [
        {"model": "median_rate", "score": "", "key": n, "group": group, "estimate": r} for n, r in rates.items()
    ]
    return pl.concat([pl.DataFrame(rows), pl.DataFrame(rate_rows)], how="diagonal")


# ----------------------------------------------------------------------------- mortal against immortal
BJ_GSE = "GSE268145"
TERT_SERIES = "Endicott fetal skin fibroblasts, TERT course (GSE197512)"


def per_doubling(frame: pl.DataFrame, group: str, unit: str = "donor") -> dict[str, float]:
    """Per 10 doublings, with one intercept per ``unit``: each score's slope, and the shares ``P/B`` and ``Q/C``
    (undefined where the look-alike slope is not above 0)."""
    units = frame[unit].to_numpy()
    x = _demean(frame["doublings_gained"].to_numpy()[:, None] / 10, units)[:, 0]
    out = {"samples": float(frame.height)}
    den = x @ x
    for s in PACE_SCORES:
        col = f"{s}_{group}"
        y = frame[col].to_numpy() if col in frame.columns else np.full(frame.height, np.nan)
        ok = np.isfinite(y)
        if ok.sum() < 3 or den <= 0:
            out[s] = float("nan")
            continue
        yd = _demean(y[ok][:, None], units[ok])[:, 0]
        xd = _demean(frame["doublings_gained"].to_numpy()[ok][:, None] / 10, units[ok])[:, 0]
        out[s] = float(xd @ yd / (xd @ xd)) if xd @ xd > 0 else float("nan")
    for gap, drift in (("P", "B"), ("Q", "C")):
        out[f"share_{gap}{drift}"] = out[gap] / out[drift] if out[drift] > 0 else float("nan")
    return out


def mortal_immortal(frame: pl.DataFrame, group: str, rng: np.random.Generator, draws: int = DRAWS) -> pl.DataFrame:
    """Per cell group of a mortal-against-immortal series (BJ: hTERT, mortal on the same chips, mortal of an
    earlier batch; Endicott's TERT course: TERT and its hygromycin vector arm), the slopes per 10 doublings and the
    shares, over all doublings and over the doublings every group of the series covers. Intervals resample samples
    within each line (trajectory or arm): time points are not independent cultures, so they are narrow at best."""
    rows = []
    for (series,), s in frame.group_by("series", maintain_order=True):
        cells = s.group_by("cells", maintain_order=True)
        hi = min(float(c["doublings_gained"].max()) for _, c in cells)
        for window, sub in (
            ("all doublings", s),
            (f"doublings gained <= {hi:.1f}", s.filter(pl.col("doublings_gained") <= hi)),
        ):
            for (cell,), c in sub.group_by("cells", maintain_order=True):
                point = per_doubling(c, group)
                parts = c.partition_by("donor")
                boot = []
                for _ in range(draws):
                    boot.append(per_doubling(pl.concat([p[rng.integers(0, p.height, p.height)] for p in parts]), group))
                for k, v in point.items():
                    if k == "samples":
                        continue
                    lo, hi_, valid = _ci(np.array([b[k] for b in boot], dtype=float), v)
                    rows.append(
                        {"gse": c["gse"][0] if "gse" in c.columns else None, "series": series, "cells": cell}
                        | {"window": window, "group": group, "measure": k}
                        | {
                            "estimate": v,
                            "ci_low": lo,
                            "ci_high": hi_,
                            "valid_draws": valid,
                            "samples": point["samples"],
                        }
                    )
    return pl.DataFrame(rows)


def mortal_frames(others: pl.DataFrame, endicott: pl.DataFrame) -> pl.DataFrame:
    """The two mortal-against-immortal series with a ``cells`` label: BJ's three groups (its sub-experiments) and
    Endicott's TERT course by arm."""
    bj = others.filter(pl.col("gse") == BJ_GSE).with_columns(cells=pl.col("subexperiment"))
    tert = endicott.filter(pl.col("subexperiment") == TERT_COURSE).with_columns(
        series=pl.lit(TERT_SERIES), gse=pl.lit(ENDICOTT_GSE), cells=pl.col("arm")
    )
    return pl.concat([bj, tert], how="diagonal_relaxed")


def mitotic_loss(array_scores: pl.DataFrame) -> pl.DataFrame:
    """From ``solo_wcgw_culture``'s saved array scores: loss of methylation at PMD solo-WCGW CpGs (a division
    counter) per 10 doublings in each BJ group and in Endicott's TERT course arms, one intercept per unit; series
    labelled as in ``mortal_frames`` so the two tables join on ``gse``, ``series`` and ``cells``."""
    tert = (pl.col("gse") == ENDICOTT_GSE) & (pl.col("subexperiment") == TERT_COURSE)
    s = (
        array_scores.filter((pl.col("gse") == BJ_GSE) | tert)
        .with_columns(series=pl.when(tert).then(pl.lit(TERT_SERIES)).otherwise(pl.col("series")))
        .drop_nulls(["doublings_gained", "loss_pmd"])
    )
    rows = []
    for (series, cell), c in s.group_by(
        "series", pl.when(pl.col("gse") == BJ_GSE).then("subexperiment").otherwise("arm"), maintain_order=True
    ):
        units = c["unit"].to_numpy()
        x = _demean(c["doublings_gained"].to_numpy()[:, None] / 10, units)[:, 0]
        y = _demean(c["loss_pmd"].to_numpy()[:, None], units)[:, 0]
        rows.append(
            {
                "gse": c["gse"][0],
                "series": series,
                "cells": cell,
                "arrays": c.height,
                "loss_pmd_per_10_pd": float(x @ y / (x @ x)) if x @ x > 0 else float("nan"),
            }
        )
    return pl.DataFrame(rows)


def pace_sizes(pooled: pl.DataFrame) -> pl.DataFrame:
    """Per series: samples, experiments, lines, whether days are recorded, whether any array lacks a noise floor
    (its C and Q unknown), and ``pd_left_share`` (how far its experiments separate doublings from days)."""
    no_floor = (
        pl.col("noise_source").str.starts_with("none").any() if "noise_source" in pooled.columns else pl.lit(None)
    )
    sizes = (
        pooled.group_by("series")
        .agg(
            pl.len().alias("samples"),
            pl.concat_str("subexperiment", "donor").n_unique().alias("experiments"),
            pl.col("donor").n_unique().alias("lines"),
            pl.col("days").is_not_null().all().alias("days_recorded"),
            no_floor.alias("no_noise_floor"),
        )
        .sort("series")
    )
    left = {n: pd_left_share(f) for (n,), f in pooled.group_by("series")}
    return sizes.with_columns(pd_left_share=pl.col("series").replace_strict(left, return_dtype=pl.Float64))


# --------------------------------------------- the primary model: only series whose arms separate doublings from days
#: The rule, set on the design before the rerun (RM46, step 1): an experiment (one line in one sub-experiment)
#: separates the two terms when it holds a dividing arm and another arm growing at ``SLOW_RATIO`` of its rate or
#: slower (rates over each arm's own days); a series enters the primary model with ``MIN_UNITS`` such experiments or
#: more. A single passaged arm separates them only by the curvature of its growth and never qualifies.
SLOW_RATIO = 0.75


def pace_arm_table(frame: pl.DataFrame, group: str) -> pl.DataFrame:
    """``arm_table`` per series over the pooled samples (``pace_samples``), with ``series`` and the standard error of
    each score's slope per 100 days (``<score>_se``); series without days give no arms."""
    keys = ["subexperiment", "donor", "arm"]
    parts = []
    for (series,), s in frame.drop_nulls("days").group_by("series", maintain_order=True):
        missing = [f"{x}_{group}" for x in SCORES if f"{x}_{group}" not in s.columns]
        s = s.with_columns(pl.lit(None, dtype=pl.Float64).alias(c) for c in missing)
        arms = arm_table(s, group)
        if arms.height:
            se = [
                dict(zip(keys, k, strict=True))
                | {
                    f"{x}_se": 100 * _fit(a["days"].to_numpy(), a[f"{x}_{group}"].cast(pl.Float64).to_numpy())[1]
                    for x in SCORES
                }
                for k, a in s.group_by(keys, maintain_order=True)
            ]
            arms = arms.join(pl.DataFrame(se), on=keys, how="left", maintain_order="left")
            parts.append(arms.with_columns(series=pl.lit(series)))
    return pl.concat(parts, how="diagonal_relaxed")


def separating_experiments(arms: pl.DataFrame) -> pl.DataFrame:
    """Per series: experiments, those that separate doublings from days, and whether the series is ``primary``."""
    rows = []
    for (series,), s in arms.group_by("series", maintain_order=True):
        separating = 0
        experiments = s.partition_by("subexperiment", "donor")
        for e in experiments:
            r = e["rate_pd_per_day"].to_numpy()
            r = r[np.isfinite(r)]
            separating += bool(r.size >= 2 and r.max() > DIVIDING and r.min() <= SLOW_RATIO * r.max())
        rows.append(
            {
                "series": series,
                "experiments": len(experiments),
                "separating": separating,
                "primary": separating >= MIN_UNITS,
            }
        )
    return pl.DataFrame(rows)


def _between_weights(x: np.ndarray, y: np.ndarray, se: np.ndarray) -> np.ndarray:
    """1 / (se^2 + tau^2), with tau^2 the between-arm variance that brings the weighted residual sum of squares of
    ``y`` on ``x`` down to its degrees of freedom (Paule-Mandel); 0 when the arms scatter no more than their errors."""
    se2 = np.maximum(se, 1e-3 * np.median(se) + 1e-12) ** 2
    df = y.size - x.shape[1]

    def excess(tau2: float) -> float:
        root = 1 / np.sqrt(se2 + tau2)
        coef, *_ = np.linalg.lstsq(x * root[:, None], y * root, rcond=None)
        return float((((y - x @ coef) * root) ** 2).sum() - df)

    if df < 1 or excess(0.0) <= 0:
        return 1 / se2
    low, high = 0.0, float(np.var(y)) * y.size
    for _ in range(25):
        mid = (low + high) / 2
        low, high = (mid, high) if excess(mid) > 0 else (low, mid)
    return 1 / (se2 + high)


def rate_space(arms: pl.DataFrame) -> dict[str, float]:
    """Drift per 100 days of each arm = c0 + c1 x its division rate (RM46, step 2). ``c0`` is the intercept of that
    straight line, an estimate of the drift without division; ``measured`` is the mean over the arrested arms
    themselves (contact inhibition, rate at or below ``DIVIDING``), and ``c0 less measured`` their difference, which
    a straight line would make 0. Keys ``arms|weights|scope|score|term``.

    ``arms``: every arm, or the dividing ones alone (no arrested agent, rate above ``DIVIDING``; c0 is then an
    extrapolation). ``weights``: ``span`` = samples x days_span^2 (set before the run; it leaves the scatter between
    arms out, so a few long arms carry it), ``between`` = 1 / (se^2 + tau^2), or ``equal``. ``scope``: one c0, or one
    per series with c1 shared. ``floor_share`` is c0 over the drift fitted at the median dividing rate (of all arms,
    or of the series); ``set_share`` (Q, P) is the set's c0 or doubling term over that of the look-alikes, below 0
    where the set drifts less. A ratio whose denominator is not above 0 is NaN."""
    out: dict[str, float] = {}
    nan = float("nan")
    rate = arms["rate_pd_per_day"].to_numpy()
    series = arms["series"].to_numpy()
    held = arms["agent"].is_in(ARREST).to_numpy()
    dividing = (rate > DIVIDING) & ~held
    contact = (arms["agent"] == "Contact_Inhibition").to_numpy() & (rate <= DIVIDING)
    span = arms["samples"].to_numpy() * arms["days_span"].to_numpy() ** 2
    for score in ("C", "Q", "B", "P"):
        y = arms[f"{score}_per_100_days"].cast(pl.Float64).fill_null(np.nan).to_numpy()
        se = arms[f"{score}_se"].cast(pl.Float64).fill_null(np.nan).to_numpy()
        for which, keep in (("all", np.isfinite(rate)), ("dividing", dividing)):
            ok = keep & np.isfinite(y) & np.isfinite(se)
            if ok.sum() < 5 or np.ptp(rate[ok]) == 0:
                continue
            for scope, levels in (("shared", ["shared"]), ("series", sorted(set(series[ok])))):
                dummies = [np.ones(ok.sum()) if g == "shared" else (series[ok] == g) * 1.0 for g in levels]
                x = np.column_stack([*dummies, rate[ok]])
                if np.linalg.matrix_rank(x) < x.shape[1]:
                    continue
                weightings = {
                    "span": span[ok],
                    "between": _between_weights(x, y[ok], se[ok]),
                    "equal": np.ones(ok.sum()),
                }
                for weights, w in weightings.items():
                    root = np.sqrt(w / w.mean())
                    coef, *_ = np.linalg.lstsq(x * root[:, None], y[ok] * root, rcond=None)
                    key = f"{which}|{weights}|{scope}|{score}"
                    out[f"{key}|per_10_pd"] = float(coef[-1]) / 10  # per 100 days per (PD a day) = per 100 PD
                    if scope == "shared":
                        out[f"{key}|arms"] = float(ok.sum())
                    for g, c in zip(levels, coef, strict=False):
                        out[f"{key}|c0 {g}"] = float(c)
                        own = ok if g == "shared" else ok & (series == g)
                        rates = rate[own & dividing]
                        if score in ("C", "B"):
                            total = c + coef[-1] * np.median(rates) if rates.size else nan
                            out[f"{key}|floor_share {g}"] = float(c / total) if total > 0 else nan
                            still = own & contact
                            if which == "all" and still.any():
                                measured = float(np.average(y[still], weights=w[still[ok]]))
                                out[f"{key}|measured {g}"] = measured
                                out[f"{key}|c0 less measured {g}"] = float(c) - measured
                        else:
                            base = f"{which}|{weights}|{scope}|{'C' if score == 'Q' else 'B'}"
                            for name, term, v in (("c0", f"c0 {g}", c), ("per_10_pd", "per_10_pd", coef[-1] / 10)):
                                den = out.get(f"{base}|{term}", nan)
                                out[f"{key}|set_share {name} {g}"] = float(v / den) if den > 0 else nan
    return out


def rate_space_effects(arms: pl.DataFrame, rng: np.random.Generator, draws: int = DRAWS) -> pl.DataFrame:
    """``rate_space`` with 95 % intervals from resampling lines within each series; none for a term of one series
    with fewer than ``MIN_LINES_CI`` lines, nor for a ratio undefined in too many draws."""
    point = rate_space(arms)
    boot = [rate_space(_resample_within_series(arms, rng)) for _ in range(draws)]
    lines = {n: f["donor"].n_unique() for (n,), f in arms.group_by("series")}
    rows = []
    for k, v in point.items():
        which, weights, scope, score, term = k.split("|", 4)
        row = {"arms": which, "weights": weights, "scope": scope, "score": score, "term": term, "estimate": v}
        few = any(term.endswith(f" {n}") and c < MIN_LINES_CI for n, c in lines.items())
        if few:
            row |= {"ci_low": np.nan, "ci_high": np.nan, "valid_draws": 0, "note": "too few lines"}
        elif term != "arms":
            lo, hi, valid = _ci(np.array([b.get(k, np.nan) for b in boot], dtype=float), v)
            row |= {"ci_low": lo, "ci_high": hi, "valid_draws": valid}
            if "share" in term and valid < UNDEFINED_SHARE * draws:
                row |= {"ci_low": np.nan, "ci_high": np.nan, "note": "denominator not above 0 in too many draws"}
        rows.append(row)
    return pl.DataFrame(rows, infer_schema_length=None)


def run_pace_primary(ctx: Context) -> list[Path]:
    """``entropy-age figures culture_pace_primary`` (after ``figures passage_pipelines passage_others``): the shared
    model on the series that separate doublings from days, and the floor from arms in rate space. Tables only."""
    paths = {s: ctx.paths.output / f / "sample_scores.parquet" for s, f in PACE_SOURCES.items()}
    others_path = ctx.paths.output / OTHERS / "sample_scores.parquet"
    missing = [str(p) for p in [*paths.values(), others_path] if not p.exists()]
    if missing:
        print(f"culture_pace_primary: {', '.join(missing)} missing. Nothing was run.", file=sys.stderr)
        return []
    frames = {s: pl.read_parquet(p) for s, p in paths.items()}
    others = pl.read_parquet(others_path)
    frames |= {n: f for (n,), f in others.group_by("series", maintain_order=True)}
    pooled = pace_samples(frames)
    out = ctx.out_dir("culture_pace_primary")
    effects, floors = [], []
    for j, group in enumerate(GROUPS):
        arms = pace_arm_table(pooled, group)
        rule = separating_experiments(arms)
        chosen = rule.filter("primary")["series"].to_list()
        if not chosen:
            print("culture_pace_primary: no series meets the rule. Nothing was run.", file=sys.stderr)
            return []
        primary = pooled.filter(pl.col("series").is_in(chosen))
        effects.append(pace_effects(primary, group, ctx.rng(5400 + j)))
        for k, (name, a) in enumerate((("primary", arms.filter(pl.col("series").is_in(chosen))), ("every", arms))):
            f = rate_space_effects(a, ctx.rng(5500 + 10 * j + k))
            floors.append(f.with_columns(series_used=pl.lit(name), group=pl.lit(group)))
    return [
        write_table(rule, out / "series_rule"),
        write_table(pl.concat(effects, how="diagonal"), out / "pace_effects"),
        write_table(pl.concat(floors, how="diagonal"), out / "rate_space", csv_max_rows=2000),
    ]


def run_pace(ctx: Context) -> list[Path]:
    """``entropy-age figures culture_pace`` (after ``figures passage_pipelines`` and ``figures passage_others``):
    the model of look-alike drift and the housekeeping gap on doublings and days shared by every rebuilt culture
    series, and the mortal-against-immortal contrasts."""
    out = ctx.out_dir("culture_pace")
    paths = {s: ctx.paths.output / f / "sample_scores.parquet" for s, f in PACE_SOURCES.items()}
    others_path = ctx.paths.output / OTHERS / "sample_scores.parquet"
    missing = [str(p) for p in [*paths.values(), others_path] if not p.exists()]
    if missing:
        print(
            f"culture_pace: per-sample scores missing ({', '.join(missing)}); run `entropy-age figures "
            "passage_pipelines passage_others` first. Nothing was run.",
            file=sys.stderr,
        )
        return []
    frames = {s: pl.read_parquet(p) for s, p in paths.items()}
    others = pl.read_parquet(others_path)
    frames |= {n: f for (n,), f in others.group_by("series", maintain_order=True)}
    pooled = pace_samples(frames)
    no_days = pooled.filter(pl.col("days").is_null())["series"].unique().sort().to_list()
    if no_days:
        print(f"culture_pace: no days recorded in {', '.join(no_days)}: doublings-only fits there", file=sys.stderr)
    effects, mortal = [], []
    endicott = frames["Endicott primary cells (GSE197512)"]
    for j, group in enumerate(GROUPS):
        effects.append(pace_effects(pooled, group, ctx.rng(5000 + j)))
        mortal.append(mortal_immortal(mortal_frames(others, endicott), group, ctx.rng(5100 + j)))
        print(f"culture_pace: {group} done", file=sys.stderr, flush=True)
    effects_t, mortal_t = pl.concat(effects, how="diagonal"), pl.concat(mortal, how="diagonal")
    write_table(effects_t, out / "pace_effects")
    write_table(mortal_t, out / "mortal_immortal")
    write_table(pace_sizes(pooled), out / "sizes")
    solo = ctx.paths.output / "solo_wcgw_culture" / "array_scores.parquet"
    if solo.exists():
        write_table(mitotic_loss(pl.read_parquet(solo)), out / "mitotic_loss")
    else:
        print(f"culture_pace: {solo} missing; the mitotic-loss check is NOT run", file=sys.stderr)
    return [_pace_figure(ctx, pooled, effects_t, mortal_t)]


def _pace_figure(ctx: Context, pooled: pl.DataFrame, effects: pl.DataFrame, mortal: pl.DataFrame) -> Path:
    plots.apply_style()
    fig, axes = plots.panels(3, ncols=3, size=4.2)
    e = effects.filter((pl.col("group") == "housekeeping") & (pl.col("score") == "C"))
    for ax, term, title in (
        (axes[0], "per_10_pd", "Look-alike drift C per 10 doublings"),
        (axes[1], "per_100_days", "C per 100 days at fixed doublings"),
    ):
        rows = e.filter((pl.col("model") == "series") & pl.col("key").str.ends_with(term))
        shared = e.filter((pl.col("model") == "shared") & (pl.col("key") == term))
        labels = []
        for i, r in enumerate(rows.iter_rows(named=True)):
            labels.append(r["key"].split("|")[0].split(" (")[0][:28])
            if r["ci_low"] is not None and np.isfinite(r["ci_low"]):
                ax.plot([r["ci_low"], r["ci_high"]], [i, i], color=plots.PALETTE[0], lw=0.9)
            ax.scatter([r["estimate"]], [i], s=14, color=plots.PALETTE[0])
        if shared.height:
            r = shared.row(0, named=True)
            i = rows.height
            labels.append("shared model")
            ax.plot([r["ci_low"], r["ci_high"]], [i, i], color=plots.ACCENT, lw=1.2)
            ax.scatter([r["estimate"]], [i], s=18, color=plots.ACCENT, marker="D")
        ax.set_yticks(range(len(labels)), labels, fontsize=6)
        ax.axvline(0, color=plots.MUTED, lw=0.6)
        ax.set_title(title, fontsize=9)
    ax = axes[2]
    m = mortal.filter(
        (pl.col("group") == "housekeeping")
        & (pl.col("measure") == "share_PB")
        & pl.col("window").str.starts_with("doublings")
    )
    for i, r in enumerate(m.iter_rows(named=True)):
        if r["ci_low"] is not None and np.isfinite(r["ci_low"]):
            ax.plot([r["ci_low"], r["ci_high"]], [i, i], color=plots.PALETTE[2], lw=0.9)
        ax.scatter([r["estimate"]], [i], s=14, color=plots.PALETTE[2])
    ax.set_yticks(
        range(m.height), [f"{r['series'][:10]} {r['cells'][:24]}" for r in m.iter_rows(named=True)], fontsize=6
    )
    ax.axvline(0, color=plots.MUTED, lw=0.6)
    ax.set(xlabel="Gap over look-alike drift per doubling (P/B)")
    ax.set_title("Mortal against immortal, shared doublings", fontsize=9)
    for ax, letter in zip(axes, "abc", strict=True):
        plots.label_panel(ax, letter)
    fig.suptitle(
        "Drift paced by division, with a part that accrues per day", x=0.02, ha="left", fontsize=11, fontweight="bold"
    )
    fig.tight_layout()
    return plots.save(fig, ctx.figure_path("culture_pace"))


# ----------------------------------------------------------------------------- mitotic clocks on the culture arrays
#: the series the mitotic clocks are scored on (theory run 02, "epiTOC counts noise"): the two whose arms pull
#: doublings and days apart, by their pace label -> GEO accession of the R SeSAMe rebuild
CLOCK_SERIES = {
    "Sturm dermal fibroblasts (GSE179847)": "GSE179847",
    "Endicott primary cells (GSE197512)": "GSE197512",
}
CLOCK_COVARIATE = "B_housekeeping"


def culture_clock_scores(paths, series: dict[str, str] = CLOCK_SERIES) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Every mitotic clock of ``mitotic_clocks`` on each series' rebuilt arrays (only the clocks' CpGs are read):
    (wide frame ``sample`` x clock, coverage frame per series and clock). A clock failing the coverage rule in a
    series is absent there, never filled."""
    from entropy_age.data import reprocessed
    from entropy_age.experiments import mitotic_clocks

    coef = mitotic_clocks.load(paths.root)
    if coef is None:
        raise FileNotFoundError(f"no mitotic clock coefficients in {mitotic_clocks.DIR}")
    wanted = mitotic_clocks.cpgs(coef)
    wide, cover = [], []
    for label, gse in series.items():
        betas = reprocessed.read_betas(paths, gse, probes=wanted).rename({"probe": "cpg"})
        samples = betas.columns[1:]
        long, coverage = mitotic_clocks.score(betas, samples, coef)
        cover.append(coverage.with_columns(series=pl.lit(label)))
        wide.append(long.pivot(on="clock", index="sample", values="prediction").with_columns(series=pl.lit(label)))
    return pl.concat(wide, how="diagonal"), pl.concat(cover, how="diagonal")


def clock_pace_quantities(frame: pl.DataFrame, clocks: list[str]) -> dict[str, float]:
    """Per clock: its slopes per 10 doublings and per 100 days (one intercept per experiment, as ``pace_fit``), then
    the same with ``CLOCK_COVARIATE`` held (the doubling term at fixed look-alike drift, and B's own coefficient), and
    per series with B held."""
    out: dict[str, float] = {}
    for clock in clocks:
        for model, cov in (("doublings + days", ()), ("doublings + days + B", (CLOCK_COVARIATE,))):
            fit = pace_fit(frame, clock, covariates=cov)
            out |= {f"{clock}|{model}|shared|{k.split('|', 1)[1]}": v for k, v in fit.items() if "|" in k}
            out |= {f"{clock}|{model}|shared|{k}": v for k, v in fit.items() if "|" not in k}
            by = pace_fit(frame, clock, by_series=True, covariates=cov)
            out |= {f"{clock}|{model}|series|{k}": v for k, v in by.items() if "|" in k and not k.startswith("all|")}
    return out


def clock_pace(frame: pl.DataFrame, clocks: list[str], rng: np.random.Generator, draws: int = DRAWS) -> pl.DataFrame:
    """``clock_pace_quantities`` with 95 % intervals from resampling lines within each series."""
    point = clock_pace_quantities(frame, clocks)
    boot = [clock_pace_quantities(_resample_within_series(frame, rng), clocks) for _ in range(draws)]
    rows = []
    for k, v in point.items():
        clock, model, scope, term = k.split("|", 3)
        row = {"clock": clock, "model": model, "scope": scope, "term": term, "estimate": v}
        if term not in COUNTS:
            lo, hi, valid = _ci(np.array([b.get(k, np.nan) for b in boot], dtype=float), v)
            row |= {"ci_low": lo, "ci_high": hi, "valid_draws": valid}
        rows.append(row)
    return pl.DataFrame(rows, infer_schema_length=None)


def run_clock_pace(ctx: Context) -> list[Path]:
    """``entropy-age figures culture_clocks`` (after ``figures passage_pipelines``): the mitotic clocks scored on
    the Sturm and Endicott rebuilt arrays, against doublings and days, and with look-alike drift held. Writes
    ``culture_pace/clock_scores``, ``clock_coverage`` and ``clock_effects``."""
    paths = {s: ctx.paths.output / PACE_SOURCES[s] / "sample_scores.parquet" for s in CLOCK_SERIES}
    missing = [str(p) for p in paths.values() if not p.exists()]
    if missing:
        print(f"culture_clocks: {', '.join(missing)} missing; run `figures passage_pipelines` first.", file=sys.stderr)
        return []
    pooled = pace_samples({s: pl.read_parquet(p) for s, p in paths.items()})
    scores, coverage = culture_clock_scores(ctx.paths)
    clocks = [c for c in scores.columns if c not in ("sample", "series")]
    frame = pooled.join(scores.drop("series"), on="sample", how="left", maintain_order="left")
    unscored = frame.filter(pl.all_horizontal(pl.col(c).is_null() for c in clocks)).height
    if unscored:
        print(f"culture_clocks: {unscored} pace samples have no clock score (not in the rebuild's QC)", file=sys.stderr)
    out = ctx.out_dir("culture_pace")
    write_table(scores, out / "clock_scores")
    write_table(coverage, out / "clock_coverage")
    return [write_table(clock_pace(frame, clocks, ctx.rng(5300)), out / "clock_effects")]
