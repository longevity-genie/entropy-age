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
        "Drift per day and per doubling under agents and oxygen (theory test 12)",
        x=0.02,
        ha="left",
        fontsize=11,
        fontweight="bold",
    )
    fig.tight_layout()
    return plots.save(fig, ctx.figure_path("culture_arms"))
