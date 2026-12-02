"""Matplotlib figures in one consistent, print-friendly style."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import polars as pl  # noqa: E402

from entropy_age.clock import ClockMetrics  # noqa: E402

INK = "#1f2933"
MUTED = "#7b8794"
POINT = "#52606d"
ACCENT = "#c2410c"
PALETTE = ("#2563eb", "#c2410c", "#0f766e", "#7c3aed", "#b45309", "#be185d", "#4d7c0f")


def apply_style() -> None:
    plt.rcParams.update(
        {
            "figure.dpi": 110,
            "savefig.dpi": 200,
            "savefig.bbox": "tight",
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.titleweight": "bold",
            "axes.labelsize": 9,
            "axes.edgecolor": MUTED,
            "axes.labelcolor": INK,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "legend.frameon": False,
            "legend.fontsize": 8,
        }
    )


#: printed widths in inches (Clinical Epigenetics: one column of 85 mm, the page of 170 mm)
COLUMN = 85 / 25.4
PAGE = 170 / 25.4


def print_style() -> None:
    """The house style for a figure drawn at the width it prints: every font size below is the printed size (7 pt
    text, 7.5 pt panel titles, nothing under 6.5 pt), lines thin enough for that size, 300 dpi, and the PNG exactly
    as wide as the figure (no tight trimming), so a figure made ``PAGE`` wide prints at 100 %."""
    apply_style()
    plt.rcParams.update(
        {
            "savefig.dpi": 300,
            "savefig.bbox": "standard",
            "font.size": 7,
            "axes.titlesize": 7.5,
            "axes.labelsize": 7,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 7,
            "legend.title_fontsize": 7,
            "figure.titlesize": 8,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "xtick.major.size": 2.5,
            "ytick.major.size": 2.5,
            "lines.linewidth": 1.0,
            "lines.markersize": 4,
        }
    )


def panel_letter(ax: plt.Axes, letter: str) -> None:
    """A panel letter at printed size (9 pt bold) at the top left of the panel, left of its y tick labels, level
    with its title."""
    from matplotlib.transforms import Bbox

    def corner(renderer):
        boxes = [ax.get_window_extent(renderer)]
        if ax.yaxis.get_visible() and (ylabels := ax.yaxis.get_tightbbox(renderer)) is not None:
            boxes.append(ylabels)
        return Bbox.union(boxes)

    ax.annotate(  # out of the layout: it sits on the tick labels' and title's room, which the layout makes
        letter,
        xy=(0, 1),
        xycoords=corner,
        xytext=(0, plt.rcParams["axes.titlepad"]),
        textcoords="offset points",
        fontsize=9,
        fontweight="bold",
        color=INK,
        ha="left",
        va="baseline",
        annotation_clip=False,
    ).set_in_layout(False)


#: an interval wider than this many SD is not estimable (the within-chip dispersion resamples, whose chips leave the
#: slope nearly unidentified, reach 10^12); it is drawn to the axis edge with an arrow so that it does not set the scale
UNBOUNDED_SD = 5.0


def contrast_rows(ax: plt.Axes, frame: pl.DataFrame, title: str, xlabel: str) -> None:
    """Contrasts at printed size, one row each (columns ``label``, ``difference``, ``ci_low``, ``ci_high``), accent
    where the interval excludes zero; intervals past ``UNBOUNDED_SD`` are clipped to the axis and end in an arrow."""
    bounded = frame.filter((pl.col("ci_low").abs() <= UNBOUNDED_SD) & (pl.col("ci_high").abs() <= UNBOUNDED_SD))
    lim = 1.08 * float(
        max(bounded["ci_low"].abs().max(), bounded["ci_high"].abs().max(), frame["difference"].abs().max())
    )
    clipped = False
    for y, row in enumerate(frame.iter_rows(named=True)):
        color = ACCENT if row["ci_high"] < 0 or row["ci_low"] > 0 else MUTED
        lo, hi = max(row["ci_low"], -lim), min(row["ci_high"], lim)
        ax.plot([lo, hi], [y, y], color=color, lw=0.9)
        ax.scatter([row["difference"]], [y], color=color, s=8, zorder=3)
        for end, edge, marker in ((row["ci_low"], -lim, "<"), (row["ci_high"], lim, ">")):
            if abs(end) > lim:
                ax.plot([edge], [y], marker=marker, color=color, ms=3)
                clipped = True
    ax.set_xlim(-lim, lim)
    ax.axvline(0, color=MUTED, lw=0.6)
    ax.set_yticks(range(frame.height), frame["label"].to_list(), fontsize=6)
    ax.set_ylim(frame.height - 0.5, -0.5)
    if clipped:
        xlabel += "\n(arrow: interval runs past the axis)"
    ax.set(xlabel=xlabel)
    ax.set_title(title, loc="left", fontsize=7)


def panels(n: int, *, ncols: int | None = None, size: float = 3.0) -> tuple[plt.Figure, np.ndarray]:
    ncols = ncols or n
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(size * ncols, size * nrows), squeeze=False)
    for ax in axes.ravel()[n:]:
        ax.set_visible(False)
    return fig, axes.ravel()


#: cohorts are named by tissue and accession on figures, never by first author: "Hannum" is also a clock, and
#: readers took the blood cohort for the only clock drawn (figures review, 2026-11-24)
COHORT_NAMES = (
    ("blood (Hannum)", "blood (GSE40279)"),
    ("Hannum blood", "blood (GSE40279)"),
    ("cortex (Jaffe)", "cortex (GSE74193)"),
    ("Jaffe cortex", "cortex (GSE74193)"),
    ("(Lunnon)", "(GSE59685)"),
    ("Lunnon ", "GSE59685 "),
)


def cohort_label(text: str) -> str:
    for old, new in COHORT_NAMES:
        text = text.replace(old, new)
    return text


def _relabel(fig: plt.Figure) -> None:
    from matplotlib.text import Text
    from matplotlib.ticker import FixedFormatter, FuncFormatter

    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            fmt = axis.get_major_formatter()
            if isinstance(fmt, FixedFormatter):
                fmt.seq = [cohort_label(str(t)) for t in fmt.seq]
            elif isinstance(fmt, FuncFormatter):  # set_ticklabels with strings
                axis.set_major_formatter(FuncFormatter(lambda x, pos, f=fmt.func: cohort_label(str(f(x, pos)))))
    for text in fig.findobj(Text):
        label = text.get_text()
        if label and cohort_label(label) != label:
            text.set_text(cohort_label(label))


def save(fig: plt.Figure, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    _relabel(fig)
    fig.savefig(path)
    plt.close(fig)
    return path


def label_panel(ax: plt.Axes, letter: str) -> None:
    ax.text(-0.16, 1.06, letter, transform=ax.transAxes, fontsize=12, fontweight="bold", color=INK, va="bottom")


def prediction_scatter(
    ax: plt.Axes,
    true: np.ndarray,
    pred: np.ndarray,
    *,
    metrics: ClockMetrics | None = None,
    title: str | None = None,
    xlabel: str = "Simulated age",
    ylabel: str = "Predicted age",
    identity: bool = True,
    color: str = POINT,
    size: float = 5.0,
) -> None:
    true = np.asarray(true, dtype=float)
    pred = np.asarray(pred, dtype=float)
    ax.scatter(true, pred, s=size, color=color, alpha=0.55, linewidths=0)
    if np.ptp(true) > 0:
        slope, intercept = np.polyfit(true, pred, 1)
        xs = np.linspace(true.min(), true.max(), 50)
        ax.plot(xs, slope * xs + intercept, color=ACCENT, lw=1.4)
    if identity:
        lo = min(true.min(), pred.min())
        hi = max(true.max(), pred.max())
        ax.plot([lo, hi], [lo, hi], ls=":", color=MUTED, lw=1)
    if metrics is not None:
        summary = (
            f"r = {metrics.pearson_r:.2f}\nR² = {metrics.r2:.2f}\nn = {metrics.n}"
            if np.isfinite(metrics.pearson_r)
            else f"no age signal:\nthe fit shrinks to a constant\nn = {metrics.n}"
        )
        ax.text(
            0.04,
            0.96,
            summary,
            transform=ax.transAxes,
            va="top",
            fontsize=8,
            color=INK,
        )
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title)


def sweep_box(
    ax: plt.Axes,
    frame: pl.DataFrame,
    *,
    x: str,
    y: str,
    order: Sequence | None = None,
    labels: Sequence[str] | None = None,
    xlabel: str | None = None,
    ylabel: str | None = None,
    title: str | None = None,
    ylim: tuple[float, float] | None = None,
    seed: int = 0,
) -> None:
    rng = np.random.default_rng(seed)
    order = list(order) if order is not None else frame[x].unique(maintain_order=True).to_list()
    data = [frame.filter(pl.col(x) == level)[y].to_numpy() for level in order]
    ax.boxplot(
        data,
        positions=range(len(order)),
        widths=0.55,
        showfliers=False,
        medianprops={"color": ACCENT, "lw": 1.5},
        boxprops={"color": MUTED},
        whiskerprops={"color": MUTED},
        capprops={"color": MUTED},
    )
    for i, values in enumerate(data):
        ax.scatter(i + rng.uniform(-0.15, 0.15, values.size), values, s=8, color=INK, alpha=0.7, linewidths=0)
    ax.set_xticks(range(len(order)), labels if labels is not None else [str(v) for v in order], rotation=45, ha="right")
    ax.set_xlabel(x if xlabel is None else xlabel)
    ax.set_ylabel(ylabel or y)
    if ylim:
        ax.set_ylim(*ylim)
    if title:
        ax.set_title(title)


def series_scatter(
    ax: plt.Axes,
    x: np.ndarray,
    series: Mapping[str, np.ndarray],
    *,
    xlabel: str = "Simulated age",
    ylabel: str = "Predicted age",
    title: str | None = None,
    size: float = 4.0,
) -> None:
    for (name, y), color in zip(series.items(), PALETTE, strict=False):
        ax.scatter(x, y, s=size, color=color, alpha=0.5, linewidths=0, label=name)
    ax.legend(markerscale=2.5, loc="upper left")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title)


def mean_band(ax: plt.Axes, x: np.ndarray, y: np.ndarray, *, label: str, color: str) -> None:
    """Mean of ``y`` per unique ``x`` with an interquartile band."""
    levels = np.unique(x)
    mean = np.array([y[x == v].mean() for v in levels])
    lo = np.array([np.quantile(y[x == v], 0.25) for v in levels])
    hi = np.array([np.quantile(y[x == v], 0.75) for v in levels])
    ax.plot(levels, mean, color=color, lw=1.6, label=label)
    ax.fill_between(levels, lo, hi, color=color, alpha=0.15, linewidth=0)
