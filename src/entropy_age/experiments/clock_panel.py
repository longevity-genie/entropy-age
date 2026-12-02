"""The clock panel in one figure: how the published clocks relate to each other, to drift and to the shield, and how
each fares beside the shield in the breast-cancer models (figures review 2026-11-24, section 2; Anton: "I want to see
multiple clocks").

Drawn from ``clock_increment``'s tables, no new fitting: ``per_woman`` (each clock's acceleration, the residual on age
among the EPIC-Italy women, standardised; B, F and P per woman) and ``nested_models``.

a. Correlation between the clocks' accelerations, clocks ordered by hierarchical clustering (average linkage on
   1 - r), a strip giving each clock's generation.
b. Each clock's acceleration against B (drift at housekeeping look-alike promoters), F (the shield share) and P (the
   absolute gap), in the same order.

A second figure, Supplementary Figure S27:

a. Odds ratio per SD of each clock alone (M0) and of F once that clock and B are in the model (M2), same chip first.
b. Per-woman disagreement between the adult blood clocks against B and against F.

``entropy-age figures clock_panel`` after ``figures clock_increment``.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl
from scipy.cluster import hierarchy
from scipy.spatial.distance import squareform

from entropy_age import plots
from entropy_age.experiments.clock_increment import GENERATION, PRIMARY, B, F, P
from entropy_age.experiments.common import Context

GEN_COLOURS = {
    "1st: chronological": plots.PALETTE[0],
    "2nd: phenotypic and mortality": plots.PALETTE[1],
    "3rd: pace of ageing": plots.PALETTE[2],
    "mitotic and stochastic": plots.PALETTE[3],
    "other": "#cbd2d9",
}
DESIGN = "same chip first"


def generation(clock: str) -> str:
    return GENERATION.get(clock, "other")


def order_clocks(acc: np.ndarray) -> np.ndarray:
    r = np.corrcoef(acc, rowvar=False)
    dist = np.clip(1 - r, 0, 2)
    np.fill_diagonal(dist, 0)
    link = hierarchy.linkage(squareform(dist, checks=False), "average")
    return hierarchy.leaves_list(link)


def run(ctx: Context) -> list[Path]:
    src = ctx.paths.output / "clock_increment"
    if not (src / "per_woman.parquet").exists():
        print("clock_panel: needs figures clock_increment (per_woman)", file=sys.stderr)
        return []
    women = pl.read_parquet(src / "per_woman.parquet")
    models = pl.read_parquet(src / "nested_models.parquet")
    # age clocks only (the four generations); trait, gestational and disease predictors stay in the tables
    clocks = [
        c.removeprefix("acc ")
        for c in women.columns
        if c.startswith("acc ") and generation(c.removeprefix("acc ")) != "other"
    ]
    acc = women.select([f"acc {c}" for c in clocks]).to_numpy()
    order = order_clocks(acc)
    clocks = [clocks[i] for i in order]
    acc = acc[:, order]
    plots.print_style()
    return [clocks_figure(ctx, clocks, acc, women), cancer_figure(ctx, clocks, women, models)]


def clocks_figure(ctx: Context, clocks: list[str], acc: np.ndarray, women: pl.DataFrame) -> Path:
    """Figure 8, at the page width it prints at: (a) the clocks against each other, (b) against drift."""
    r = np.corrcoef(acc, rowvar=False)
    n = len(clocks)
    measures = [(B, "B drift"), (F, "F shield"), (P, "P gap")]
    fig = plots.plt.figure(figsize=(plots.PAGE, 4.6), layout="constrained")
    grid = fig.add_gridspec(1, 4, width_ratios=[0.35, n * 0.95, 3 * 2.2, 4.6])
    ax_gen = fig.add_subplot(grid[0])
    ax_r = fig.add_subplot(grid[1], sharey=ax_gen)
    ax_d = fig.add_subplot(grid[2], sharey=ax_gen)
    ax_key = fig.add_subplot(grid[3])
    ax_key.axis("off")

    y = np.arange(n)
    ax_gen.barh(y, 1, color=[GEN_COLOURS[generation(c)] for c in clocks], height=1)
    ax_gen.set(yticks=y, yticklabels=clocks, xticks=[], ylim=(n - 0.5, -0.5))
    ax_gen.spines[["left", "bottom"]].set_visible(False)
    ax_gen.tick_params(axis="y", length=0)

    im = ax_r.imshow(r, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    ax_r.set_xticks(y, clocks, rotation=90)
    ax_r.tick_params(axis="y", left=False, labelleft=False)
    ax_r.set_title("Clocks against each other")
    plots.panel_letter(ax_gen, "a")

    strip = np.array(
        [[np.corrcoef(women[f"acc {c}"].to_numpy(), women[m].to_numpy())[0, 1] for m, _ in measures] for c in clocks]
    )
    im_d = ax_d.imshow(strip, cmap="RdBu_r", vmin=-0.6, vmax=0.6, aspect="auto")
    for i in range(n):
        for j in range(len(measures)):
            ax_d.text(
                j,
                i,
                f"{strip[i, j]:+.2f}".replace("+0.", "+.").replace("-0.", "−."),
                ha="center",
                va="center",
                fontsize=7,
                color="white" if abs(strip[i, j]) > 0.35 else plots.INK,
            )
    ax_d.set_xticks(range(len(measures)), [name for _, name in measures], rotation=90)
    ax_d.tick_params(axis="y", left=False, labelleft=False)
    ax_d.set_title("With drift")
    plots.panel_letter(ax_d, "b")

    cax = ax_key.inset_axes((0.06, 0.9, 0.85, 0.035))
    fig.colorbar(im, cax=cax, orientation="horizontal", label="a: r of accelerations")
    cax_d = ax_key.inset_axes((0.06, 0.7, 0.85, 0.035))
    fig.colorbar(im_d, cax=cax_d, orientation="horizontal", label="b: r with drift", ticks=[-0.6, 0, 0.6])
    handles = [plots.plt.Rectangle((0, 0), 1, 1, color=v) for k, v in GEN_COLOURS.items() if k != "other"]
    ax_key.legend(
        handles,
        [k.replace(" and ", "\nand ") for k in GEN_COLOURS if k != "other"],
        title="Clock generation",
        loc="upper left",
        bbox_to_anchor=(0.0, 0.5),
        handlelength=1,
        handletextpad=0.4,
        labelspacing=0.5,
    )
    return plots.save(fig, ctx.figure_path("clock_panel"))


def cancer_figure(ctx: Context, clocks: list[str], women: pl.DataFrame, models: pl.DataFrame) -> Path:
    """Supplementary Figure S27, at the page width it prints at: (a) breast-cancer odds
    ratios of each clock and of the shield given that clock, (b) clock disagreement against drift."""
    fig, (ax_or, ax_dis) = plots.plt.subplots(
        1, 2, figsize=(plots.PAGE, 3.9), layout="constrained", gridspec_kw={"width_ratios": [1.25, 1]}
    )
    prim = models.filter(pl.col("design") == DESIGN)
    rows = {row["clock"]: row for row in prim.iter_rows(named=True)}
    for i, c in enumerate(clocks):
        row = rows.get(c)
        if row is None or row.get("clock_or") is None:
            continue
        colour = GEN_COLOURS[generation(c)]
        ax_or.plot([row["clock_low"], row["clock_high"]], [i - 0.17] * 2, color=colour, lw=0.9)
        ax_or.plot(row["clock_or"], i - 0.17, "o", color=colour, ms=3)
        ax_or.plot([row["F_low"], row["F_high"]], [i + 0.17] * 2, color=plots.INK, lw=0.9)
        ax_or.plot(
            row["F_or_given_B"], i + 0.17, "s", color=plots.INK, ms=2.6, mfc="white" if c != PRIMARY else plots.INK
        )
    ax_or.axvline(1, color=plots.MUTED, lw=0.6, ls="--")
    ax_or.set_xscale("log")
    from matplotlib.ticker import FixedLocator, NullLocator, ScalarFormatter

    ax_or.xaxis.set_major_locator(FixedLocator([0.25, 0.5, 1, 2, 4]))
    ax_or.xaxis.set_major_formatter(ScalarFormatter())
    ax_or.xaxis.set_minor_locator(NullLocator())
    ax_or.set_yticks(range(len(clocks)), clocks)
    ax_or.set_ylim(len(clocks) - 0.5, -0.5)
    ax_or.set(xlabel="Odds ratio per SD (log scale), breast cancer > 2 y after the draw")
    ax_or.set_title("Breast cancer")
    plots.panel_letter(ax_or, "a")

    for measure, name, colour in ((B, "B drift", plots.PALETTE[1]), (F, "F shield", plots.PALETTE[0])):
        x, d = women[measure].to_numpy(), women["disagreement"].to_numpy()
        ax_dis.scatter(x, d, s=3, alpha=0.45, lw=0, color=colour, label=f"{name}, r {np.corrcoef(x, d)[0, 1]:+.2f}")
    ax_dis.set(xlabel="Drift measure (SD)", ylabel="Disagreement between clocks (SD)")
    ax_dis.set_title("Disagreement between clocks")
    ax_dis.legend(loc="upper right", markerscale=2.5, handletextpad=0.2)
    plots.panel_letter(ax_dis, "b")
    from matplotlib.lines import Line2D

    shown = {k: v for k, v in GEN_COLOURS.items() if k != "other"}
    handles = [Line2D([], [], marker="o", ls="-", lw=0.9, ms=3, color=v) for v in shown.values()] + [
        Line2D([], [], marker="s", ls="-", lw=0.9, ms=2.6, color=plots.INK, mfc="white"),
        Line2D([], [], marker="s", ls="-", lw=0.9, ms=2.6, color=plots.INK),
    ]
    names = [f"clock alone, {k}" for k in shown] + [
        "shield F given the clock and B",
        "shield F given PhenoAge (pre-specified) and B",
    ]
    fig.legend(handles, names, loc="outside lower center", ncols=2, handletextpad=0.4)
    return plots.save(fig, ctx.figure_path("clock_panel_cancer"))
