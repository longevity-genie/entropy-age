"""One page that shows every theory the project put to a test: seven explanations of the shield against twelve tests,
and 26 predictions, each with the outcome that would refute it written down before its verdict.

``entropy-age figures theory_table``. Nothing is computed: the verdicts are those of ``theory/README.md`` (runs 01 and
03), kept in ``theory/mechanism_tests.csv`` and ``theory/prediction_tests.csv``. A word outside the vocabularies below
is refused, so a typing error cannot be drawn as an empty cell.
"""

from __future__ import annotations

import textwrap
from pathlib import Path

import matplotlib.pyplot as plt
import polars as pl
from matplotlib.patches import Rectangle

from entropy_age import plots
from entropy_age.experiments.common import Context

MECHANISMS = {  # column: heading, where it stands after the twelve tests
    "activity": ("Gene\nuse", "fits best"),
    "replication": ("Repair at\ndivision", "sets pace\nin culture"),
    "selection": ("Loss of\nbad cells", "not\nsupported"),
    "erasure": ("Active\nerasure", "open"),
    "polycomb": ("Polycomb\ngain", "not main\ncause"),
    "history": ("Division\nhistory", "deaths,\nnot gap"),
    "artefact": ("Cell mix,\nartefact", "part of\nthe size"),
}
OUTCOMES = {  # word: mark, colour, legend
    "for": ("+", "#0f766e", "the result it predicted"),
    "against": ("−", "#c2410c", "not the result it predicted"),
    "mixed": ("±", "#b45309", "both"),
    "none": ("", "#eef1f4", "does not decide"),
}
VERDICTS = {  # word: label, colour
    "held": ("held up", "#0f766e"),
    "weak": ("held weakly", "#5b8f89"),
    "refuted": ("refuted", "#c2410c"),
    "unknown": ("could not tell", "#7b8794"),
}
HEIGHT = 9.3  # inches, a full page with room for the page number


def read_tables(folder: Path) -> tuple[pl.DataFrame, pl.DataFrame]:
    """The two tables, refused when a cell holds a word without a meaning here."""
    mechanisms = pl.read_csv(folder / "mechanism_tests.csv")
    predictions = pl.read_csv(folder / "prediction_tests.csv")
    for column in MECHANISMS:
        if unknown := set(mechanisms[column]) - set(OUTCOMES):
            raise ValueError(f"mechanism_tests.csv, {column}: no such outcome {sorted(map(str, unknown))}")
    if unknown := set(predictions["verdict"]) - set(VERDICTS):
        raise ValueError(f"prediction_tests.csv: no such verdict {sorted(map(str, unknown))}")
    return mechanisms, predictions


def _text(ax: plt.Axes, x: float, y: float, text: str, width: int = 0, **kwargs) -> None:
    text = "\n".join(textwrap.wrap(text, width)) if width else text
    ax.text(x, y, text, **{"va": "center", "fontsize": 6.5, "color": plots.INK, "linespacing": 1.0, **kwargs})


def _mechanism_panel(ax: plt.Axes, table: pl.DataFrame) -> None:
    n, left, step = len(table), 0.515, (1 - 0.515) / len(MECHANISMS)
    ax.set(xlim=(0, 1), ylim=(n + 1.35, -1.5))
    for k, (heading, standing) in enumerate(MECHANISMS.values()):
        x = left + (k + 0.5) * step
        _text(ax, x, -0.75, heading, ha="center", fontsize=6, fontweight="bold")
        _text(ax, x, n + 0.55, standing, ha="center", fontsize=6, fontstyle="italic")
    _text(ax, 0, -0.75, "Test", fontweight="bold")
    _text(ax, 0.265, -0.75, "What we saw", fontweight="bold")
    _text(ax, 0, n + 0.55, "Where each explanation stands after the tests", fontstyle="italic")
    for i, row in enumerate(table.iter_rows(named=True)):
        _text(ax, 0, i + 0.5, row["test"], 32)
        _text(ax, 0.265, i + 0.5, row["seen"], 32)
        for k, column in enumerate(MECHANISMS):
            mark, colour, _ = OUTCOMES[row[column]]
            ax.add_patch(Rectangle((left + k * step + 0.003, i + 0.06), step - 0.006, 0.88, color=colour, lw=0))
            _text(ax, left + (k + 0.5) * step, i + 0.5, mark, ha="center", color="white", fontsize=9, fontweight="bold")
        ax.axhline(i, color="#dde2e7", lw=0.4, zorder=0)


def _prediction_panel(ax: plt.Axes, table: pl.DataFrame) -> None:
    groups = table["question"].unique(maintain_order=True).to_list()
    ax.set(xlim=(0, 1), ylim=(len(table) + 0.9 * len(groups), 0))
    y = 0.0
    for group in groups:
        _text(ax, 0, y + 0.5, group, fontweight="bold")
        y += 0.9
        for row in table.filter(pl.col("question") == group).iter_rows(named=True):
            label, colour = VERDICTS[row["verdict"]]
            ax.axhline(y, color="#dde2e7", lw=0.4, zorder=0)
            _text(ax, 0.01, y + 0.5, row["prediction"])
            _text(ax, 0.43, y + 0.5, row["seen"])
            ax.add_patch(Rectangle((0.865, y + 0.08), 0.135, 0.84, color=colour, lw=0))
            _text(ax, 0.9325, y + 0.5, label, ha="center", color="white", fontweight="bold")
            y += 1


def draw(mechanisms: pl.DataFrame, predictions: pl.DataFrame, path: Path) -> Path:
    plots.print_style()
    fig = plt.figure(figsize=(plots.PAGE, HEIGHT))
    top = fig.add_axes((0.035, 0.555, 0.95, 0.41))
    bottom = fig.add_axes((0.035, 0.012, 0.95, 0.475))
    _mechanism_panel(top, mechanisms)
    _prediction_panel(bottom, predictions)
    for ax in (top, bottom):
        ax.axis("off")
    counts = predictions["verdict"].value_counts()
    counts = dict(zip(counts["verdict"], counts["count"], strict=True))
    tally = ", ".join(f"{counts.get(v, 0)} {label}" for v, (label, _) in VERDICTS.items())
    titles = (
        (0.978, "a", f"{len(MECHANISMS)} explanations of why active promoters drift less, {len(mechanisms)} tests"),
        (0.503, "b", f"{len(predictions)} predictions, each with a stated way to fail: {tally}"),
    )
    for y, letter, title in titles:
        fig.text(0.008, y, letter, fontsize=9, fontweight="bold", color=plots.INK)
        fig.text(0.035, y, title, fontsize=7.5, fontweight="bold", color=plots.INK)
    x = 0.035
    for mark, colour, label in OUTCOMES.values():
        fig.patches.append(Rectangle((x, 0.5325), 0.017, 0.0115, transform=fig.transFigure, color=colour, lw=0))
        fig.text(x + 0.0085, 0.538, mark, color="white", fontsize=7, fontweight="bold", ha="center", va="center")
        fig.text(x + 0.023, 0.538, label, fontsize=6.5, color=plots.INK, va="center")
        x += 0.235
    fig.savefig(path)
    plt.close(fig)
    return path


def run(ctx: Context) -> list[Path]:
    return [draw(*read_tables(ctx.paths.root / "theory"), ctx.paths.figures / "theory_table.png")]
