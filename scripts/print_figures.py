"""Redraw the figures from the cached output tables and measure them at their printed width.

Clinical Epigenetics prints a figure one column (85 mm) or the page (170 mm) wide and asks for text of at least 6 pt
at that size and 300 dpi. Every figure here is drawn by its own module from tables an earlier run wrote; nothing is
recomputed. While a figure is saved, every piece of text actually drawn is recorded, and its size is scaled from the
width the PNG was drawn at to the width it prints at. The table printed at the end gives, per figure, the printed
width, the dpi at that width, the smallest text at that width and which text it is.

    uv run python scripts/print_figures.py                 # every figure, into docs/figures
    uv run python scripts/print_figures.py fig8 --out DIR  # one figure, into another folder
    uv run python scripts/print_figures.py --committed     # read output tables as committed (see below)

``--committed`` reads every output table another session has changed in the working tree but not committed from the
last commit instead, so a redraw shows the committed results only.
"""

from __future__ import annotations

import argparse
import importlib.util
import os
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.figure  # noqa: E402
import matplotlib.text  # noqa: E402
from PIL import Image  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
COLUMN_MM, PAGE_MM = 85.0, 170.0


def _script(name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _figures() -> dict[str, tuple[str, float, Callable]]:
    """name -> (file, printed width in mm, drawing function taking the Context)."""
    from entropy_age.experiments import (
        chromatin_match,
        clock_atlas,
        clock_drift,
        clock_panel,
        composition_gaps,
        gill_reprogramming,
        headline_figures,
        human_tissues,
        meer_tissues,
        mouse_tissues,
        placebo_sets,
        probe_robustness,
        rna_tms,
        species_floor,
        species_shield,
        tissue_contrast,
    )

    return {
        "abstract": ("forest_series", PAGE_MM, lambda ctx: _script("forest_series").main()),
        "box1": ("box1_schematic", PAGE_MM, lambda ctx: _script("box1_schematic").main()),
        "fig1": ("tissue_contrast", PAGE_MM, tissue_contrast.redraw),
        "fig2": ("placebo_sets", PAGE_MM, placebo_sets.redraw),
        "fig3": ("species_shield", PAGE_MM, species_shield.redraw),
        "fig4": ("chromatin_match", PAGE_MM, chromatin_match.redraw),
        "fig5": ("expression_shield", PAGE_MM, headline_figures.expression_figure),
        "fig6": ("division_shield", PAGE_MM, headline_figures.division_figure),
        "fig7": ("clock_drift", PAGE_MM, clock_drift.redraw),
        "fig8": ("clock_panel", PAGE_MM, clock_panel.run),
        "figS27": ("clock_panel_cancer", PAGE_MM, clock_panel.run),
        # supplementary figures redrawn from their cached tables (figure review follow-up, 2 Dec)
        "figS5": ("composition_gaps", COLUMN_MM, composition_gaps.redraw),
        "figS6": ("mouse_tissues", PAGE_MM, mouse_tissues.redraw),
        "figS7": ("species_floor", PAGE_MM, species_floor.redraw),
        "figS8": ("gtex_tissues", PAGE_MM, human_tissues.redraw),
        "figS9": ("meer_tissues", PAGE_MM, meer_tissues.redraw),
        "figS13": ("probe_robustness", PAGE_MM, probe_robustness.redraw),
        "figS16": ("gill_reprogramming", PAGE_MM, gill_reprogramming.redraw),
        "figS19a": ("rna_tms", PAGE_MM, rna_tms.redraw),
        "figS23": ("clock_atlas", PAGE_MM, clock_atlas.redraw),
    }


def committed_overlay(scratch: Path) -> Path:
    """A data folder that links to the real one, with the output tables changed since the last commit read from it."""
    data = ROOT / "data"
    changed = subprocess.run(
        ["git", "diff", "--name-only", "HEAD", "--", "data/output"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=True,
    ).stdout.split()
    overlay = scratch / "data"
    overlay.mkdir(parents=True, exist_ok=True)
    for entry in data.iterdir():
        if entry.name != "output" and not (overlay / entry.name).exists():
            (overlay / entry.name).symlink_to(entry)
    out = overlay / "output"
    out.mkdir(exist_ok=True)
    dirty = {Path(c).parts[2] for c in changed}
    for folder in (data / "output").iterdir():
        target = out / folder.name
        if target.exists() or target.is_symlink():
            continue
        if folder.name not in dirty:
            target.symlink_to(folder)
            continue
        target.mkdir()
        for f in folder.iterdir():
            (target / f.name).symlink_to(f)
    for c in changed:
        dest = overlay / Path(c).relative_to("data")
        dest.unlink()
        dest.write_bytes(subprocess.run(["git", "show", f"HEAD:{c}"], cwd=ROOT, capture_output=True, check=True).stdout)
    print(f"reading {len(changed)} changed output tables as committed: {', '.join(changed)}", file=sys.stderr)
    return overlay


class Meter:
    """Records the text drawn while a figure is saved and where the PNG went; can redirect saves to another folder."""

    def __init__(self, out: Path | None) -> None:
        self.out = out
        self.saved: dict[str, tuple[float, str, int, float]] = {}  # stem -> (min pt, text, px wide, dpi)
        self.cut: dict[str, list[str]] = {}  # stem -> text running past the figure's edge
        self._sizes: list[tuple[float, str]] = []
        self._cut: set[str] = set()
        text_draw, savefig = matplotlib.text.Text.draw, matplotlib.figure.Figure.savefig
        meter = self

        def draw(text, renderer):
            if text.get_visible() and text.get_text().strip():
                meter._sizes.append((float(text.get_fontsize()), text.get_text().strip()[:40]))
                if text.figure is not None and text.get_in_layout():
                    box, page = text.get_window_extent(renderer), text.figure.bbox
                    if box.x0 < page.x0 - 1 or box.x1 > page.x1 + 1 or box.y0 < page.y0 - 1 or box.y1 > page.y1 + 1:
                        meter._cut.add(text.get_text().strip()[:40])
            return text_draw(text, renderer)

        def save(fig, fname, *args, **kwargs):
            path = Path(fname)
            if meter.out is not None:
                path = meter.out / path.name
                path.parent.mkdir(parents=True, exist_ok=True)
            meter._sizes, meter._cut = [], set()
            result = savefig(fig, path, *args, **kwargs)
            if matplotlib.rcParams["savefig.bbox"] != "tight" and kwargs.get("bbox_inches") != "tight":
                meter.cut[path.stem] = sorted(meter._cut)
            size, text = min(meter._sizes) if meter._sizes else (float("nan"), "")
            dpi = kwargs.get("dpi") or matplotlib.rcParams["savefig.dpi"]
            dpi = fig.dpi if dpi == "figure" else float(dpi)
            with Image.open(path) as img:
                meter.saved[path.stem] = (size, text, img.size[0], dpi)
            return result

        matplotlib.text.Text.draw = draw
        matplotlib.figure.Figure.savefig = save


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("names", nargs="*", help="figures to draw (default: all)")
    parser.add_argument("--out", type=Path, help="write the PNGs here instead of docs/figures")
    parser.add_argument("--committed", action="store_true", help="read changed output tables as last committed")
    args = parser.parse_args()
    if args.committed:
        scratch = Path(os.environ.get("TMPDIR", "/tmp")) / f"print_figures_{os.getpid()}"
        os.environ["ENTROPY_AGE_DATA"] = str(committed_overlay(scratch))
    meter = Meter(args.out)

    from entropy_age.experiments import Context, Scale
    from entropy_age.paths import ProjectPaths

    ctx = Context(ProjectPaths.default(), Scale.of("paper"), 42)
    if args.committed:
        forest = _script("forest_series")  # it reads data/output by its own constant
        forest.OUT = ctx.paths.output
        sys.modules["forest_series"] = forest
    figures = _figures()
    done = set()
    for name in args.names or list(figures):
        stem, _, draw = figures[name]
        if draw in done:
            continue
        done.add(draw)
        if name == "abstract" and args.committed:
            forest.main()
        else:
            draw(ctx)
    print(f"{'figure':10} {'file':22} {'print mm':>8} {'px':>6} {'dpi':>5} {'min pt':>7}  smallest text")
    for name in args.names or list(figures):
        stem, mm, _ = figures[name]
        if stem not in meter.saved:
            print(f"{name:10} {stem:22} not drawn")
            continue
        size, text, px, dpi = meter.saved[stem]
        drawn_mm = px / dpi * 25.4
        printed = size * mm / drawn_mm
        print(f"{name:10} {stem:22} {mm:8.0f} {px:6d} {px / (mm / 25.4):5.0f} {printed:7.1f}  {text!r}")
        if meter.cut.get(stem):
            print(f"{'':10} cut at the edge: {meter.cut[stem]}")


if __name__ == "__main__":
    main()
