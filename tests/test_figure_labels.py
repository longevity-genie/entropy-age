"""Supplementary figure helpers of the figure review follow-up (2 Dec 2026): readable, unique row labels for the clock
atlas (Figure S23), and contrast rows whose unbounded intervals do not set the axis (Figure S6c)."""

from __future__ import annotations

import polars as pl

from entropy_age import plots
from entropy_age.experiments.clock_atlas import row_label


def test_row_labels_name_platform_and_left_out_cpgs():
    rows = [
        ("lung_450k", "GSE314841", "lung"),
        ("lung_450k_no_field_d10", "GSE314841", "lung"),
        ("lung_450k_no_field_d20", "GSE314841", "lung"),
        ("lung_epic", "GSE314841", "lung"),
        ("lung_epicv2", "GSE314841", "lung"),
        ("tcga_brca_adjacent", "TCGA-BRCA", "breast, next to a tumour (TCGA-BRCA)"),
        ("multi_tissue_mammal40", "GSE184211", "skeletal_muscle"),
    ]
    labels = [row_label(*r) for r in rows]
    assert len(set(labels)) == len(labels)
    assert labels[0] == "lung (GSE314841, 450k)"
    assert labels[1] == "lung (GSE314841, 450k, tumour-field CpGs out (0.10))"
    assert labels[4] == "lung (GSE314841, EPICv2)"
    assert labels[5] == "breast, next to a tumour (TCGA-BRCA)"
    assert labels[6] == "skeletal muscle (GSE184211, mammalian array)"
    assert not any("_" in label for label in labels)


def test_unbounded_interval_does_not_set_the_axis():
    frame = pl.DataFrame(
        {
            "label": ["bounded", "unbounded"],
            "difference": [-0.1, 0.05],
            "ci_low": [-0.3, -1.1e12],
            "ci_high": [0.1, 1.2e12],
        }
    )
    fig, ax = plots.plt.subplots()
    plots.contrast_rows(ax, frame, "t", "x")
    lo, hi = ax.get_xlim()
    assert -0.4 < lo < -0.3 and 0.3 < hi < 0.4
    assert "arrow" in ax.get_xlabel()
    plots.plt.close(fig)


def test_forest_legend_counts_follow_the_table():
    import csv
    import importlib.util
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location("figures_with_legends", root / "scripts" / "figures_with_legends.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    with (root / "docs" / "forest_series.csv").open(newline="") as handle:
        species = [row["species"] for row in csv.DictReader(handle)]
    caption = module.forest_caption()
    assert f"in {len(species)} independent" in caption
    assert f"{species.count('human')} human" in caption and f"{species.count('mouse')} mouse" in caption
