"""Theory test 8 helpers: class assignment, the class difference interval, the gap's share of matched drift."""

import numpy as np
import polars as pl
import pytest

from entropy_age.experiments.read_entropy_classes import (
    CLASSES,
    _class_setup,
    block_of,
    boot_difference,
    class_of,
    gap_share,
)


def test_class_of_assigns_and_leaves_others_blank():
    groups = np.array([g for gs in CLASSES.values() for g in gs] + ["Hepatocyte|Liver"])
    got = class_of(groups)
    assert got[0] == "post-mitotic" and got[-2] == "renewing" and got[-1] == ""
    assert (got == "post-mitotic").sum() == len(CLASSES["post-mitotic"])


def test_class_of_refuses_a_missing_or_doubled_group():
    with pytest.raises(ValueError, match="absent"):
        class_of(np.array(["Neuronal|Brain"]))
    with pytest.raises(ValueError, match="two classes"):
        class_of(np.array(["a"]), {"x": ("a",), "y": ("a",)})


def test_boot_difference_interval_and_missing():
    a = np.linspace(1.0, 2.0, 101)
    b = np.zeros(101)
    lo, hi, n = boot_difference(a, b)
    assert n == 101 and lo == pytest.approx(1.025) and hi == pytest.approx(1.975)
    a[:60] = np.nan
    assert np.isnan(boot_difference(a, b)[0])


def test_gap_share_needs_a_matched_slope_away_from_zero():
    rng = np.random.default_rng(0)
    boots = np.column_stack([np.full(200, 0.5), 1 + 0.01 * rng.standard_normal(200), np.full(200, -0.5), np.zeros(200)])
    share, lo, hi = gap_share((0.5, 1.0, -0.5, 0.0), boots)
    assert share == pytest.approx(-0.5) and lo < -0.49 and hi > -0.51
    boots[:, 1] = rng.standard_normal(200)  # matched slope indistinguishable from zero: no share
    assert np.isnan(gap_share((0.5, 1.0, -0.5, 0.0), boots)[0])


def test_gap_share_refuses_a_zero_matched_draw():
    boots = np.column_stack([np.zeros(20), np.linspace(1, 2, 20), np.full(20, -0.5), np.zeros(20)])
    boots[3, 1] = 0.0  # interval of the matched slope still excludes zero, but one ratio is undefined
    assert np.isnan(gap_share((0.0, 1.5, -0.5, 0.0), boots)[1])


def test_block_of_joins_donor_sharing_groups():
    got = block_of(np.array(["Alpha|Pancreas", "Delta|Pancreas", "Neuronal|Brain", "T effector cell CD8|Blood"]))
    assert got[0] == got[1] != got[2] and got[2] == "Neuronal|Brain" and got[3].startswith("T cells")


def test_class_setup_keeps_rows_aligned_and_draws_local():
    samples = pl.DataFrame(
        {
            "sample": [f"s{i}" for i in range(6)],
            "age": [20.0, 30.0, 40.0, 50.0, 60.0, 70.0],
            "female": [True, False, True, False, True, False],
            "group": ["A|x", "B|y", "A|x", "B|y", "A|x", "B|y"],
            "tissue": ["x", "y", "x", "y", "x", "y"],
            "lab": ["L"] * 6,
            "class": ["c", "d", "c", "d", "c", "d"],
        }
    )
    counts = np.arange(6)[:, None, None] * np.ones((6, 2, 16))
    sub, cc, group, donors, within, clusters = _class_setup(samples, counts, "d")
    assert sub["sample"].to_list() == ["s1", "s3", "s5"] and cc[:, 0, 0].tolist() == [1, 3, 5]
    assert (group == "B|y").all() and donors.size == 3
    rng = np.random.default_rng(1)
    for draw in (within, clusters):
        rows = draw(rng)
        assert rows.size == 3 and rows.max() < 3
