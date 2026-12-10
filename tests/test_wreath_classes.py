"""Wreath classes: probes land in the right bin, and a gap a class makes closes once the class is matched."""

import numpy as np
import polars as pl
import pytest

from entropy_age.experiments.tissue_contrast import LIFESPAN_METRICS
from entropy_age.experiments.wreath_classes import (
    COARSE,
    NONE,
    WITH_CLASS,
    composition,
    gaps,
    probe_classes,
    summarise,
)


def test_a_probe_gets_the_class_of_the_bin_holding_its_cytosine():
    bins = pl.DataFrame(
        {
            "chrom": ["chr1", "chr1", "chr2"],
            "bin_start": [12251, 12351, 12251],
            "bin_end": [12350, 12450, 12350],
            "methylation_class": [31, 3, 41],
        }
    )
    manifest = pl.DataFrame(
        {
            "Probe_ID": ["first", "last", "next", "other_chrom", "unlabelled", "unmapped"],
            "CpG_chrm": ["chr1", "chr1", "chr1", "chr2", "chr1", None],
            "CpG_beg": ["12250", "12349", "12350", "12300", "99999", None],  # 0-based, as the manifest has them
        }
    )
    found = dict(probe_classes(manifest, bins).iter_rows())
    assert found == {"first": 31, "last": 31, "next": 3, "other_chrom": 41, "unlabelled": NONE}


def test_a_label_file_off_the_grid_is_refused():
    bins = pl.DataFrame({"chrom": ["chr1"], "bin_start": [12250], "bin_end": [12349], "methylation_class": [1]})
    manifest = pl.DataFrame({"Probe_ID": ["a"], "CpG_chrm": ["chr1"], "CpG_beg": ["12250"]})
    with pytest.raises(ValueError, match="do not start at 51"):
        probe_classes(manifest, bins)


def _table(rng, n=6000):
    """CpGs whose drift depends on their class only: class 41 drifts 1 less than the others at any level."""
    klass = rng.choice([41, 17, 5, NONE], size=n, p=[0.2, 0.4, 0.3, 0.1])
    drift = rng.normal(size=n) - 1.0 * (klass == 41)
    frame = pl.DataFrame(
        {
            "feature": [f"cg{i:05d}" for i in range(n)],
            "baseline": rng.uniform(0, 0.3, n),
            "cpg_island": rng.uniform(size=n) < 0.7,
            "wreath_class": klass,
            **{m: drift for m in LIFESPAN_METRICS},
        }
    )
    in_set = np.where(klass == 41, rng.uniform(size=n) < 0.6, rng.uniform(size=n) < 0.05)  # a set mostly of class 41
    plain = rng.uniform(size=n) < 0.1  # a set with no class preference
    membership = pl.concat(
        [
            pl.DataFrame({"feature": frame["feature"].filter(pl.Series(in_set)), "group": "housekeeping"}),
            pl.DataFrame({"feature": frame["feature"].filter(pl.Series(plain)), "group": "non_essential"}),
        ]
    )
    return frame, membership


def test_a_gap_made_by_the_class_closes_when_the_class_is_matched_and_inside_the_class():
    frame, membership = _table(np.random.default_rng(11))
    rows = {(r["scope"], r["matching"], r["group"]): r for r in gaps(frame, membership)}
    metric = LIFESPAN_METRICS[0]

    assert rows[("all CpGs", COARSE, "housekeeping")][metric] < -0.5  # the set looks shielded
    assert abs(rows[("all CpGs", WITH_CLASS, "housekeeping")][metric]) < 0.12  # it was its class
    assert abs(rows[("inside C41", COARSE, "housekeeping")][metric]) < 0.15
    assert abs(rows[("all CpGs", COARSE, "non_essential")][metric]) < 0.12
    assert rows[("all CpGs", COARSE, "C41")][metric] < -0.9  # the class as a set shows its own drift
    in_set = frame["feature"].is_in(membership.filter(pl.col("group") == "housekeeping")["feature"].implode())
    assert rows[("all CpGs", COARSE, "housekeeping")]["n"] == in_set.sum()
    assert rows[("inside C41", COARSE, "housekeeping")]["n"] == (in_set & (frame["wreath_class"] == 41)).sum()


def test_composition_shares_sum_to_one_and_count_the_sets_cpgs():
    frame, membership = _table(np.random.default_rng(12))
    table = composition(frame, membership)
    filled = table.filter(pl.col("cpgs") > 0)
    shares = filled.select(pl.sum_horizontal("C41", "C17", "other_class", "no_class"))
    assert filled.height == 3 and np.allclose(shares.to_series().to_numpy(), 1.0)
    everyone = table.filter(pl.col("group") == "every CpG").row(0, named=True)
    assert everyone["cpgs"] == frame.height
    assert everyone["C41"] == pytest.approx((frame["wreath_class"] == 41).mean())
    house = table.filter(pl.col("group") == "housekeeping").row(0, named=True)
    assert house["C41"] > 2 * everyone["C41"]
    assert table.filter(pl.col("group") == "core_essential")["cpgs"].item() == 0


def test_summary_scales_by_the_spread_and_takes_the_change_against_the_coarse_matching():
    head = {"tissue": "t", "scope": "all CpGs", "group": "housekeeping", "metric": "entropy_slope", "n": 5}
    point = pl.DataFrame(
        [head | {"matching": COARSE, "matched_diff": -0.4}, head | {"matching": WITH_CLASS, "matched_diff": -0.1}]
    )
    boot = pl.concat(
        [
            point.with_columns(matched_diff=pl.col("matched_diff") + shift, boot=pl.lit(seed))
            for seed, shift in enumerate([-0.2, 0.0, 0.2])
        ]
    )
    spread = pl.DataFrame({"tissue": ["t"], "metric": ["entropy_slope"], "sd": [2.0]})
    out = {r["matching"]: r for r in summarise(point, boot, spread).to_dicts()}
    assert out[COARSE]["gap_sd"] == pytest.approx(-0.2) and out[COARSE]["delta_sd"] == pytest.approx(0.0)
    assert out[WITH_CLASS]["gap_sd"] == pytest.approx(-0.05) and out[WITH_CLASS]["delta_sd"] == pytest.approx(0.15)
    assert out[WITH_CLASS]["delta_lo"] == pytest.approx(0.15) and out[WITH_CLASS]["delta_hi"] == pytest.approx(0.15)
    assert out[COARSE]["gap_lo"] < out[COARSE]["gap_sd"] < out[COARSE]["gap_hi"]
