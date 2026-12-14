"""Theory run 03: a clock's housekeeping share against how widely it is valid (``housekeeping_validity``)."""

import numpy as np
import polars as pl
import pytest
from scipy import stats

from entropy_age.experiments.clock_atlas import COMPOSITION_NAMES, TRACKS_AGE_R, housekeeping_validity


def _tables():
    names = list(COMPOSITION_NAMES)[:6]
    kinds = ["chronological", "chronological", "chronological", "chronological", "mortality", "phenotypic"]
    share = [0.30, 0.20, 0.10, 0.05, 0.00, 0.15]
    composition = pl.DataFrame(
        {"clock": [*names, "background"], "kind": [*kinds, "background"], "share_housekeeping": [*share, 0.09]}
    )
    rng = np.random.default_rng(0)
    rows = []
    for name, s in zip(names, share, strict=True):
        atlas_name = COMPOSITION_NAMES[name]
        for g in range(10):
            rows.append(
                {
                    "clock": atlas_name,
                    "group": f"g{g}",
                    "valid": g < int(round(30 * s)),  # more housekeeping CpGs, more valid groups
                    "r_age": float(np.clip(s * 3 + rng.normal(0, 0.05), -1, 1)),
                }
            )
    return composition, pl.DataFrame(rows)


def test_housekeeping_validity_maps_names_and_reads_spearman_from_the_joined_table():
    composition, clocks = _tables()
    joined, table = housekeeping_validity(composition, clocks)
    assert joined.height == 6 and "background" not in joined["composition_name"].to_list()
    assert set(joined["clock"].to_list()) <= set(COMPOSITION_NAMES.values())
    for row in joined.iter_rows(named=True):
        mine = clocks.filter(pl.col("clock") == row["clock"])
        assert row["valid_share"] == pytest.approx(mine["valid"].mean())
        assert row["tracks_age_share"] == pytest.approx((mine["r_age"] > TRACKS_AGE_R).mean())
    every = table.filter((pl.col("subset") == "all clocks") & (pl.col("measure") == "valid_share")).row(0, named=True)
    rho = stats.spearmanr(joined["share_housekeeping"].to_numpy(), joined["valid_share"].to_numpy())[0]
    assert every["spearman"] == pytest.approx(rho) and every["spearman"] > 0.9
    age_trained = table.filter(pl.col("subset") == "age-trained clocks")
    assert (age_trained["clocks"] == 4).all()  # mortality and phenotypic targets left out of that subset


def test_housekeeping_validity_reports_unknown_when_a_measure_does_not_vary():
    composition, clocks = _tables()
    flat = clocks.with_columns(valid=pl.lit(True))
    _, table = housekeeping_validity(composition, flat)
    row = table.filter((pl.col("subset") == "all clocks") & (pl.col("measure") == "valid_share")).row(0, named=True)
    assert np.isnan(row["spearman"])  # no spread: no correlation, never 0
