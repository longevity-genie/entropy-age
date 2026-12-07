"""The paired table keeps the point estimates' row order (R193: it changed from run to run)."""

import numpy as np
import polars as pl

from entropy_age.experiments.reprocessed_jaffe import with_intervals

KEYS = ["metric", "group", "source"]


def _point(n_metrics: int) -> pl.DataFrame:
    rows = [
        {"metric": f"m{m}", "group": g, "source": s, "matched_diff_sd": float(m)}
        for m in range(n_metrics)
        for g in ("housekeeping", "non_essential", "core_essential")
        for s in ("deposited", "rebuilt")
    ]
    return pl.DataFrame(rows)


def test_rows_stay_in_point_order_whatever_the_order_of_the_intervals():
    point = _point(400)
    order = np.random.default_rng(3).permutation(point.height)
    ci = point.select(*KEYS, lo=pl.col("matched_diff_sd") - 1, hi=pl.col("matched_diff_sd") + 1)[order]
    out = with_intervals(point, ci, KEYS)
    assert out.select(KEYS).equals(point.select(KEYS))
    assert (out["hi"] - out["lo"]).to_list() == [2.0] * point.height
    assert out["lo"].to_list() == (point["matched_diff_sd"] - 1).to_list()


def test_a_key_without_an_interval_is_dropped_and_the_rest_keep_their_order():
    point = _point(2)
    ci = point.select(*KEYS, lo=pl.lit(0.0), hi=pl.lit(1.0)).filter(pl.col("group") != "non_essential")
    out = with_intervals(point, ci, KEYS)
    assert out.select(KEYS).equals(point.filter(pl.col("group") != "non_essential").select(KEYS))


def test_no_point_estimates_gives_no_rows():
    point = _point(1).head(0)
    ci = _point(1).select(*KEYS, lo=pl.lit(0.0), hi=pl.lit(1.0))
    assert with_intervals(point, ci, KEYS).height == 0
