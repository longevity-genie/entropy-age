import polars as pl

from entropy_age.experiments.series import groups_of, sample_table, specs


def test_every_description_file_parses_and_names_its_columns():
    for name, spec in specs().items():
        assert {"accession", "age", "groups"} <= set(spec), name
        assert all(isinstance(filters, dict) for filters in spec["groups"].values()), name


def test_groups_keep_one_passing_array_per_donor():
    chars = pl.DataFrame(
        {
            "sample": ["a", "b", "c", "d", "e"],
            "age": ["30", "40", "50", "x", "60"],
            "Sex": ["F", "F", "M", "M", "M"],
            "dx": ["Control", "Control", "Case", "Control", "Control"],
        }
    )
    spec = {
        "age": "age",
        "sex": "Sex",
        "donor": "title:^(\\w+)_",
        "hold": ["dx"],
        "groups": {"controls": {"dx": "Control"}, "all": {}},
    }
    table = sample_table(chars, ["D1_x", "D1_y", "D2_x", "D3_x", "D4_x"], spec)
    assert table["donor"].to_list() == ["D1", "D1", "D2", "D4"]  # d has no age
    groups = groups_of(table, spec, usable=["b", "c", "e"], exclude={"D4"})
    assert groups["controls"]["sample"].to_list() == ["b"]  # a failed detection, D4 is excluded
    assert groups["all"]["sample"].to_list() == ["b", "c"]


def test_donor_interval_brackets_the_point_estimate():
    import numpy as np

    from entropy_age.experiments.series import donor_intervals
    from entropy_age.protection import matched_scores
    from entropy_age.stochasticity import drift_metrics

    rng = np.random.default_rng(3)
    donors, cpgs = 80, 600
    ages = rng.uniform(20, 80, donors)
    in_set = np.arange(cpgs) < 150
    drift = np.where(in_set, 0.0004, 0.0012)  # the set gains spread a third as fast
    x = np.clip(0.3 + rng.normal(0, 1, (donors, cpgs)) * (0.02 + drift * (ages[:, None] - 20)), 0.01, 0.99)
    feats = [f"c{i}" for i in range(cpgs)]
    island = np.zeros(cpgs, bool)
    cov = np.empty((donors, 0))
    out = donor_intervals(x, ages, cov, feats, island, {"set": (in_set, None)}, 60, rng)
    lo, hi, kept = out[("all", "dispersion_slope", "set")]
    assert kept == 60
    full = drift_metrics(x, ages, feats, covariates=None, spearman=False)
    values = full["dispersion_slope"].to_numpy()
    strata = np.char.add(
        "False|",
        __import__("entropy_age.stochasticity", fromlist=["x"])
        .baseline_strata(full["baseline"].to_numpy(), 10)
        .astype(str),
    )
    point = float(matched_scores(values[None, :], in_set, strata)[0][0]) / float(values.std())
    assert lo < point < hi and point < 0
    assert abs((lo + hi) / 2 - point) < 0.35 * abs(point)  # not pulled toward zero


def _band_fixture(seed: int = 5):
    import numpy as np

    rng = np.random.default_rng(seed)
    donors, cpgs = 70, 500
    ages = rng.uniform(20, 80, donors)
    level = rng.uniform(0.02, 0.98, cpgs)  # young levels across the whole range, so each band is a strict subset
    in_set = np.arange(cpgs) % 4 == 0
    drift = np.where(in_set, 0.0004, 0.0012)
    x = np.clip(level + rng.normal(0, 1, (donors, cpgs)) * (0.02 + drift * (ages[:, None] - 20)), 0.001, 0.999)
    feats = [f"c{i}" for i in range(cpgs)]
    island = np.arange(cpgs) % 3 == 0
    membership = pl.DataFrame(
        {"feature": [f for f, s in zip(feats, in_set, strict=True) if s], "group": "housekeeping"}
    ).with_columns(gene=pl.format("g{}", pl.int_range(pl.len()) // 2))
    return rng, x, ages, feats, island, in_set, membership


def test_series_bands_add_20_80_and_leave_the_other_bands_unchanged():
    import numpy as np

    from entropy_age.experiments.brain_replication import BANDS, METRICS, group_gaps
    from entropy_age.experiments.series import SERIES_BANDS, donor_intervals
    from entropy_age.stochasticity import drift_metrics

    _, x, ages, feats, island, in_set, membership = _band_fixture()
    cov = np.empty((ages.size, 0))
    island_of = dict(zip(feats, island.tolist(), strict=True))
    old = group_gaps(x, ages, cov, feats, island_of, membership, 30, 7)
    new = group_gaps(x, ages, cov, feats, island_of, membership, 30, 7, bands=SERIES_BANDS)
    assert [r for r in new if r["band"] in BANDS] == old
    baseline = drift_metrics(x, ages, feats, covariates=None, spearman=False)["baseline"].to_numpy()
    inside = (baseline >= 0.2) & (baseline <= 0.8)
    strict = [r for r in new if r["band"] == "20-80 %"]
    assert strict and {r["cpgs"] for r in strict} == {int(inside.sum())}
    assert {r["n_set"] for r in strict} == {int((in_set & inside).sum())}
    assert 0 < inside.sum() < len(feats)

    sets = {"housekeeping": (in_set, None)}
    by_old = donor_intervals(x, ages, cov, feats, island, sets, 20, np.random.default_rng(1), bands=BANDS)
    by_new = donor_intervals(x, ages, cov, feats, island, sets, 20, np.random.default_rng(1))
    assert {k: v for k, v in by_new.items() if k[0] in BANDS} == by_old
    assert {k for k in by_new if k[0] == "20-80 %"} == {("20-80 %", m, "housekeeping") for m in METRICS}
    # the band's interval is the interval of the in-band CpGs alone (per-CpG fits, strata and SD from them)
    sub = {"housekeeping": (in_set[inside], None)}
    alone = donor_intervals(
        x[:, inside],
        ages,
        cov,
        [f for f, k in zip(feats, inside, strict=True) if k],
        island[inside],
        sub,
        20,
        np.random.default_rng(1),
        bands={"20-80 %": (0.0, 1.0)},
    )
    banded = {k: v for k, v in by_new.items() if k[0] == "20-80 %"}
    assert alone.keys() == banded.keys()
    for k, (lo, hi, kept) in alone.items():
        assert kept == banded[k][2] and np.allclose([lo, hi], banded[k][:2], rtol=1e-9, atol=1e-12)


def test_sample_table_refuses_titles_without_a_donor():
    import pytest

    chars = pl.DataFrame({"sample": ["a", "b"], "age": ["30", "40"], "Sex": ["F", "M"]})
    spec = {"age": "age", "sex": "Sex", "donor": "title:^(D\\d+)_", "groups": {"all": {}}}
    with pytest.raises(ValueError, match="do not match"):
        sample_table(chars, ["D1_x", "other"], spec)


def test_age_labels_map_to_numbers():
    """A series with young/old labels and no numeric ages enters age as the mapped value.

    An unmapped label is dropped.
    """
    import polars as pl

    from entropy_age.experiments.series import sample_table

    chars = pl.DataFrame({"sample": ["a", "b", "c"], "tissue": ["H", "H", "H"]})
    spec = {
        "age": "age_group",
        "age_values": {"Young": 0, "Old": 1},
        "donor": "sample",
        "derive": {"age_group": "title:^(\\w+) "},
        "groups": {"all": {"tissue": "H"}},
    }
    table = sample_table(chars, ["Young mouse", "Old mouse", "Middle mouse"], spec)
    assert table.sort("sample")["age"].to_list() == [0.0, 1.0]


def test_age_identifiable_uses_rank():
    """Age fully determined by chip is not identifiable; redundant dummy columns do not cost degrees of freedom."""
    import numpy as np

    from entropy_age.experiments.series import age_identifiable

    chips = np.repeat([0, 1, 2, 3], 10)
    ages = chips * 10.0  # each chip holds one age
    cov = np.eye(4)[chips]
    assert not age_identifiable(ages, cov)
    ages_mixed = ages + np.tile(np.arange(10.0), 4)
    assert age_identifiable(ages_mixed, cov)
    assert age_identifiable(ages_mixed, np.column_stack([cov, cov]))  # duplicated columns change nothing


def test_sample_resampled_gaps_gives_paired_share():
    """Donor resampling returns a gap interval per matching and a share interval paired against island x level."""
    import numpy as np

    from entropy_age.experiments.chromatin_match import sample_resampled_gaps
    from entropy_age.experiments.tissue_contrast import Prepared

    rng = np.random.default_rng(5)
    donors, cpgs = 60, 300
    ages = rng.uniform(20, 80, donors)
    in_set = np.arange(cpgs) < 60
    drift = np.where(in_set, 0.0005, 0.0015)
    x = np.clip(0.2 + rng.normal(0, 1, (donors, cpgs)) * (0.02 + drift * (ages[:, None] - 20)), 0.01, 0.99)
    feats = [f"c{i}" for i in range(cpgs)]
    cov = np.empty((donors, 0))
    prepared = Prepared("t", x, ages, cov, feats, np.arange(donors).astype(str), cov)
    strata = np.repeat("a", cpgs)
    variants = {"island x level": strata, "+ other": np.where(np.arange(cpgs) % 2 == 0, "b", "c")}
    rows = sample_resampled_gaps(prepared, np.zeros(donors), {"set": (in_set, None)}, variants, 20, rng)
    by = {r["matching"]: r for r in rows}
    assert set(by) == {"island x level", "+ other"}
    assert by["island x level"]["donor_ci_high"] < 0  # the set drifts less
    assert by["island x level"]["resamples"] == 20
