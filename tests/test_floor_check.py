import numpy as np
import polars as pl

from entropy_age.experiments.common import Context, Scale
from entropy_age.experiments.floor_check import BANDS, band_table
from entropy_age.experiments.tissue_contrast import Prepared, _lifespan_metrics
from entropy_age.paths import ProjectPaths


def _cohort(label: str, seed: int) -> tuple[Prepared, pl.DataFrame, pl.DataFrame]:
    rng = np.random.default_rng(seed)
    donors, cpgs = 60, 400
    ages = rng.uniform(20, 80, donors)
    level = rng.uniform(0.02, 0.98, cpgs)
    in_set = np.arange(cpgs) % 4 == 0
    drift = np.where(in_set, 0.0003, 0.0012)  # the set gains spread a quarter as fast, at every level
    x = np.clip(level + rng.normal(0, 1, (donors, cpgs)) * (0.02 + drift * (ages[:, None] - 20)), 0.001, 0.999)
    features = [f"{label}{i}" for i in range(cpgs)]
    sex = rng.integers(0, 2, (donors, 1)).astype(float)
    p = Prepared(label, x, ages, sex, features, np.array([f"d{i}" for i in range(donors)]), sex)
    probes = pl.DataFrame({"cpg": features, "cpg_island": [i % 3 == 0 for i in range(cpgs)]})
    members = [f for f, s in zip(features, in_set, strict=True) if s]
    genes = [f"g{i // 2}" for i in range(len(members))]
    membership = pl.DataFrame({"feature": members, "group": "housekeeping", "gene": genes})
    return p, probes, membership


def test_band_table_counts_each_band_and_brackets_its_gap(tmp_path, monkeypatch):
    monkeypatch.setenv("ENTROPY_AGE_BOOT", "30")
    paths = ProjectPaths(root=tmp_path).ensure()
    ctx = Context(paths, Scale.of("paper"))
    p, probes, membership = _cohort("colon", 11)
    assert band_table(ctx, "floor_check_test", iter([p]), probes, membership, np.random.default_rng(2)) == []
    table = pl.read_csv(paths.output / "floor_check_test" / "gaps_by_band.csv")
    assert set(table["band"]) == set(BANDS) and set(table["tissue"]) == {"colon"}
    baseline = _lifespan_metrics(p)["baseline"].to_numpy()
    in_set = np.isin(p.features, membership["feature"].to_list())
    for name, (lo, hi) in BANDS.items():
        rows = table.filter((pl.col("band") == name) & (pl.col("group") == "housekeeping"))
        inside = (baseline >= lo) & (baseline <= hi)
        assert set(rows["n"]) == {int((in_set & inside).sum())}
        kl = rows.filter(pl.col("metric") == "kl_slope").row(0, named=True)
        assert kl["lo"] < kl["matched_diff_sd"] < kl["hi"] and kl["hi"] < 0  # slower set: shielded in every band
    strict = table.filter(pl.col("band") == "20-80 %")["n"].max()
    assert 0 < strict < table.filter(pl.col("band") == "all levels")["n"].max()
