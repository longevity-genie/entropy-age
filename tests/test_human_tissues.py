import gzip
from pathlib import Path

import numpy as np
import polars as pl
import pytest

from entropy_age.data.cohorts import _fibres, _gtex
from entropy_age.experiments.human_tissues import (
    ADJUSTMENTS,
    FIBRES,
    TURNOVER,
    FibreSet,
    _boot_fibres,
    _boot_gtex,
    _subsample,
    summarise_fibres,
    summarise_gtex,
)
from entropy_age.experiments.tissue_contrast import Prepared, _run_parallel

DONORS = '\t"collaborator_participant_id: GTEX-A"\t"collaborator_participant_id: GTEX-B"'
GTEX_MATRIX = """!Series_title\t"gtex toy"
!Sample_title\t"GTEX-A-1"\t"GTEX-B-1"\t"GTEX-A-2"
!Sample_geo_accession\t"GSM1"\t"GSM2"\t"GSM3"
!Sample_characteristics_ch1{donors}\t"collaborator_participant_id: GTEX-A"
!Sample_characteristics_ch1\t"Sex: 1"\t"Sex: 2"\t"Sex: 1"
!Sample_characteristics_ch1\t"autolysis_score: Mild"\t"autolysis_score: NA"\t"autolysis_score: Severe"
!Sample_characteristics_ch1\t"tissue: Muscle - Skeletal"\t"tissue: Whole Blood"\t"tissue: Colon - Transverse"
!Sample_characteristics_ch1\t"age: 20-29"\t"age: 60-69"\t"age: 20-29"
!Sample_characteristics_ch1\t"smoker_status: Never"\t"smoker_status: Current"\t"smoker_status: Never"
!Sample_characteristics_ch1\t"sample_plate: P1"\t"sample_plate: P2"\t"sample_plate: P1"
!series_matrix_table_begin
"ID_REF"\t"GSM1"\t"GSM2"\t"GSM3"
!series_matrix_table_end
""".replace("{donors}", DONORS)


def _gz(path: Path, text: str) -> Path:
    with gzip.open(path, "wt") as handle:
        handle.write(text)
    return path


def test_gtex_sheet_maps_titles_bins_and_tissues(tmp_path: Path):
    matrix = _gz(tmp_path / "m.txt.gz", GTEX_MATRIX)
    betas = _gz(tmp_path / "b.txt.gz", '"","GTEX-A-2","GTEX-A-1","GTEX-B-1"\n"cg1",0.1,0.2,0.3\n"cg2",0.4,NA,0.6\n')
    samples, frame = _gtex(matrix, betas)
    assert samples["tissue"].to_list() == ["skeletal muscle", "whole blood", "colon"]
    assert samples["age"].to_list() == [25.0, 65.0, 25.0]  # bin midpoints
    assert samples["sex"].to_list() == ["male", "female", "male"]
    assert samples["donor"].to_list() == ["GTEX-A", "GTEX-B", "GTEX-A"]
    assert frame.columns == ["cpg", "GSM3", "GSM1", "GSM2"]  # titles -> accessions
    assert frame["GSM1"].to_list()[1] is None and frame["GSM3"].to_list() == pytest.approx([0.1, 0.4])

    stray = _gz(tmp_path / "s.txt.gz", '"","GTEX-A-1","GTEX-Z-9"\n"cg1",0.1,0.2\n')
    with pytest.raises(ValueError, match="not GEO sample titles"):
        _gtex(matrix, stray)
    odd = _gz(tmp_path / "o.txt.gz", GTEX_MATRIX.replace("Whole Blood", "Brain - Cortex"))
    with pytest.raises(ValueError, match="unknown GTEx tissues"):
        _gtex(odd, betas)


FIBRE_MATRIX = """!Series_title\t"fibre toy"
!Sample_title\t"s1_pre_WM_rep1"\t"f2_pre_WM_rep1"\t"TIIx_pre_rep1"
!Sample_geo_accession\t"GSM1"\t"GSM2"\t"GSM3"
!Sample_characteristics_ch1\t"Sex: male"\t"Sex: female"\t"Sex: not provided"
!Sample_characteristics_ch1\t"sample_id: s1"\t"sample_id: f2"\t"sample_id: Mix"
!series_matrix_table_begin
"ID_REF"\t"GSM1"\t"GSM2"\t"GSM3"
!series_matrix_table_end
"""


def test_fibre_columns_parse_drop_pools_and_average_replicate_probes(tmp_path: Path):
    matrix = _gz(tmp_path / "m.txt.gz", FIBRE_MATRIX)
    header = "Probe_ID,T2X.T2X-Pre,WM.s1-preWM-2,T1.s1-preT1,T2.f2-12wT2,WM.s1-4wWM,T1.Pooled-T1\n"
    rows = "cg2_BC21,0.9,0.5,0.5,0.5,0.5,0.9\ncg1_BC21,0.9,0.2,0.4,0.6,0.8,0.9\ncg1_TC21,0.9,0.4,0.6,0.8,1.0,0.9\n"
    betas = _gz(tmp_path / "b.csv.gz", header + rows)
    samples, frame = _fibres(matrix, betas)
    assert samples["sample"].to_list() == ["WM.s1-preWM-2", "T1.s1-preT1", "T2.f2-12wT2", "WM.s1-4wWM"]
    assert samples["fibre"].to_list() == ["WM", "T1", "T2", "WM"]
    assert samples["timepoint"].to_list() == ["pre", "pre", "12 weeks", "4 weeks"]
    assert samples["replicate"].to_list() == [2, 1, 1, 1]
    assert samples["sex"].to_list() == ["male", "male", "female", "male"]
    assert frame["cpg"].to_list() == ["cg1", "cg2"]
    assert frame.filter(pl.col("cpg") == "cg1").row(0)[1:] == pytest.approx((0.3, 0.5, 0.7, 0.9))

    bad = _gz(tmp_path / "x.csv.gz", "Probe_ID,WM.s1-preWM,T3.s1-preT3\ncg1_BC21,0.1,0.2\n")
    with pytest.raises(ValueError, match="do not parse"):
        _fibres(matrix, bad)


def test_subsample_draws_distinct_rows_of_the_same_size():
    rng = np.random.default_rng(0)
    for n in (47, 224):
        rows = _subsample(rng, n, 32)
        assert rows.size == 32 and np.unique(rows).size == 32 and rows.max() < n
        assert np.all(np.diff(rows) > 0)
    assert _subsample(rng, 20, 32).tolist() == list(range(20))  # a smaller tissue keeps everyone


def _synthetic_gtex(rng: np.random.Generator, features: list[str], members: int, sizes: dict[str, int]):
    """Every CpG drifts toward 0.5 (entropy gain); set members drift less, except in muscle."""
    out = {}
    for tissue, n in sizes.items():
        ages = rng.uniform(25, 75, n)
        level = rng.choice([0.08, 0.92], len(features)) + rng.uniform(-0.05, 0.05, len(features))
        rate = rng.uniform(0.004, 0.008, len(features))
        if TURNOVER[tissue] != "post-mitotic":
            rate[:members] *= 0.3
        drift = (0.5 - level) * np.clip(rate * (ages[:, None] - 20), 0, 1)
        x = np.clip(level + drift + 0.02 * rng.normal(size=(n, len(features))), 0, 1)
        sex = (rng.random(n) < 0.5).astype(float)[:, None]
        p = Prepared(tissue, x, ages, sex, features, np.array([f"{tissue}{i}" for i in range(n)]), sex)
        for adjustment in ADJUSTMENTS:
            out[(tissue, adjustment)] = p
    return out


def test_gtex_bootstrap_finds_the_unprotected_tissue_and_is_reproducible():
    rng = np.random.default_rng(5)
    features = [f"cg{i}" for i in range(400)]
    probes = pl.DataFrame({"cpg": features, "cpg_island": [i % 2 == 0 for i in range(400)]})
    membership = pl.DataFrame({"feature": features[:80], "group": "housekeeping", "gene": "g"})
    sizes = {"colon": 120, "lung": 90, "skeletal muscle": 40}
    tissues = _synthetic_gtex(rng, features, 80, sizes)
    state = {"tissues": tissues, "probes": probes, "membership": membership, "size": 30}
    serial = pl.DataFrame(_run_parallel(_boot_gtex, list(range(12)), 1, state))
    parallel = pl.DataFrame(_run_parallel(_boot_gtex, list(range(12)), 2, state))
    keys = ["boot", "tissue", "adjustment", "metric", "group"]
    assert serial.sort(keys).equals(parallel.sort(keys))
    assert set(serial["tissue"].to_list()) == set(sizes)

    point = serial.filter(pl.col("boot") == 0).drop("boot")
    summary = summarise_gtex(serial, point)
    entropy = summary.filter((pl.col("metric") == "entropy_slope") & (pl.col("adjustment") == "covariates"))
    for contrast in ("renewing - post-mitotic", "slow - post-mitotic", "colon - skeletal muscle"):
        row = entropy.filter(pl.col("contrast") == contrast)
        assert row.height == 1 and row["ci_high"][0] < 0, contrast  # more protection than in muscle


def test_fibre_bootstrap_compares_the_same_people():
    rng = np.random.default_rng(9)
    features = [f"cg{i}" for i in range(300)]
    probes = pl.DataFrame({"cpg": features, "cpg_island": [i % 3 == 0 for i in range(300)]})
    membership = pl.DataFrame({"feature": features[:60], "group": "housekeeping", "gene": "g"})
    n = 14
    level = rng.uniform(0.2, 0.8, len(features))
    x = {}
    for fibre in FIBRES:
        sd = np.full(len(features), 0.05)
        if fibre == "WM":
            sd[:60] = 0.015  # protected only where some cells divide
        x[fibre] = np.clip(level + sd * rng.normal(size=(n, len(features))), 0, 1)
    fs = FibreSet("pre", x, np.array(["male", "female"] * 7), np.array([f"p{i}" for i in range(n)]), features, level)
    state = {"sets": {"pre": fs}, "probes": probes, "membership": membership}
    boot = pl.DataFrame(_run_parallel(_boot_fibres, list(range(30)), 1, state))
    spread = boot.group_by("fibre", "group").agg(pl.col("matched_diff_sd").std())["matched_diff_sd"]
    assert spread.min() > 0  # every resample draws other people
    summary = summarise_fibres(boot)
    assert set(summary["contrast"].to_list()) == {"WM - T1", "WM - T2"}
    assert (summary["ci_high"] < 0).all()


# ----------------------------------------------------------------------------- Hardy arms (illness before death)
def test_hardy_arm_maps_text_and_numeric_codes_and_leaves_unknowns_null():
    from entropy_age.data.gtex_rna import HARDY_ARMS, hardy_arm

    text = pl.Series(["0", "1", "2", "3", "4", "", None, "9", " 4", "x"])
    assert hardy_arm(text).to_list() == [
        "ventilator", "fast", "fast", "slow", "slow", None, None, None, "slow", None
    ]  # fmt: skip
    numbers = pl.Series([0.0, 1.0, 2.0, 3.0, 4.0, None, 5.0])
    assert hardy_arm(numbers).to_list() == ["ventilator", "fast", "fast", "slow", "slow", None, None]
    assert sorted(c for codes in HARDY_ARMS.values() for c in codes) == [0, 1, 2, 3, 4]  # every code in one arm


def test_arm_plan_needs_fast_deaths_and_a_second_arm_and_draws_all_arms_alike():
    from entropy_age.experiments.human_tissues import arm_plan

    arms = np.array(["fast"] * 50 + ["slow"] * 40 + ["ventilator"] * 28 + [None] * 5, dtype=object)
    assert arm_plan(arms, cap=32) == (["fast", "slow"], 28)  # ventilator below 30 donors; 70 % of the smallest arm
    assert arm_plan(arms, cap=20) == (["fast", "slow"], 20)  # never more than the cap
    assert arm_plan(arms, cap=32, min_arm=28) == (["fast", "slow", "ventilator"], 19)
    assert arm_plan(arms, cap=32, min_arm=45) == ([], 0)  # fast alone: nothing to compare
    no_fast = np.array(["slow"] * 40 + ["ventilator"] * 40, dtype=object)
    assert arm_plan(no_fast, cap=32) == ([], 0)
    assert arm_plan(np.array([], dtype=object), cap=32) == ([], 0)


def test_arm_rows_draw_each_arm_at_one_size_within_the_arm():
    from entropy_age.experiments.human_tissues import arm_rows

    arms = np.array(["fast", "slow", None] * 30 + ["fast"] * 10, dtype=object)
    rows = arm_rows(np.random.default_rng(1), arms, ["fast", "slow"], 25)
    assert set(rows) == {"fast", "slow"}
    for arm, r in rows.items():
        assert r.size == 25 and np.unique(r).size == 25 and set(arms[r]) == {arm}
    assert not set(rows["fast"]) & set(rows["slow"])


def _hardy_tissues(rng: np.random.Generator, features: list[str], members: int, sizes: dict[str, dict[str, int]]):
    """Every CpG drifts toward 0.5; set members drift less, except in donors of the slow arm."""
    tissues, arms = {}, {}
    for tissue, by_arm in sizes.items():
        labels = np.array([arm for arm, n in by_arm.items() for _ in range(n)], dtype=object)
        n = labels.size
        ages = rng.uniform(25, 75, n)
        level = rng.choice([0.08, 0.92], len(features)) + rng.uniform(-0.05, 0.05, len(features))
        rate = np.tile(rng.uniform(0.004, 0.008, len(features)), (n, 1))
        rate[labels != "slow", :members] *= 0.3
        drift = (0.5 - level) * np.clip(rate * (ages[:, None] - 20), 0, 1)
        x = np.clip(level + drift + 0.02 * rng.normal(size=(n, len(features))), 0, 1)
        sex = (rng.random(n) < 0.5).astype(float)[:, None]
        p = Prepared(tissue, x, ages, sex, features, np.array([f"{tissue}{i}" for i in range(n)]), sex)
        for adjustment in ADJUSTMENTS:
            tissues[(tissue, adjustment)] = p
        arms[tissue] = labels
    return tissues, arms


def test_gtex_hardy_bootstrap_finds_the_arm_that_lost_its_protection():
    from entropy_age.experiments.human_tissues import POOLED, _boot_gtex_hardy, summarise_arms

    rng = np.random.default_rng(7)
    features = [f"cg{i}" for i in range(400)]
    probes = pl.DataFrame({"cpg": features, "cpg_island": [i % 2 == 0 for i in range(400)]})
    membership = pl.DataFrame({"feature": features[:80], "group": "housekeeping", "gene": "g"})
    sizes = {
        "colon": {"fast": 45, "slow": 40, "ventilator": 50},
        "lung": {"fast": 40, "slow": 10, "ventilator": 40},  # too few slow deaths: fast against ventilator only
        "testis": {"slow": 40, "ventilator": 40},  # no fast deaths: not measured
    }
    tissues, arms = _hardy_tissues(rng, features, 80, sizes)
    arms = {t: a for t, a in arms.items() if t != "testis"}  # run_hardy keeps only tissues with a plan
    state = {"tissues": tissues, "arms": arms, "probes": probes, "membership": membership, "size": 32}
    serial = pl.DataFrame(_run_parallel(_boot_gtex_hardy, list(range(12)), 1, state))
    parallel = pl.DataFrame(_run_parallel(_boot_gtex_hardy, list(range(12)), 2, state))
    keys = ["boot", "tissue", "adjustment", "arm", "metric", "group"]
    assert serial.sort(keys).equals(parallel.sort(keys))
    assert set(serial.select("tissue", "arm").unique().iter_rows()) == {
        ("colon", "fast"), ("colon", "slow"), ("colon", "ventilator"), ("lung", "fast"), ("lung", "ventilator")
    }  # fmt: skip

    intervals, contrasts = summarise_arms(serial)
    assert set(intervals["resamples"].to_list()) == {12}
    spread = serial.group_by("tissue", "arm", "adjustment", "metric", "group").agg(pl.col("value").std())
    assert spread["value"].min() > 0  # every arm, the smallest too, is drawn anew in each resample
    kl = contrasts.filter((pl.col("metric") == "kl_slope") & (pl.col("adjustment") == "covariates"))
    got = {(r["tissue"], r["contrast"], r["group"]): r for r in kl.iter_rows(named=True)}
    assert got[("colon", "fast - slow", "housekeeping")]["ci_high"] < 0  # the slow arm drifts like its look-alikes
    assert got[(POOLED, "fast - slow", "housekeeping")]["tissues"] == 1  # only colon has both arms
    assert got[(POOLED, "fast - ventilator", "housekeeping")]["tissues"] == 2
    for tissue in ("colon", "lung"):  # both arms protected alike
        row = got[(tissue, "fast - ventilator", "housekeeping")]
        assert row["ci_low"] < 0.5 and row["ci_high"] > -0.5, row
    assert ("lung", "fast - slow", "housekeeping") not in got
    # the pooled value is the mean of the tissues' differences in each resample
    wide = serial.filter(
        (pl.col("metric") == "kl_slope") & (pl.col("adjustment") == "covariates") & (pl.col("group") == "background")
    ).pivot(on="arm", index=["boot", "tissue"], values="value")
    per_boot = wide.with_columns(d=pl.col("fast") - pl.col("ventilator")).group_by("boot").agg(pl.col("d").mean())
    pooled = got[(POOLED, "fast - ventilator", "background")]
    assert pooled["difference"] == pytest.approx(float(np.median(per_boot["d"].to_numpy())))


def test_refuse_unjoined_when_no_donor_got_a_hardy_arm(capsys):
    from entropy_age.experiments.human_tissues import arm_table, refuse_unjoined

    ages = np.full(4, 50.0)
    unjoined = arm_table("colon", np.array([None] * 4, dtype=object), ages, 32)
    assert not refuse_unjoined(unjoined, "gtex_hardy")
    assert "do not join" in capsys.readouterr().err
    joined = arm_table("colon", np.array(["fast", None, None, None], dtype=object), ages, 32)
    assert refuse_unjoined(joined, "gtex_hardy")


def test_hardy_redraw_refuses_without_tables_and_draws_from_them(tmp_path, capsys):
    from entropy_age.experiments import FIGURES
    from entropy_age.experiments.common import Context, Scale
    from entropy_age.experiments.human_tissues import POOLED
    from entropy_age.paths import ProjectPaths

    paths = ProjectPaths(tmp_path).ensure()
    ctx = Context(paths, Scale.of("quick"))
    assert FIGURES["gtex_hardy_redraw"](ctx) == []
    assert "run `figures gtex_hardy` first" in capsys.readouterr().err
    rows = [
        {"tissue": t, "adjustment": "covariates", "metric": "kl_slope", "group": g, "contrast": c, "tissues": 1,
         "difference": d * s, "ci_low": (d - 1) * s, "ci_high": (d + 1) * s, "p_bootstrap": 0.5}
        for t in ("colon", POOLED) for c in ("fast - slow", "fast - ventilator")
        for g, s in (("housekeeping", 0.05), ("background", 1e-5)) for d in (0.5,)
    ]  # fmt: skip
    (paths.output / "gtex_hardy").mkdir(parents=True)
    pl.DataFrame(rows).write_parquet(paths.output / "gtex_hardy" / "arm_contrasts.parquet")
    assert FIGURES["gtex_hardy_redraw"](ctx) == [paths.figures / "gtex_hardy.png"]
    assert (paths.figures / "gtex_hardy.png").stat().st_size > 0
