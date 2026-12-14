"""RM28 SJLIFE: first draws per person, and death models with the treatment covariates."""

import numpy as np
import polars as pl

from entropy_age.experiments.sjlife_deaths import EXPOSURES, death_rows, first_draws, joint_rows


def test_first_draw_is_the_youngest_sample_of_each_person():
    p = pl.DataFrame({"title": ["A1", "A1_1", "A1_2", "B2"], "age": [30.0, 25.0, 35.0, 40.0]})
    f = first_draws(p).sort("person")
    assert f["title"].to_list() == ["A1_1", "B2"]


def test_death_model_finds_a_marker_beyond_age_and_treatment():
    rng = np.random.default_rng(21)
    n = 3000
    age = rng.uniform(20, 60, n)
    chest = (rng.uniform(size=n) < 0.3).astype(float)
    marker = rng.normal(size=n)
    risk = -4 + 0.04 * (age - 40) + 1.0 * chest + 0.6 * marker
    died = rng.uniform(size=n) < 1 / (1 + np.exp(-risk))
    people = pl.DataFrame(
        {
            "age": age,
            "female": rng.uniform(size=n) < 0.5,
            "survivor": rng.uniform(size=n) < 0.9,
            "diagnosis": rng.choice(["ALL", "HL", "control"], n),
            **{e: (chest if e == EXPOSURES[0] else rng.integers(0, 2, n).astype(float)) for e in EXPOSURES},
            "age_at_death": np.where(died, age + rng.uniform(0.5, 10, n), np.nan),
        }
    ).with_columns(pl.col("age_at_death").fill_nan(None))
    people = people.with_columns(barcode=pl.Series([f"{i % 40}_R01C01" for i in range(n)]))
    measures = {"m": marker, "null": rng.normal(size=n)}
    rows = {
        (r["adjusted"], r["lag_over_2y"], r["measure"]): r
        for r in death_rows(people, measures, rng.normal(size=(n, 2)))
    }
    assert rows[(False, False, "m")]["odds_ratio"] > 1.5 and rows[(False, False, "m")]["p"] < 1e-6
    assert rows[(True, False, "m")]["odds_ratio"] > 1.5
    assert rows[(False, False, "null")]["p"] > 0.001
    assert rows[(False, True, "m")]["deaths"] < rows[(False, False, "m")]["deaths"]


def test_streaming_reader_picks_rows_and_columns(tmp_path):
    import gzip

    from entropy_age.experiments.sjlife_deaths import stream_header, stream_rows

    path = tmp_path / "t.txt.gz"
    with gzip.open(path, "wt") as h:
        h.write("CpG_ID,b1,b2,b3\ncg1,0.1,0.2,0.3\ncg2,0.4,NA,0.6\ncg3,0.7,0.8,0.9\n")
    assert stream_header(path) == ["CpG_ID", "b1", "b2", "b3"]
    names, x = stream_rows(path, {"cg3", "cg2"}, ["b3", "b2"])
    assert names == ["cg2", "cg3"] and x.shape == (2, 2)
    assert x[0].tolist() == [0.6, 0.9] and np.isnan(x[1, 0]) and x[1, 1] == 0.8


# ----------------------------------------------------------------------------- rebuilt betas (RM41, R194)
def _rebuild(tmp_path, monkeypatch, chunks: list[pl.DataFrame], detection: dict[str, float]):
    """A rebuild folder as scripts/sesame_preprocess.R leaves it: beta chunks and the QC table."""
    from entropy_age.experiments.sjlife_deaths import GSE
    from entropy_age.paths import ProjectPaths

    monkeypatch.delenv("ENTROPY_AGE_SESAME_DIR", raising=False)
    paths = ProjectPaths(tmp_path)
    folder = paths.interim / "sesame" / GSE
    folder.mkdir(parents=True)
    for i, chunk in enumerate(chunks, start=1):
        chunk.write_parquet(folder / f"{GSE}.betas.chunk{i:03d}.parquet")
    pl.DataFrame(
        {
            "sample": list(detection),
            "frac_dt": list(detection.values()),
            "chip": ["1"] * len(detection),
            "platform": ["EPIC"] * len(detection),
        }
    ).write_csv(folder / f"{GSE}.qc.csv")
    return paths


def test_rebuilt_rows_follow_the_asked_samples_and_leave_out_failed_arrays(tmp_path, monkeypatch):
    from entropy_age.experiments.sjlife_deaths import rebuilt_rows

    rng = np.random.default_rng(8)
    probes = [f"cg{i:02d}" for i in range(12)]
    values = {f"GSM{j}": rng.uniform(size=12) for j in range(1, 6)}
    values["GSM2"][3] = np.nan  # one value masked by detection
    one = pl.DataFrame({"probe": probes[::-1], "GSM1": values["GSM1"][::-1], "GSM2": values["GSM2"][::-1]})
    two = pl.DataFrame({"probe": probes, **{g: values[g] for g in ("GSM3", "GSM4", "GSM5")}})
    detection = {"GSM1": 0.99, "GSM2": 0.95, "GSM3": 0.80, "GSM4": 0.97, "GSM5": 0.96}
    paths = _rebuild(tmp_path, monkeypatch, [one, two], detection)

    wanted = {"cg03", "cg07", "cg01", "cg99"}  # cg99 is on no array
    asked = ["GSM4", "GSM3", "GSM9", "GSM2", "GSM1"]  # GSM3 fails detection, GSM9 was never rebuilt, GSM5 not asked
    cpgs, x, kept = rebuilt_rows(paths, wanted, asked)

    assert kept == ["GSM4", "GSM2", "GSM1"]
    assert cpgs == ["cg01", "cg03", "cg07"]
    expected = np.array([[values[g][int(c[2:])] for c in cpgs] for g in kept])
    assert np.array_equal(x, expected, equal_nan=True)
    assert np.isnan(x[1, 1]) and np.isnan(x).sum() == 1


def test_rebuilt_rows_with_no_passing_array_asked_is_empty(tmp_path, monkeypatch):
    from entropy_age.experiments.sjlife_deaths import rebuilt_rows

    chunk = pl.DataFrame({"probe": ["cg01", "cg02"], "GSM1": [0.1, 0.2]})
    paths = _rebuild(tmp_path, monkeypatch, [chunk], {"GSM1": 0.5})
    assert rebuilt_rows(paths, {"cg01"}, ["GSM1", "GSM2"])[2] == []


def test_rebuilt_rows_refuse_a_series_that_was_not_rebuilt(tmp_path, monkeypatch):
    import pytest

    from entropy_age.experiments.sjlife_deaths import rebuilt_rows
    from entropy_age.paths import ProjectPaths

    monkeypatch.delenv("ENTROPY_AGE_SESAME_DIR", raising=False)
    with pytest.raises(FileNotFoundError, match="no R SeSAMe rebuild"):
        rebuilt_rows(ProjectPaths(tmp_path), {"cg01"}, ["GSM1"])


def test_fill_missing_takes_each_cpgs_median_and_flags_a_cpg_never_measured():
    from entropy_age.experiments.sjlife_deaths import fill_missing

    x = np.array(
        [[0.1, np.nan, np.nan, 0.5], [0.3, np.nan, 0.8, 0.5], [np.nan, np.nan, 0.2, 0.5], [0.9, np.nan, 0.4, 0.5]]
    )
    filled, measured = fill_missing(x)
    assert measured.tolist() == [True, False, True, True]
    assert np.isnan(filled[:, 1]).all() and np.isfinite(filled[:, measured]).all()
    assert filled[2, 0] == np.nanmedian(x[:, 0]) and filled[0, 2] == np.nanmedian(x[:, 2])
    assert np.array_equal(filled[~np.isnan(x)], x[~np.isnan(x)])
    assert np.isnan(x[2, 0])  # the input is left as it was


def test_the_run_refuses_rebuilt_betas_when_there_is_no_rebuild(tmp_path, monkeypatch, capsys):
    from entropy_age.experiments import sjlife_deaths
    from entropy_age.experiments.common import Context
    from entropy_age.paths import ProjectPaths

    monkeypatch.setenv("ENTROPY_AGE_BETAS", "sesame")
    monkeypatch.delenv("ENTROPY_AGE_SESAME_DIR", raising=False)
    paths = ProjectPaths(tmp_path)
    ctx = Context(paths=paths, scale="quick", seed=42)
    assert sjlife_deaths.run(ctx) == []
    assert "has no rebuild" in capsys.readouterr().err
    assert not (paths.output / "sjlife_deaths_rsesame").exists()


def test_joint_model_gives_the_risk_to_the_clock_a_measure_only_follows():
    rng = np.random.default_rng(5)
    n = 4000
    age = rng.uniform(20, 60, n)
    chip = np.array([i % 40 for i in range(n)])
    clock = rng.normal(size=n)
    follower = 0.6 * clock + 0.8 * rng.normal(size=n)  # correlated with the clock, no risk of its own
    own = rng.normal(size=n)  # a risk of its own
    risk = -3 + 0.03 * (age - 40) + 0.7 * clock + 0.5 * own
    died = rng.uniform(size=n) < 1 / (1 + np.exp(-risk))
    people = pl.DataFrame(
        {
            "age": age,
            "female": rng.uniform(size=n) < 0.5,
            "survivor": rng.uniform(size=n) < 0.9,
            "diagnosis": rng.choice(["ALL", "HL"], n),
            **{e: rng.integers(0, 2, n).astype(float) for e in EXPOSURES},
            "age_at_death": np.where(died, age + 1.0, np.nan),
            "barcode": [f"{c}_R01C01" for c in chip],
        }
    ).with_columns(pl.col("age_at_death").fill_nan(None))
    measures = {"B follower": follower, "B own": own, "DunedinPACE": clock, "Hannum": rng.normal(size=n)}
    alone = {r["measure"]: r for r in death_rows(people, measures) if not r["lag_over_2y"]}
    assert alone["B follower"]["low"] > 1  # by itself the follower looks like a risk
    rows = {(r["model"], r["term"]): r for r in joint_rows(people, measures)}
    assert set(rows) == {
        ("B follower + DunedinPACE", "B follower"),
        ("B follower + DunedinPACE", "DunedinPACE"),
        ("B own + DunedinPACE", "B own"),
        ("B own + DunedinPACE", "DunedinPACE"),
    }
    kept = people.filter(pl.col("survivor"))
    assert rows[("B own + DunedinPACE", "B own")]["deaths"] == kept["age_at_death"].is_not_null().sum()
    assert rows[("B own + DunedinPACE", "B own")]["alive"] == kept["age_at_death"].is_null().sum()
    follows = rows[("B follower + DunedinPACE", "B follower")]
    assert follows["low"] < 1 < follows["high"]
    assert rows[("B follower + DunedinPACE", "DunedinPACE")]["odds_ratio"] > 1.6
    assert rows[("B own + DunedinPACE", "B own")]["low"] > 1.3


def test_reading_rebuilt_betas_keeps_the_first_chunks_probe_order(tmp_path, monkeypatch):
    from entropy_age.data import reprocessed

    probes = [f"cg{i:03d}" for i in range(400)]
    rng = np.random.default_rng(3)
    order = [probes[i] for i in rng.permutation(400)]
    one = pl.DataFrame({"probe": order, "GSM1": rng.uniform(size=400)})
    two = pl.DataFrame({"probe": probes + ["cg999"], "GSM2": rng.uniform(size=401)})  # one probe only this chunk has
    paths = _rebuild(tmp_path, monkeypatch, [one, two], {"GSM1": 0.99, "GSM2": 0.99})

    frame = reprocessed.read_betas(paths, "GSE314261")

    assert frame["probe"].to_list() == [*order, "cg999"]
    assert frame.columns == ["probe", "GSM1", "GSM2"]
    assert frame.filter(pl.col("probe") == "cg999")["GSM1"].to_list() == [None]


# ----------------------------------------------------------------------------- replicate arrays (theory run 02, test 3)
def test_same_day_pairs_keep_only_arrays_of_one_person_and_age_on_another_chip():
    from entropy_age.experiments.sjlife_deaths import same_day_pairs

    person = np.array(["a", "a", "a", "b", "b", "c", "c"])
    age = np.array([10.0, 10.0, 12.0, 5.0, 5.0, 7.0, 7.0])
    chip = np.array(["1", "2", "1", "3", "3", "4", "5"])
    pairs = same_day_pairs(person, age, chip)
    # a: arrays 0 and 1 same day, chips differ; b: same chip (left out); a at 12 has no partner; c: kept
    assert sorted(map(tuple, pairs.T.tolist())) == [(0, 1), (5, 6)]


def _replicate_scores(trait_sd: float, n_people: int, rng):
    """First draws and one same-day replicate each: B shared by the pair up to noise, P = 0.6 B + a person trait of
    ``trait_sd`` + array noise (SD 1)."""
    b_person = rng.normal(1.0, 0.3, n_people)
    trait = rng.normal(0.0, trait_sd, n_people) if trait_sd else np.zeros(n_people)
    b = np.concatenate([b_person, b_person]) + rng.normal(0, 0.02, 2 * n_people)
    p = 0.6 * b + np.concatenate([trait, trait]) + rng.normal(0, 1.0, 2 * n_people)
    age = np.tile(rng.uniform(20, 60, n_people), 2)
    pairs = np.array([np.arange(n_people), np.arange(n_people) + n_people])
    return {"P_housekeeping": p, "B_housekeeping": b, "F_housekeeping": p / b}, pairs, age


def test_replicate_reliability_of_p_given_b_reads_the_person_trait_and_not_b():
    from entropy_age.experiments.sjlife_deaths import replicate_rows

    rng = np.random.default_rng(209)
    n = 400
    for trait_sd in (0.0, 2.0):
        scores, pairs, age = _replicate_scores(trait_sd, n, rng)
        fit = np.arange(n)  # first draws only
        rows = {r["measure"]: r for r in replicate_rows(scores, fit, pairs, age, 300, np.random.default_rng(1))}
        assert set(rows) == {"P (A)", "B", "F", "P given B", "P given B and age"}
        # expected from the fixture: residual of P on B by a line fitted on the first draws, then the pair correlation
        p, b = scores["P_housekeeping"], scores["B_housekeeping"]
        slope, intercept = np.polyfit(b[fit], p[fit], 1)
        resid = p - (intercept + slope * b)
        expected = np.corrcoef(resid[pairs[0]], resid[pairs[1]])[0, 1]
        got = rows["P given B"]
        assert got["pairs"] == n and got["valid_draws"] == 300
        assert np.isclose(got["reliability"], expected)
        assert got["ci_low"] < got["reliability"] < got["ci_high"]
        assert rows["B"]["reliability"] > 0.95  # B is shared by the pair
        truth = trait_sd**2 / (trait_sd**2 + 1.0)  # share of P given B that belongs to the person
        assert abs(got["reliability"] - truth) < 0.12


def test_replicate_reliability_is_unknown_with_too_few_pairs():
    from entropy_age.experiments.sjlife_deaths import pair_reliability

    r = pair_reliability(np.array([1.0, 2.0]), np.array([1.0, 2.5]), 50, np.random.default_rng(0))
    assert r["pairs"] == 2 and np.isnan(r["reliability"]) and r["valid_draws"] == 0
