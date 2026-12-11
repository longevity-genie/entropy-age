import numpy as np
import polars as pl

from entropy_age.experiments.clock_composition import boot_change, centre_within, fisher_interval, link_rows, r2_on


def _people(n: int, seed: int):
    rng = np.random.default_rng(seed)
    age = rng.uniform(20, 80, n)
    female = rng.random(n) < 0.5
    raw = rng.gamma(2.0, 1.0, (n, 12))
    fractions = raw / raw.sum(axis=1, keepdims=True)
    return rng, age, female, fractions


BASE, CELLS = "age, sex", "age, sex, 11 cell fractions"
CHIP, CHIP_CELLS = "age, sex, chip", "age, sex, chip, 11 cell fractions"


def test_fisher_interval_contains_r_and_narrows_with_n():
    lo1, hi1 = fisher_interval(-0.4, 100, 3)
    lo2, hi2 = fisher_interval(-0.4, 1000, 3)
    assert lo1 < -0.4 < hi1 and lo2 < -0.4 < hi2
    assert (hi2 - lo2) < (hi1 - lo1)
    assert np.isnan(fisher_interval(0.2, 5, 3)[0])  # no degrees of freedom left
    assert np.isnan(fisher_interval(float("nan"), 100, 3)[0])


def test_link_made_by_composition_falls_when_fractions_held():
    rng, age, female, fractions = _people(800, 1)
    mix = fractions[:, 0] - fractions[:, 1]  # one shift of the cell mix moves both
    clock = 0.02 * age + 5 * mix + 0.05 * rng.standard_normal(age.size)
    f = -5 * mix + 0.05 * rng.standard_normal(age.size)
    mean_beta = 0.5 + 0.01 * rng.standard_normal(age.size)
    chip = rng.integers(0, 40, age.size)
    rows = pl.DataFrame(
        link_rows("toy", {"epiTOC2": clock}, {"F": f}, age, female, fractions, mean_beta, chip, rng, draws=100)
    )
    r = dict(zip(rows["design"], rows["r"], strict=True))
    assert r[BASE] < -0.8  # the shared mix makes a strong negative link
    assert abs(r[CELLS]) < 0.15  # and holding the fractions removes it
    held = rows.filter(pl.col("design") == CELLS).row(0, named=True)
    assert held["change"] == held["r"] - r[BASE]
    assert held["change_low"] <= held["change"] <= held["change_high"]
    assert held["boot_draws"] == 100 and held["versus"] == BASE
    with_chip = dict(zip(rows["design"], rows["r"], strict=True))
    assert with_chip[CHIP] < -0.8 and abs(with_chip[CHIP_CELLS]) < 0.15  # chip held: same answer


def test_chip_centring_removes_a_chip_made_link():
    rng, age, female, fractions = _people(800, 4)
    chip = rng.integers(0, 40, age.size)
    shift = rng.standard_normal(40)[chip]  # a chip effect moves clock and F together
    clock = 0.02 * age + 3 * shift + 0.3 * rng.standard_normal(age.size)
    f = -3 * shift + 0.3 * rng.standard_normal(age.size)
    rows = pl.DataFrame(
        link_rows("toy", {"epiTOC2": clock}, {"F": f}, age, female, fractions, np.zeros(age.size), chip, rng, 20)
    )
    r = dict(zip(rows["design"], rows["r"], strict=True))
    assert r[BASE] < -0.8 and abs(r[CHIP]) < 0.15
    assert rows.filter(pl.col("design") == CHIP)["chips"][0] == 40
    a = rng.standard_normal((800, 2))
    centred = centre_within(a, chip)
    for g in range(40):
        assert np.allclose(centred[chip == g].mean(axis=0), 0)


def test_direct_link_survives_fractions():
    rng, age, female, fractions = _people(800, 2)
    shared = rng.standard_normal(age.size)  # a person-level source unrelated to the mix
    clock = 0.02 * age + shared + 0.3 * rng.standard_normal(age.size)
    f = -shared + 0.3 * rng.standard_normal(age.size)
    mean_beta = 0.5 + 0.01 * rng.standard_normal(age.size)
    chip = rng.integers(0, 40, age.size)
    rows = pl.DataFrame(
        link_rows("toy", {"epiTOC2": clock}, {"F": f}, age, female, fractions, mean_beta, chip, rng, 50)
    )
    r = dict(zip(rows["design"], rows["r"], strict=True))
    assert r[BASE] < -0.8 and r[CELLS] < -0.8
    held = rows.filter(pl.col("design") == CELLS).row(0, named=True)
    assert held["change_low"] < 0 < held["change_high"]  # no change beyond noise


def test_r2_and_boot_change_edges():
    rng, age, female, fractions = _people(300, 3)
    base = np.column_stack([age, female.astype(float)])
    v = fractions[:, 0] * 10 + 0.001 * rng.standard_normal(age.size)
    assert r2_on(v, base, fractions[:, :-1]) > 0.99
    noise = rng.standard_normal(age.size)
    assert r2_on(noise, base, fractions[:, :-1]) < 0.1
    # a design with more columns than people leaves no draw
    lo, hi, k = boot_change(noise[:8], noise[:8], base[:8], np.column_stack([base[:8], fractions[:8]]), rng, 10)
    assert k == 0 and np.isnan(lo) and np.isnan(hi)
