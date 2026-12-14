import numpy as np
import polars as pl

from entropy_age.experiments.cancer_matched import clogit, effects, match


def test_match_prefers_same_chip_and_uses_controls_once():
    cases = pl.DataFrame({"age": [50.0, 51.0], "chip": ["a", "b"]})
    controls = pl.DataFrame({"age": [50.5, 50.0, 51.0, 70.0], "chip": ["b", "a", "b", "a"]})
    sets = match(cases, controls, k=1, caliper=3.0)
    assert len(sets) == 2
    flat = [j for s in sets for j in s[1:]]
    assert len(flat) == len(set(flat)) and 2 + 3 not in flat  # the 70-year-old is out of the caliper
    by_case = {s[0]: s[1] for s in sets}
    assert by_case[1] == 2 + 2  # case on chip b, age 51: the same-chip 51-year-old
    assert by_case[0] == 2 + 1  # case on chip a: the same-chip control


def test_clogit_recovers_a_known_effect():
    rng = np.random.default_rng(1)
    rows, sets = [], []
    for _ in range(1500):
        x = rng.normal(size=4)
        w = np.exp(0.7 * x)
        case = rng.choice(4, p=w / w.sum())
        order = [case, *[j for j in range(4) if j != case]]
        sets.append(list(range(len(rows), len(rows) + 4)))
        rows += [x[j] for j in order]
    beta, se = clogit(np.array(rows)[:, None], sets)
    assert abs(beta[0] - 0.7) < 3 * se[0]


def test_short_supply_spreads_over_all_cases():
    cases = pl.DataFrame({"age": [50.0, 51.0, 52.0], "chip": ["a", "a", "a"]})
    controls = pl.DataFrame({"age": [50.0, 51.0, 52.0, 50.5], "chip": ["a", "a", "a", "a"]})
    sets = match(cases, controls, k=3, caliper=3.0)
    assert len(sets) == 3  # every case gets one before any gets a second
    assert sorted(len(s) - 1 for s in sets) == [1, 1, 2]


def test_clogit_converges_where_an_undamped_step_overshoots():
    x = np.array([[3.0], [-3.0], [2.5], [-2.0], [2.8], [0.0]])
    beta, se = clogit(x, [[0, 1], [2, 3], [4, 5]])  # cases always higher: the estimate grows, never flips sign
    assert np.isfinite(beta).all() and beta[0] > 0


def _women(seed: int, n_case: int = 40, n_control: int = 160) -> pl.DataFrame:
    """Breast cases and cancer-free controls on six chips; chip moves the measure, not the outcome."""
    rng = np.random.default_rng(seed)
    n = n_case + n_control
    chip = rng.choice([f"c{i}" for i in range(6)], size=n)
    m = rng.normal(size=n) + np.array([2.0 * int(c[1:]) for c in chip])
    return pl.DataFrame(
        {
            "age": rng.uniform(50, 60, n),
            "chip": chip,
            "icd": ["C50"] * n_case + [None] * n_control,
            "years_to_diagnosis": [5.0] * n_case + [None] * n_control,
            "S core_essential": m,
        }
    )


def test_same_chip_only_puts_every_control_on_its_cases_chip():
    women = _women(3)
    loose = effects(women, None, 0, np.random.default_rng(0), measures=("S core_essential",))
    strict = effects(women, None, 0, np.random.default_rng(0), same_chip_only=True, measures=("S core_essential",))
    assert loose and strict
    assert strict[0]["same_chip_share"] == 1.0
    assert loose[0]["same_chip_share"] < 1.0  # the default only prefers the same chip
    cases = women.filter(pl.col("icd").is_not_null())
    controls = women.filter(pl.col("icd").is_null())
    pool = pl.concat([cases, controls])
    sets = match(cases, controls, same_chip_only=True)
    assert strict[0]["sets"] == len(sets)
    for s in sets:
        assert {pool["chip"][j] for j in s} == {pool["chip"][s[0]]}


def test_effects_reads_only_the_measures_asked():
    women = _women(4).with_columns(other=pl.col("S core_essential") * 2)
    rows = effects(women, None, 0, np.random.default_rng(0), measures=("other",))
    assert {r["measure"] for r in rows} == {"other"}
