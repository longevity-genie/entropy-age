"""RM25: tissue paces from result tables and the agreement of their orders."""

import polars as pl
import pytest

from entropy_age.experiments.tissue_pace import agreement, paces


def _table(values: dict[str, float], kind: str = "abs_slope", **extra) -> pl.DataFrame:
    n = len(values)
    return pl.DataFrame(
        {
            "metric": [kind] * n + ["entropy_slope"] * n,
            "group": ["housekeeping"] * (2 * n),
            "tissue": list(values) * 2,
            "median_rest": list(values.values()) + [9.0] * n,
            **{k: [v] * (2 * n) for k, v in extra.items()},
        }
    )


def test_paces_keep_the_kind_and_filter():
    t = pl.concat([_table({"a": 1.0, "b": 2.0}, species="mouse"), _table({"a": 5.0, "b": 6.0}, species="rat")])
    p = paces(t, {"species": "rat"})
    assert p.sort("tissue")["pace"].to_list() == [5.0, 6.0]
    assert p["kind"].unique().to_list() == ["abs_slope"]


def test_agreement_is_spearman_over_shared_tissues_only():
    a = paces(_table({"a": 1.0, "b": 2.0, "c": 3.0, "d": 4.0, "x": 0.0}), {})
    b = paces(_table({"a": 10.0, "b": 20.0, "c": 30.0, "d": 40.0, "y": 0.0}), {})
    (r,) = agreement(a, b)
    assert r["tissues"] == 4 and r["rho"] == pytest.approx(1.0)
    reversed_ = paces(_table({"a": 4.0, "b": 3.0, "c": 2.0, "d": 1.0}), {})
    assert agreement(a, reversed_)[0]["rho"] == pytest.approx(-1.0)


def test_too_few_shared_tissues_give_no_row():
    a = paces(_table({"a": 1.0, "b": 2.0, "c": 3.0}), {})
    assert agreement(a, a) == []


def test_permutation_p_is_exact_for_few_tissues_and_sampled_for_many():
    import itertools

    import numpy as np

    from entropy_age.experiments.tissue_pace import EXACT_UP_TO, permutation_p

    rng = np.random.default_rng(0)
    x = np.array([1.0, 2.0, 3.0, 4.0])
    assert permutation_p(x, x * 10, rng) == pytest.approx(2 / 24)  # the order and its reverse, of 4! orders
    assert permutation_p(x, -x, rng) == pytest.approx(2 / 24)  # two-sided
    y = np.array([2.0, 1.0, 4.0, 3.0])  # rho 0.6: count the orders at least as extreme by hand
    rho = lambda o: np.corrcoef(x, y[list(o)])[0, 1]  # noqa: E731
    extreme = sum(abs(rho(o)) >= 0.6 - 1e-12 for o in itertools.permutations(range(4)))
    assert permutation_p(x, y, rng) == pytest.approx(extreme / 24)
    many = np.arange(EXACT_UP_TO + 4, dtype=float)
    p = permutation_p(many, many, rng)
    assert 0 < p < 1e-3  # a perfect order of 12 tissues; sampled p is never zero
    shuffled = rng.permutation(many)
    assert permutation_p(many, shuffled, rng) == pytest.approx(permutation_p(many, shuffled, rng), abs=0.02)


def test_shared_names_map_keep_unmapped_and_refuse_two_tissues_on_one_name():
    from entropy_age.experiments.tissue_pace import shared

    frame = paces(_table({"left ventricle": 1.0, "right atrium": 2.0, "liver": 3.0}), {})
    out = shared(frame, {"left ventricle": "heart", "liver": "liver"})
    assert set(out["tissue"].to_list()) == {"heart", "right atrium", "liver"}
    assert dict(out.select("tissue", "pace").iter_rows()) == {"heart": 1.0, "right atrium": 2.0, "liver": 3.0}
    with pytest.raises(ValueError, match="two tissues map to"):
        shared(frame, {"left ventricle": "heart", "right atrium": "heart"})


def test_mammal_paces_take_the_per_year_columns_of_one_species():
    from entropy_age.experiments.tissue_pace import mammal_paces

    t = pl.DataFrame(
        {
            "species": ["Mouse", "Mouse", "Rat"],
            "tissue": ["Blood", "Liver", "Blood"],
            "directed_year": [1.0, 2.0, 3.0],
            "noise_year": [-1.0, -2.0, -3.0],
            "directed_life": [9.0, 9.0, 9.0],
            "noise_life": [9.0, 9.0, 9.0],
        }
    )
    got = {(r["tissue"], r["kind"]): r["pace"] for r in mammal_paces(t, "Mouse").iter_rows(named=True)}
    assert got == {
        ("Blood", "abs_slope"): 1.0, ("Liver", "abs_slope"): 2.0,
        ("Blood", "dispersion_slope"): -1.0, ("Liver", "dispersion_slope"): -2.0,
    }  # fmt: skip


def test_ranks_put_the_fastest_tissue_first_within_each_source_and_kind():
    from entropy_age.experiments.tissue_pace import ranks

    a = paces(_table({"x": 1.0, "y": 3.0, "z": 2.0}), {}).with_columns(source=pl.lit("A"))
    b = paces(_table({"x": 5.0, "y": 4.0}), {}).with_columns(source=pl.lit("B"))
    r = ranks(pl.concat([a, b]))
    got = {(s, t): (k, n) for s, t, k, n in r.select("source", "tissue", "rank", "of").iter_rows()}
    assert got == {("A", "y"): (1, 3), ("A", "z"): (2, 3), ("A", "x"): (3, 3), ("B", "x"): (1, 2), ("B", "y"): (2, 2)}


def test_agreement_lists_the_shared_tissues_and_its_permutation_p():
    a = paces(_table({"a": 1.0, "b": 2.0, "c": 3.0, "d": 4.0, "x": 0.0}), {})
    b = paces(_table({"d": 40.0, "c": 30.0, "b": 20.0, "a": 10.0, "y": 0.0}), {})
    (r,) = agreement(a, b)
    assert r["shared"] == "a, b, c, d" and r["p_permutation"] == pytest.approx(2 / 24)


def test_permutation_p_of_an_all_tied_order_is_unknown_not_significant():
    import numpy as np

    from entropy_age.experiments.tissue_pace import permutation_p

    rng = np.random.default_rng(0)
    x = np.arange(5.0)
    assert np.isnan(permutation_p(x, np.ones(5), rng)) and np.isnan(permutation_p(np.ones(12), np.arange(12.0), rng))


def test_ranks_count_only_tissues_with_a_pace():
    from entropy_age.experiments.tissue_pace import ranks

    a = paces(_table({"x": 1.0, "y": 3.0, "z": None}), {}).with_columns(source=pl.lit("A"))
    r = ranks(a)
    assert dict(r.select("tissue", "of").iter_rows()) == {"x": 2, "y": 2, "z": 2}
    assert dict(r.select("tissue", "rank").iter_rows()) == {"y": 1, "x": 2, "z": None}
