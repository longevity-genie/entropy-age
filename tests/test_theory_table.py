"""The theory table shows the verdicts recorded in theory/README.md, and refuses a word it cannot draw."""

import re
from pathlib import Path

import polars as pl
import pytest

from entropy_age.experiments.theory_table import draw, read_tables

THEORY = Path(__file__).parents[1] / "theory"


def readme_verdicts() -> dict[str, str]:
    """Theory name -> SURVIVES, REFUTED or UNKNOWN, from the summary tables of both halves of run 03."""
    text = (THEORY / "README.md").read_text()
    text = text[text.index("# Refuting tests, run 03") :]
    row = re.compile(r"^\| (?:\d+[ab]? \| )?([^|]+?) \| (SURVIVES|REFUTED|UNKNOWN)[^|]*\| [^|]+\|$", re.M)
    return dict(row.findall(text))


def test_every_recorded_verdict_is_drawn_as_recorded():
    _, predictions = read_tables(THEORY)
    recorded = readme_verdicts()
    shown = dict(zip(predictions["readme_name"], predictions["verdict"], strict=True))
    words = {"held": "SURVIVES", "weak": "SURVIVES", "refuted": "REFUTED", "unknown": "UNKNOWN"}
    assert recorded and {name: words[v] for name, v in shown.items()} == recorded
    assert predictions["readme_name"].n_unique() == len(predictions)


def test_every_test_of_the_first_run_is_a_row():
    mechanisms, _ = read_tables(THEORY)
    tests = re.findall(r"^\*\*Test (\d+):", (THEORY / "README.md").read_text(), re.M)
    assert len(mechanisms) == len(set(tests))


@pytest.mark.parametrize(
    ("name", "column"), [("mechanism_tests.csv", "selection"), ("prediction_tests.csv", "verdict")]
)
@pytest.mark.parametrize("word", ["helt", None])
def test_a_word_without_a_meaning_is_refused(tmp_path, name, column, word):
    for table in ("mechanism_tests.csv", "prediction_tests.csv"):
        frame = pl.read_csv(THEORY / table)
        if table == name:
            first = pl.int_range(pl.len()) == 0
            frame = frame.with_columns(pl.when(first).then(pl.lit(word)).otherwise(pl.col(column)).alias(column))
        frame.write_csv(tmp_path / table)
    with pytest.raises(ValueError, match=name):
        read_tables(tmp_path)


def test_the_page_is_drawn_without_overlapping_columns(tmp_path, monkeypatch):
    """No text runs into the next column: every text box of a row stays clear of the others."""
    import matplotlib.pyplot as plt

    figures = []
    monkeypatch.setattr(plt, "close", figures.append)
    path = draw(*read_tables(THEORY), tmp_path / "page.png")
    assert path.stat().st_size > 0
    fig = figures[0]
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        boxes = [(t.get_text(), t.get_window_extent(renderer)) for t in ax.texts if t.get_text()]
        clashes = [(a, b) for i, (a, p) in enumerate(boxes) for b, q in boxes[i + 1 :] if p.overlaps(q)]
        assert not clashes
        assert all(box.x1 <= fig.bbox.x1 and box.x0 >= 0 for _, box in boxes)
