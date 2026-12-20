import numpy as np
import polars as pl
from test_culture_epialleles import sam

from entropy_age.experiments import culture_windows as cw


def _windows():
    cpgs = pl.DataFrame({"chrom": ["chr1"] * 6, "pos": [100, 102, 104, 106, 108, 300]})
    probes = pl.DataFrame({"cpg": ["cgA", "cgB", "cgX"], "chrom": ["chr1"] * 3, "pos": [100, 104, 101]})
    return cw.window_table(cpgs, probes)


def test_windows_take_the_probe_cpg_and_the_next_three_and_drop_probes_off_a_cpg():
    w = _windows()
    assert w["cpg"].to_list() == ["cgA", "cgB"]
    assert w.filter(pl.col("cpg") == "cgA").select("p0", "p1", "p2", "p3").row(0) == (100, 102, 104, 106)
    assert w.filter(pl.col("cpg") == "cgB").select("p0", "p1", "p2", "p3").row(0) == (104, 106, 108, 300)


def test_window_codes_halves_and_incomplete_pairs():
    long = cw._long_windows(_windows())
    lines = [
        sam("SRR1.1_x", "chr1", 100, "8M", "Z.z.Z.z."),  # window A: 1010 = 10, spot 1 -> half 1
        sam("SRR1.2_x", "chr1", 100, "8M", "Z.Z.Z.Z."),  # window A: 1111 = 15, half 0; window B lacks 108, 300
        sam("SRR1.4_x", "chr1", 100, "4M", "Z.Z."),  # two CpGs only: no window
        sam("SRR1.4_x", "chr1", 104, "6M", "z.z.Z."),  # mate fills 104, 106, 108: window A complete, code 1100
    ]
    t = cw.window_counts(cw.ce.parse_sam(lines), long).sort("wid", "half", "code")
    a = t.filter(pl.col("wid") == 0)
    assert sorted(zip(a["half"].to_list(), a["code"].to_list(), a["n"].to_list(), strict=True)) == [
        (0, 12, 1),
        (0, 15, 1),
        (1, 10, 1),
    ]
    assert t.filter(pl.col("wid") == 1).is_empty()


def test_streamed_counts_equal_the_whole():
    rng = np.random.default_rng(1)
    long = cw._long_windows(_windows())
    lines = []
    for r in range(80):
        xm = "".join(("Z" if rng.random() < 0.5 else "z") if j % 2 == 0 else "." for j in range(10))
        lines += [sam(f"SRR1.{r}_x", "chr1", 100, "10M", xm)] * 2
    whole = cw.window_counts(cw.ce.parse_sam(lines), long).sort("wid", "half", "code")
    streamed = cw.count_stream(iter(lines), long, size=7)
    assert whole.equals(streamed)


def test_measures_at_fixed_depth():
    counts = np.zeros((3, 16), dtype=np.int64)
    counts[0, 0] = 20  # one epiallele: entropy 0, dominant 1, pdr 0
    counts[1, :] = 2  # all 16 equally: entropy 1 bit per CpG
    counts[2, 0] = 3  # below depth
    m = cw.measures(counts, 8, np.random.default_rng(0), draws=5)
    assert m["entropy"][0] == 0 and m["dominant"][0] == 1 and m["pdr"][0] == 0
    assert 0.6 < m["entropy"][1] < 1.0  # 8 draws of 16 kinds: plug-in entropy below 1
    assert np.isnan(m["entropy"][2])


def test_a_set_that_gains_less_entropy_shows_a_negative_gap_and_the_shuffle_null_does_not():
    rng = np.random.default_rng(3)
    n = 4000
    member = np.zeros(n, dtype=bool)
    member[:800] = True
    change = {m: rng.normal(0.05, 0.02, n) for m in cw.MEASURES}
    change["entropy"][member] -= 0.03
    frame = {
        "baseline": rng.random(n),
        "fragments": rng.integers(8, 30, n).astype(float),
        "island": np.where(rng.random(n) < 0.5, "Island", "OpenSea"),
    }
    members = {g: member for g in cw.SETS}
    chrom = np.array(["chr1"] * n)
    pos = np.arange(n) * 50_000
    codes = cw.strata(frame["island"], frame["baseline"], frame["fragments"])
    boots = cw.block_draws(cw.block_index(chrom, pos), rng, 50)
    balance = {"start_mean": frame["baseline"]}
    rows = cw.contrast_rows(change, codes, members, balance, boots, rng, 50)
    ent = next(r for r in rows if r["measure"] == "entropy")
    assert -0.035 < ent["gap"] < -0.025 and ent["gap_high"] < 0 and ent["shuffle_low"] > ent["gap"]
    assert abs(ent["balance_start_mean"]) < 0.02
    other = next(r for r in rows if r["measure"] == "pdr")
    assert other["gap_low"] < 0 < other["gap_high"]


def test_the_cpg_report_reader_takes_top_strand_cpgs_of_a_seven_column_gzip(tmp_path, monkeypatch):
    import gzip

    report = tmp_path / "r.CpG_report.txt.gz"
    rows = ["chr1\t100\t+\t0\t0\tCG\tCGA", "chr1\t101\t-\t3\t1\tCG\tCGT"]
    rows += [f"chr1\t{p}\t+\t1\t0\tCG\tCGA" for p in (102, 104, 106)]
    with gzip.open(report, "wt") as h:
        h.write("\n".join(rows) + "\n")
    probes = pl.DataFrame({"cpg": ["cgA"], "chrom": ["chr1"], "pos": [100]})
    monkeypatch.setattr(cw.ce, "_promoter_probes", lambda paths: (probes, None))
    monkeypatch.setattr(cw.ce, "probe_positions", lambda manifest, promoter: probes)
    monkeypatch.setattr(cw.pl, "read_csv", _passthrough_manifest(cw.pl.read_csv, report))

    class P:
        input = tmp_path

    (tmp_path / "annotation" / "zhou").mkdir(parents=True)
    (tmp_path / "annotation" / "zhou" / cw.ce.MANIFEST).write_text("x\n")
    out = cw.build_windows(report, tmp_path / "w.parquet", P())
    assert pl.read_parquet(out).select("p0", "p1", "p2", "p3").row(0) == (100, 102, 104, 106)


def _passthrough_manifest(read_csv, report):
    def inner(path, *a, **k):
        if str(path) != str(report):
            return pl.DataFrame({"x": []})
        return read_csv(path, *a, **k)

    return inner


def test_block_resamples_index_the_panel_and_not_the_full_table():
    chrom = np.array(["chr1"] * 10)
    pos = np.arange(10) * 600_000
    ok = np.ones(10, dtype=bool)
    ok[[0, 4, 9]] = False  # windows left out at the start, middle and end
    rows = np.flatnonzero(ok)
    blocks = cw.block_index(chrom[rows], pos[rows])
    assert sorted(np.concatenate(blocks).tolist()) == list(range(rows.size))
    for draw in cw.block_draws(blocks, np.random.default_rng(0), 20):
        assert draw.max() < rows.size


def test_entropy_classes_keep_the_zero_mass_apart_and_ratio_verdicts():
    e = np.array([0, 0, 0, 0, 0, 0, 0.1, 0.2, 0.3, 0.4, np.nan])
    assert cw.entropy_class(e).tolist() == [0] * 6 + [1, 1, 2, 2, 3]
    assert cw.ratio_verdict(0.7, 1.6) == "constant"
    assert cw.ratio_verdict(2.2, 4.0) == "not constant"
    assert cw.ratio_verdict(0.3, 1.5) == "undecided"
    assert cw.ratio_verdict(np.nan, 1.0) == "unknown"
