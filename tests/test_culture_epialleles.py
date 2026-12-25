import numpy as np
import polars as pl
import pytest

from entropy_age.experiments import culture_epialleles as ce


def sam(qname: str, chrom: str, pos: int, cigar: str, xm: str, strand: str = "CT") -> str:
    return (
        "\t".join(
            [
                qname,
                "99",
                chrom,
                str(pos),
                "42",
                cigar,
                "=",
                "0",
                "0",
                "N" * len(xm),
                "I" * len(xm),
                f"XM:Z:{xm}",
                "XR:Z:CT",
                f"XG:Z:{strand}",
            ]
        )
        + "\n"
    )


def test_calls_land_on_the_reference_through_deletions_insertions_and_the_bottom_strand():
    xm = "...Z...z.."
    assert ce.call_positions(100, "10M", xm, bottom=False) == [(103, True), (107, False)]
    assert ce.call_positions(100, "10M", xm, bottom=True) == [(102, True), (106, False)]
    # 3 read bases, 2 deleted reference bases, then 7 read bases: read index 3 sits at reference 100 + 3 + 2
    assert ce.call_positions(100, "3M2D7M", xm, bottom=False) == [(105, True), (109, False)]
    # an inserted read base (index 2) consumes no reference: read index 3 sits at reference 102
    assert ce.call_positions(100, "2M1I7M", xm, bottom=False) == [(102, True), (106, False)]
    # the simple path and the walk agree on a plain match
    assert ce.call_positions(100, "10M", xm, False) == ce.call_positions(100, "5M0D5M", xm, False)


def test_a_read_without_bismark_tags_is_refused():
    line = "\t".join(["q", "99", "chr1", "1", "42", "4M", "=", "0", "0", "NNNN", "IIII"]) + "\n"
    with pytest.raises(ValueError):
        ce.parse_sam([line])


def test_mates_count_a_shared_cpg_once_and_drop_it_where_they_disagree():
    calls = ce.parse_sam([sam("a", "chr1", 100, "6M", "Z.Z.z."), sam("a", "chr1", 102, "6M", "Z.Z...")])
    paired = ce.pair_calls(calls)
    # 100 (Z), 102 (Z in both), 104 (z vs Z: dropped)
    assert dict(zip(paired["pos"].to_list(), paired["methylated"].to_list(), strict=True)) == {100: True, 102: True}


def test_tally_counts_depth_long_pairs_and_discordant_pairs_at_each_probe():
    probes = pl.DataFrame({"cpg": ["cg1", "cg2"], "chrom": ["chr1", "chr1"], "pos": [100, 500]})
    lines = [
        sam("r1", "chr1", 100, "8M", "Z.Z.Z.Z."),  # 4 CpGs, concordant
        sam("r2", "chr1", 100, "8M", "Z.z.Z.Z."),  # 4 CpGs, discordant
        sam("r3", "chr1", 100, "4M", "z.Z."),  # 2 CpGs: counts for depth, not for discordance
        sam("r4", "chr2", 100, "2M", "Z."),  # another chromosome
    ]
    t = ce.tally(ce.parse_sam(lines), probes)
    row = t.filter(pl.col("cpg") == "cg1").row(0, named=True)
    assert row == {"cpg": "cg1", "depth": 3, "methylated": 2, "reads4": 2, "discordant": 1}
    assert "cg2" not in t["cpg"].to_list()


def test_chunks_never_split_a_pair_and_the_streamed_tally_equals_the_whole():
    rng = np.random.default_rng(0)
    probes = pl.DataFrame(
        {"cpg": [f"cg{i}" for i in range(5)], "chrom": ["chr1"] * 5, "pos": [100 + 2 * i for i in range(5)]}
    )
    lines = []
    for r in range(60):
        start = 100 + 2 * int(rng.integers(0, 3))
        for _ in range(2):  # two mates, adjacent
            xm = "".join(("Z" if rng.random() < 0.5 else "z") if j % 2 == 0 else "." for j in range(6))
            lines.append(sam(f"q{r}", "chr1", start, "6M", xm))
    blocks = list(ce.chunks(iter(lines), size=7))
    assert sum(len(b) for b in blocks) == len(lines)
    for a, b in zip(blocks, blocks[1:], strict=False):
        assert a[-1].split("\t")[0] != b[0].split("\t")[0]
    whole = ce.tally(ce.parse_sam(lines), probes).sort("cpg")
    assert ce.tally_stream(iter(lines), probes, size=7).equals(whole)


def test_shuffles_keep_each_stratums_count_of_set_cpgs():
    rng = np.random.default_rng(1)
    codes = rng.integers(0, 6, 500)
    in_group = rng.random(500) < 0.2
    out = ce.shuffle_within(in_group, codes, rng)
    assert not np.array_equal(out, in_group)
    for c in range(6):
        assert out[codes == c].sum() == in_group[codes == c].sum()


def test_change_table_keeps_cpgs_deep_enough_on_both_sides_and_nulls_a_thin_pdr():
    start = pl.DataFrame(
        {
            "cpg": ["a", "b", "c"],
            "depth": [10, 3, 10],
            "level": [0.1, 0.5, 0.2],
            "reads4": [6, 6, 2],
            "pdr": [0.1, 0.2, 0.3],
        }
    )
    later = start.with_columns(pl.col("level") + 0.1, pl.col("pdr") + 0.05)
    islands = pl.DataFrame({"cpg": ["a", "b", "c"], "cpg_island": [True, False, True]})
    t = ce.change_table(start, later, islands)
    assert t["feature"].to_list() == ["a", "c"]  # b too shallow
    assert t["pdr_change"].to_list()[1] is None  # c has 2 long pairs
    assert t["level_change"].to_list() == pytest.approx([0.1, 0.1])
    assert t["kl"].to_list() == pytest.approx(ce.relative_entropy(np.array([0.2, 0.3]), np.array([0.1, 0.2])).tolist())


def _frame(n: int, rng, shift: float):
    level = rng.random(n)
    in_set = rng.random(n) < 0.15
    change = rng.normal(0, 1, n) + shift * in_set
    frame = pl.DataFrame(
        {
            "feature": [f"cg{i}" for i in range(n)],
            "baseline": level,
            "depth_min": rng.integers(5, 30, n),
            "cpg_island": rng.random(n) < 0.5,
            "level_change": change,
            "kl": change,
            "pdr_change": change,
        }
    )
    members = [f"cg{i}" for i in np.flatnonzero(in_set)]
    membership = pl.DataFrame(
        {"feature": members * 3, "group": [g for g in ce.SETS for _ in members], "gene": members * 3}
    )
    return frame, membership


def test_a_set_that_changes_less_gets_a_negative_gap_outside_its_shuffle_null():
    rng = np.random.default_rng(2)
    frame, membership = _frame(4000, rng, shift=-0.5)
    rows = ce.set_gaps(frame, membership, rng, n_shuffle=200)
    assert len(rows) == len(ce.MEASURES) * len(ce.SETS)
    for r in rows:
        assert r["gap_sd"] < r["null_low"] < 0 < r["null_high"]
        assert r["p_shuffle"] < 0.01


def test_a_set_like_its_lookalikes_sits_inside_its_null():
    rng = np.random.default_rng(3)
    frame, membership = _frame(4000, rng, shift=0.0)
    rows = ce.set_gaps(frame, membership, rng, n_shuffle=200)
    assert all(r["p_shuffle"] > 0.01 for r in rows)


def _replicates(rng, n: int = 6000, depth: int = 8):
    """Two noisy readings (start, later) of unchanged CpGs and a deep independent reference. Set CpGs sit at 0.05,
    controls anywhere: a stratum picked by a noisy low start reading holds controls that truly sit higher."""
    in_set = rng.random(n) < 0.15
    true = np.where(in_set, 0.05, rng.random(n))
    cpg = [f"cg{i}" for i in range(n)]

    def reading(d: int) -> pl.DataFrame:
        m = rng.binomial(d, true)
        return pl.DataFrame({"cpg": cpg, "depth": np.full(n, d), "level": m / d, "reads4": np.full(n, 0), "pdr": 0.0})

    islands = pl.DataFrame({"cpg": cpg, "cpg_island": np.full(n, True)})
    members = [c for c, s in zip(cpg, in_set, strict=True) if s]
    membership = pl.DataFrame(
        {"feature": members * 3, "group": [g for g in ce.SETS for _ in members], "gene": members * 3}
    )
    return reading(depth), reading(depth), reading(400), islands, membership


def test_an_independent_stratifier_removes_the_gap_two_readings_of_one_sample_make():
    rng = np.random.default_rng(5)
    start, later, reference, islands, membership = _replicates(rng)

    def level_gap(ref):
        frame = ce.change_table(start, later, islands, ref).with_columns(pl.col("level_change").alias("pdr_change"))
        rows = ce.set_gaps(frame, membership, rng, n_shuffle=200)
        return [r for r in rows if r["measure"] == "level_change"]

    for r in level_gap(None):  # stratified on the start reading itself: a gap with no change at all
        assert r["gap_sd"] < r["null_low"] and r["p_shuffle"] < 0.01
    for r in level_gap(reference):
        assert r["p_shuffle"] > 0.01


def test_read_two_loses_its_false_ends_in_both_orientations_and_read_one_keeps_all():
    xm = "Z" * 150
    forward, reverse = ce.mask_read2(163, xm), ce.mask_read2(147, xm)
    kept = "Z" * (ce.R2_LAST - 1 - ce.R2_START)
    assert forward == "." * ce.R2_START + kept + "."
    assert reverse == "." + kept + "." * ce.R2_START  # stored in reference orientation: it starts at the right
    assert ce.mask_read2(99, xm) == xm and ce.mask_read2(83, xm) == xm
    assert ce.mask_read2(163, "ZZ") == ".."  # a read shorter than the mask
    assert ce.mask_read2(163, "ZZZZZ") == "...ZZ"  # trimmed before base 150: nothing taken off its end


def test_a_false_read_two_start_neither_counts_nor_cancels_its_mate():
    mate1 = sam("q", "chr1", 1, "8M", "Z.Z.Z.Z.")
    mate2 = sam("q", "chr1", 1, "8M", "z.z.Z.Z.").replace("\t99\t", "\t163\t")
    calls = ce.pair_calls(ce.parse_sam([mate1, mate2]))
    assert dict(calls.select("pos", "methylated").iter_rows()) == {1: True, 3: True, 5: True, 7: True}
    alone = ce.parse_sam([mate2])
    assert alone["pos"].to_list() == [5, 7]


def test_left_out_cpgs_remove_the_probes_on_and_near_them_on_their_own_chromosome(tmp_path):
    path = tmp_path / "RUN.left_out_cpgs.tsv"
    path.write_text(
        "contig\tposition\tstart\tend\tstrand_with_variant_signal\treason\treads\tmethylated\tunmethylated\n"
        "1\t1000\t999\t1000\t+\tvariant\t8\t3\t5\n"
        "X\t5000\t4999\t5000\t-\tvariant\t9\t1\t8\n"
    )
    left_out = ce.read_left_out(path)
    probes = pl.DataFrame(
        {
            "cpg": ["on", "near", "edge", "beyond", "other_chrom", "on_x"],
            "chrom": ["chr1", "chr1", "chr1", "chr1", "chr2", "chrX"],
            "pos": [1000, 1001, 850, 849, 1000, 5000],
        }
    )
    assert ce.near_variant(probes, left_out, 0).to_list() == ["on", "on_x"]
    assert ce.near_variant(probes, left_out, 150).to_list() == ["edge", "near", "on", "on_x"]


def test_the_variant_check_refuses_when_no_list_is_there(tmp_path):
    tallies = tmp_path / "tallies"
    tallies.mkdir()
    for runs in ce.RUNS.values():
        for r in runs:
            pl.DataFrame({"cpg": ["a"]}).write_parquet(tallies / f"{r}.parquet")
    with pytest.raises(SystemExit, match="left_out_cpgs"):
        ce.variant_check(ce.ProjectPaths.default(), tallies, tmp_path)
