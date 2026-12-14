def test_low_intensity_arrays_fail_qc():
    """An array passing detection at a tenth of the median signal is dropped and flagged (protocol change 4)."""
    import polars as pl

    from entropy_age.data.reprocessed import _intensity

    qc = pl.DataFrame(
        {
            "sample": ["a", "b", "c", "d"],
            "passed": [True, True, True, False],
            "mean_intensity": [5000.0, 4800.0, 450.0, 100.0],
        }
    )
    out = _intensity(qc)
    assert out["passed"].to_list() == [True, True, False, False]
    assert out["low_intensity"].to_list() == [False, False, True, False]


def test_read_betas_with_probes_is_the_full_read_restricted_to_them(tmp_path):
    """Theory run 03: a clock's CpGs read lazily come out as the whole matrix filtered, EPIC v2 suffixes included."""
    import polars as pl

    from entropy_age.data.reprocessed import read_betas, series_dir
    from entropy_age.paths import ProjectPaths

    paths = ProjectPaths(root=tmp_path)
    d = series_dir(paths, "GSE1")
    d.mkdir(parents=True)
    probes = ["cg01", "cg02", "cg03_TC21", "cg04"]
    pl.DataFrame({"probe": probes, "s1": [0.1, 0.2, 0.3, 0.4], "s2": [0.5, 0.6, 0.7, 0.8]}).write_parquet(
        d / "GSE1.betas.chunk001.parquet"
    )
    pl.DataFrame({"probe": probes[::-1], "s3": [0.9, 0.8, 0.7, 0.6]}).write_parquet(d / "GSE1.betas.chunk002.parquet")
    full = read_betas(paths, "GSE1", passed_only=False, collapse=False)
    some = read_betas(paths, "GSE1", passed_only=False, collapse=False, probes={"cg03", "cg01", "cg99"})
    assert some.columns == full.columns  # every array of every chunk
    assert some["probe"].to_list() == ["cg01", "cg03_TC21"]  # the suffixed EPIC v2 id by its CpG
    assert some.equals(full.filter(pl.col("probe").is_in(["cg01", "cg03_TC21"])))
