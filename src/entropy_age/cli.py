"""Command line interface: ``uv run entropy-age --help``."""

from __future__ import annotations

import os
from pathlib import Path
from typing import Annotated

# keep BLAS from saturating every core (the figures are many small fits, not one big one)
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "2")

import polars as pl  # noqa: E402
import typer  # noqa: E402

from entropy_age.data.geo import fetch_series_matrix, prepare_series  # noqa: E402
from entropy_age.data.matrix import FeatureMatrix  # noqa: E402
from entropy_age.data.upstream import UpstreamLayout, fetch_upstream, prepare_upstream  # noqa: E402
from entropy_age.paths import ProjectPaths  # noqa: E402

app = typer.Typer(no_args_is_help=True, help="Aging clocks from accumulating stochastic variation.")
fetch_app = typer.Typer(no_args_is_help=True, help="Download and prepare input data.")
app.add_typer(fetch_app, name="fetch")


@fetch_app.command("upstream")
def fetch_upstream_cmd(
    from_dir: Annotated[
        Path | None, typer.Option(help="Copy from a local clone's Data/ folder instead of GitHub")
    ] = None,
    overwrite: Annotated[bool, typer.Option(help="Re-download files that already exist")] = False,
) -> None:
    """Clock coefficients, sample sheets and the dolphin methylation example from the upstream repo."""
    paths = ProjectPaths.default().ensure()
    files = fetch_upstream(paths, from_dir=from_dir, overwrite=overwrite)
    layout = prepare_upstream(paths)
    typer.echo(f"{len(files)} input files in {layout.input}\nparquet in {layout.interim}")


@fetch_app.command("geo")
def fetch_geo_cmd(
    accession: Annotated[str, typer.Argument(help="GEO series, e.g. GSE41037")] = "GSE41037",
    overwrite: bool = False,
) -> None:
    """A GEO series matrix (beta values + sample characteristics), saved as parquet."""
    paths = ProjectPaths.default().ensure()
    raw = fetch_series_matrix(accession, paths, overwrite=overwrite)
    samples, betas = prepare_series(accession, paths)
    typer.echo(f"downloaded {raw}\nsamples -> {samples}\nbetas   -> {betas}")


@fetch_app.command("annotation")
def fetch_annotation_cmd(overwrite: bool = False) -> None:
    """Illumina 27k probe manifest (GEO GPL8490) and curated gene sets (essential, non-essential, housekeeping)."""
    from entropy_age.data.annotation import fetch_annotation, prepare_annotation

    paths = ProjectPaths.default().ensure()
    files = fetch_annotation(paths, overwrite=overwrite)
    layout = prepare_annotation(paths)
    typer.echo(
        f"{len(files)} input files in {layout.input}\nprobes    -> {layout.probes}\ngene sets -> {layout.gene_sets}"
    )


@fetch_app.command("chromatin")
def fetch_chromatin_cmd(overwrite: bool = False) -> None:
    """Roadmap Epigenomics chromHMM 15-state segmentations of blood and brain epigenomes (~10 MB each)."""
    from entropy_age.data.chromatin import ChromatinLayout, fetch_chromatin

    paths = ProjectPaths.default().ensure()
    files = fetch_chromatin(paths, overwrite=overwrite)
    typer.echo("\n".join(str(f) for f in files) + f"\n-> {ChromatinLayout(paths).segmentation('E062').parent}")


@fetch_app.command("clocks")
def fetch_clocks_cmd(overwrite: bool = False) -> None:
    """Published clocks' CpGs and weights (biolearn's data at a pinned commit, each file hash-checked)."""
    from entropy_age.data.clocks import fetch_clocks

    paths = ProjectPaths.default().ensure()
    files = fetch_clocks(paths, overwrite=overwrite)
    typer.echo(f"{len(files)} clocks in {files[0].parent}")


@fetch_app.command("rrbs")
def fetch_rrbs_cmd(overwrite: bool = False) -> None:
    """Mouse blood RRBS of GSE80672 (about 3 GB) and mm10 promoter and CpG-island tracks, parsed to promoter CpGs."""
    from entropy_age.data.rrbs import fetch_rrbs, prepare_rrbs

    paths = ProjectPaths.default().ensure()
    files = fetch_rrbs(paths, overwrite=overwrite)
    layout = prepare_rrbs(paths)
    typer.echo(f"{len(files)} files\nsamples -> {layout.samples}\nbetas   -> {layout.betas}")


@fetch_app.command("rrbs-tissues")
def fetch_rrbs_tissues_cmd(overwrite: bool = False) -> None:
    """Mouse RRBS of six tissues (GSE120132, about 6.4 GB), parsed per tissue to promoter CpGs."""
    from entropy_age.data.rrbs import fetch_thompson, prepare_thompson

    paths = ProjectPaths.default().ensure()
    files = fetch_thompson(paths, overwrite=overwrite)
    layout = prepare_thompson(paths)
    typer.echo(f"{len(files)} files\nsamples -> {layout.samples}")


@fetch_app.command("mammals")
def fetch_mammals_cmd(overwrite: bool = False) -> None:
    """The Mammalian Methylation Consortium (GSE223748): sample sheet and normalised betas (about 4.5 GB)."""
    from entropy_age.data.download import download
    from entropy_age.experiments.species_shield import BETAS, GSE, layout

    paths = ProjectPaths.default().ensure()
    matrix, betas = layout(paths)
    base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE223nnn/{GSE}"
    download(f"{base}/matrix/{matrix.name}", matrix, overwrite=overwrite, timeout=600)
    download(f"{base}/suppl/{BETAS}", betas, overwrite=overwrite, timeout=14400)
    typer.echo(f"{matrix}\n{betas}")


@fetch_app.command("atac")
def fetch_atac_cmd(overwrite: bool = False) -> None:
    """Morandini 2023 PBMC ATAC counts (GSE193140, 10 MB) and Zhou's hg38 450k manifest (23 MB)."""
    from entropy_age.data.download import download
    from entropy_age.experiments.atac_variance import COUNTS, GSE, HG38_MANIFEST_URL, layout

    paths = ProjectPaths.default().ensure()
    counts, matrix, manifest = layout(paths)
    base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE193nnn/{GSE}"
    download(f"{base}/suppl/{COUNTS}", counts, overwrite=overwrite, timeout=600)
    download(f"{base}/matrix/{matrix.name}", matrix, overwrite=overwrite, timeout=600)
    download(HG38_MANIFEST_URL, manifest, overwrite=overwrite, timeout=600)
    typer.echo(f"{counts}\n{matrix}\n{manifest}")


@fetch_app.command("chip")
def fetch_chip_cmd(overwrite: bool = False) -> None:
    """Basrai 2026 cardiogenic-shock blood EPIC with clonal haematopoiesis per person (GSE315366, ~0.5 GB)."""
    from entropy_age.data.download import download
    from entropy_age.experiments.chip_methylation import BETAS, GSE, layout

    paths = ProjectPaths.default().ensure()
    matrix, betas = layout(paths)
    base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE315nnn/{GSE}"
    download(f"{base}/matrix/{matrix.name}", matrix, overwrite=overwrite, timeout=600)
    download(f"{base}/suppl/{BETAS}", betas, overwrite=overwrite, timeout=3600)
    typer.echo(f"{matrix}\n{betas}")


@fetch_app.command("reprogramming")
def fetch_reprogramming_cmd(overwrite: bool = False) -> None:
    """Browder 2022 cyclic OSKM in vivo, six mouse tissues on the mammalian array (GSE190665, ~50 MB)."""
    from entropy_age.data.download import download
    from entropy_age.experiments.reprogramming import BETAS, GSE, layout

    paths = ProjectPaths.default().ensure()
    matrix, betas = layout(paths)
    base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE190nnn/{GSE}"
    download(f"{base}/matrix/{matrix.name}", matrix, overwrite=overwrite, timeout=600)
    download(f"{base}/suppl/{BETAS}", betas, overwrite=overwrite, timeout=1800)
    typer.echo(f"{matrix}\n{betas}")


@fetch_app.command("tet1")
def fetch_tet1_cmd(overwrite: bool = False) -> None:
    """Foong 2024 Tet1 knockout and catalytic-dead cortex on the mouse array (GSE271375, ~150 MB)."""
    from entropy_age.data.download import download
    from entropy_age.experiments.tet1_cortex import GSE, layout

    paths = ProjectPaths.default().ensure()
    target = layout(paths)
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE271nnn/{GSE}/suppl/{GSE}_{target.name}"
    download(url, target, overwrite=overwrite, timeout=3600)
    typer.echo(target)


@fetch_app.command("dnmt3a")
def fetch_dnmt3a_cmd(overwrite: bool = False) -> None:
    """Sarni 2026 Dnmt3a W326R/+ gain of function, 3 tissues x 4 ages, mouse array (GSE324160, ~150 MB)."""
    from entropy_age.data.download import download
    from entropy_age.experiments.dnmt3a_gain import BETAS, GSE, layout

    paths = ProjectPaths.default().ensure()
    matrix, betas = layout(paths)
    base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE324nnn/{GSE}"
    download(f"{base}/matrix/{matrix.name}", matrix, overwrite=overwrite, timeout=600)
    download(f"{base}/suppl/{BETAS}", betas, overwrite=overwrite, timeout=3600)
    typer.echo(f"{matrix}\n{betas}")


@fetch_app.command("epidish")
def fetch_epidish_cmd(overwrite: bool = False) -> None:
    """EpiDISH's 12-cell-type blood reference for the 450k array (cent12CT450k, 50 kB)."""
    from entropy_age.data.download import download
    from entropy_age.experiments.stochastic_component import EPIDISH, EPIDISH_URL

    paths = ProjectPaths.default().ensure()
    target = paths.input / EPIDISH
    download(EPIDISH_URL, target, overwrite=overwrite, timeout=600)
    typer.echo(target)


@fetch_app.command("taxonomy")
def fetch_taxonomy_cmd() -> None:
    """NCBI Taxonomy lineages of the consortium's species in R12's table (a few hundred small requests)."""
    from entropy_age.data.taxonomy import fetch_lineages
    from entropy_age.experiments.species_phylo import lineages_path, organisms
    from entropy_age.experiments.species_shield import layout

    paths = ProjectPaths.default().ensure()
    matrix, _ = layout(paths)
    species = pl.read_csv(paths.output / "species_shield" / "species_gaps.csv")["species"].unique(maintain_order=True)
    names = organisms(matrix).filter(pl.col("species").is_in(species.implode()))["organism"].to_list()
    table = fetch_lineages(names, lineages_path(paths))
    typer.echo(f"{table.height} lineages -> {lineages_path(paths)}")


@fetch_app.command("syndromes")
def fetch_syndromes_cmd(overwrite: bool = False) -> None:
    """Blood 450k of chromatin-writer syndromes: GSE74432 (NSD1, EZH2) and GSE97362 (KMT2D, CHD7), ~0.7 GB."""
    from entropy_age.data.download import download
    from entropy_age.experiments.syndromes import SERIES, matrix_path

    paths = ProjectPaths.default().ensure()
    for gse in SERIES:
        target = matrix_path(paths, gse)
        url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/matrix/{target.name}"
        download(url, target, overwrite=overwrite, timeout=1800)
        typer.echo(target)


@fetch_app.command("mouse-annotation")
def fetch_mouse_annotation_cmd(overwrite: bool = False) -> None:
    """Mammalian-array probe annotation (GEO GPL32543, ~200 MB) and MGI mouse-human orthologs."""
    from entropy_age.data.mouse import fetch_mouse_annotation, prepare_mouse_annotation

    paths = ProjectPaths.default().ensure()
    files = fetch_mouse_annotation(paths, overwrite=overwrite)
    layout = prepare_mouse_annotation(paths)
    typer.echo(
        f"{len(files)} input files in {layout.input}\nprobes    -> {layout.probes}\ngene sets -> {layout.gene_sets}"
    )


@fetch_app.command("rodent-rna")
def fetch_rodent_rna_cmd(overwrite: bool = False) -> None:
    """Mouse and rat aging RNA atlases (GSE314817, GSE314970): series matrices and raw counts, ~80 MB each."""
    from entropy_age.data.download import download
    from entropy_age.data.geo import series_matrix_url
    from entropy_age.experiments.rna_rodents import SPECIES

    paths = ProjectPaths.default().ensure()
    for gse, counts in SPECIES.values():
        folder = paths.input / "geo" / gse
        url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/suppl/{counts}"
        for target, source in (
            (folder / f"{gse}_series_matrix.txt.gz", series_matrix_url(gse)),
            (folder / counts, url),
        ):
            download(source, target, overwrite=overwrite, timeout=3600)
            typer.echo(f"{gse}: {target}")


@fetch_app.command("cohort")
def fetch_cohort_cmd(
    names: Annotated[list[str], typer.Argument(help="hannum jaffe lunnon huang gtex fibres endicott sturm")],
    overwrite: bool = False,
) -> None:
    """450k methylation cohorts for the cell-type test (GB-scale downloads; run on a cluster)."""
    from entropy_age.data.cohorts import fetch_cohort, prepare_cohort

    paths = ProjectPaths.default().ensure()
    for name in names:
        files = fetch_cohort(name, paths, overwrite=overwrite)
        lay = prepare_cohort(name, paths)
        typer.echo(f"[{name}] {len(files)} input files; samples -> {lay.samples}; betas -> {lay.betas}")


@app.command()
def figures(
    names: Annotated[
        list[str] | None, typer.Argument(help="figure names, e.g. fig1 tissues gtex rna_gtex (default: all)")
    ] = None,
    scale: Annotated[str, typer.Option(help="quick (laptop) or paper (publication sizes)")] = "quick",
    seed: int = 42,
) -> None:
    """Regenerate figures into docs/figures and tables into output/."""
    from entropy_age.experiments import FIGURES, Context, Scale

    ctx = Context(ProjectPaths.default().ensure(), Scale.of(scale), seed)
    for name in names or list(FIGURES):
        if name not in FIGURES:
            raise typer.BadParameter(f"unknown figure {name!r}; choose from {', '.join(FIGURES)}")
        typer.echo(f"[{name}] running at scale={scale} seed={seed}")
        for path in FIGURES[name](ctx):
            typer.echo(f"[{name}] wrote {path}")


@app.command()
def stochasticity(
    betas: Annotated[Path, typer.Argument(help="Parquet matrix frame: feature column + one column per sample")],
    samples: Annotated[Path, typer.Argument(help="Parquet/CSV with sample and age columns")],
    out: Annotated[Path, typer.Option(help="Where to write per-feature metrics (parquet)")] = Path(
        "stochasticity.parquet"
    ),
    sample_col: str = "sample",
    age_col: str = "age",
    feature_col: Annotated[str | None, typer.Option(help="Defaults to the first column of BETAS")] = None,
    groups: Annotated[Path | None, typer.Option(help="Parquet/CSV with feature and group columns")] = None,
    metric: Annotated[str, typer.Option(help="Metric compared between groups")] = "entropy_slope",
) -> None:
    """Per-feature drift, entropy, dispersion and relaxation-rate estimates; optional gene-set contrasts."""
    from entropy_age.stochasticity import compare_groups, drift_metrics, fit_relaxation

    def read(path: Path) -> pl.DataFrame:
        return pl.read_parquet(path) if path.suffix == ".parquet" else pl.read_csv(path)

    table = read(samples).select(pl.col(sample_col).cast(pl.String), pl.col(age_col).cast(pl.Float64))
    frame = pl.read_parquet(betas)
    table = table.filter(pl.col(sample_col).is_in(frame.columns)).drop_nulls()
    matrix = FeatureMatrix.from_frame(frame, feature_col=feature_col, samples=table[sample_col].to_list())
    ages = table[age_col].to_numpy()
    metrics = fit_relaxation(matrix.values, ages, matrix.features).join(
        drift_metrics(matrix.values, ages, matrix.features),
        on="feature",
        maintain_order="left",
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    metrics.write_parquet(out)
    typer.echo(f"{metrics.height} features x {len(matrix.samples)} samples -> {out}")
    if groups is not None:
        contrasts = compare_groups(metrics, read(groups).select("feature", "group"), metric=metric)
        contrasts_path = out.with_name(out.stem + f"_groups_{metric}.parquet")
        contrasts.write_parquet(contrasts_path)
        typer.echo(contrasts)


@app.command()
def info() -> None:
    """Show where data lives and what is already prepared."""
    paths = ProjectPaths.default()
    layout = UpstreamLayout(paths)
    checks = {
        "upstream clocks": layout.clock("horvath"),
        "dolphin methylation": layout.dolphin_betas,
        "GSE41037 sample sheet": layout.gse41037_samples,
        "GSE41037 beta values": paths.interim / "geo" / "gse41037_betas.parquet",
        "27k probe annotation + gene sets": paths.interim / "annotation" / "gene_sets.parquet",
    }
    typer.echo(f"root    {paths.root}\ndata    {paths.data}\nfigures {paths.figures}")
    for label, path in checks.items():
        typer.echo(f"{'ok ' if path.exists() else '-- '} {label}: {path}")


def main() -> None:
    app()


if __name__ == "__main__":
    main()
