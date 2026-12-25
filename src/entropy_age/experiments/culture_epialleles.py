"""The shield in culture, read by read (RM13 item 3 (b); GSE253985, D6).

Moqri et al. (PRC2-AgeIndex, PMID 39009581) sequenced two human fibroblast lines (neonatal foreskin, ``NEO``; dermal
fibroblasts of an 86-year-old donor, ``OLD``) at passages 2, 5 and 8 by enzymatic whole-genome methylation
sequencing. R197 aligned the reads with Bismark (GRCh38, directional, deduplicated). The level tracks alone
(exploratory, 2026-12-10) carried no depth, so a set at better-covered CpGs would have looked shielded by depth
alone. Here every 450k promoter CpG (the probes' hg38 positions, so the gene sets and island status are those of the
array analyses) gets, per sample:

* ``depth`` and ``level``: CpG calls at the probe's cytosine and the share methylated (both mates of a pair count
  once; a pair whose mates disagree at a CpG drops that CpG);
* ``reads4`` and ``pdr``: read pairs covering the probe that carry at least ``MIN_CPG`` CpG calls, and the share of
  them whose CpGs are discordant (some methylated, some not; Landan 2012's proportion of discordant reads).
  Discordance is what clonal drift and stochastic loss look like inside one molecule, which a level cannot show.

Per line and later passage, the change from passage 2 per CpG: the level change, the relative entropy of the later
level from the passage-2 level (bits; the paper's headline measure in a two-time form) and the PDR change. Each set
against CpGs of the same island status, decile of the passage-2 level and depth tertile (``level_match.stratum_gap``),
in SD of the change over all CpGs; below zero, the set changes less than its look-alikes. A null per row: the set's
labels shuffled within strata ``N_SHUFFLE`` times. A null for the design: the old line's two passage-2 runs
(SRR27696462, SRR27696463: one library sequenced twice) as if they were two passages, where no biology separates them.

Two steps. ``extract`` runs per Bismark BAM as a Slurm job (``samtools`` from ``ENTROPY_AGE_SAMTOOLS`` or the path;
streams the unsorted, deduplicated BAM, mates adjacent) and writes a per-probe tally parquet. ``analyse`` reads the
tallies of all seven runs from ``ENTROPY_AGE_CULTURE_TALLIES`` (default ``data/interim/culture_epialleles``) and
refuses when one is missing. Checked on R197's first run (SRR27696462): on chr1 the tally's depth equals that of
Bismark's own CpG report at 99.6 % of 19,112 probes (correlation 0.9995; the rest is mate-overlap handling), in
74 s for a 7.6 GB BAM (measured before ``mask_read2``, which drops calls Bismark's report keeps). Usage:
``python -m entropy_age.experiments.culture_epialleles extract BAM OUT`` and ``... analyse``;
``... variants FOLDER`` repeats the discordance gaps
without the probes on or near a likely DNA variant (``variant_check``).
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections.abc import Iterable, Iterator
from pathlib import Path

import numpy as np
import polars as pl

from entropy_age.data.annotation import AnnotationLayout, link_membership
from entropy_age.experiments.common import write_table
from entropy_age.experiments.level_match import _codes, stratum_gap
from entropy_age.experiments.tissue_contrast import SETS
from entropy_age.paths import ProjectPaths
from entropy_age.stochasticity import baseline_strata

MANIFEST = "HM450.hg38.manifest.tsv.gz"
MIN_CPG = 4  # CpG calls a read pair needs for its discordance to count
MIN_DEPTH = 5  # calls at a CpG in each of the two samples compared, for the level measures
MIN_READS4 = 4  # pairs with MIN_CPG calls at a CpG in each sample, for the PDR measure
N_SHUFFLE = 1000
CHUNK_LINES = 2_000_000
EPS = 1e-3  # level clip for the relative entropy

# GSE253985 runs (ENA filereport of PRJNA1068062): sample -> runs
RUNS = {
    ("OLD", 2): ("SRR27696462", "SRR27696463"),
    ("OLD", 5): ("SRR27696461",),
    ("OLD", 8): ("SRR27696460",),
    ("NEO", 2): ("SRR27696466",),
    ("NEO", 5): ("SRR27696465",),
    ("NEO", 8): ("SRR27696464",),
}
HALVES = ("SRR27696462", "SRR27696463")  # one library, two runs: the design's null
MEASURES = ("level_change", "kl", "pdr_change")
_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
#: Read 2's false calls in these libraries (Bismark's M-bias tables, all seven runs): bases 1 to 3 read 2, 24 and 60 %
#: methylated against 66 % further in, and base 150 reads 100 %. No call is taken there (found 2026-12-25; the runs
#: before that date took them, about 1.3 % of all CpG calls).
R2_START = 3
R2_LAST = 150
#: Distances from a probe within which a left-out CpG (a likely DNA variant) removes it from ``variant_check``: the
#: probe itself, one 150-base read, and a whole read pair, since discordance reads every CpG of the pair (inserts in
#: SRR27696463: median 209, 99th percentile 464, maximum 500 in the first 1.5 million alignments at the probes).
VARIANT_REACH = (0, 150, 500)
LIST_COLUMNS = ("contig", "start", "reads", "methylated")
MIN_SHARED = 100  # probes a list must share with its own run's tally, both at MIN_DEPTH, to be checked against it
MIN_AGREEMENT = 0.8  # correlation of the two levels there (0.98 for SRR27696463); a list on another build shares few


def mask_read2(flag: int, xm: str) -> str:
    """``xm`` with the calls of read 2's first ``R2_START`` bases and of base ``R2_LAST`` blanked. ``xm`` is stored in
    reference orientation, so a reverse-mapped read (flag 16) starts at its right end. Read 1 comes back unchanged."""
    if not flag & 128:
        return xm
    s = xm[::-1] if flag & 16 else xm
    n = min(R2_START, len(s))
    s = "." * n + s[n:]
    if len(s) >= R2_LAST:
        s = s[: R2_LAST - 1] + "." + s[R2_LAST:]
    return s[::-1] if flag & 16 else s


# ----------------------------------------------------------------------------- reads -> calls
def call_positions(pos: int, cigar: str, xm: str, bottom: bool) -> list[tuple[int, bool]]:
    """(top-strand 1-based position of the CpG's C, methylated) for every CpG call (``Z``/``z``) of one read.

    ``pos`` is the SAM 1-based leftmost position, ``xm`` Bismark's call string over the read as stored (reference
    orientation). On the bottom strand (``XG:Z:GA``) the called C is the CpG's G on the top strand, one base right of
    the C, so its position moves one left: both strands of one CpG then share the coordinate of the CpG report's ``+``
    row and of the manifest's ``CpG_beg + 1``.
    """
    out = []
    shift = 1 if bottom else 0
    if cigar.endswith("M") and cigar[:-1].isdigit():
        for i, ch in enumerate(xm):
            if ch == "Z" or ch == "z":
                out.append((pos + i - shift, ch == "Z"))
        return out
    ref, read = pos, 0
    for length, op in _CIGAR.findall(cigar):
        n = int(length)
        if op in "M=X":
            for i in range(n):
                ch = xm[read + i]
                if ch == "Z" or ch == "z":
                    out.append((ref + i - shift, ch == "Z"))
            ref += n
            read += n
        elif op in "IS":
            read += n
        elif op in "DN":
            ref += n
    return out


def parse_sam(lines: Iterable[str]) -> pl.DataFrame:
    """CpG calls of SAM text lines: ``qname``, ``chrom``, ``pos``, ``methylated``; read 2's ends are masked
    (``mask_read2``). Lines without an ``XM`` tag are
    refused: a BAM that is not Bismark's would otherwise give no calls and look like an empty sample."""
    qn, ch, ps, me = [], [], [], []
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 11:
            continue
        tags = {t[:2]: t[5:] for t in f[11:]}
        if "XM" not in tags or "XG" not in tags:
            raise ValueError(f"culture_epialleles: a read without Bismark's XM/XG tags: {f[0]}")
        for p, m in call_positions(int(f[3]), f[5], mask_read2(int(f[1]), tags["XM"]), tags["XG"] == "GA"):
            qn.append(f[0])
            ch.append(f[2])
            ps.append(p)
            me.append(m)
    return pl.DataFrame(
        {"qname": qn, "chrom": ch, "pos": ps, "methylated": me},
        schema={"qname": pl.String, "chrom": pl.String, "pos": pl.Int64, "methylated": pl.Boolean},
    )


def pair_calls(calls: pl.DataFrame) -> pl.DataFrame:
    """One call per (pair, CpG): where both mates call a CpG and agree, once; where they disagree, dropped."""
    return (
        calls.group_by("qname", "chrom", "pos", maintain_order=True)
        .agg(pl.col("methylated").min().alias("lo"), pl.col("methylated").max().alias("hi"))
        .filter(pl.col("lo") == pl.col("hi"))
        .select("qname", "chrom", "pos", pl.col("lo").alias("methylated"))
    )


def tally(calls: pl.DataFrame, probes: pl.DataFrame) -> pl.DataFrame:
    """Per probe (``cpg``, ``chrom``, ``pos``): ``depth``, ``methylated``, ``reads4``, ``discordant``."""
    paired = pair_calls(calls)
    reads = paired.group_by("qname", maintain_order=True).agg(
        pl.len().alias("n"), pl.col("methylated").sum().alias("n_meth")
    )
    reads = reads.with_columns(
        (pl.col("n") >= MIN_CPG).alias("long"),
        ((pl.col("n") >= MIN_CPG) & (pl.col("n_meth") > 0) & (pl.col("n_meth") < pl.col("n"))).alias("disc"),
    )
    hits = paired.join(probes, on=["chrom", "pos"], how="inner", maintain_order="left").join(
        reads, on="qname", how="left", maintain_order="left"
    )
    return hits.group_by("cpg", maintain_order=True).agg(
        pl.len().alias("depth"),
        pl.col("methylated").cast(pl.Int64).sum().alias("methylated"),
        pl.col("long").cast(pl.Int64).sum().alias("reads4"),
        pl.col("disc").cast(pl.Int64).sum().alias("discordant"),
    )


def _add(total: pl.DataFrame | None, part: pl.DataFrame) -> pl.DataFrame:
    if total is None:
        return part
    return pl.concat([total, part]).group_by("cpg", maintain_order=True).agg(pl.all().sum())


def chunks(lines: Iterator[str], size: int = CHUNK_LINES) -> Iterator[list[str]]:
    """Blocks of about ``size`` lines that never split one read name (mates are adjacent in Bismark's output)."""
    block: list[str] = []
    for line in lines:
        if len(block) >= size and line.split("\t", 1)[0] != block[-1].split("\t", 1)[0]:
            yield block
            block = []
        block.append(line)
    if block:
        yield block


def tally_stream(lines: Iterator[str], probes: pl.DataFrame, size: int = CHUNK_LINES) -> pl.DataFrame:
    total = None
    for block in chunks(lines, size):
        total = _add(total, tally(parse_sam(block), probes))
    if total is None:
        return pl.DataFrame(
            schema={"cpg": pl.String, **dict.fromkeys(("depth", "methylated", "reads4", "discordant"), pl.Int64)}
        )
    return total.sort("cpg")


# ----------------------------------------------------------------------------- probes and sets
def probe_positions(manifest: pl.DataFrame, promoter: pl.DataFrame) -> pl.DataFrame:
    """``cpg``, ``chrom``, ``pos`` (1-based top-strand C: ``CpG_beg + 1``, checked against R197's first CpG report:
    46,492 of 46,823 chr1 probes at offset 0, 4 at -1) for the promoter probes in ``promoter`` (``cpg``)."""
    return (
        manifest.drop_nulls(["CpG_chrm", "CpG_beg"])
        .select(
            pl.col("Probe_ID").alias("cpg"),
            pl.col("CpG_chrm").alias("chrom"),
            (pl.col("CpG_beg").cast(pl.Int64) + 1).alias("pos"),
        )
        .filter(pl.col("cpg").is_in(promoter["cpg"].implode()))
        .sort("cpg")
    )


def _promoter_probes(paths: ProjectPaths) -> tuple[pl.DataFrame, pl.DataFrame]:
    annotation = AnnotationLayout(paths)
    probes = pl.read_parquet(annotation.probes_450k).filter(pl.col("promoter") & ~pl.col("chr").is_in(["X", "Y"]))
    membership = link_membership(pl.read_parquet(annotation.links_450k), pl.read_parquet(annotation.gene_sets))
    membership = membership.filter(pl.col("group").is_in(SETS) & pl.col("feature").is_in(probes["cpg"].implode()))
    return probes.select("cpg", "cpg_island"), membership


def _manifest(paths: ProjectPaths) -> pl.DataFrame:
    path = paths.input / "annotation" / "zhou" / MANIFEST
    if not path.exists():
        raise SystemExit(f"culture_epialleles: missing {path}; nothing run")
    return pl.read_csv(path, separator="\t", null_values="NA", infer_schema_length=0)


def extract(bam: Path, out: Path, paths: ProjectPaths) -> Path:
    samtools = os.environ.get("ENTROPY_AGE_SAMTOOLS") or shutil.which("samtools")
    if not samtools:
        raise SystemExit("culture_epialleles: no samtools (set ENTROPY_AGE_SAMTOOLS); nothing run")
    manifest = _manifest(paths)
    promoter, _ = _promoter_probes(paths)
    probes = probe_positions(manifest, promoter)
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as bed:
        for chrom, pos in probes.select("chrom", "pos").sort("chrom", "pos").iter_rows():
            bed.write(f"{chrom}\t{pos - 1}\t{pos + 1}\n")
    try:
        proc = subprocess.Popen([samtools, "view", "-L", bed.name, str(bam)], stdout=subprocess.PIPE, text=True)
        assert proc.stdout is not None
        table = tally_stream(iter(proc.stdout), probes)
        if proc.wait() != 0:
            raise SystemExit(f"culture_epialleles: samtools exited {proc.returncode} on {bam}")
    finally:
        os.unlink(bed.name)
    out.parent.mkdir(parents=True, exist_ok=True)
    table.write_parquet(out)
    print(f"culture_epialleles: {table.height} probes, {int(table['depth'].sum())} calls -> {out}", flush=True)
    return out


# ----------------------------------------------------------------------------- analysis
def sample_table(tallies: dict[str, pl.DataFrame], runs: tuple[str, ...]) -> pl.DataFrame:
    """Sum of the runs' tallies: ``cpg``, ``depth``, ``level``, ``reads4``, ``pdr``."""
    total = None
    for run in runs:
        total = _add(total, tallies[run])
    assert total is not None
    return total.select(
        "cpg",
        "depth",
        (pl.col("methylated") / pl.col("depth")).alias("level"),
        "reads4",
        (pl.col("discordant") / pl.col("reads4")).alias("pdr"),
    )


def relative_entropy(later: np.ndarray, start: np.ndarray) -> np.ndarray:
    """Binary relative entropy (bits) of the later level from the start level, both clipped to [EPS, 1 - EPS]."""
    q = np.clip(later, EPS, 1 - EPS)
    p = np.clip(start, EPS, 1 - EPS)
    return q * np.log2(q / p) + (1 - q) * np.log2((1 - q) / (1 - p))


def change_table(
    start: pl.DataFrame, later: pl.DataFrame, islands: pl.DataFrame, reference: pl.DataFrame | None = None
) -> pl.DataFrame:
    """Per CpG measured in both: ``baseline``, ``depth_min``, ``cpg_island`` and the three changes;
    ``pdr_change`` null where either side has fewer than ``MIN_READS4`` long pairs.

    ``baseline`` is the start level, or, given ``reference`` (an independent sample, kept where it has
    ``MIN_DEPTH``), the reference's level. Stratifying on the start level itself matches a set that sits truly low
    with controls picked by a noisy low reading, which regress toward their true level: the gap then appears between
    two runs of one library (the first result, 2026-12-14). An independent reading carries no such shared noise."""
    both = (
        start.join(later, on="cpg", suffix="_later", maintain_order="left")
        .filter((pl.col("depth") >= MIN_DEPTH) & (pl.col("depth_later") >= MIN_DEPTH))
        .join(islands, on="cpg", maintain_order="left")
    )
    if reference is not None:
        ref = reference.filter(pl.col("depth") >= MIN_DEPTH).select("cpg", pl.col("level").alias("ref_level"))
        both = both.join(ref, on="cpg", maintain_order="left")
    else:
        both = both.with_columns(pl.col("level").alias("ref_level"))
    kl = relative_entropy(both["level_later"].to_numpy(), both["level"].to_numpy())
    pdr_ok = (pl.col("reads4") >= MIN_READS4) & (pl.col("reads4_later") >= MIN_READS4)
    return both.select(
        pl.col("cpg").alias("feature"),
        pl.col("ref_level").alias("baseline"),
        pl.min_horizontal("depth", "depth_later").alias("depth_min"),
        "cpg_island",
        (pl.col("level_later") - pl.col("level")).abs().alias("level_change"),
        pl.Series("kl", kl),
        pl.when(pdr_ok).then(pl.col("pdr_later") - pl.col("pdr")).alias("pdr_change"),
    )


def strata(frame: pl.DataFrame) -> np.ndarray:
    """Island status x decile of the start level x tertile of the smaller depth."""
    decile = baseline_strata(frame["baseline"].to_numpy(), 10)
    depth = baseline_strata(frame["depth_min"].to_numpy().astype(float), 3)
    return _codes([frame["cpg_island"].cast(pl.String).to_numpy(), decile.astype(str), depth.astype(str)])


def shuffle_within(in_group: np.ndarray, codes: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """The labels permuted within each stratum (each stratum keeps its count of set CpGs)."""
    order = np.lexsort((rng.random(codes.size), codes))
    out = np.empty_like(in_group)
    out[order] = in_group[np.lexsort((np.arange(codes.size), codes))]
    return out


def set_gaps(frame: pl.DataFrame, membership: pl.DataFrame, rng: np.random.Generator, n_shuffle: int) -> list[dict]:
    """Each set's matched gap per measure, in SD of the measure over the CpGs used, with its shuffle null."""
    rows = []
    for measure in MEASURES:
        f = frame.filter(pl.col(measure).is_not_null() & pl.col(measure).is_finite())
        if f.height < 10:
            continue
        codes = strata(f)
        sd = float(f[measure].std())
        for group in SETS:
            members = membership.filter(pl.col("group") == group)["feature"].unique().implode()
            in_group = f["feature"].is_in(members).to_numpy()
            found = stratum_gap(f, in_group, codes, (measure,))
            gap = found[measure] / sd
            null = np.array(
                [
                    stratum_gap(f, shuffle_within(in_group, codes, rng), codes, (measure,))[measure] / sd
                    for _ in range(n_shuffle)
                ]
            )
            null = null[np.isfinite(null)]
            p = float((1 + (np.abs(null) >= abs(gap)).sum()) / (1 + null.size)) if null.size else float("nan")
            rows.append(
                {
                    "measure": measure,
                    "group": group,
                    "cpgs": int(in_group.sum()),
                    "matched": found["n_matched"],
                    "controls": int((~in_group).sum()),
                    "gap_sd": gap,
                    "null_low": float(np.quantile(null, 0.025)) if null.size else float("nan"),
                    "null_high": float(np.quantile(null, 0.975)) if null.size else float("nan"),
                    "p_shuffle": p,
                    "abs_level_diff": found["abs_level_diff"],
                }
            )
    return rows


OTHER_LINE = {"NEO": "OLD", "OLD": "NEO"}


def comparisons(
    tallies: dict[str, pl.DataFrame],
) -> list[tuple[str, str, pl.DataFrame, pl.DataFrame, pl.DataFrame]]:
    """(line, comparison, start sample, later sample, reference): passage 2 to 5 and to 8 per line, and the two runs
    of one passage-2 library (the null). The reference, for the independent stratifier, is the other line's
    passage 2 (for the null, the neonatal line's)."""
    out = []
    for line in ("NEO", "OLD"):
        start = sample_table(tallies, RUNS[(line, 2)])
        reference = sample_table(tallies, RUNS[(OTHER_LINE[line], 2)])
        for later in (5, 8):
            out.append((line, f"P2 -> P{later}", start, sample_table(tallies, RUNS[(line, later)]), reference))
    a, b = HALVES
    out.append(
        (
            "OLD",
            "P2 run A -> run B (null)",
            sample_table(tallies, (a,)),
            sample_table(tallies, (b,)),
            sample_table(tallies, RUNS[("NEO", 2)]),
        )
    )
    return out


def read_tallies(folder: Path) -> dict[str, pl.DataFrame]:
    needed = sorted({r for runs in RUNS.values() for r in runs})
    missing = [r for r in needed if not (folder / f"{r}.parquet").exists()]
    if missing:
        raise SystemExit(f"culture_epialleles: no tally for {', '.join(missing)} in {folder}; nothing run")
    return {r: pl.read_parquet(folder / f"{r}.parquet") for r in needed}


def analyse(paths: ProjectPaths, folder: Path, seed: int = 42, n_shuffle: int = N_SHUFFLE) -> list[Path]:
    tallies = read_tallies(folder)
    islands, membership = _promoter_probes(paths)
    rng = np.random.default_rng([seed, 197])
    rows, coverage = [], []
    for line, comparison, start, later, reference in comparisons(tallies):
        for stratifier, ref in (("start level", None), ("other line's P2", reference)):
            frame = change_table(start, later, islands, ref).filter(pl.col("baseline").is_not_null())
            key = {"line": line, "comparison": comparison, "stratifier": stratifier}
            coverage.append(
                key
                | {
                    "cpgs": frame.height,
                    "cpgs_pdr": int(frame["pdr_change"].is_not_null().sum()),
                    "median_depth_min": float(frame["depth_min"].median()),
                }
            )
            rows += [key | r for r in set_gaps(frame, membership, rng, n_shuffle)]
    out = paths.output / "culture_epialleles"
    depth = (
        pl.concat(
            [
                sample_table(tallies, runs).select(
                    pl.lit(line).alias("line"), pl.lit(passage).alias("passage"), "depth", "reads4", "pdr", "level"
                )
                for (line, passage), runs in RUNS.items()
            ]
        )
        .group_by("line", "passage", maintain_order=True)
        .agg(
            pl.len().alias("probes_seen"),
            pl.col("depth").median().alias("median_depth"),
            pl.col("reads4").median().alias("median_reads4"),
            pl.col("pdr").filter(pl.col("reads4") >= MIN_READS4).mean().alias("mean_pdr"),
            pl.col("level").mean().alias("mean_level"),
        )
    )
    return [
        write_table(pl.DataFrame(rows), out / "gaps"),
        write_table(pl.DataFrame(coverage), out / "coverage"),
        write_table(depth, out / "samples"),
    ]


LIST_STATUS = {
    "line": pl.String,
    "run": pl.String,
    "status": pl.String,
    "left_out": pl.Int64,
    "shared_probes": pl.Int64,
    "level_correlation": pl.Float64,
}


def read_left_out(path: Path) -> pl.DataFrame:
    """``chrom``, ``pos`` (1-based top-strand C, both strands), ``reads``, ``methylated`` of the CpGs another pipeline
    left out of a run as likely DNA variants (just-pipelines' ``<run>.left_out_cpgs.tsv``; contigs come without
    ``chr``, ``start`` counts from 0). A list that is empty, lacks a column or a position, or names no CpG on one of
    chromosomes 1 to 22 is refused: it would read as a donor without variants."""

    def refuse(why: str) -> SystemExit:
        return SystemExit(f"culture_epialleles: {path.name} {why}; nothing run")

    try:
        table = pl.read_csv(path, separator="\t", schema_overrides={"contig": pl.String})
    except pl.exceptions.PolarsError as e:
        raise refuse(f"cannot be read ({type(e).__name__})") from e
    if absent := [c for c in LIST_COLUMNS if c not in table.columns]:
        raise refuse(f"has no column {', '.join(absent)}")
    if table.is_empty():
        raise refuse("lists no CpG")
    if n_null := table.select(pl.any_horizontal(pl.col(LIST_COLUMNS).is_null()).sum()).item():
        raise refuse(f"has {n_null} rows with an empty value")
    out = table.select(
        ("chr" + pl.col("contig").str.strip_prefix("chr")).alias("chrom"),
        (pl.col("start").cast(pl.Int64) + 1).alias("pos"),
        "reads",
        "methylated",
    ).unique(["chrom", "pos"], keep="first", maintain_order=True)
    if absent := [c for n in range(1, 23) if (c := f"chr{n}") not in set(out["chrom"])]:
        raise refuse(f"lists no CpG on {', '.join(absent)}, so it is cut short or names its contigs otherwise")
    return out


def check_list(name: str, left_out: pl.DataFrame, probes: pl.DataFrame, tally_: pl.DataFrame) -> tuple[int, float]:
    """Refuse a list that does not describe its own run: at the probes it shares with the run's tally the two levels
    must agree. Another genome build shares few probes; another run's or donor's list does not agree."""
    both = (
        probes.join(left_out.filter(pl.col("reads") >= MIN_DEPTH), on=["chrom", "pos"])
        .join(tally_.filter(pl.col("depth") >= MIN_DEPTH).select("cpg", "depth", m="methylated"), on="cpg")
        .select(theirs=pl.col("methylated") / pl.col("reads"), ours=pl.col("m") / pl.col("depth"))
    )
    if both.height < MIN_SHARED:
        raise SystemExit(
            f"culture_epialleles: {name} shares {both.height} probes with its run's tally, fewer than {MIN_SHARED}: "
            "another genome build, or a list cut short; nothing run"
        )
    agreement = float(both.select(pl.corr("theirs", "ours")).item())
    if not agreement >= MIN_AGREEMENT:  # a NaN is refused too
        raise SystemExit(
            f"culture_epialleles: {name} and its run's tally correlate at {agreement:.2f} over {both.height} probes, "
            f"below {MIN_AGREEMENT}: the list of another sample; nothing run"
        )
    return both.height, agreement


def near_variant(probes: pl.DataFrame, left_out: pl.DataFrame, reach: int) -> pl.Series:
    """The probes (``cpg``) with a left-out CpG at most ``reach`` bases away on their chromosome (0: at the probe)."""
    hits = (
        probes.sort("pos")
        .join_asof(
            left_out.select("chrom", "pos", pl.col("pos").alias("variant")).sort("pos"),
            on="pos",
            by="chrom",
            strategy="nearest",
            check_sortedness=False,
        )
        .filter((pl.col("variant") - pl.col("pos")).abs() <= reach)
    )
    return hits["cpg"].sort()


def variant_check(
    paths: ProjectPaths, folder: Path, lists: Path, seed: int = 42, n_shuffle: int = N_SHUFFLE
) -> list[Path]:
    """The gaps of each line whose donor has a list of left-out CpGs, over all probes and without the probes on or near
    one (``VARIANT_REACH``). A list from any run of a line serves the line, since a variant belongs to the donor. A line
    with no list has no gaps here and reads ``not checked`` in ``variant_lists``, never free of variants. A list names
    only CpGs its pipeline could test (enough reads on the strand opposite the cytosine), so a probe that stays is one
    with no CpG flagged near it, which is weaker than one without a variant."""
    tallies = read_tallies(folder)
    found = {
        line: [
            (r, f)
            for (own, _), runs in RUNS.items()
            if own == line
            for r in runs
            if (f := lists / f"{r}.left_out_cpgs.tsv").exists()
        ]
        for line in OTHER_LINE
    }
    if not any(found.values()):
        raise SystemExit(f"culture_epialleles: no *.left_out_cpgs.tsv of these runs in {lists}; nothing run")
    islands, membership = _promoter_probes(paths)
    probes = probe_positions(_manifest(paths), islands)
    rows, counts, status = [], [], []
    for line, files in found.items():
        if not files:
            print(f"culture_epialleles: no list of left-out CpGs for line {line}; its gaps are not checked")
            status.append({"line": line, "run": None, "status": "not checked: no list"})
            continue
        listed = []
        for run, f in files:
            one = read_left_out(f)
            shared, agreement = check_list(f.name, one, probes, tallies[run])
            status.append(
                {
                    "line": line,
                    "run": run,
                    "status": "checked",
                    "left_out": one.height,
                    "shared_probes": shared,
                    "level_correlation": agreement,
                }
            )
            listed.append(one.select("chrom", "pos"))
        left_out = pl.concat(listed).unique(maintain_order=True)
        for reach in (None, *VARIANT_REACH):
            drop = pl.Series("cpg", [], dtype=pl.String) if reach is None else near_variant(probes, left_out, reach)
            label = "all probes" if reach is None else f"no flagged CpG within {reach} bp"
            counts += [
                {"line": line, "probes": label, "group": g, "dropped": n_drop, "of": n}
                for g, n_drop, n in [("promoter probes", len(drop), probes.height)]
                + [
                    (
                        g,
                        m.filter(pl.col("feature").is_in(drop.implode()))["feature"].n_unique(),
                        m["feature"].n_unique(),
                    )
                    for g in SETS
                    for m in [membership.filter(pl.col("group") == g)]
                ]
            ]
            kept = {r: t.filter(~pl.col("cpg").is_in(drop.implode())) for r, t in tallies.items()}
            rng = np.random.default_rng([seed, 198])
            for own, comparison, start, later, reference in comparisons(kept):
                if own != line:
                    continue
                frame = change_table(start, later, islands, reference).filter(pl.col("baseline").is_not_null())
                key = {"line": line, "comparison": comparison, "probes": label}
                rows += [key | r for r in set_gaps(frame, membership, rng, n_shuffle) if r["measure"] == "pdr_change"]
    out = paths.output / "culture_epialleles"
    return [
        write_table(pl.DataFrame(rows), out / "variant_gaps"),
        write_table(pl.DataFrame(counts), out / "variant_counts"),
        write_table(pl.DataFrame(status, schema=LIST_STATUS), out / "variant_lists"),
    ]


def main(argv: list[str]) -> None:
    paths = ProjectPaths.default()
    if argv[:1] == ["extract"] and len(argv) == 3:
        extract(Path(argv[1]), Path(argv[2]), paths)
    elif argv[:1] == ["analyse"]:
        folder = Path(os.environ.get("ENTROPY_AGE_CULTURE_TALLIES") or paths.interim / "culture_epialleles")
        for p in analyse(paths, folder):
            print(p)
    elif argv[:1] == ["variants"] and len(argv) == 2:
        folder = Path(os.environ.get("ENTROPY_AGE_CULTURE_TALLIES") or paths.interim / "culture_epialleles")
        for p in variant_check(paths, folder, Path(argv[1])):
            print(p)
    else:
        raise SystemExit("usage: culture_epialleles extract BAM OUT.parquet | analyse | variants FOLDER_OF_LISTS")


if __name__ == "__main__":
    main(sys.argv[1:])
