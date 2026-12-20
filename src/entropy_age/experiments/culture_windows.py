"""Epiallele diversity across passages 2, 5 and 8 (theory test 11; GSE253985, R197).

``culture_epialleles`` scored each 450k promoter CpG by its share of discordant read pairs. This module reads the same
Bismark BAMs as ``read_entropy`` reads the Loyfer atlas: the window of ``WIDTH`` = 4 consecutive CpGs starting at each
promoter probe's CpG (hg38; the next three CpGs taken from Bismark's genome-wide CpG report), and per read pair that
calls all four, one of 16 epialleles. Per sample and window, at a fixed number of fragments (``rarefy`` to ``DEPTH``,
``DRAWS`` draws averaged, so plug-in entropy carries the same small-sample bias in every sample):

- **entropy**, Shannon entropy of the epialleles in bits per CpG; **epipolymorphism**, 1 - sum p^2; **pdr**, the
  share of discordant fragments; **dominant**, the share of the most common epiallele; **mean** methylation
  (``read_entropy.epiallele_metrics``).

The question (theory/README.md, test 11): if clones sweep through a passaged culture (T3, selection), the diversity
of epialleles among cells falls where cells differed, the look-alike windows included, and the most common epiallele
gains share. If drift and the shield accrue per division in every cell (T2), the look-alikes' diversity rises and the
set-minus-look-alike gap grows by about the same amount in each three-passage interval (passages, not counted
doublings). Rules fixed before the numbers were read: look-alike diversity "falls" in an interval when the block
interval of its mean entropy change lies below zero and below the lowest bound of the split-half nulls' intervals
for the same windows (``trajectory``, kind ``null``); an amount per interval is "constant" when the interval of its
second-over-first ratio lies within [0.5, 2] and "not constant" when wholly outside (``ratio_verdict``), and unknown
when the first interval's amount has an interval that reaches zero. A fall is read as consistent with a sweep, a
rise as against a sweep-dominated culture; neither names the mechanism alone (directed change toward 0 or 1 also
lowers diversity).

Panels. ``common``: windows with ``DEPTH`` fragments in each half of each passage of the line, so every passage
comparison and every null is scored on the same windows; ``pairwise P2 -> P5`` etc.: windows with ``DEPTH`` in the two
samples compared (broader, no null on the same windows). Matching: island status x decile of the other line's
passage-2 level (``culture_epialleles``' independent stratifier) x tertile of the fragment count, and, as a check,
also the class of the other line's passage-2 entropy (zero, low or high positive). Tables:

- ``gaps``: per line, panel and comparison, each set's matched mean change and its look-alikes', the gap in raw units
  with an interval from resampling 1 Mb genomic blocks (the primary uncertainty), the gap in SD of the change, a
  within-stratum label shuffle (descriptive only: it ignores neighbouring windows sharing reads and labels), and the
  matched differences of the line's own passage-2 mean and entropy (balance);
- ``trajectory``: on the common panel, the mean change of the windows outside every set per interval, over all of them
  and per class of the line's own passage-2 entropy, the class read in one half of the passage-2 reads and the change
  measured from the other half (then swapped), with that held-out half's entropy as a check;
- ``increments``: on the common panel, the look-alikes' change and each set's gap in P2 -> P5 and in P5 -> P8, their
  ratio and difference with block intervals and the verdict.

Nulls with no biology between the two readings: each sample's read pairs split in two by the parity of their SRA
spot number (``half``), the halves compared at the same ``DEPTH`` on the common panel; and the old line's two
passage-2 runs (one library), where the depth of the smaller run allows. The old line's passage 2 sums two runs that
were deduplicated apart, so one molecule can count twice; the variant ``P2 larger run only`` repeats the old line
without the smaller run.

Two steps, as in ``culture_epialleles``: ``windows REPORT OUT`` builds the window table once from one run's CpG report;
``extract BAM WINDOWS OUT`` per BAM as a Slurm job; ``analyse`` once all seven count tables exist
(``ENTROPY_AGE_CULTURE_WINDOWS``, default ``data/interim/culture_windows``).
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from collections.abc import Iterator
from pathlib import Path

import numpy as np
import polars as pl

from entropy_age.experiments import culture_epialleles as ce
from entropy_age.experiments.common import write_table
from entropy_age.experiments.read_entropy import epiallele_metrics, matched_sides, rarefy
from entropy_age.experiments.tissue_contrast import SETS
from entropy_age.paths import ProjectPaths
from entropy_age.stochasticity import baseline_strata

WIDTH = 4
CODES = 2**WIDTH
DEPTH = 8  # fragments per window after rarefaction
DEPTHS = (DEPTH, 4)  # 4: a common panel (every half of every passage) far larger than at 8
DRAWS = 10
N_SHUFFLE = 200
N_BOOT = 200
BLOCK = 1_000_000
MEASURES = ("entropy", "epipolymorphism", "pdr", "dominant", "mean")


# ----------------------------------------------------------------------------- windows and reads
def window_table(cpgs: pl.DataFrame, probes: pl.DataFrame) -> pl.DataFrame:
    """``cpg``, ``chrom``, ``p0``..``p3``: the probe's CpG and the next three CpGs of the genome (``cpgs``: ``chrom``,
    ``pos`` of every top-strand CpG C). Probes whose position is not a CpG of the list are dropped."""
    rows = []
    for (chrom,), part in probes.group_by("chrom"):
        pos = np.sort(cpgs.filter(pl.col("chrom") == chrom)["pos"].to_numpy())
        if pos.size < WIDTH:
            continue
        at = np.searchsorted(pos, part["pos"].to_numpy())
        ok = (at + WIDTH - 1 < pos.size) & (pos[np.minimum(at, pos.size - 1)] == part["pos"].to_numpy())
        sub = part.filter(pl.Series(ok))
        at = at[ok]
        rows.append(sub.select("cpg", "chrom").with_columns(*[pl.Series(f"p{k}", pos[at + k]) for k in range(WIDTH)]))
    return pl.concat(rows).sort("cpg") if rows else pl.DataFrame()


def _long_windows(windows: pl.DataFrame) -> pl.DataFrame:
    """One row per (window CpG): ``chrom``, ``pos``, ``wid`` (row of ``windows``), ``bit`` (8, 4, 2, 1 for its
    first to fourth CpG)."""
    w = windows.with_row_index("wid").with_columns(pl.col("wid").cast(pl.Int64))
    return pl.concat(
        [
            w.select("chrom", pl.col(f"p{k}").alias("pos"), "wid", pl.lit(2 ** (WIDTH - 1 - k), pl.Int64).alias("bit"))
            for k in range(WIDTH)
        ]
    )


def spot_half(qname: pl.Expr) -> pl.Expr:
    """0 or 1 by the parity of the SRA spot number in the read name (``SRR123.<spot>_...``)."""
    return qname.str.extract(r"^[^.]+\.(\d+)", 1).cast(pl.Int64) % 2


def window_counts(calls: pl.DataFrame, long: pl.DataFrame) -> pl.DataFrame:
    """Per (``wid``, ``half``, ``code``) the read pairs calling all four CpGs of the window, ``n``. The code's most
    significant bit is the window's first CpG (``read_entropy``'s convention), 1 = methylated."""
    paired = ce.pair_calls(calls)
    if paired.is_empty():
        return pl.DataFrame(schema={"wid": pl.Int64, "half": pl.Int64, "code": pl.Int64, "n": pl.Int64})
    hits = paired.join(long, on=["chrom", "pos"], how="inner")
    if hits.height and hits["qname"].str.extract(r"^[^.]+\.(\d+)", 1).null_count():
        raise ValueError("culture_windows: a read name without an SRA spot number; cannot split halves")
    per = (
        hits.group_by("qname", "wid")
        .agg(
            pl.len().alias("n_calls"),
            (pl.col("methylated").cast(pl.Int64) * pl.col("bit")).sum().alias("code"),
        )
        .filter(pl.col("n_calls") == WIDTH)
        .with_columns(spot_half(pl.col("qname")).alias("half"))
    )
    return per.group_by("wid", "half", "code").agg(pl.len().cast(pl.Int64).alias("n"))


def _add(total: pl.DataFrame | None, part: pl.DataFrame) -> pl.DataFrame:
    if total is None:
        return part
    return pl.concat([total, part]).group_by("wid", "half", "code").agg(pl.col("n").sum())


def count_stream(lines: Iterator[str], long: pl.DataFrame, size: int = ce.CHUNK_LINES) -> pl.DataFrame:
    total = None
    for block in ce.chunks(lines, size):
        total = _add(total, window_counts(ce.parse_sam(block), long))
    if total is None:
        return pl.DataFrame(schema={"wid": pl.Int64, "half": pl.Int64, "code": pl.Int64, "n": pl.Int64})
    return total.sort("wid", "half", "code")


def build_windows(report: Path, out: Path, paths: ProjectPaths) -> Path:
    """The window table from a Bismark ``CpG_report.txt.gz`` (every CpG of the genome, both strands)."""
    manifest = paths.input / "annotation" / "zhou" / ce.MANIFEST
    if not manifest.exists() or not report.exists():
        raise SystemExit(f"culture_windows: missing {manifest} or {report}; nothing run")
    promoter, _ = ce._promoter_probes(paths)
    probes = ce.probe_positions(
        pl.read_csv(manifest, separator="\t", null_values="NA", infer_schema_length=0), promoter
    )
    cpgs = (
        pl.read_csv(
            report,
            separator="\t",
            has_header=False,
            columns=[0, 1, 2],
            infer_schema=False,
        )
        .select(
            pl.col("column_0").alias("chrom"),
            pl.col("column_1").cast(pl.Int64).alias("pos"),
            pl.col("column_2").alias("strand"),
        )
        .filter((pl.col("strand") == "+") & pl.col("chrom").is_in(probes["chrom"].unique().implode()))
        .select("chrom", "pos")
    )
    windows = window_table(cpgs, probes)
    out.parent.mkdir(parents=True, exist_ok=True)
    windows.write_parquet(out)
    span = (windows["p3"] - windows["p0"]).to_numpy()
    print(
        f"culture_windows: {windows.height} of {probes.height} probes at a CpG of the report; "
        f"window span median {np.median(span):.0f} bp, 90 % under {np.quantile(span, 0.9):.0f} -> {out}",
        flush=True,
    )
    return out


def extract(bam: Path, windows_path: Path, out: Path) -> Path:
    samtools = os.environ.get("ENTROPY_AGE_SAMTOOLS") or shutil.which("samtools")
    if not samtools:
        raise SystemExit("culture_windows: no samtools (set ENTROPY_AGE_SAMTOOLS); nothing run")
    windows = pl.read_parquet(windows_path)
    long = _long_windows(windows)
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as bed:
        for chrom, a, b in windows.select("chrom", "p0", "p3").sort("chrom", "p0").iter_rows():
            bed.write(f"{chrom}\t{a - 1}\t{b + 1}\n")
    try:
        proc = subprocess.Popen([samtools, "view", "-L", bed.name, str(bam)], stdout=subprocess.PIPE, text=True)
        assert proc.stdout is not None
        table = count_stream(iter(proc.stdout), long)
        if proc.wait() != 0:
            raise SystemExit(f"culture_windows: samtools exited {proc.returncode} on {bam}")
    finally:
        os.unlink(bed.name)
    table = table.join(windows.with_row_index("wid").select(pl.col("wid").cast(pl.Int64), "cpg"), on="wid")
    out.parent.mkdir(parents=True, exist_ok=True)
    table.select("cpg", "half", "code", "n").write_parquet(out)
    print(f"culture_windows: {table['cpg'].n_unique()} windows, {int(table['n'].sum())} fragments -> {out}", flush=True)
    return out


# ----------------------------------------------------------------------------- per-sample measures
def count_array(table: pl.DataFrame, cpgs: list[str]) -> np.ndarray:
    """(windows, 2 halves, 16) counts in the order of ``cpgs``; windows absent from ``table`` are zero."""
    row = {c: i for i, c in enumerate(cpgs)}
    out = np.zeros((len(cpgs), 2, CODES), dtype=np.int64)
    idx = np.array([row.get(c, -1) for c in table["cpg"].to_list()], dtype=np.int64)
    ok = idx >= 0
    np.add.at(out, (idx[ok], table["half"].to_numpy()[ok], table["code"].to_numpy()[ok]), table["n"].to_numpy()[ok])
    return out


def measures(counts: np.ndarray, depth: int, rng: np.random.Generator, draws: int = DRAWS) -> dict[str, np.ndarray]:
    """Per window (rows of ``(windows, 16)`` counts) each measure averaged over ``draws`` rarefactions to ``depth``
    fragments; NaN where the window has fewer. ``fragments`` is the unrarefied count."""
    acc = {m: np.zeros(counts.shape[0]) for m in MEASURES}
    for _ in range(draws):
        cut = rarefy(counts, depth, rng)
        got = epiallele_metrics(cut, WIDTH, depth)
        p = cut / np.maximum(cut.sum(axis=1), 1)[:, None]
        low = cut.sum(axis=1) < depth
        got["pdr"] = np.where(low, np.nan, 1 - p[:, 0] - p[:, -1])
        got["dominant"] = np.where(low, np.nan, p.max(axis=1))
        for m in MEASURES:
            acc[m] += got[m]
    out = {m: acc[m] / draws for m in MEASURES}
    out["fragments"] = counts.sum(axis=1).astype(float)
    return out


# ----------------------------------------------------------------------------- contrasts
def block_index(chrom: np.ndarray, pos: np.ndarray, size: int = BLOCK) -> list[np.ndarray]:
    """Positions (0..n-1 of the arrays given) grouped by genomic block (``size`` bp of one chromosome)."""
    key = np.char.add(np.char.add(chrom.astype(str), ":"), (pos // size).astype(str))
    _, inv = np.unique(key, return_inverse=True)
    order = np.argsort(inv, kind="stable")
    return np.split(order, np.flatnonzero(np.diff(inv[order])) + 1)


def block_draws(blocks: list[np.ndarray], rng: np.random.Generator, n: int) -> list[np.ndarray]:
    """``n`` resamples of whole blocks with replacement, as positions into the arrays ``blocks`` indexes."""
    return [np.concatenate([blocks[i] for i in rng.integers(0, len(blocks), len(blocks))]) for _ in range(n)]


def entropy_class(entropy: np.ndarray) -> np.ndarray:
    """0 for zero entropy, 1 and 2 for positive entropy below and above its median, 3 where unmeasured. Quantile
    bins would collapse on the mass at zero."""
    out = np.full(entropy.shape, 3, dtype=int)
    ok = np.isfinite(entropy)
    out[ok & (entropy <= 1e-12)] = 0
    pos = ok & (entropy > 1e-12)
    if pos.any():
        med = np.median(entropy[pos])
        out[pos & (entropy <= med)] = 1
        out[pos & (entropy > med)] = 2
    return out


def strata(island: np.ndarray, baseline: np.ndarray, fragments: np.ndarray, extra: np.ndarray | None = None):
    """Island status x decile of the reference level x tertile of the smaller fragment count (x ``extra``)."""
    decile = baseline_strata(baseline, 10)
    tert = baseline_strata(fragments.astype(float), 3)
    key = np.char.add(np.char.add(island.astype(str), "|"), decile.astype(str))
    key = np.char.add(np.char.add(key, "|"), tert.astype(str))
    if extra is not None:
        key = np.char.add(np.char.add(key, "|"), extra.astype(str))
    return np.unique(key, return_inverse=True)[1]


def interval(draws: list[float], n_boot: int) -> tuple[float, float, int]:
    """2.5 and 97.5 % of the finite draws; NaN when fewer than 90 % of the resamples gave one."""
    d = np.asarray(draws, dtype=float)
    d = d[np.isfinite(d)]
    if d.size < 0.9 * n_boot or d.size == 0:
        return float("nan"), float("nan"), int(d.size)
    return float(np.quantile(d, 0.025)), float(np.quantile(d, 0.975)), int(d.size)


def _gap(v: np.ndarray, member: np.ndarray, codes: np.ndarray) -> float:
    a, b = matched_sides(v, member, codes)
    return a - b


def contrast_rows(
    change: dict[str, np.ndarray],
    codes: np.ndarray,
    members: dict[str, np.ndarray],
    balance: dict[str, np.ndarray],
    boots: list[np.ndarray],
    rng: np.random.Generator,
    n_shuffle: int,
) -> list[dict]:
    """Per measure and set, on one panel (every array already cut to it): set and matched mean change, the gap in raw
    units with its block interval, in SD of the change, a within-stratum shuffle (descriptive: it ignores the
    clustering of neighbouring windows), and the matched differences of ``balance`` (start values of the line)."""
    rows = []
    n_boot = len(boots)
    for m in MEASURES:
        v = change[m]
        if not np.isfinite(v).all():
            raise ValueError(f"culture_windows: non-finite {m} change on a panel that should be complete")
        sd = float(np.std(v, ddof=1))
        for group in SETS:
            member = members[group]
            inside, matched = matched_sides(v, member, codes)
            gap = inside - matched
            n_in = np.bincount(codes, weights=member.astype(float))
            n_all = np.bincount(codes).astype(float)
            mixed = ((n_in > 0) & (n_in < n_all))[codes]
            lo, hi, usable = interval([_gap(v[i], member[i], codes[i]) for i in boots], n_boot)
            null = np.array(
                [_gap(v, ce.shuffle_within(member, codes, rng), codes) for _ in range(n_shuffle)], dtype=float
            )
            null = null[np.isfinite(null)]
            rows.append(
                {
                    "measure": m,
                    "group": group,
                    "windows": int(member.sum()),
                    "controls": int((~member).sum()),
                    "windows_matched": int((member & mixed).sum()),
                    "controls_matched": int((~member & mixed).sum()),
                    "set_change": inside,
                    "matched_change": matched,
                    "gap": gap,
                    "gap_low": lo,
                    "gap_high": hi,
                    "boots_usable": usable,
                    "gap_sd": gap / sd if sd > 0 else float("nan"),
                    "shuffle_low": float(np.quantile(null, 0.025)) if null.size else float("nan"),
                    "shuffle_high": float(np.quantile(null, 0.975)) if null.size else float("nan"),
                    **{f"balance_{k}": _gap(b, member, codes) for k, b in balance.items()},
                }
            )
    return rows


def _amount(x: np.ndarray, sel: np.ndarray, codes: np.ndarray, plain_mean: bool) -> float:
    """The mean of ``x`` over ``sel`` (look-alikes), or the matched gap of ``sel`` (a set)."""
    return float(np.mean(x[sel])) if plain_mean else _gap(x, sel, codes)


def ratio_verdict(low: float, high: float) -> str:
    """The rule fixed before the numbers were read: per-interval amounts are constant when the interval of the
    second interval's amount over the first's lies within [0.5, 2], not constant when it lies wholly outside."""
    if not (np.isfinite(low) and np.isfinite(high)):
        return "unknown"
    if low >= 0.5 and high <= 2:
        return "constant"
    if high < 0.5 or low > 2:
        return "not constant"
    return "undecided"


# ----------------------------------------------------------------------------- the analysis
def analyse(
    paths: ProjectPaths,
    folder: Path,
    seed: int = 42,
    n_shuffle: int = N_SHUFFLE,
    n_boot: int = N_BOOT,
    depths: tuple[int, ...] = DEPTHS,
    draws: int = DRAWS,
) -> list[Path]:
    needed = sorted({r for runs in ce.RUNS.values() for r in runs})
    missing = [r for r in needed if not (folder / f"{r}.parquet").exists()]
    if missing or not (folder / "windows.parquet").exists():
        raise SystemExit(f"culture_windows: missing windows.parquet or counts for {missing} in {folder}; nothing run")
    windows = pl.read_parquet(folder / "windows.parquet")
    islands, membership = ce._promoter_probes(paths)
    windows = windows.join(islands, on="cpg", how="inner", maintain_order="left")
    cpgs = windows["cpg"].to_list()
    island = windows["cpg_island"].cast(pl.String).to_numpy()
    members = {
        g: windows["cpg"].is_in(membership.filter(pl.col("group") == g)["feature"].unique().implode()).to_numpy()
        for g in SETS
    }
    outside = ~np.logical_or.reduce([members[g] for g in SETS])
    chrom, pos = windows["chrom"].to_numpy(), windows["p0"].to_numpy()
    raw = {r: count_array(pl.read_parquet(folder / f"{r}.parquet"), cpgs) for r in needed}
    rng = np.random.default_rng([seed, 11])
    sample = {k: sum(raw[r] for r in runs) for k, runs in ce.RUNS.items()}  # (W, 2, 16)
    # Codex: OLD P2 sums two runs of one library deduplicated apart, so a molecule can count twice; this variant
    # takes the larger run alone.
    alone = dict(sample)
    alone[("OLD", 2)] = raw[ce.HALVES[1]]
    lines = [("NEO", "all runs", sample), ("OLD", "all runs", sample), ("OLD", "P2 larger run only", alone)]
    gaps, traj, incs, cover, samples = [], [], [], [], []
    for depth in depths:
        measured = {}

        def get(smp: dict, key, half: int | None, measured: dict = measured, depth: int = depth) -> dict:
            tag = (id(smp[key]), key, half)
            if tag not in measured:
                c = smp[key].sum(axis=1) if half is None else smp[key][:, half]
                measured[tag] = measures(c, depth, rng, draws)
            return measured[tag]

        for line, variant, smp in lines:
            ref = get(sample, (ce.OTHER_LINE[line], 2), None)
            full = {p: get(smp, (line, p), None) for p in (2, 5, 8)}
            halves = {(p, h): get(smp, (line, p), h) for p in (2, 5, 8) for h in (0, 1)}
            base_ok = np.isfinite(ref["mean"])
            common = base_ok & np.logical_and.reduce([np.isfinite(v["entropy"]) for v in halves.values()])
            intervals = {"P2 -> P5": (2, 5), "P5 -> P8": (5, 8), "P2 -> P8": (2, 8)}
            panels = [("common", common, None)]
            for name, (a, b) in intervals.items():
                panels.append(
                    (
                        f"pairwise {name}",
                        base_ok & np.isfinite(full[a]["entropy"]) & np.isfinite(full[b]["entropy"]),
                        name,
                    )
                )
            for panel, ok, only in panels:
                rows_ok = np.flatnonzero(ok)
                boots = block_draws(block_index(chrom[rows_ok], pos[rows_ok]), rng, n_boot)
                mem = {g: members[g][ok] for g in SETS}
                frag3 = np.minimum.reduce([full[p]["fragments"][ok] for p in (2, 5, 8)])
                ent_ref = entropy_class(ref["entropy"][ok])
                balance = {"start_mean": full[2]["mean"][ok], "start_entropy": full[2]["entropy"][ok]}
                comps = []
                for name, (a, b) in intervals.items():
                    if only is None or only == name:
                        comps.append((name, "passage", full[a], full[b]))
                if only is None:
                    for p in (2, 5, 8):
                        comps.append((f"P{p} half 0 -> half 1", "null", halves[(p, 0)], halves[(p, 1)]))
                for name, kind, s0, s1 in comps:
                    change = {m: (s1[m] - s0[m])[ok] for m in MEASURES}
                    frag = np.minimum(s0["fragments"], s1["fragments"])[ok] if only else frag3
                    key = {
                        "line": line,
                        "variant": variant,
                        "panel": panel,
                        "comparison": name,
                        "kind": kind,
                        "depth": depth,
                    }
                    cover.append(
                        key
                        | {
                            "windows": int(ok.sum()),
                            "median_fragments": float(np.median(frag)),
                            **{f"{g}_windows": int(mem[g].sum()) for g in SETS},
                        }
                    )
                    for matching, extra in (("island x level x fragments", None), ("+ entropy class", ent_ref)):
                        codes = strata(island[ok], ref["mean"][ok], frag, extra)
                        gaps.extend(
                            key | {"matching": matching} | r
                            for r in contrast_rows(change, codes, mem, balance, boots, rng, n_shuffle)
                        )
                if only is not None:
                    continue
                # look-alikes (windows outside every set): change per interval, over all of them and by the
                # line's own P2 diversity class read in one half of the P2 reads. From P2 the change is measured
                # from the other half (then the halves swapped); P5 -> P8 and the split-half nulls of P5 and P8 do
                # not touch P2; the P2 null would reuse the half that set the class, so it has no class rows.
                out_ok = outside[ok]
                classes = [entropy_class(halves[(2, h)]["entropy"][ok]) for h in (0, 1)]
                readings = [(name, "passage", a, b) for name, (a, b) in intervals.items()]
                readings += [(f"P{p} half 0 -> half 1", "null", p, p) for p in (2, 5, 8)]
                for m in MEASURES:
                    for name, kind, a, b in readings:
                        for label in ("all", "zero", "low positive", "high positive"):
                            vals, held, picks = [], [], []
                            if label == "all":
                                if kind == "null":
                                    v = (halves[(a, 1)][m] - halves[(a, 0)][m])[ok]
                                else:
                                    v = (full[b][m] - full[a][m])[ok]
                                vals.append(np.where(out_ok, v, np.nan))
                            elif kind == "null" and a == 2:
                                continue
                            else:
                                cls = {"zero": 0, "low positive": 1, "high positive": 2}[label]
                                for h in (0, 1):
                                    pick = out_ok & (classes[h] == cls)
                                    if kind == "null":
                                        v = (halves[(a, 1)][m] - halves[(a, 0)][m])[ok]
                                    elif a == 2:
                                        v = (full[b][m] - halves[(2, 1 - h)][m])[ok]
                                    else:
                                        v = (full[b][m] - full[a][m])[ok]
                                    vals.append(np.where(pick, v, np.nan))
                                    held.append(np.nanmean(np.where(pick, halves[(2, 1 - h)]["entropy"][ok], np.nan)))
                                    picks.append(int(pick.sum()))
                            point = float(np.mean([np.nanmean(v) for v in vals]))
                            lo, hi, usable = interval(
                                [np.mean([np.nanmean(v[i]) for v in vals]) for i in boots], n_boot
                            )
                            traj.append(
                                {
                                    "line": line,
                                    "variant": variant,
                                    "depth": depth,
                                    "measure": m,
                                    "comparison": name,
                                    "kind": kind,
                                    "windows_of": label,
                                    "windows": int(out_ok.sum()) if label == "all" else picks[0],
                                    "windows_other_half": picks[1] if picks else int(out_ok.sum()),
                                    "mean_change": point,
                                    "low": lo,
                                    "high": hi,
                                    "boots_usable": usable,
                                    "held_out_p2_entropy": float(np.mean(held)) if held else float("nan"),
                                }
                            )
                # constancy per interval: second three passages against the first, look-alikes and set gaps
                codes = strata(island[ok], ref["mean"][ok], frag3)
                for m in ("entropy", "epipolymorphism", "pdr", "dominant"):
                    d1, d2 = (full[5][m] - full[2][m])[ok], (full[8][m] - full[5][m])[ok]
                    targets = [("look-alikes (outside every set)", None)] + [(f"gap {g}", g) for g in SETS]
                    for what, g in targets:
                        sel = out_ok if g is None else mem[g]
                        first, second = _amount(d1, sel, codes, g is None), _amount(d2, sel, codes, g is None)
                        rb, db, fb = [], [], []
                        for i in boots:
                            x1 = _amount(d1[i], sel[i], codes[i], g is None)
                            x2 = _amount(d2[i], sel[i], codes[i], g is None)
                            rb.append(x2 / x1 if x1 != 0 else np.nan)
                            db.append(x2 - x1)
                            fb.append(x1)
                        flo, fhi, _ = interval(fb, n_boot)
                        rlo, rhi, r_usable = interval(rb, n_boot)
                        dlo, dhi, usable = interval(db, n_boot)
                        # a ratio is read only when the first interval's amount is clearly away from zero
                        identified = np.isfinite(flo) and np.isfinite(fhi) and (flo > 0 or fhi < 0)
                        incs.append(
                            {
                                "line": line,
                                "variant": variant,
                                "depth": depth,
                                "measure": m,
                                "what": what,
                                "first_p2_p5": first,
                                "second_p5_p8": second,
                                "ratio": second / first if first != 0 else float("nan"),
                                "ratio_low": rlo,
                                "ratio_high": rhi,
                                "difference": second - first,
                                "difference_low": dlo,
                                "difference_high": dhi,
                                "first_low": flo,
                                "first_high": fhi,
                                "ratio_boots_usable": r_usable,
                                "difference_boots_usable": usable,
                                "verdict": ratio_verdict(rlo, rhi) if identified else "unknown (first amount spans 0)",
                            }
                        )
        # the design's null: the old line's two passage-2 runs, each at the same depth (where the smaller run allows)
        a, b = ce.HALVES
        ra, rb_ = measures(raw[a].sum(axis=1), depth, rng, draws), measures(raw[b].sum(axis=1), depth, rng, draws)
        ref = get(sample, ("NEO", 2), None)
        ok = np.isfinite(ra["entropy"]) & np.isfinite(rb_["entropy"]) & np.isfinite(ref["mean"])
        if ok.sum() >= 1000:
            rows_ok = np.flatnonzero(ok)
            boots = block_draws(block_index(chrom[rows_ok], pos[rows_ok]), rng, n_boot)
            frag = np.minimum(ra["fragments"], rb_["fragments"])[ok]
            codes = strata(island[ok], ref["mean"][ok], frag)
            key = {
                "line": "OLD",
                "variant": "two runs",
                "panel": "run pair",
                "comparison": "P2 run A -> run B",
                "kind": "null",
                "depth": depth,
                "matching": "island x level x fragments",
            }
            balance = {"start_mean": ra["mean"][ok], "start_entropy": ra["entropy"][ok]}
            change = {m: (rb_[m] - ra[m])[ok] for m in MEASURES}
            gaps.extend(
                key | r
                for r in contrast_rows(change, codes, {g: members[g][ok] for g in SETS}, balance, boots, rng, n_shuffle)
            )
        cover.append(
            {
                "line": "OLD",
                "variant": "two runs",
                "panel": "run pair",
                "comparison": "P2 run A -> run B",
                "kind": "null",
                "depth": depth,
                "windows": int(ok.sum()),
            }
        )
        for line, variant, smp in lines:
            for p in (2, 5, 8):
                f = get(smp, (line, p), None)
                samples.append(
                    {
                        "line": line,
                        "variant": variant,
                        "passage": p,
                        "depth": depth,
                        "windows_scored": int(np.isfinite(f["entropy"]).sum()),
                        "median_fragments": float(np.median(f["fragments"])),
                        **{f"mean_{m}": float(np.nanmean(f[m])) for m in MEASURES},
                    }
                )
    out = paths.output / "culture_windows"
    return [
        write_table(pl.DataFrame(gaps), out / "gaps"),
        write_table(pl.DataFrame(traj), out / "trajectory"),
        write_table(pl.DataFrame(incs), out / "increments"),
        write_table(pl.DataFrame(cover, infer_schema_length=None), out / "coverage"),
        write_table(pl.DataFrame(samples), out / "samples"),
    ]


def main(argv: list[str]) -> None:
    paths = ProjectPaths.default()
    folder = Path(os.environ.get("ENTROPY_AGE_CULTURE_WINDOWS") or paths.interim / "culture_windows")
    if argv[:1] == ["windows"] and len(argv) == 3:
        build_windows(Path(argv[1]), Path(argv[2]), paths)
    elif argv[:1] == ["extract"] and len(argv) == 4:
        extract(Path(argv[1]), Path(argv[2]), Path(argv[3]))
    elif argv[:1] == ["analyse"]:
        for p in analyse(paths, folder):
            print(p)
    else:
        raise SystemExit("usage: culture_windows windows REPORT OUT | extract BAM WINDOWS OUT | analyse")


if __name__ == "__main__":
    main(sys.argv[1:])
