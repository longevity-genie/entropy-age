# Runs

The brief for the runner seat (`docs/seats/RUNNER.md`): the batch runs to do on the cluster, in order,
written by the maintainers and the lead. The runner works it top down and records what happened in
`docs/RUN_STATUS.md` and `docs/RUN_LOG.md`; a run that is done leaves this file.

Each entry is a section `## Rn — name` whose first line is `**State:** ... · **Owner:** ...` in the kit's plan
grammar (`unattended`, `urgent`, `building`, `after <R-id>` or `after job <slurm id>`, `waits until YYYY-MM-DD`,
`blocked: desk #N`), read by the account's queue table, with:

- the command (`uv run entropy-age fetch ...` or `uv run entropy-age figures NAME --scale paper --seed S`);
- the roadmap item it serves (`RMn`);
- what the lead needs back (a table, a figure, a number), and anything the run must not do.

## R197 — GSE253985 reads aligned: two fibroblast lines at passages 2, 5 and 8 (RM13 item 3 (b), D6)

- Why: the level tracks show essential promoters changing less across passages, but carry no read depth, and the
  epiallele (clonality) test needs reads. Anton chose the alignment (D6), accepting days of CPU on the shared cap.
- Inputs: SRA project PRJNA1068062, 7 runs (SRR27696460 to SRR27696466; about 590 Gb of bases, about 300 GB
  compressed), enzymatic conversion (EM-seq-like; paired end as SRA lists it: check `vdb-dump --info` first).
  Fetch paced: one run at a time with `prefetch`, a pause between runs; NCBI refused this cluster after about
  4 GB in one burst once (CLAUDE.md §8). Everything under `/data/uq2347/datasets/gse253985/`, never in the repo.
- Reference: GRCh38 primary assembly without alt contigs (the analysis set used by ENCODE), fetched once, its
  checksum written beside it; Bismark index built from it with bowtie2 (`bismark_genome_preparation`).
- Tools: bismark, bowtie2, samtools, sra-tools in a pixi or micromamba environment under `/data/uq2347/envs/`
  (not the repository's environment); write the versions into the run log.
- Run: trim (`trim_galore --paired`, default adapters; report the trimmed share), `bismark`, first on one
  million read pairs of one run in directional and in non-directional mode (Novogene's enzymatic kit is not named;
  keep the mode with the higher mapping efficiency and say which), then all runs; deduplicate, `bismark_methylation_extractor
  --bedGraph --cytosine_report --CX` off (CpG only) and keep the deduplicated BAMs: item (b)'s epiallele test reads
  them. CPU jobs on `compute` with `--nice=100`, gpu11-13 excluded, each with its `--comment`; size `--time` from
  the first run's measured rate, not by guess.
- Back: per run, reads in, trimmed share, mapping efficiency, duplicate share, mean CpG depth, CpG methylation
  overall, wall time and peak memory; the paths of the CpG reports and BAMs; any run that failed, with its error.
- Must not: commit any data or the environment, use the A100 nodes, or delete the SRA files before the BAMs are
  checked.
