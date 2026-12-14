# Runner notes

The state the runner's last holder left. State, not rules: the rules are the priming, `RUNNER.md` beside
this file, and the kit's role `classes/runner/RUNNER.md`.

## 2026-11-10, first seating

- Held by the same session as the lead, on antonkulaga's word.
- The cluster machine's `slurm.toml` written from the account's own rules; the share is in `RUNNER.md`.
- No job submitted, no job watcher armed. R1 (GSE179847, RM5) waits on the lead's layout for that series.

## 2026-11-11

- Every job goes in with `--comment 'seat=entropy-age/runner; what=<one line>; eta=<ISO-8601 or ?>; cuda=-'`, and
  `scontrol update JobId=N Comment=...` when the estimate moves (the account's rigger, for every seat on the account).
  `what` names no person and no private data: every login reads it.
- R1 done (GSE179847). R2 (the per-person score, RM6) running as job 6428234, comment set.

## 2026-12-07

- Seated on the cluster machine; queue empty of our jobs, no watcher armed. `RUN_STATUS.md` brought up to date (it
  had stopped at 2026-11-11 while the log runs to 2026-11-24).
- `docs/RUNS.md` still lists R43, done 2026-11-12 (job 6436659): the lead told, in the repository's channel.
- No `uv sync` or `pytest` run this session: nothing was submitted. Do both before the first `sbatch`.
- R193 submitted 23:13 CET at a0fb4bd (pytest 601 passed): jobs 6760999 (mouse, sesame), 6761000 (jena_rrbs,
  mouse_atlas_rrbs, series_neurons), 6761001 (reprocessed_jaffe); script and logs in the account's log folder,
  `entropy_r193.sbatch`, `entropy-r193-<name>-<job>.out`. One-shot watchers armed for each (background tasks of
  the session; re-arm after a reset). Each log ends with `git diff --stat` and a KEPT-COPY line per changed table.
- R194: fetch runs as a background task of the session (`fetch_r194.sh`, `fetch_r194.log` beside the job logs);
  after a reset, run the script again, it resumes. Rebuild not yet submitted.
- The eight changed tables carried one timestamp, 2026-12-02 22:12: said to the lead, not interpreted.
- Jobs r159 to r174 ran after 2026-11-24 (sacct); `RUN_LOG.md` has entries only to R158 plus three later. The
  lead, 2026-12-08: the reruns on rebuilt arrays of 24 Nov to 2 Dec (R93 to R192) are recorded in
  `docs/CHANGELOG.md`, which is their record; the log is not backfilled.
- R194: rebuild job 6761959 (REBUILD_ONLY=1), figure job 6762031 queued afterok on it (code 3fbc86e or later); script entropy_r194.sbatch. Watchers: one per job, re-arm after a reset. Send the lead the figure's stderr lines (first draws with betas, median-filled CpGs, clocks not scored) with the tables.
- 2026-12-08: the first rebuild job (6761959, 12 workers, 96 GB) died of memory in chunk 3; relaunched as 6762178
  (8 workers, 128 GB), figure requeued as 6762179 behind it. Measured for EPIC with chunks of 64: about 13 GB per
  worker at the peak (103.9 GB at 8 workers), not growing across chunks; the 5 GB per worker of the November
  rebuilds was for series of under 200 arrays. Size the next large rebuild from this.
- One array failed to read in chunk 1 (GSM9386853, "error reading from connection"), under the 12-worker job that
  later ran out of memory: check its IDATs and retry it alone once the rebuild ends; chunk 1 is skipped on resume.
- 01:50: the second rebuild job (6762178) also died of memory, in chunk 20 at 127.5 GB; the flat 103.9 GB over
  chunks 6 to 9 did not hold, so the "13 GB per worker" line above is wrong as a sizing rule: use grows over the
  chunks of one R process. Item stopped (same failure twice); figure job 6762179 cancelled; the lead asked for a
  clean stop after N chunks. The role's text sends a twice-failed item to the desk: sent to the lead instead,
  since the fix is in the lead's script and holds no choice for the maintainers. Said to the person in session.
- 02:03: R194 relaunched on 5baa4ec: rebuild 6762807 (MAX_CHUNKS 6 in a loop), figure 6762808 afterok. Watchers armed per job.
- 05:05: rebuild 6762807 done (79 chunks, 18 min per 6 chunks, peak 56.6 GB at 8 workers with a fresh process
  every 6 chunks: size the next large EPIC rebuild from this). 7 arrays failed to read (lists in the
  `failed.chunkNNN.csv` files beside the betas); counts sent to the lead in the runs topic. Figure job 6762808
  runs since 05:05, watcher armed; the job script's last `git status` line names the wrong folders, the tables
  are under `data/output/sjlife_deaths_rsesame/`. The R194 entry of `RUN_LOG.md` is still to write, once the
  figure ends.
- 05:09: figure job 6762808 done (3 min 57 s, peak 37.5 GB: size `figures sjlife` on the rebuild from this, not
  96 GB). First result kept in `data/interim/r194_first_result/`. On the lead's word, a retry of chunks 1, 20, 26,
  74 (the 7 unread arrays are all in the scored cohort): their files and the joined QC table moved to
  `data/interim/sesame/GSE314261_first_pass_chunks/`, job 6764483 rebuilds them, watcher armed. If one of the
  seven reads: rerun the figure, send both sets with what moved. If all fail the same way: move the files back
  unchanged, keep the first result, send one array's error text.
- 05:23: retry job 6764483 done (12 min 41 s, peak 50.2 GB): all seven arrays read, no failed list left, the
  joined QC table has 5,013 arrays. Figure rerun submitted as job 6764615 (4 cores, 48 GB, from the measured 37.5 GB);
  **no watcher armed for it** (the session's usage limit was reached). Still owed: send the lead the second set
  of tables with what moved against `data/interim/r194_first_result/`, the detection count over 5,013, then the
  R194 entry of `RUN_LOG.md` and `RUN_STATUS.md`.
- 06:45: figure rerun 6764615 done; second result and the comparison sent to the lead, with the question on
  where r159 to r174 are logged. R194 logged. No job running, no watcher armed. Kept until the lead says:
  `data/interim/r194_first_result/`, `data/interim/sesame/GSE314261_first_pass_chunks/`.
- 06:47: the lead committed R194's tables and figure; on the lead's word the first-pass chunk files and the kept
  first result were removed from `data/interim/`. `docs/RUNS.md` holds no waiting run.
- 06:48: R195 submitted at b21b565: jobs 6765332 (deposited betas) and 6765333 (rebuild), 4 cores and 48 GB each (measured 37.9 and 37.6 GB), script entropy_r193.sbatch, logs entropy-r195-sjlife-<variant>-<job>.out. Watchers armed per job. Nothing of it is committed.
- The three times above were first written ahead of the clock (06:50, 07:00, 07:15) and corrected here: read
  `date` before writing a time.
- 07:05: R195 done (jobs 6765332, 6765333), reported and logged. No job running, no watcher armed.
- 08:50: R196 submitted at 13a5dd8: jobs 6766836 (jena_rrbs, 8 cores, 48 GB), 6766837 (reprocessed_jaffe, 4 cores, 16 GB), 6766838 (mouse on rebuilt arrays, 4 cores, 16 GB): the cores and memory of R193's jobs, so the times compare; 16 cores in all, the whole share. Script entropy_r193.sbatch, logs entropy-r196-<name>-<job>.out. Watchers armed per job. R193's times to set beside them: jena_rrbs 52 min 19 s and 27.6 GB (job 6761000; the brief says 46 min, job 6761001), reprocessed_jaffe 32 min 55 s and 4.9 GB, mouse 3 h 05 min and 1.7 GB.
- 09:45: R196 jaffe (6766837) and jena (6766836) done and sent to the lead; mouse (6766838) runs, watcher armed. Changed and left in the tree for the lead: jena_rrbs/gaps.csv, gaps_off_floor.csv (row order only).
- 11:30: R196 mouse (6766838) done, sent, logged. No job running, no watcher armed. Left changed in the tree for
  the lead: `data/output/mouse_tissues_rsesame/set_sizes.csv`.

## 2026-12-10

- R197 (GSE253985, D6) started 20:55. Everything under the account's datasets folder `gse253985/`: `ref/` (reference
  and its md5, `genome/` the Bismark index), `sra/` (runs; `<run>.ok` written after `vdb-validate`), `trial/`.
  Tools in the env `bismark` under the account's envs folder (micromamba). This Bismark is the Rust suite 3.6.0:
  one binary with subcommands (`bismark align|dedup|extract`), options differ from the Perl one: read
  `bismark <sub> --help` before writing a job.
- Scripts beside the job logs: `r197_genome.sbatch`, `r197_trial.sbatch`, `r197_fetch.sh` (paced loop, resumes,
  skips runs with `.ok`; run it in a herdr tab). Jobs 6808106 (index) and 6808127 (trial, afterok), watcher per job.
- The SRA files come from AWS's open-data copy (`vdb-dump --info` path), not NCBI's own servers; still paced.
- Runs to samples (SRA runinfo): NEO P2 SRR27696466, P5 SRR27696465, P8 SRR27696464; OLD P2 SRR27696462 and
  SRR27696463 (one sample, two runs), P5 SRR27696461, P8 SRR27696460.
- 21:37: first run (SRR27696462, 4.46 GB) fetched in 3 min; the fetch loop runs in herdr tab `r197-fetch` (w1:t3), log `r197_fetch.log` beside the job logs. Index job at 39 min, 11.5 GB so far.
- 23:50: trial done, directional kept. Per-run script `r197_align.sbatch` (RUN=..., resumable by `.done` markers per step under `gse253985/runs/<run>/`). First run job 6809900, watcher armed.

## 2026-12-11

- 01:33: fetch loop ended "R197 FETCH DONE", 7 of 7 validated (184 GB). The herdr tab `r197-fetch` can close.
- 02:25: run 1 (6809900) done in 2 h 40 min and sent to the lead. The log's "Chromosomal sequence could not be
  extracted ... chrM" lines are pairs at the ends of chrM, not an error.
- 02:30: runs 2 to 7 queued in two `afterany` chains (A 6811722-24, B 6811725-27), 8 cores and 40 GB each,
  `--time` 1.5 times the estimate. Never delete SRA files before the BAMs are checked (the brief). The extractor
  writes CHG/CHH split files (~5 GB per 43 M pairs); asked the lead whether to keep them.
- 04:13: the lead (649109222): delete each run's CHG/CHH split files (`meth/CH[GH]_*.txt.gz`) once its numbers are
  in the log; the next test needs only the deduplicated BAMs. Queued jobs keep the script as submitted, so the
  files are deleted by hand after each run is logged. Run 1's are gone (meth/ is 1.2 GB now).
- 05:51: the lead (649126822) queued one read-tally job per run, `afterok` on each alignment: 6811722->6813815,
  6811723->6813816, 6811724->6813817, 6811725->6813818, 6811726->6813819, 6811727->6813820, then the analysis
  6813821. These are the lead's jobs: never touch them. If an alignment is resubmitted or cancelled, tell the lead
  the new job id at once; otherwise its tally waits forever.

## 2026-12-14

- 01:16: run 7 (6811727) done in 24 h 41 min, logged, its CHG/CHH files deleted, sent to the lead. R197 complete:
  no alignment was resubmitted, so the lead's tally ids stand. SRA files (184 GB) stay until the lead says the
  BAMs are checked.
