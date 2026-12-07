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
- Jobs r159 to r174 ran after 2026-11-24 (sacct); `RUN_LOG.md` has entries only to R158 plus three later. To
  check with the lead: where those runs are logged.
