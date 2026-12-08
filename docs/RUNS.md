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

## R195 — `figures sjlife` twice at current code: deposited betas, then the rebuild

- Why: the figure now writes `joint.csv` (each drift measure beside DunedinPACE and beside PhenoAge), and the
  committed deposited table is of 2026-11-13 code. Serves RM41 item 1.
- Run: `uv run entropy-age figures sjlife --scale paper --seed 42`, then the same with `ENTROPY_AGE_BETAS=sesame`.
  The rebuild run took 2 min 33 s and 37.6 GB (job 6764615); the deposited run streams the 27 GB table (R48b: 9 min 48 s).
- Back: per folder, the printed lines, `git diff --stat HEAD -- data/output/sjlife_deaths data/output/sjlife_deaths_rsesame`,
  the largest change of an odds ratio in `effects.csv` against `HEAD`, and the `joint.csv` rows of housekeeping B.
- Must not: commit the tables or figures (the lead reads them first).
