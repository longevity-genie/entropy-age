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

## R196 — three figures after the row-order batches: what moves, and what the ordered grouping costs

- Why: RM44 made every join, `group_by` and `unique` keep its order (four batches, to 82089be) and no figure was
  rerun since. Before a new result is compared with a committed table we need the size of the effect, and the time.
- Run, each `--scale paper --seed 42` at the current commit: `figures jena_rrbs` (R193: 46 min at a0fb4bd, job
  6761001; its time is the measure of the cost), `figures reprocessed_jaffe` (bootstrap intervals), and
  `ENTROPY_AGE_BETAS=sesame uv run entropy-age figures mouse` (R193: 3 h 05 min, job 6760999; reads rebuilt arrays
  through `reprocessed.read_betas`, whose probe order changed).
- Back: per figure, wall time and peak memory beside R193's; `git diff --stat HEAD -- data/output/<folder>`; for each
  table that differs, whether the rows are the same set in another order, and the largest change of a number.
- Must not: commit any regenerated table or figure, or `git checkout` the changed files (the lead reads them first).
