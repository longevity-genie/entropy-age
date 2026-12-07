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

## R193 — five figures rerun on current code: do the committed tables still hold?

**State:** unattended · **Owner:** runner

- Why: eight tracked outputs sit changed and uncommitted in the cluster clone since 2026-12-02 or earlier, from a
  run nobody logged (kept as found in `data/interim/uncommitted_2026-12-02/`). Two differ from `HEAD` only in row
  order (`jena_rrbs/gaps.csv`, `mouse_atlas_rrbs/gaps.csv`); three differ in values (`reprocessed_jaffe/gaps.csv`:
  the `kl_slope` rows; `series_neurons/gaps.csv`; `mouse_tissues_rsesame/tissues.csv`: about 700 fewer CpGs per
  tissue). The paper quotes the committed values.
- What, each at `--scale paper --seed 42` on the clone's current commit, with the environment its last logged run
  used (`docs/RUN_LOG.md`: `ENTROPY_AGE_BETAS=sesame` for the `_rsesame` folder): `figures reprocessed_jaffe`
  (last: R61b, 4 cores, 64 GB, 7 to 34 min), `figures series_neurons`, `figures mouse_tissues`,
  `figures jena_rrbs` (last 46 min), `figures mouse_atlas_rrbs`. Serves RM37 (the last check of the paper's numbers).
- Back: per figure, the commit it ran at and `git diff --stat HEAD -- data/output/<folder>` after the run; for each
  table that differs from `HEAD`, whether it equals the copy in `data/interim/uncommitted_2026-12-02/`.
- Must not: commit any regenerated table or figure (the lead reads the differences first), or `git checkout` the
  changed files.

