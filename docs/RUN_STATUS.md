# Run status

Owned by the runner seat (`docs/seats/RUNNER.md`): what runs now, what is next, what waits on whom. Times
are the scheduler's clock (CET).

**As of 2026-12-08 01:55 CET.** 4 cores running.

- **Running, R193, last of five:** job 6760999, `figures mouse` with `ENTROPY_AGE_BETAS=sesame`, 4 cores, since
  23:13 at a0fb4bd; last run 2 h 38 min (R107). The other four figures finished and the lead read them
  (159ab87, 9d576ba); see `docs/RUN_LOG.md`.
- **Stopped, R194 rebuild:** out of memory twice (job 6761959, 12 workers, 96 GB, in chunk 3; job 6762178, 8
  workers, 128 GB, in chunk 20 after 55 min, its use rising over the chunks). 19 of 79 chunks are written and
  kept in `data/interim/sesame/GSE314261/` (archive fetched and checked, 5,013 IDAT pairs unpacked). Not
  launched a third time unchanged.
- **Waits on the lead:** a way for `scripts/sesame_preprocess.R` to end cleanly after some chunks, so a job can
  run it in fresh processes (asked in the repository's channel). The figure job (`figures sjlife` on the
  rebuild) is cancelled until then.
- **Next:** nothing further in `docs/RUNS.md`.
