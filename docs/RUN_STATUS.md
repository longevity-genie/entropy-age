# Run status

Owned by the runner seat (`docs/seats/RUNNER.md`): what runs now, what is next, what waits on whom. Times
are the scheduler's clock (CET).

**As of 2026-12-08 01:20 CET.** 12 cores running, 4 queued behind the rebuild.

- **Running, R193, last of five:** job 6760999, `figures mouse` with `ENTROPY_AGE_BETAS=sesame`, 4 cores, since
  23:13 at a0fb4bd; last run 2 h 38 min (R107). The other four figures finished and the lead read them
  (159ab87, 9d576ba); see `docs/RUN_LOG.md`.
- **Running, R194 rebuild:** job 6762178, 8 cores, 128 GB, since 00:55: SeSAMe EPIC in 79 chunks of 64 arrays into
  `data/interim/sesame/GSE314261/` (archive fetched and checked: 74,741,227,520 bytes, 5,013 IDAT pairs unpacked).
  Measured: about 2.6 min a chunk, peak 103.9 GB and flat over chunks 6 to 9; expected end about 04:20. The first
  job (6761959, 12 workers, 96 GB) was killed for memory in its third chunk; its two chunks are kept.
- **Queued, R194 figure:** job 6762179, 4 cores, 96 GB, starts if the rebuild ends well: `figures sjlife` with
  `ENTROPY_AGE_BETAS=sesame` on main at 3fbc86e or later (the lead's change: the figure reads the rebuild).
- **Next:** nothing further in `docs/RUNS.md`.
