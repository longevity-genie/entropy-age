# Run status

Owned by the runner seat (`docs/seats/RUNNER.md`): what runs now, what is next, what waits on whom. Times
are the scheduler's clock (CET).

**As of 2026-12-08 02:05 CET.** 12 cores running, 4 queued behind the rebuild.

- **Running, R193, last of five:** job 6760999, `figures mouse` with `ENTROPY_AGE_BETAS=sesame`, 4 cores, since
  23:13 at a0fb4bd; last run 2 h 38 min (R107). The other four figures finished and the lead read them
  (159ab87, 9d576ba); see `docs/RUN_LOG.md`.
- **Running, R194 rebuild:** job 6762807, 8 cores, 128 GB, since 02:03, on 5baa4ec: SeSAMe EPIC, 60 of 79 chunks
  of 64 arrays left, a fresh R process every 6 chunks (the lead's `MAX_CHUNKS`). Two earlier jobs died of memory
  (6761959 in chunk 3, 6762178 in chunk 20: one process's use grew over the chunks). About 3 h at the measured
  rate of 2.5 to 3.5 min a chunk.
- **Queued, R194 figure:** job 6762808, 4 cores, 96 GB, starts if the rebuild ends well: `figures sjlife` with
  `ENTROPY_AGE_BETAS=sesame`.
- **Next:** nothing further in `docs/RUNS.md`.
