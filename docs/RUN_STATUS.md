# Run status

Owned by the runner seat (`docs/seats/RUNNER.md`): what runs now, what is next, what waits on whom. Times
are the scheduler's clock (CET).

**As of 2026-12-08 00:45 CET.** 16 cores in use, the whole share.

- **Running, R193, last of five:** job 6760999, `figures mouse` with `ENTROPY_AGE_BETAS=sesame`, 4 cores, since
  23:13 at a0fb4bd; last run 2 h 38 min (R107). The other four figures finished and the lead read them
  (159ab87, 9d576ba); see `docs/RUN_LOG.md`.
- **Running, R194 rebuild:** job 6761959, 12 cores, 96 GB: unpack of `GSE314261_RAW.tar` (fetched and checked:
  74,741,227,520 bytes, 10,026 members), then SeSAMe EPIC in chunks of 64 arrays into
  `data/interim/sesame/GSE314261/`. Its time is unknown until the first chunks are written.
- **Waits on the lead:** R194's figure step. `figures sjlife` reads only the deposited table and ignores
  `ENTROPY_AGE_BETAS`, so it is not run until the code reads the rebuild (asked in the repository's channel).
- **Next:** nothing further in `docs/RUNS.md`.
