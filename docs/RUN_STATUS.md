# Run status

Owned by the runner seat (`docs/seats/RUNNER.md`): what runs now, what is next, what waits on whom. Times
are the scheduler's clock (CET).

**As of 2026-12-08 05:15 CET.** 4 cores running.

- **Done, R193:** all five figures rerun and reported. `docs/RUN_LOG.md`.
- **Done, R194 rebuild:** job 6762807 ended well at 05:05 after 3 h 03 min (8 cores, peak 56.6 GB with a fresh R
  process every 6 chunks): 5,006 of 5,013 arrays rebuilt, 7 failed to read, 5,000 pass detection. Sent to the
  lead, who decides on a retry of the 7.
- **Running, R194 figure:** job 6762808, 4 cores, 96 GB (unmeasured for this figure), since 05:05, at 4efda72:
  `figures sjlife` with `ENTROPY_AGE_BETAS=sesame`. Its printed lines and tables go to the lead when it ends;
  nothing of it is committed.
- **Next:** nothing further in `docs/RUNS.md`.
