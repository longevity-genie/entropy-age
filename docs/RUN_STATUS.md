# Run status

Owned by the runner seat (`docs/seats/RUNNER.md`): what runs now, what is next, what waits on whom. Times
are the scheduler's clock (CET).

**As of 2026-12-13 21:40 CET.** 8 cores running.

- **R197, GSE253985 reads (D6):** runs 1 to 6 done (OLD P2 in two parts, OLD P8, NEO P2, OLD P5, NEO P5), numbers in
  `docs/RUN_LOG.md` and sent to the lead. Rate 214 to 283 s per million pairs at 8 cores; the eta below uses 247.
  - Chain B: 6811727 (SRR27696464) running since 12-13 00:33, eta 12-14 02:10 (limit 44 h); the last run.
  - A run that times out is resubmitted from its last finished step, and the lead gets the new job id (their
    tally jobs 6813815 to 6813820 wait on each alignment, `afterok`).
- **Done:** R193 to R196, in `docs/RUN_LOG.md`.
