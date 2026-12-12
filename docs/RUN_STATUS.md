# Run status

Owned by the runner seat (`docs/seats/RUNNER.md`): what runs now, what is next, what waits on whom. Times
are the scheduler's clock (CET).

**As of 2026-12-12 15:40 CET.** 16 cores running.

- **R197, GSE253985 reads (D6):** runs 1 to 4 done (OLD P2 in two parts, OLD P8, NEO P2), numbers in `docs/RUN_LOG.md`
  and sent to the lead. Rate 214 to 283 s per million pairs at 8 cores; the etas below use 283.
  - Chain A: 6811724 (SRR27696465) running since 12-12 15:37, eta 12-13 23:30 (limit 48 h).
  - Chain B: 6811726 (SRR27696461) running since 05:18, eta 12-13 04:38 (limit 28 h); then 6811727
    (SRR27696464), eta 12-14 10:00 (limit 44 h).
  - A run that times out is resubmitted from its last finished step, and the lead gets the new job id (their
    tally jobs 6813815 to 6813820 wait on each alignment, `afterok`).
- **Done:** R193 to R196, in `docs/RUN_LOG.md`.
