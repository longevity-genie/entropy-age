# Run status

Owned by the runner seat (`docs/seats/RUNNER.md`): what runs now, what is next, what waits on whom. Times
are the scheduler's clock (CET).

**As of 2026-12-11 15:45 CET.** 16 cores running.

- **R197, GSE253985 reads (D6):** runs 1 and 2 done (both parts of OLD P2), numbers in `docs/RUN_LOG.md` and sent
  to the lead. Measured rate 214 to 223 s per million pairs at 8 cores.
  - Chain A: 6811723 (SRR27696466) running since 15:38, eta 12-12 12:21; then 6811724 (SRR27696465), eta 12-13 12:28.
  - Chain B: 6811725 (SRR27696460) running since 05:47, eta 12-12 00:16; then 6811726 (SRR27696461), then
    6811727 (SRR27696464), eta 12-13 17:46.
  - The lead's read-tally jobs (6813815 to 6813820, analysis 6813821) wait on each alignment (`afterok`).
- **Done:** R193 to R196, in `docs/RUN_LOG.md`.
