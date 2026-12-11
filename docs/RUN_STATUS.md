# Run status

Owned by the runner seat (`docs/seats/RUNNER.md`): what runs now, what is next, what waits on whom. Times
are the scheduler's clock (CET).

**As of 2026-12-11 02:35 CET.** 16 cores queued.

- **R197, GSE253985 reads (D6):** all 7 runs fetched and validated. Run 1 (SRR27696462) is done, and its numbers
  have gone to the lead (`docs/RUN_LOG.md`).
  - Queued: runs 2 to 7 in two chains of three, 8 cores each. They are sized from run 1's rate (223 s per million
    pairs). If both chains run without waiting, all six end in about 61 h.
  - Chain A: 6811722 (SRR27696463, ~14 h), then 6811723 (SRR27696466, ~22 h), then 6811724 (SRR27696465, ~25 h).
  - Chain B: 6811725 (SRR27696460, ~19 h), then 6811726 (SRR27696461, ~18 h), then 6811727 (SRR27696464, ~23 h).
- **Done:** R193 to R196, in `docs/RUN_LOG.md`.
