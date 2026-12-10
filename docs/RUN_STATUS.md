# Run status

Owned by the runner seat (`docs/seats/RUNNER.md`): what runs now, what is next, what waits on whom. Times
are the scheduler's clock (CET).

**As of 2026-12-10 21:10 CET.** 8 cores running, 8 queued.

- **R197, GSE253985 reads (D6):** started 20:55. Environment built (Bismark 3.6.0, Bowtie 2 2.5.5, samtools 1.25,
  Trim Galore 2.7.0, under the account's envs folder); reference GRCh38 no-alt analysis set fetched (checksum matches
  NCBI's); seven runs, 2x150 paired, 205 GB of SRA files in all (not 300 GB).
  - Running: job 6808106, the Bismark Bowtie 2 index, 8 cores, 48 GB (unmeasured).
  - Queued behind it: job 6808127, the trial on one million read pairs, directional against non-directional.
  - Fetch: one run at a time, smallest first, 10 min pause between runs, each checked by `vdb-validate`.
  - Then: each run aligned in its own job, sized from the trial's rate.
- **Done:** R193 to R196, in `docs/RUN_LOG.md`.
