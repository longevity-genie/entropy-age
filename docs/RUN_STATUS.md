# Run status

Owned by the runner seat (`docs/seats/RUNNER.md`): what runs now, what is next, what waits on whom. Times
are the scheduler's clock (CET).

**As of 2026-12-10 23:55 CET.** 8 cores queued.

- **R197, GSE253985 reads (D6):** started 20:55; environment, reference and Bismark index done (index: 46 min, 5.9 GB).
  - Trial (job 6808127) done: directional kept (mapping 80.0 % in both modes; non-directional twice as slow).
    Alignment rate 214 s per million pairs at 8 cores: about 118 h of 8-core time over the seven runs.
  - Queued: job 6809900, SRR27696462 (43 M pairs) end to end, 8 cores, 32 GB; the other runs are sized from it.
  - Fetch: 3 of 7 runs fetched and validated; the loop runs in a herdr tab.
- **Done:** R193 to R196, in `docs/RUN_LOG.md`.
