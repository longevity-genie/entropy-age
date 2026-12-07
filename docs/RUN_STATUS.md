# Run status

Owned by the runner seat (`docs/seats/RUNNER.md`): what runs now, what is next, what waits on whom. Times
are the scheduler's clock (CET).

**As of 2026-12-07 23:20 CET.**

- **Running, R193** (five figures at `--scale paper --seed 42`, commit a0fb4bd, tests passed before submission;
  16 cores in all, the whole share). Nothing regenerated is committed: the lead reads the differences first.
  - job 6760999, `figures mouse` with `ENTROPY_AGE_BETAS=sesame` (the brief's "mouse_tissues": the figure's
    registered name is `mouse`, its folder `mouse_tissues_rsesame`); 4 cores, 16 GB; last run 2 h 38 min (R107).
  - job 6761000, `jena_rrbs`, `mouse_atlas_rrbs`, `series_neurons` in turn; 8 cores, 48 GB; last runs 46, 18 and
    20 min.
  - job 6761001, `reprocessed_jaffe`; 4 cores, 16 GB; last run 34 min.
- **Running, R194 step 2** (the fetch, in the seat's session, no cores of the share): GEO holds
  `GSE314261_RAW.tar`, 74,741,227,520 bytes, 5,013 `_Grn`/`_Red` IDAT pairs by its file list. Fetched at 15 MB/s
  into `data/input/geo/GSE314261/`, resumable; renamed from `.part` only after the byte count and a whole `tar -t`.
  About 1 h 25 min if NCBI does not refuse.
- **Next:** R194's rebuild (SeSAMe, EPIC) once R193 frees cores and the archive is checked, then
  `figures sjlife` on the rebuild.
- **Waits on the lead:** reading R193's differences.
