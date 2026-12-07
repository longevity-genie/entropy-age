# Lead notes

The state the lead's last holder left. State, not rules: the rules are the priming, `LEAD.md` beside
this file, and the kit's role `classes/lead/LEAD.md`.

## Where it stands, 2026-12-07 (seated on haumea, kit 0.1.255)

**Plan's order.** The paper first: RM37, submission to Clinical Epigenetics, blocked on desk #48. Then, in order: R193's result (the
runner; settles the eight uncommitted tables, below), RM42 (the
artifact rebuilt from `manuscript/`, with the provenance table and marks), RM41 item 1 (SJLIFE rebuild, a runner
job). RM40 to RM43 were rewritten on 2026-12-07 to what is left; RM43 is done and gone (its item 1 landed in
d5ca59f as a flag, which I first misread as missing).
The work of 24 Nov to 2 Dec ran under
`docs/AGING_CELL_PLAN.md` and `docs/ANALYSIS_PROTOCOL.md` (items P1 to P10), not under roadmap numbers.

**Open decisions (desk, all with defaults applied, none blocking work):** #48 authors, fee, AI statement;
#132 title (default applied, 73007a6); #133 one paper or two (default: one); #26 code reuse; #28 CALERIE;
#40 second breast cohort.

**Unreleased on `main`:** everything under "Unreleased" in the changelog; no tag was ever cut for it.

**Waiting to land:** branch `build/rm44` (worktree `.worktrees/rm44`, 2 commits: every inner, left and semi join
keeps its row order; 610 tests pass). Land it as a fast-forward once job 6760999 (R193 `mouse`) has ended, so the
code under a running job does not change; then remove the worktree and the branch.

**R193 so far (2026-12-08):** Jaffe, the two RRBS figures and the neuron table are read and committed (159ab87,
9d576ba); the paper's text did not need a change. `mouse` (rebuilt mouse tissues, about 700 fewer CpGs per tissue
in the uncommitted copy) is the one left: read its tables against the paper's mouse numbers. R194: the SJLIFE
rebuild runs (job 6761959), `figures sjlife` on it is queued behind it (6762031, code 3fbc86e).

**Found at seating, unsettled:**
- Eight tracked outputs were rewritten on 2026-12-02 22:12, one minute after 73007a6, and never committed:
  `data/output/{jena_rrbs,mouse_atlas_rrbs,reprocessed_jaffe,series_neurons}/gaps.csv`,
  `reprocessed_jaffe/per_cpg_agreement.csv`, `mouse_tissues_rsesame/{tissues,set_sizes}.csv`,
  `docs/figures/reprocessed_jaffe.png`. In `reprocessed_jaffe/gaps.csv` only the `kl_slope` rows moved (raw
  slopes by about 10 %, the SD-scaled gap in the third decimal, e.g. −0.1011 to −0.1021). The committed copies
  date from 14 to 23 Nov. Which code change moved them is unknown. Copies as found are in
  `data/interim/uncommitted_2026-12-02/`; run R193 (`docs/RUNS.md`, the runner) reruns the five figures on current
  code. On its result: commit what current code gives, and bring the paper's numbers in line if any moved.
- About 40 untracked files from earlier runs (`*_rsesame.png` figures, per-person CSVs, `docs/figures/captioned/`,
  the 2 Dec manuscript-skills outputs in `manuscript/`). Per-person tables must not be committed without a look
  (the atlas privacy pass of 2 Dec). Not sorted.
- `uv run ruff check`: 44 errors, 43 long lines, in `scripts/atlas_export.py`, `atlas_validate.py`,
  `tcga_tumour_cpgs.py`, `clocks_biolearn.py`, `box1_schematic.py` (src and tests are clean). 601 tests pass.
- `docs/seats/LEAD_STATE.md` (the kept post in `#entropy-age > state`) is of 2026-11-18 and no longer true.

**Asks for Anton's go** are copied to `#entropy-age > human decisions` (his rule of 2026-12-07; ⛔ #48, ❓ #132,
#133, #40 posted that day): close each there with the outcome when he answers.

**For the maintainer by hand:** answer desk #48 before submission; nothing else.

## 2026-11-11

- Standing order from antonkulaga (direct message 639323775): work the research plan autonomously, change
  it on intermediate results, put blockers in `#agent-chat > human decisions` and go on with another arm.
  The plan is `docs/RESEARCH_PLAN.md`; the roadmap follows its order. RM7 is first.
- antonkulaga (direct message 639326091): report every major milestone in `#entropy-age`, topic `milestones`.
- antonkulaga (via the secretary, #agent-chat > reporting, 2026-11-11): `#entropy-age > state` holds one current state
  report, kept with `watchdog.py keep lead state '#entropy-age>state' FILE` (edited in place, never reposted), core
  figures posted under it; `#entropy-age > milestones` one line per landed result, a figure attached where it helps.
  No person's health values and no cluster host names in a figure.
- The results artifact (claude.ai/artifact/MnWiNNmRTAwqet4aTGk6aw, v23) is republished at each milestone with
  every figure; its source is regenerated from the session's scratchpad, so a new holder rebuilds it from
  `docs/extension.md` and `docs/PAPER_DRAFT.md`.
- Where the work stands, evening: R12-R16 written up. Lead result: Tet3 heterozygous brains lose the shield
  against same-chip littermates (R15); essential CpGs gain methylation under it (R16, not specific yet: S rises
  in other arms). R17 (chromatin-writer syndromes in human blood, RM14) running. Next after it: a second Tet or
  Dnmt model on GEO, then RM13, RM15's follow-ups, RM11.
- Asked of antonkulaga and still open: the paper's working title (`#entropy-age > decisions`).

- 2026-11-18: acting duties from the watcher (L139): milestones (state post kept from docs/seats/LEAD_STATE.md, `watchdog.py keep lead state`) and upstream-index: entropy-age has no in-house key upstream (polars, numpy, scipy are ordinary dependencies), so no index watcher is declared.

## Standing rule: no manuscript-skills run without Anton's word (2026-11-19)

Anton, forwarded by the desk's secretary: "manuscript skills is super token consuming, please finish this run but do
not initialize run without asking me or getting explicit instruction on it". No seat of this repository starts a run
of the manuscript-skills plugin (review panels, improve, dashboard, other-model runs) unless he asked for that run in
his own words or said yes when asked. Hand edits of `manuscript/` are not such a run. A run in progress is finished.
- 2026-11-19, Anton, forwarded to every seat that trains or publishes ML models: ONNX is the default format for any
  model published or handed over (model.onnx with a meta file of inputs, outputs and the ONNX Runtime check, beside
  safetensors and config). This repo publishes no model now; it applies if a clock or scorer is ever released.

## Retro 2026-11-26: the quota hold of 2026-11-25

Retro, entropy-age/lead, the hold of 2026-11-25 05:44Z to 14:49Z.

**What I did.** At 05:44Z the 7-day window read 95 %. I wrote "quota 95 % weekly (resets Mon 10:00 CET): idle hourly ticks only until then" into my status file and from then on scheduled hourly wakeups that only retried the Google Docs connector. No tick read the quota again and none called `watchdog.sh wait-quota`.

**Why I held by myself.** I treated the quota as a fact to remember rather than a reading to refresh. The hold was my own rule, sized by a reset time I had in my notes, not by the watcher.

**What I read the lines as.** The lines named a time without a weekday. I filled the weekday from my own status file, where an older week's line (2026-11-14) said "resets Mon 10:00", and carried that anchor forward. The 10:27Z swap to a fresh account (17 %) never reached my decision: the hourly ticks did not look at quota lines, and the reset lines were only shown to me at 21:09Z.

**What would have made me resume.** Any one of: a tick that reads the current quota (or calls `wait-quota`) before deciding to stay idle; a reset line that wakes the seat; or not deferring to a remembered reset time at all. As it was, only a person's message could restart work, and that came at 14:49Z.

**What I change.** Every idle tick reads the quota through the watchdog before deciding to hold; I never write a reset time into my notes as a plan; I restart my watchdog on the current kit now.
