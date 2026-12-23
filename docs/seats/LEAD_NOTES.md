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

**Open decisions (desk, all with defaults applied, none blocking work):** #200 paper title (default: keep it, one
Abstract sentence on maintenance over selection); #190 nigra multiome access (default: no request, RM19 parked);
#48 authors, fee, AI statement;
#132 title (default applied, 73007a6); #133 one paper or two (default: one);
#40 second breast cohort; #154 the results page (claude.ai refuses this account: the page's owner is another
organisation; default: nothing published, RM42 waits). Closed: #26 code reuse, term over 2026-12-12, default
applied (nothing moves; docs/REUSE_REVIEW.md keeps the ranking). Closed: #28 CALERIE, term over 2026-12-13,
default applied (no application; the CR result stays reported as weak; RM3 waits for a public series).

**Unreleased on `main`:** everything under "Unreleased" in the changelog; no tag was ever cut for it.

**SJLIFE is closed (2026-12-08):** R194 rebuilt all 5,013 arrays, R195 reran `figures sjlife` on deposited and
rebuilt betas at b21b565 (tables identical to the committed ones; `joint.csv` new). The paper reports deposited
betas; the supplement gives the rebuild beside the 1.01 (1.08, 0.98-1.19), a hand edit Anton has not read yet.
RM41 left the roadmap (changelog, 2026-12-08).

**RM44 is closed (2026-12-08):** four batches, three reruns (R196): no number moved, three tables changed row
order only, no measurable cost. A figure not rerun since may still reorder its table on its next run.

**Kit:** this clone's pin is v0.1.178 (`.claude/settings.json`) while the session runs v0.1.255, so `watchdog.sh`
runs the old copy, which has no `wait-quota` and exits 0 on it. Until the tooling seat moves the pin (asked in
`#agent-chat > kit defects`, 2026-12-08), call `classes/base/watchdog.py wait-quota lead --note ...` of the
session's own copy; that one works.

**Settled from seating (2026-12-08):** lint is clean over the repository (bc39edd); the untracked November
outputs are sorted (4bcfa51). Left untracked on purpose: three figures stale or being rewritten, and the
manuscript-skills outputs of 2 Dec in `manuscript/`. The state post was refreshed (13a5dd8).

**Per-person tables already public:** this repository is public and tracks, since November, per-person tables of
human cohorts with exact ages: `data/output/incident_cancer/per_person.csv` (GEO sample id, age, ICD code, years to
diagnosis, scores, clock values), `data/output/per_person/same_donor_scores.csv`. The values come from public GEO
records; desk #94 (2 Dec) binned ages only for the atlas release. Told to Anton in the report of 2026-12-08; not
asked on the desk, nothing changed. New per-person human tables are ignored by `.gitignore`.

**Asks for Anton's go** are copied to `#entropy-age > human decisions` (his rule of 2026-12-07; ⛔ #48, ❓ #132,
#133, #40 posted that day, #154 on 2026-12-08): close each there with the outcome when he answers.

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

## Standing rule: human-readable names (Anton, 2026-12-20)

Anton, relayed to every lead (#agent-chat > experiment naming, 653351947): "when you make research arms, experiments
and other items, ALWAYS USE HUMAN READABLE NAMES, NEVER USE a,b,c,d or alphanumeric ids". Every arm, run, plan item
and table row is named by what it tests ("epiallele diversity across culture passages"), a run id (R210) or job id
only after it in parentheses. In theory/README.md the theories and tests already carry names after their labels; in
reports, lead with the name (e.g. "activity-coupled maintenance (T1)", "post-mitotic against renewing cells (test 8)").

## Submission facts from the person's session (2026-12-23)

- Anton is the only author of the paper (the desk #48 default is confirmed in the session).
- The publication fee: IBIMA at the University of Rostock will be asked to pay it.
- The AI-use statement is in the paper (Declarations). Desk #48 still shows open on the desk; only Anton closes it there.

## Codex reviews while Codex is down (2026-12-23)
- Anton, through the desk's secretary: Codex-based seats are down for now (a sign-in failure after an account swap). A review that would go to Codex goes to a fresh subagent that reads the code and data itself, and the post says so. This holds until the secretary posts that Codex is back.
