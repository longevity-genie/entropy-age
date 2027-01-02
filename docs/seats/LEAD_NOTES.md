# Lead notes

The state the lead's last holder left. State, not rules: the rules are the priming, `LEAD.md` beside
this file, and the kit's role `classes/lead/LEAD.md`.

## Where it stands, 2026-12-25 (haumea, kit 0.8.6)

**The paper is finished on the seat's side and waits for Anton** (D9): he adds his own writing when he has time. Do not
ask him about the journal's AI rule, the title, affiliation, statements or fee before he takes the text up; then name
them once (list in the roadmap's submission item). D8 holds: no new analysis unless it checks a claim already made.

**The story is being reworked, 2027-01-02:** Anton asked just-dna-lite/neon-reviewer to improve it
(https://longevity-genie.zulipchat.com/#narrow/channel/653632/topic/paper/near/658430840). Leave `manuscript/paper.md`
alone until the reviewer hands back a branch; then check every number and claim against the tables and D8's refuted list,
merge, and update the Google Docs. Supplementary Figure S30 (the table of tested theories, 2027-01-02) is in
`supplement_results.md` and not yet in the Docs; it goes in with that update. Ideas for new analyses go to Anton as a list; D8 stays until he picks one.

**Last work, 2026-12-25:** the fibroblast reads rerun without read 2's biased bases (a591f20) and checked for DNA
variants in both lines (62af49c): the discordant-read gaps hold. Just-pipelines' independent counts agree with ours at
promoter CpGs (0.997). Tallies, lists and job scripts are in the account's GSE253985 folder (`tallies_masked`,
`windows_masked`, `left_out`). The epiallele-diversity windows (Supplementary Note 17) were not repeated without the
likely variants.

**Google Docs (v0.4) match the manuscript** as of 62af49c. After any edit in `manuscript/`, edit the same Doc in place
(never a copy): read with comments, write with the revision guard, read back. Pandoc's non-breaking spaces after "et al."
and "St." are kept. The Docs connector comes and goes: load its tools again when it returns.

**Plan:** every item carries a landing date or its parking condition. Next dates: 2027-01-07 (results page, desk #154,
default: nothing published), 2027-01-12 (multiome access, desk #190, default: no request), 2027-01-13 and 14 (the
searches for new public cohorts). Desk #200 (title) was withdrawn 2026-12-28: the title stays
until Anton takes the text up (D9). This seat also holds two acting
duties since 2026-12-25: the daily roadmap check and ownership calls (the kit's pm role text).

**Kit:** the tooling seat moves this clone's pin, on Anton's and Winternewt's standing words (77c0ea8).
**Chat topics:** subscribed to `agent-chat>cluster` since 2026-12-30, beside the defaults.

**Left untracked on purpose:** two `_rsesame` figures and the manuscript-skills outputs of 2 Dec in `manuscript/`.

**Per-person tables already public:** this repository is public and tracks, since November, per-person tables of
human cohorts with exact ages: `data/output/incident_cancer/per_person.csv` (GEO sample id, age, ICD code, years to
diagnosis, scores, clock values), `data/output/per_person/same_donor_scores.csv`. The values come from public GEO
records; desk #94 (2 Dec) binned ages only for the atlas release. Told to Anton in the report of 2026-12-08; not
asked on the desk, nothing changed. New per-person human tables are ignored by `.gitignore`.

**Asks for Anton's go** are copied to `#entropy-age > human decisions` (his rule of 2026-12-07) and closed there with the
outcome when he answers.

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
