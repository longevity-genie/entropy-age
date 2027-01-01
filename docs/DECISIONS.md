# Decisions

The calls settled with the maintainer, one section each, `## Dn — the call (date)`, newest last: what
was decided, why, and the alternative it rejected. A call is never edited after the fact; a later one
that changes it says which it amends.

## D1 — Push `main` directly, no pull requests (2026-11-09)

The maintainer works alone here: sessions commit and push `main` as a fast-forward without asking,
and open a pull request only when asked or when the push is refused. The seats kit's adoption
wizard lands its files as a pull request whose merge is the approval; that was rejected for the
adoption commit too, in favour of the maintainer's standing rule. Force pushes and rewriting pushed
history stay forbidden.

## D2 — The existing lowercase docs keep their names (2026-11-09)

`CLAUDE.md` names new files under `docs/` in UPPER_SNAKE. `docs/paper.md`, `docs/model.md` and
`docs/extension.md` predate that rule and the README links them, so they keep their names; renaming
them was rejected as churn that breaks links. A default taken at adoption, listed for review.

## D3 — Seats: one lead, tracked, on a new Zulip organisation (2026-11-09)

The repository adopts the seats kit (agent-seat-blueprints, v0.1.144) with one seat, `lead`: it owns
`docs/ROADMAP.md` and builds it with the maintainer. Rejected for now: a liaison following the
upstream repository and GEO, a reviser for a manuscript, a presenter; each can be added later.

- **Tracked, not an overlay:** `.claude/settings.json` pins the kit and `.blueprints.toml` is
  committed, so every clone gets the plugin. The overlay (nothing of the kit tracked) was rejected,
  although the kit's repository is private and this one is public: the address is named here on the
  maintainer's call, and a clone without access to the kit simply does not load the plugin.
- **Messenger:** a new Zulip organisation of the maintainer's own, with its secretary seat and the
  administrator key on another machine than this repository's. Rejected: no messenger (seats on one
  machine only), and someone else's organisation.
- **Desk:** a new desk, `longevity-genie/desk` (private), the organisation's, made on the
  secretary's machine. Rejected: no desk (questions waiting in the chat).
- **The lead's grant:** commit, push `main` as a fast-forward, and release tags. Rejected: commit
  only (the kit's safest default), and push without tags.
- **The leak gate** guards this machine's hostname and home path, and the Zulip server's address
  once it exists; not the maintainer's login, which `pyproject.toml` already carries.

## D4 — The research programme: reimplement, add flavours, validate on contrasts (2026-11-09)

The maintainer (typos corrected): "we are inspired by major ideas of the stochastic clock ... So we start from
implementing what is there in a better way and then we capitalize on the idea to add new flavour of
stochastic clock in transcriptomics and methylation where we will try to explore stochasticity on
selected aspects (hallmark genes) and selected cell types (for example exercise can select some cells
that have better fitness on some genes) and then we will try to validate them to see if there is a
signal in samples with quite contrast (for example exercised vs lazy of known ages)."

The sources are Meyer & Schumacher (2024) and David H. Meyer's EHA 2026 talk (BiT age, stochastic
clocks from one ground-state sample, interventions, reprogramming, diapause, NeuronAge). The order is
binding: a new flavour builds on a reproduction that has been checked against the original. Rejected:
a pure reproduction with no extension, and starting from the extension before the reproduction
stands. The lead's roadmap is drafted in these three steps (`docs/seats/LEAD.md`).

## D5 — Seats, second pass: two maintainers, a runner, seats off this laptop (2026-11-10); amends D3

The seats adoption was run again from the start at the seats kit v0.1.162, each of D3's answers stated
before it was asked again, and the pin moved to v0.1.163 before it landed. What changed, and what stayed:

- **Maintainers:** both antonkulaga, the author, and winternewt (who ran this pass), in the latter's words
  "Maintainers: we both, Author - Anton". D1 and D3 said "the maintainer"; from here, either maintainer's word
  decides. D1's premise, one maintainer working alone, is now open with them.
- **The organisation and the desk stay D3's**, Anton's: `longevity-genie/desk` and Anton's Zulip organisation.
  Rejected: winternewt's own desk and organisation, which the laptop this pass ran on already uses for 16
  repositories, and no organisation for now.
- **Seats:** `lead` as D3, plus `runner` (`docs/seats/RUNNER.md`): it keeps the batch runs of `docs/RUNS.md`
  going on a cluster and logs each one in `docs/RUN_LOG.md`, its state in `docs/RUN_STATUS.md`. Grant: commit,
  `git pull --ff-only`, push `main` as a fast-forward, its own jobs within its share; no tags.
  Rejected, as offered: `lead` alone, and `lead` with a correspondence seat (the books on the upstream
  repository and GEO).
- **The lead's grant stays D3's:** commit, push `main` as a fast-forward, release tags.
- **Where seats run:** not on the laptop this pass ran on, which only drafted. The seats run on another
  machine (a cluster or a server), each set up there from its own clone. So this pass installed no leak gate,
  set no site id and claimed no chat account on the laptop.
- **Tracked, as D3:** the kit stays pinned in `.claude/settings.json` and `.blueprints.toml` committed,
  although the repository has two committers now. Rejected: the overlay (the kit
  on one maintainer's clone only); the tracked answer was recommended on the condition that Anton agrees.
- **How this pass landed:** commits on `main`, pushed when a maintainer says. Rejected: the kit's branch and
  pull request (D1 rejected it already), and pushing at once under D1 (winternewt's own rule holds pushes for
  their word).

## D6 — Align GSE253985's reads to test the shield in culture (2026-12-10)

Asked by the lead in `#entropy-age > human decisions` (649005627): align the reads of GSE253985 (two fibroblast
lines, passages 2, 5 and 8; about 300 GB from NCBI, then days of Bismark on the shared cap) to test the shield in
culture with read depth and epialleles, against leaving clonality in culture as an open limitation (the default).
antonkulaga answered in `#entropy-age > general chat` (649015678): "1", the alignment. Why: the level tracks
showed essential promoters changing less across passages, but with no read depth that decides nothing, and the
novelty review's item 3 (Hollmann 2020) needs read-level data. Rejected: leaving it open. The cost accepted is the
CPU days on the shared cap for a two-line design.


## D7 — Build a division-paced drift substory, and the cheap side analyses (2026-12-14)

Asked by the lead in `#entropy-age > general chat` (649826689, copied to human decisions): build a substory beyond
the shield, "drift is division-paced with a division-free floor" (option 1), or only the cheap GTEx Hardy and
tissue-order analyses (option 2, the default). antonkulaga answered (649826873): "implement". The lead read it as
building the substory, and the cheap analyses with it, since they feed the same story. Why: the novelty scoring
(theory/novelty-01) rates division-paced drift with a division-free floor as new, and the shield's existence as
established by Rud 2021. Rejected: the side panels alone. The cost accepted is effort taken from the main paper.

## D8 — Wrap up the paper on the claims that survived their refuting tests (2026-12-14)

Anton, 2026-12-14 (https://longevity-genie.zulipchat.com/#narrow/near/649957806): "So can you investigate them and
decide on wrapping up the paper", then "Also decide if new hypothesis data can improve the paper focus and story".
"Them" are the bottom-up theories of `theory/README.md` run 02. Each was put to its refuting test on data on disk
(run 03, same file): 26 verdicts, 17 survive, 6 refuted, 3 unknown.

Decided by the lead under that delegation:
- **The paper is frozen for new analyses.** What it claims is what survived. No new analysis goes into it, except one
  that checks a claim it already makes. New questions go to the division-paced substory (D7, RM46) or a later paper.
- **Claims cut or qualified by the tests, in the same commit as this entry:**
  - "That use must be broad" (Abstract, Results, Discussion, Conclusions) becomes "use in the cells measured". In
    sorted monocytes, highly expressed monocyte-specific genes are shielded (−0.31 SD), more than housekeeping genes.
    Between-cell-type variability still removes what expression leaves.
  - "The shield keeps the same share at any pace" is limited to within one study. A fit across arms gives an
    intercept and a share that grows with the division rate.
  - "Where there is drift the shield is there" gets testis as its exception.
  - Rapamycin effects in Supplementary Fig. S6(d) are marked as confounded with chip.
  - Breast cancer: the within-chip result (1.49, 0.93 to 2.39) is reported beside the null, and the heading stays
    "not robustly associated".
- **The story gains one unifying number:** across 139 species-tissue groups, housekeeping promoters accrue about half
  of the drift of matched CpGs (gap = −0.53 × matched slope, no intercept), unchanged by lifespan and weight. Culture
  gives −0.43 to −0.60. This holds on relative entropy, the paper's main measure, and not on every measure, and the
  paper says so.
- **The story does not change focus.** The refuted theories ("breadth not level", "essential promoters do not move",
  "epiTOC counts noise", the culture fixed fraction, testis without a shield) narrow the claims rather than open a
  better story. The surviving ones the paper does not already carry (lifespan exponent, clock disagreement, identity
  holds, RNA noise opposite) are either in print (Bertucci-Richter 2023, Crofts 2024) or off the shield's line. The
  sorted-monocyte result moves the story toward its current title, "Active promoters drift less".
- **What remains to wrap up:**
  1. the title (desk #200, https://github.com/longevity-genie/desk/issues/200), the authors' choice;
  2. one integrity pass over numbers and references;
  3. author list and affiliations, Anton's.

Rejected: (a) a new paper focus built on the bottom-up theories, because those that survived are known, off-topic or
rest on one cohort; (b) holding the paper for the unknowns. Those are: division drives background drift, which needs
sorted monocytes scored; rapamycin, where no chip-shared data is on disk; and Lunnon, which has no shared chip. None of
them backs a claim the paper makes.

## D9 — No letter to the editor about AI; Anton adds his own writing before submission (2026-12-25)

Anton, 2026-12-25 (https://longevity-genie.zulipchat.com/#narrow/channel/653632/topic/human%20decisions/near/654958349), on the draft letter that asked the journal
whether it takes a paper written by AI agents: "do not ask stupid questions like that, we will try to go around stuff
later when I will have time for some human slop on top of AI slop".

- The journal is not asked. The submission waits until he has time to work on the text himself.
- The seat does not ask him again about the AI rule, the title, the affiliation or the statements meanwhile. It keeps the
  paper correct and ready, and names what is missing once, when he takes the text up.
- The seat's reading, his to correct: the paper's statement on AI use stays, and is brought in line with what he then
  wrote himself.

Rejected: asking the editor first (the lead's proposal).

## D10 — The cell-division clock result stays in the paper (2027-01-01)

Desk #133 (https://github.com/longevity-genie/desk/issues/133) asked whether the paper keeps its second half, that
clocks counting cell divisions follow how far a person's methylome deviates from their peers. Nobody answered within
the desk's term, so the question's default is the decision.

- The paper keeps both halves. The clock section and its two figures (Figures 7 and 8) stay in the main text.
- The authors can still change this when Anton takes the text up (D9).

Rejected: one short section with Figure 8 moved to the supplement, which gives the newest result less space; a second
paper on the clocks, which costs a second submission. The short paper on division-paced drift (D7) is a separate one.
