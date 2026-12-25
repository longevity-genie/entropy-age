# Roadmap

Open work only, in order. Each item is a section `## RMn — name` with a line saying its state and its
owner. A done item leaves this file; `docs/CHANGELOG.md` says what landed.
The order and the rule for each item are argued in `docs/RESEARCH_PLAN.md`.

## RM37 — Manuscript: submission to Clinical Epigenetics

**State:** blocked: desk #200 (the title; default: keep it); the submission waits for Anton's own pass over the text (D9), do not ask him meanwhile · **ETA:** parked until Anton takes the text up (D9); the lead checks at each day's first idle turn · **Owner:** lead

The paper is frozen for new analyses (D8). The numbers pass (2026-12-15), the online reference check (2026-12-14) and a
whole-text submission pass (2026-12-25, 5e0a0cc) are done. Corrected 2026-12-25: this item said that only the title was
left; that was wrong. Left, all the author's:

1. The journal's AI rule. The paper declares that AI agents produced the analyses, the code and the text. Search excerpts
   of Springer Nature's guidance (2026-12-25; the policy pages themselves answered 503) put AI that writes the discussion
   and interprets the findings by itself in the red category, and AI drafting that the author checks and declares in the
   amber one. The rule saved in the manuscript plugin lists AI-written results or discussion as not permitted. Settled by D9:
   the editor is not asked, and Anton adds his own writing when he has time. The declaration is then brought in line.
2. Affiliation, funding statement, competing interests and author's contributions: absent from the paper.
3. The title (desk #200).
4. IBIMA at the University of Rostock is to be asked to pay the fee.



The three v0.4 Google Docs match the manuscript as of a591f20 (2026-12-25, read back).

The lead's, and no reason to hold the submission: just-pipelines ran SRR27696463 independently and reports a correlation
of 0.997 with our counts at promoter CpGs (2026-12-25). It leaves out 2,920 of our promoter CpGs with 10 reads or more,
probably DNA variants, which look like lost methylation in bisulfite-type reads. The older donor's list is
here (2026-12-25, SRR27696463): 823 of 192,997 promoter probes sit on such a CpG, 120 of them housekeeping. A trial of
`culture_epialleles variants` leaves the old line's gaps where they were (housekeeping by passage 8: −0.164 over all
probes, −0.164 without those, −0.162 without any probe within 150 or 500 bp of one). The code is reviewed and its faults
fixed (2026-12-25). The newborn's list is here too (SRR27696464: 1,385 promoter probes on such a CpG), and both
lists agree with our own counts (levels correlate at 0.98). Left: read the full run with 1,000 shuffles for both lines
(job 7031530), and a sentence in Supplementary Note 11. That sentence says "no CpG flagged as a likely variant": by the review's estimate about 5 % of the
promoter probes had too few reads on both strands to be flagged, and more of the non-essential ones than of the others.

## RM42 — Provenance of every comparison: the artifact's table and icons

**State:** blocked: desk #154 (the page belongs to another account's organisation, claude.ai refuses this session; a new page is the maintainer's to allow) · **ETA:** parked until desk #154 is answered; its 30-day term ends 2027-01-07 on the default (no page published), and the lead then closes or re-scopes the item · **Owner:** lead

Landed: `docs/provenance.csv`, Supplementary Tables S4 (provenance) and S5 (analysis coverage), the Methods
paragraph, cross-study and cross-platform pairings named in Results, the chromatin reruns on matched references
(R104, R121). Left: the results artifact carries the same table, and each result there the three marks he asked for
(same or different chip; second modality from the same samples or not; same cell or tissue type or not). The
artifact was last published before the December manuscript rounds; it is rebuilt from `manuscript/` first.

## RM40 — Replacement data: what the searches did not find

**State:** waits until 2027-01-14 (search again, with RM4) · **ETA:** 2027-01-14, the search itself · **Owner:** lead

The external search's fetch order of 2026-11-19 is worked through (R109 to R192: colon and hippocampus RRBS,
division against arrest, the expression-linked cohorts, the second breast series, the brain and neuron series of
`docs/DATASET_SEARCH_2026-11-24_*.md`). Three needs stay unmet, to look for again on the date: sequencing-based
methylation with a second modality from the same samples and an age per sample (0 of the analyses in
`docs/provenance.csv`); CR and ad-lib blood at more than one age in shared batches (the CR 12-week contrast stays
unresolved); single-cell methylation with ages.
- Searched 2026-12-14 (GEO series since 2026-11-15): none met. GSE334935 (RRBS and RNA of Treg, young against old,
  UHRF1-deficient chimeras, 14 samples) is too small and an engineered model; GSE285769 (lung CD4 T cells with
  ages, methylation and RNA) is an EPIC array, not sequencing; no CR blood series.

## RM15 — Directed demethylation outside promoters: the culture and cortex follow-ups

**State:** after RM19 · **ETA:** parked with RM19 · **Owner:** lead

Progress: first part done (`figures intergenic`, R14, `docs/extension.md`): in blood, solo-WCGW CpGs lose
methylation 2.7 times as fast as other open-sea CpGs (directed, not noise); none in cortex; the PCA does not single
it out. Left: the same test in the culture series (EPIC manifest needed for the tags; the loss should grow with
doublings), and what cortex's two strongly age-tracking components are.
## RM13 — Answer the prior work (novelty review)

**State:** after RM37 (the culture reads were analysed, R197 and R210; what is left is optional) · **ETA:** parked with RM37; the lead checks at each day's first idle turn · **Owner:** lead

Progress: `docs/NOVELTY_REVIEW.md`. To make the paper new, in order: (1) does essentiality still predict protection
after matching on chromatin, expression level and breadth? First answer from R4's tables (`docs/extension.md`):
in blood, core-essential genes keep almost nothing beyond chromatin, housekeeping genes a small clear remainder,
brain both; left: a DepMap gradient within broadly expressed genes, and expression level as a matching variable.
(2) absolute drift slopes beside the CR share; (3) clonality in the culture series where reads allow (epiallele
structure), against Hollmann 2020; (4) read the species result against Crofts 2026 (stem-cell dynamics) and the
floor of near-0 % essential promoters; (5) the shield score against Seeboth 2020's confounders.
- (1) done (R58): within genes expressed in 50+ GTEx tissues, DepMap essentiality still predicts less drift with
  chromatin state, expression and breadth held (blood entropy 0.022 SD per unit, cortex 0.018-0.027), a tenth or
  less of the raw contrast, in cortex too. Next: (2) absolute drift slopes beside the CR share.
- (2) answered: the CR tables give drift B beside F; CR does not slow absolute drift in the within-batch series
  (B6D2F1 B −0.004, p 0.37; −0.008 with 5 components, p 0.12; R55), so its effect is on the share, not the rate.
- (4) done (R59): off the 0 % floor (10-90 % CpGs) the species shield holds (−0.24 SD, negative in 93 % of
  groups) and the lifespan lean vanishes (−0.014, p 0.48): the lean was the floor; fits Crofts 2026.
- (3) found 2026-12-10: GSE253985 (Moqri, PRC2-AgeIndex, PMID 39009581), enzymatic whole-genome methylation
  sequencing of two fibroblast lines (neonatal foreskin; dermal, donor 86 y) at passages 2, 5 and 8, reads in SRA
  (PRJNA1068062, 6 samples, 7 runs, about 590 Gb of bases, so about 300 GB to fetch). Cost before any answer:
  the fetch, paced for NCBI, and a Bismark alignment of the order of days on 32 cores of the shared cap. Weak
  design: two lines, three passages each. (a) done 2026-12-10 from the level tracks (exploratory, not a module):
  essential and housekeeping promoter CpGs change less from passage 2 than CpGs of the same island status and
  level (relative entropy, -0.06 to -0.11 SD in both lines, outside 200 within-stratum label shuffles), and the
  non-essential set more (+0.08 to +0.11). It does not decide anything: the mean change is nearly as large at
  passage 5 as at 8 (0.044 against 0.048 in the neonatal line), so most of it is sampling noise, and the tracks
  carry no read depth, so a set at better-covered CpGs would look shielded by depth alone. (b) needs the reads:
  depth per CpG first, then the epiallele test. Anton chose to run it (D6, 2026-12-10): R197 aligns the reads.
  First run (SRR27696462, 12.9 of the old line's 79.5 Gb at passage 2; 2026-12-11): 80 % mapped, 10.6 %
  duplicates, mean depth 1.95 at covered CpGs (60.6 % covered), CHH 0.7 %. Scaled by bases, each sample should
  reach about 10-15x at covered CpGs (runs: OLD P2 = SRR27696462 + SRR27696463, P5 SRR27696461, P8 SRR27696460;
  NEO P2 SRR27696466, P5 SRR27696465, P8 SRR27696464). Test: per 450k promoter CpG, the share of reads (pairs
  with 4+ CpGs) with discordant CpGs (PDR) and the level, change from passage 2, sets against island-by-level
  matched CpGs with depth as a stratum; the old line's two passage-2 runs against each other as the null.
  The other six runs end about 2026-12-13 to 2026-12-14 (two chains, 61 h). `culture_epialleles` (84b1497) does
  the test; its tally of run 1 matches Bismark's CpG report (99.6 % of chr1 probes at equal depth). Queued: one
  extraction per run after its alignment job (6813815-6813820, `afterok`), then `analyse` (6813821), all from
  `/data/uq2347/datasets/gse253985/tallies/*.sbatch`; a resubmitted alignment needs its extraction resubmitted.
- First result (2026-12-14, job 6813821, `data/output/culture_epialleles/`; median depth 15-24 per sample, about
  190,000 promoter CpGs per comparison). Level change and KL: housekeeping and core-essential gaps of −0.06 to
  −0.11 SD after passage, but the technical null (old line, passage 2, run A against run B) gives the same,
  −0.07 to −0.11 SD (p 0.001). Those two measures are read as matching bias, not culture: start level is
  stratified on the same noisy measurement it changes from, so sets that sit truly low regress less than controls
  picked by a noisy low reading. PDR: the null is near zero (housekeeping −0.02 SD, core +0.03), the passages are
  not, and grow with passage in both lines (housekeeping −0.06 to −0.12 SD from P5 to P8 in the neonatal line, −0.11
  to −0.18 in the old; non-essential +0.09 to +0.18): essential promoters gain discordant reads more slowly.
  Caveat: the null runs at depth 6, not 15-19, and the PDR can carry the same matching bias. Rerun: each
  comparison stratified both ways, on its start level and on the other line's passage 2 (column `stratifier`);
  the samples table's mean PDR now averages pairs with 4+ long reads (was NaN). An independent stratifier removes
  the shared-noise part only: a set truly lower than its stratum's controls still changes less under binomial
  noise, so the null comparison under the new stratifier is the check.
- Rerun read (2026-12-14, job 6859063, 64 min). Level and KL: the null shrinks only part way under the other
  line's stratifier (housekeeping level −0.106 → −0.082, KL −0.106 → −0.059, p 0.001), so both stay unreadable,
  as the true-level mismatch predicted. PDR: the null stays near zero (housekeeping −0.015, p 0.12; core-essential
  +0.037), and the passages keep their gap under the independent stratifier: housekeeping −0.041 (P5) and −0.098
  (P8) in the neonatal line, −0.099 and −0.163 in the old; core-essential −0.032, −0.090, −0.102, −0.137. Mean PDR
  rises with passage (old line 0.240, 0.273, 0.278). Rerun with read 2's false start masked (2026-12-25): the same gaps
  within 0.003 SD (housekeeping −0.041, −0.099, −0.099, −0.164; null −0.012). Reading: essential promoters gain discordant reads more slowly
  than matched CpGs as fibroblasts divide, and the gap grows with doublings in both lines. Left as caveats: the null
  runs at depth 6 against 15-24, and two lines only. In the paper since 2026-12-14 (Results, after the culture
  shield; Supplementary Note 11).
- (5) done (R60): slide batch explains 36 % of B against 13 % by chance, 20-23 % of F and S; smoking moves only S;
  chemotherapy moves F against B (alkylating F −0.16, anthracyclines +0.21). Batch must be held in every use.

## RM19 — Does chromatin accessibility become stochastic with age?

**State:** blocked: desk #190 (request access to the substantia nigra multiome, Zenodo 24947733; default: no request, RM19 stays parked) · **ETA:** parked until desk #190 is answered; its 30-day term ends 2027-01-12 on the default (no request), and the lead then closes or re-scopes the item · **Owner:** lead

Progress: asked by antonkulaga (2026-11-12): can we collect enough comparable ATAC-seq data to test stochastic
changes of chromatin opening? Test: per region, the age slope of between-individual (or between-cell)
accessibility variability, essential promoters against matched regions, as for methylation. First a survey of
public data (one tissue, one protocol, many individuals across ages, processed counts).
- Survey done (`docs/ATAC_SURVEY.md`): no published test of per-region accessibility variance against age, none
  against essential promoters. First test: Morandini 2023 PBMC bulk ATAC (GSE193140, 157 libraries, 20-74 y,
  10 MB counts). Then Catching 2026 prefrontal cortex snATAC (362 donors, 15-100 y, Zenodo 18394349, 14.5 GB)
  and Zemke 2024 hippocampus (GSE278576, 40 donors). Controlled-access cohorts (Márquez 2020, CIMA) later.
- First test done (`figures atac_variance`, `docs/extension.md`): with cell mix removed, housekeeping and
  core-essential promoter peaks spread apart more slowly with age (−0.05 SD, p 0.02; −0.08 SD, p 0.05); raw not
  significant. Next: per cell type in the 362-donor cortex set (a 14.5 GB download; a Slurm job).
- Done (R23, R24): in all seven cortical cell types essential promoters spread apart with age *more* than
  matched ones (core-essential +0.07 to +0.23 SD after quality and composition adjustment). No general
  accessibility shield. Next: hippocampus (Zemke 2024, GSE278576) to replicate in brain; a sorted blood set.
- Done (R27): hippocampus does not replicate cleanly: signs flip with the adjustment in 20-40 donors.
  Accessibility spread is too sensitive to sample quality to read the shield. RM19 parks; revisit with a
  cohort that has per-sample TSS enrichment and fragment QC, or sorted bulk ATAC.
- Found 2026-12-14: Catching 2026 substantia nigra multiome (177 donors, single nuclei, Zenodo 24947733,
  restricted, CC-BY 4.0; pipeline NIH-CARD/scMAVERICS branch SN). Single nuclei should carry the QC; donors are
  mostly old. The access request is antonkulaga's (desk #190).

## RM20 — Why would long life or CR weaken the shield?

**State:** after RM3 (parked by antonkulaga until the pattern is firmer; desk #28 closed 2026-12-13 on its default,
no CALERIE data) · **ETA:** parked with RM3, looked at again 2027-01-13 · **Owner:** lead

Progress: asked by antonkulaga (2026-11-12). The pattern: no lifespan effect overall (p 0.40), a lean toward a
weaker shield in blood of long-lived species (p 0.054), CR weakening it in one blood study and not in liver,
Tet3 loss weakening it in brain. Hypotheses, each with its test:
1. Catch-up: better fidelity everywhere lowers drift at unprotected CpGs toward the protected floor. Test: species
   look-alike drift B per year and per lifespan fraction against lifespan; CR blood already shows B unchanged.
2. Purging: part of the blood shield is selection in fast-renewing marrow; long life and CR damp proliferation.
   Test: blood against skin and liver within species; rapamycin and GHRKO blood; clonal haematopoiesis (R25), bottleneck (R57).
3. Investment: long-lived species favour genome-wide fidelity (DNMT1, UHRF1, repair) over targeted promoter
   protection (TET, CFP1, H3K4me3). Test: cross-species expression of that machinery against lifespan (public
   multi-species RNA, e.g. Fushan 2015, Ma 2016).
4. Tet3 removes the protection directly, in non-dividing cells: a separate mechanism (done, R15-R16).
- Done (R22): hypothesis 1 not supported: look-alike drift falls as lifespan^−1.4, but the relative gap holds or
  grows.
- The blood lean rests largely on human (jackknife: +0.085 → +0.047 without it, p 0.30); 12 and 7 species
  with paired tissues are too few for hypothesis 2. RM20 parks until the pattern is firmer (Anton told).
- Since (2026-11-13): hypothesis 2 tested three ways without support: the CR effect goes mostly with chromatin
  openness (R55), a second CR blood series does not repeat it (R56), a transplant bottleneck changes nothing
  specific to essential genes (R57). The pattern got weaker, not firmer; hypothesis 3 is the one left untested.

## RM28 — Does the shield (and drift) predict death and disease? Open follow-up cohorts

**State:** waits until 2027-01-14 (looked at again with RM40; the cohorts left need a controlled-access application, which only a maintainer can make; desk #40 closed) · **ETA:** 2027-01-14, the second look · **Owner:** lead

Progress: asked by antonkulaga (2026-11-12) for longitudinal cohorts with age and health; survey in
docs/LONGITUDINAL_SURVEY.md. Open: SJLIFE GSE314261 (4,520 people, 294 deaths with age at death, 378 with 2-5
draws), Vitality 90+ GSE68194 (115 nonagenarians, 39 deaths, follow-up in days), EPIC-Italy GSE51032 (845, 421
incident cancers, time to diagnosis), SATSA S-BSST1206 (596 people, up to 8 draws over 20 years; no mortality).
Order: Vitality 90+ (small, a true survival test), EPIC-Italy, SJLIFE, SATSA (within-person change). Controlled
cohorts with mortality (Generation Scotland, Lothian, Framingham, Normative Aging Study) need antonkulaga's
application; links in the survey.
- Done (R42): Vitality 90+ uninformative (mortality clocks fail too). Done (R46, R46b): EPIC-Italy, drift B
  first read as predicting breast cancer years ahead. **Superseded:** on arrays rebuilt from IDATs the odds
  ratio per SD of B is 1.01; failed arrays in the breast part drove the first reading (the paper, "Drift at
  unprotected promoters was not robustly associated with later breast cancer"). A second breast cohort (NOWAC or
  Breakthrough Generations, controlled: antonkulaga's application) would only test a null.
- Done (R48, R48b): SJLIFE deaths; drift and shield add nothing beyond DunedinPACE.
- Done (R52, R52b): SATSA. A person's own shield share grows with age (F -0.14 SD per decade, as between
  people); CpG-level divergence gap small (-0.017), but the deposited betas keep little of the shield even
  cross-sectionally. Open data left: none with outcomes; a raw-IDAT SATSA rerun (E-MTAB-7309) is optional.

- Done (R66): SATSA rebuilt from 1,072 IDATs: within-person directed change −0.14 SD (deposited −0.002); the
  cross-sectional shield reappears. Next: the mortality cohorts (waits on Anton).
## RM14 — Natural experiments in chromatin: broken writers, knockouts, edits

**State:** waits until 2027-01-13 (search again for a cohort meeting the rule) · **ETA:** 2027-01-13, the search itself · **Owner:** lead

Progress: asked by antonkulaga (2026-11-11): cell lines tell little about clocks; can public data show what
happens when chromatin is changed? Three sources, in order:
1. Blood methylation of people with a constitutional variant in a chromatin writer: Sotos (NSD1), Weaver (EZH2),
   Tatton-Brown-Rahman (DNMT3A), Kabuki (KMT2D). Martin-Herranz et al. 2019 found clocks accelerated in Sotos.
   Test: is the essential-gene shield weaker than in matched controls? Search GEO for the cohorts.
2. Mouse knockouts: Tet3 heterozygous brain (GSE223748, at hand after R12); Tet2 and Dnmt3a mutant blood.
3. Edited cells over time: CRISPRoff (Nunez et al. 2021) tracked imposed promoter methylation for months.
Rule: a cohort with at least 10 carriers and matched controls on one platform.
- Done: Tet3 heterozygous brain loses the shield against same-chip wild types (R15, R16).
- Done (R18): Sotos, NSD1 variants, Weaver, Kabuki and CHARGE carriers drift more in blood but keep the shield
  (F unchanged or more negative); KMT2D and CHD7 variants show nothing within the controls' ages.
- Next: the DNMT3A loss-against-gain pair below; a TET2 or TET3 human cohort if one exists.
- Checked and not run (2026-11-13): the DNMT3A pair is smaller than listed. GSE120428's blood holds 2 TBRS
  carriers, 1 person with the gain-of-function dwarfism and 2 controls (its fibroblasts are replicates of one
  patient); GSE128801 is one family, 5 TBRS carriers against 7 relatives. A gain arm of one cannot be read.
- Waits until a TET2, TET3 or DNMT3A cohort meeting the rule (10+ carriers, matched controls) is found.
- Searched 2026-12-13 (GEO series since 2025-11: DNMT3A or Tatton-Brown with a methylation array; TET2 or TET3
  germline; episignature): no cohort meets the rule. GSE297435 is single-locus dCas9 editing in HEK293T, a cell
  line, not used.

## RM3 — Interventions: replicate the CR result

**State:** waits until 2027-01-13 (search again for a public CR or rapamycin series meeting the rule below; desk #28
closed 2026-12-13 on its default: no CALERIE application, the paper reports the CR result as weak) · **ETA:** 2027-01-13, the search itself · **Owner:** lead

Progress: GSE80672 done (`figures interventions`, `docs/extension.md`): in living mouse blood the shield's share
grows with age, and CR weakens it by a quarter in the one within-batch comparison (B6D2F1, 12 against 10 mice,
robust to composition), without slowing drift. Left, to replicate it:
- **GSE89275** (liver RRBS: Ames dwarf, rapamycin, CR) and its WGBS companions GSE89273/89274: about 4 mice
  per arm, below the plan's 8; not used.
- Another blood series with CR and controls sequenced together (to find).
- GSE199979 (BXD liver) done (`figures bxd`): the shield's share grows with age in liver too, so the growth needs
  no renewing tissue; HFD's effect is the cell mix. It has no CR arm.
- Left: a second CR (or rapamycin) series with treated and control animals sequenced together, at least 8 per
  arm, in blood or another tissue (to find).
## RM4 — Stochasticity in RNA

**State:** waits until 2027-01-14 (no RNA shield replicated: GTEx null, rat weak, Tabula Muris Senis null (R75);
the intervention and RNA-clock items test a shield not yet shown, so they wait for a reason to expect one) · **ETA:** 2027-01-14, the second look · **Owner:** lead

Progress: the turnover test is done in GTEx v10 (`figures rna_gtex`, 47 tissues) and in the mouse and rat
atlases (`figures rna_rodents`); see `docs/extension.md`. Mouse repeats the methylation result (brain
without protection, heart with it), rat leans the same way, GTEx shows no turnover effect in spread.
Left:
- **Health at death (antonkulaga, 2026-11-11):** rerun done (D7, `figures gtex_hardy`, `figures rna_gtex_hardy`,
  docs/extension.md "Illness before death"): the shield gap (methylation) and its absence (RNA) hold within fast
  deaths alone; background RNA spread grows faster after a slow death once composition is held (pooled over 37
  tissues). Left: only methylation colon, lung, ovary and prostate have arms of 30 donors, so the methylation side
  rests on four tissues; an age-matched version of the arms (slow deaths are older, ventilator cases younger) would
  tell whether the RNA spread difference is illness or age range.

- **A stochastic RNA clock**, trained on simulated transcriptional noise as the paper does for
  methylation, tested on the rodent atlases (exact ages).
- **GTEx with more power:** the same-donor design (every tissue of one donor against that donor's
  blood), and subsamples larger than 70 donors in the tissues that allow them.
- Done (R75): Tabula Muris Senis bulk (GSE132040): no RNA shield and no turnover order; the mouse-atlas pattern
  does not replicate.
- Interventions: **GSE280382** (rapamycin and exenatide) and **GSE131754** (eight liver interventions).

## RM46 — Substory: drift paced by division, with a division-free floor (D7)

**State:** after RM37 (steps 1 to 3 are done; step 4, the short paper, is left; outline and model in `docs/DIVISION_PACED_DRIFT.md`) · **ETA:** parked with RM37; the lead checks at each day's first idle turn · **Owner:** lead

The maintainers chose to build this beside the main paper (D7). Done: `figures passage_others` scores four more
rebuilt culture series, and `figures culture_pace` fits one model across all of them. Results so far:

- look-alike drift is +0.0094 per 10 doublings and +0.0122 per 100 days at fixed doublings, a floor of about a fifth to
  a third of drift;
- the housekeeping shield takes about half of both parts;
- mortal BJ fibroblasts add drift that the shield does not cover.

Left, in order:

1. Done 2026-12-25 (`figures culture_pace_primary`): two series qualify, Sturm and Endicott; floor share 0.23 and 0.17.
2. Done 2026-12-25, same run: c0 is above zero under every weighting, and its share of drift is 0.26 to 0.46. The size of
   the floor is not settled by the public series (`docs/DIVISION_PACED_DRIFT.md`, section 1b).
3. Done 2026-12-14 (609c1ae, `data/output/culture_pace/clock_effects.csv`): epiTOC2 and epiTOC3 rise with doublings,
   and their per-day term is not resolved (both intervals include 0).
4. The outline turned into a short paper, after RM37 is submitted. Its claim is that a floor exists; its size stays open. This item shares RM5's need for an arrest with more
   drift.

## RM5 — Direct selection test: protection against division count in culture

**State:** after RM4 · **ETA:** parked with RM4, looked at again 2027-01-14 · **Owner:** lead

Progress: GSE197512 and its replication GSE179847 done (`figures passage`, `figures passage_sturm`,
`docs/extension.md`): in both the protection is a roughly constant fraction of drift and does not grow
with doublings; the MMC arms (25 days) and contact inhibition (120 days) carry too little drift to decide
whether protection needs divisions. Left:

- An arrest with more drift than GSE179847's contact inhibition gives (quiescence over a year, or senescent
  cells kept for months), so that a gap without divisions can be measured above the noise floor.
- GSE268145 (BJ, 175 MB, downloaded), GSE202554 (astrocytes), GSE131280 (glucose): smaller replications.
