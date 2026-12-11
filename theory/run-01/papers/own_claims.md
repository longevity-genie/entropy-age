# Own claims ledger (CLAIMS.md)

*entropy-age repository, file `docs/CLAIMS.md` at commit a09f850, copied 2026-12-11.*

# Claims ledger: each claim with its predictions, refuters and alternatives

Asked by Anton (2026-11-12): every evidence claim should say what must be seen if it is true, what must
not be seen, and what else could explain it. One section per claim; the argumentation graph in the results
artifact is drawn from these. Numbers are those of `docs/extension.md`. The matrix `docs/evidence_matrix.csv` scores every result against every hypothesis and four artefact
explanations (−2 contradicts … +2 strongly predicts); its row spread is the result's diagnosticity. Status: **holds** (predictions met,
refuter absent, main alternatives tested), **open** (an alternative not yet excluded), **weak** (one study or
a test with little power), **refuted**.

## C1 — Essential promoters drift less with age than matched CpGs (the shield)

- **If true, we should see:** a negative gap in every tissue and species; robust to how CpGs are matched
  (island status, starting level, probe design); present per person, not only on average.
- **We should not see:** the gap vanish or flip once CpGs are matched more finely, or in an independent cohort.
- **Observed:** negative in human blood, brain and GTEx tissues, most of 11 mouse tissues (on Huang's mouse array not ordered by turnover once
  chip is held, R92; on the consortium's array ordered by turnover within chips, R118), 88 % of 139 species-tissue
  groups of 65 mammals (R68c; 86 % of 122 with chip intercepts, R118), and inside sorted monocytes (R44, R68b;
  the CD4+ T-cell size was withdrawn in R68); culture's shield vanished on rebuilt arrays (R94);
  molecule by molecule in read-level WGBS (entropy -0.05 to -0.075 SD, R50; cfDNA -0.03 to -0.06, R51; within 27 sorted cell types -0.04 to -0.08, R53); within one person over
  time weakly (SATSA housekeeping divergence -0.017 SD, R52, on betas with cell counts regressed out; -0.003, p 0.41, on the
  450k draws alone, R119, so this small gap rested on pooling two arrays; the shield-share slope does not);
  probe design explains a sixth of blood's gap, masks nothing (R20); per-person reliability 0.997.
- **Alternatives:** (a) a floor: CpGs near 0 % cannot drift down, and deciles leave a floor inside the lowest
  stratum; (b) array compression at the extremes; (c) island CpGs vary less for technical reasons.
- **Separating test:** finer level matching in the lowest decile; read-level WGBS free of array effects
  (Loyfer 2023, R50: holds, so (b) is excluded as the whole story); (c) matched on island status.
- **Reprocessing (R61, R93):** Jaffe cortex from its raw IDATs keeps every essential-set gap below zero; R SeSAMe and
  methylprep agree within 0.004 SD, and both make the gap stronger than the deposited betas (housekeeping spread
  −0.072 → −0.119 SD on 208 identical donors). The blood claims rest on Hannum, which has no raw IDATs: not rebuilt.
- **Metric audit (R68, `docs/METRIC_AUDIT.md`):** binary entropy reads a loss at low levels as order, and
  essential promoters lose faster (R67). On relative entropy from the young state the gap keeps its sign
  everywhere but is 1.7-3.6× smaller (blood housekeeping −0.15 SD, not −0.35; cortex −0.06, not −0.21); CD4+ T
  cells shrink to −0.015; non-essential genes drift more in blood only (cortex −0.00, p 0.94).
- **SATSA from IDATs (R66):** within one person housekeeping CpGs change less in direction than look-alikes (−0.14
  SD, p 0.001; −0.002 on the deposited, cell-regressed betas); the cross-sectional shield reappears (|mean| −0.11).
- **Placebo sets (R69):** random non-set genes through the same matching sit at or just above 0 (+0.01 to +0.05
  SD); none of 200 draws reaches an essential set's gap, in blood or cortex, on any metric: the matching does not
  make the shield.
- **Stochastic or specific (R72):** in blood the CpGs whose spread rises fastest are concentrated at Polycomb
  targets (2×) and kept out of active chromatin; in cortex they are spread broadly (0.7-1.3×). Essential promoters
  are the largest deficit in both. "Stochastic" drift holds for cortex; in blood it is noise outside a Polycomb
  programme.
- **Cell composition (R70):** 12 reference-based blood-cell fractions held leave the blood gaps unchanged (relative
  entropy −0.152 → −0.152 SD); only the dispersion gap shrinks by a third.
- **Status:** holds, at about half the size first reported; (a) answered for the species array: off the floor (CpGs at 10-90 %) the gap holds in 93 % of
  139 groups (R59).

## C2 — Promoter activity, read as chromatin state, expression or accessibility, accounts for much of the gap

- **If true, we should see:** matching on the tissue's own chromatin removes most of the gap, another tissue's
  much less; a fixed share of drift as cells divide; no dependence on turnover; loss of a promoter-maintaining
  enzyme removes it.
- **We should not see:** the shield grow with divisions or follow turnover; survive chromatin matching intact.
- **Observed:** a related reference chromatin state (E062 mononuclear cells, E030 neutrophils; whole blood has no own
  map) removes 83-91 % in blood, 96 % with both maps held (R121; 67 % on Lunnon dispersion), cortex's about 30 %; in cortex blood's state removes as
  much as cortex's own (29 % against 25 %), so the reference acts there as a generic activity label (review 2026-11-18); no detectable change of the share with
  doublings (−0.14 per 10, −0.33 to +0.06; second series −0.055, −0.21 to +0.10: wide, not equivalence); not ordered by turnover; Tet3 loss removes it (C4).
- **Alternatives:** circularity: active chromatin and an unmethylated promoter may both be outcomes of the same
  protection, so matching on one removes the other without showing cause; reference epigenomes come from other
  people.
- **Separating test:** change chromatin and watch drift (natural experiments: writer syndromes kept it,
  Tet3 removed it); chromatin and methylation from the same people.
- **Metric audit (R68):** blood's share holds (83-91 % on relative entropy); cortex's falls to a quarter with its own
  chromatin state, a half with sorted ATAC (entropy said 43-69 %). Essentiality beyond chromatin survives in cortex
  only (R58's blood remainder is entropy-only). On the mouse array the corrected measure orders the shield by
  turnover: present in all three renewing tissues, reversed in four of five post-mitotic ones, but only without
  chip. Aged and young share no chip in spleen and adipose and one in colon and kidney; among animals on shared
  chips, with chip intercepts (R92), renewing minus post-mitotic is +0.02 (−0.06 to +0.19) and white blood cells
  turn from −0.08 to +0.04. The ordering is not separable from array chip, so it neither supports nor cuts against
  this claim.
- **Beyond the state map (R74):** within active-TSS chromatin, essential island promoters still lose methylation
  faster than other active promoters (blood core +0.006, cortex +0.006-0.007 per decade); the state explains most
  of their lower resting level.
- **Status:** holds in part (2026-11-24). Reference chromatin state removes 83-91 % of the housekeeping gap in blood (96 % with both blood maps) and 25 % (deposited) to 44 % (rebuilt arrays) in cortex, where another tissue's map does as well as cortex's own; expression in the same samples removes 70-82 % in monocytes, epidermis and cultured fibroblasts, but not in CD4+ T cells; in rebuilt cortex state, expression and sorted accessibility together remove 77 %. Chromatin matching was run in blood, cortex and epidermis only. Whether activity causes the protection is untested, and the matching may be circular (an active, unmethylated promoter and its state may be outcomes of the same protection).

## C3 — The gap is larger in some dividing cells and tissues; whether selection or replication-coupled maintenance makes it is open

- **If selection, we should see:** the shield grow with divisions; stronger in renewing tissues; absent in
  non-dividing neurons; weaker when proliferation slows (CR); changed in clonal expansions.
- **If selection, we should not see:** a shield in neurons; a constant share over doublings.
- **Observed:** no detectable change of the share in culture (intervals wide enough to allow selection-sized growth;
  on betas rebuilt from IDATs, R94, Endicott's shield is about zero at the reference and its change per 10
  doublings −0.18, −0.39 to +0.04, the direction selection predicts; Sturm unchanged); not ordered by turnover; equal in blood and brain after chromatin;
  bulk brain tissue loses it when Tet3 is halved; clonal haematopoiesis leaves it; not tuned to lifespan. One result
  favours selection: CR weakened it in one blood study, not replicated in liver; with chromatin openness
  matched two thirds of that effect goes with the shield (R55); a second, short CR series in young mice shows CR's
  changes sparing essential promoters only as a point estimate (R56: F −0.09; R91's within-chip randomisation,
  which refits the reference per assignment, gives p 0.16, not 0.006; and its 12-week
  aging contrast is confounded with chip); a transplant bottleneck moves essential and non-essential promoters
  alike (R57).
- **Alternatives (to the rejection):** long-term cultures turn oligoclonal (Hollmann 2020), and steady
  selection per doubling also gives a constant share; clonal haematopoiesis clones were diluted (no allele
  fractions).
- **Separating test:** sorted stem cells young against old; a cohort with clone sizes (controlled access).
- **Status:** supported in part (2026-11-24). For: colon over hippocampus in one mouse cohort (−0.19 against −0.08; off the floor −0.25 against +0.01); one glial fraction over paired neurons (−0.055, p 0.025, at the study-wide threshold); a gap per doubling in telomerase fibroblasts, primary and immortalised astrocytes; replicative senescence carries a share of drift in two series; no drift detected in two arrested donors. Against a general rule: testis near zero; Huang's 11 mouse tissues lose their ordering within chip; muscle equals blood in one mouse series; Endicott's lines lose the shield on rebuilt arrays; the second sorted series (−0.044) and the oligodendrocyte lineage (−0.003) do not separate from neurons; neurons alone −0.030 with chip held, donors −0.102 to +0.037. Tissues do not order by turnover. Selection and replication-coupled maintenance are not separated by any data in hand.

## C4 — In one study of bulk mouse brain, Tet3 heterozygous animals had a weaker shield

- **If true, we should see:** in Tet3-deficient brain, essential CpGs gain methylation and lose the shield
  against littermates, in neurons that do not divide; specific to Tet3, not every TET.
- **We should not see:** the effect explained by batch or age; an equal change at all CpGs (a global shift).
- **Observed:** against same-chip, same-age wild types (litters not recorded) F +0.17 (cortex), +0.25 (striatum); essential CpGs gain
  methylation (S +0.012, +0.014); Tet1 loss strengthens the shield instead (R35; holds on arrays rebuilt from IDATs, 19 of 24 pass, R99).
- **Alternatives:** (a) array compression lifting the lowest CpGs (S also rose in other arms); (b) a shift of
  neuron and glia proportions in Tet3 mice; (c) one study, 8 mice per tissue; different arrays for Tet1 and Tet3, which share only
  150 CpG positions; with the gene sets cut to the 314 genes both arrays cover, the opposite signs hold (Tet1 F −0.19,
  Tet3 +0.17 and +0.25; R120).
- **Separating test:** S with compression held fixed (R36): the gain stays (+0.010 cortex, +0.013 striatum), so
  (a) is excluded; composition components; a Tet3 knockout on the same platform; sorted neurons.
- **Gain and loss (R67, R74):** essential island promoters lose methylation faster than other active promoters;
  Tet3 loss makes them gain (S +0.012-0.014) and Tet1 loss makes them lose (S −0.02), so the faster removal fits
  Tet3, not Tet1.
- **Status:** weak (one study, 8 heterozygous mice per tissue, bulk tissue at one age, no raw files). Against same-chip wild types F rose +0.17 and +0.25; the signed shift S of +0.012 and +0.014 is the core-essential set (housekeeping +0.002, p 0.14, without compression held). Tet1 knockout, another study on another array, shifted the other way. The result does not identify a removal rate, a neuronal effect or Tet3 specificity; 5-hydroxymethylcytosine is read as methylation on these arrays.

## C5 — Broken chromatin writers add noise but keep the shield

- **If true, we should see:** higher drift in carriers of NSD1, EZH2, KMT2D, CHD7 variants, with an unchanged or
  stronger shield share.
- **We should not see:** a weaker shield share.
- **Observed:** drift up in Sotos, Weaver, Kabuki, CHARGE; shield share unchanged or stronger. Holds on arrays rebuilt
  from raw IDATs (R95): Sotos F −0.051 → −0.069, Weaver −0.063 → −0.078; drift effects within 0.002.
- **Alternatives:** each syndrome's own methylation signature raises drift by design; the Sotos/Weaver series
  has no ages; infants misled the first run (fixed).
- **Separating test:** ages for GSE74432; signatures removed before scoring.
- **Status:** weak.

## C6 — The shield is present across mammals; a relation to lifespan is not resolved

- **If true, we should see:** a negative gap in nearly every species; no lifespan slope with relatedness held
  fixed; long-lived species drift slower at unprotected CpGs with the shield's share kept.
- **We should not see:** a stronger shield in long-lived species.
- **Observed:** 96 % of 139 groups; lifespan slope +0.025 (p 0.40) with phylogeny; look-alike drift falls as
  lifespan^−1.4 with the relative shield kept or larger; the blood lean rests on human; off the 0 % floor the
  lifespan slope is −0.014 (p 0.48, R59). Metric audit (R68): relative entropy keeps 88 % of groups negative (R149)
  (−0.13 SD; 73 % off the floor) and no lifespan slope off the floor (+0.004, p 0.84); "the relative shield grows
  with lifespan" (R22) was entropy-only (relative entropy +1.4, p 0.23) and is withdrawn.
  With chip intercepts in every age slope (R118): 86 % of the 122 groups that can be fitted (88.5 % of the same
  groups without chip terms), median −0.108 against −0.126, correlation of the two fits 0.93; no lifespan slope
  (p 0.93). Chip going with age does not make the result.
- **Alternatives:** conserved array CpGs at essential promoters sit near 0 % (floor); taxonomy covariance is
  coarse.
- **Separating test:** a dated phylogeny; species with WGBS.
- **Status:** holds for presence, open for lifespan (2026-11-24). The gap is negative in 88 % of 139 species-tissue groups on relative entropy (73 % off the floor). Off the floor the lifespan coefficient is +0.004 per log unit (−0.036 to +0.044), which does not exclude a change across species as large as the gap itself; the committed species table predates the relative-entropy fix and is to be regenerated.

## C7 — Part of age drift is directed, mitotic loss (H3)

- **If true, we should see:** solo-WCGW CpGs lose methylation in dividing tissue (blood), not in neurons; more
  loss with more divisions (culture).
- **We should not see:** the same loss in cortex.
- **Observed:** blood 2.7x faster loss (p 0.0002); none in cortex; epiTOC1 diverges in blood only.
- **Alternatives:** a shift of blood cell types with age that differ in late-replicating methylation.
- **Separating test:** composition-adjusted; sorted cells; culture series with doublings (`solo_wcgw_culture`, 2026-11-28): in six rebuilt series, loss at the 678 PMD solo-WCGWs rises per 10 doublings (Endicott +1.86, 1.64 to 2.48 over lines; Sturm +1.56, 1.05 to 2.06; higher = more loss) and stays level in 13 arrested arms (-0.06 per 10 days, -0.21 to +0.09). Over all solo-WCGWs it is +0.70 and +0.48 per 10 doublings, against -0.02 to +0.10 for WCGW-with-neighbour and SCGS CpGs matched on island relation, starting level and replication timing (difference -0.61, -0.68 to -0.48, and -0.47, -0.53 to -0.35): the division-linked loss is solo-WCGW-specific. Housekeeping promoter solo-WCGWs do not lose; with replication timing matched their gap is -0.35 (-0.50 to -0.27) and -0.22 (-0.33 to +0.01), and in early-replicating domains, where matched solo-WCGWs do not lose either, -0.16 (-0.29 to -0.11) and -0.03 (-0.10 to +0.12) (below zero = housekeeping CpGs lose less).
- **Status:** supported for culture (dividing cells lose methylation at solo-WCGWs per doubling; arrested cells hold it over days); the housekeeping escape is mostly early replication. Blood composition and sorted cells still open.

## C8 — Clocks read unprotected noise; outcome clocks do not see the shield (H5)

- **If true, we should see:** clock acceleration rise with drift at unprotected CpGs; at equal overall drift,
  no weaker shield in people with fast clocks; outcome clocks unrelated to the shield.
- **We should not see:** fast clocks with a weaker shield at equal drift.
- **Observed:** acceleration rises with B; at equal B faster clocks go with a stronger shield; PhenoAge,
  DunedinPACE, mortality r ≤ 0.07.
- **Alternatives:** clock CpGs are themselves look-alike-type CpGs, so the link at equal drift is partly built
  in.
- **Separating test:** clocks trained on shielded and look-alike CpGs only (R33): equal accuracy, so a clock
  does not need unprotected CpGs; the shielded clock's acceleration overlaps less (r 0.63 against 0.80). Clocks
  retrained on simulated change (R38): each CpG's direction keeps 70-80 % of their accuracy, undirected noise 0-10 %.
- **Status:** revised. Clocks read directed change with random timing, not undirected noise; that is why they are
  blind to the shield, which acts on undirected drift. The first half of the title is refuted, the second holds.

## C9 — PhenoAge's non-stochastic part is blood-cell composition

- **If true, we should see:** PhenoAge's acceleration and its gap to its stochastic twin shrink when 12 blood-cell
  fractions are removed.
- **We should not see:** an unchanged non-stochastic part after composition is removed.
- **Observed:** in Tong 2024, PhenoAge's COVID-19 acceleration vanishes with composition. In Hannum (R38), 11 cell
  fractions explain 15.5 % of PhenoAge's acceleration (4.9 % of StocP's); removing them leaves the two accelerations'
  agreement unchanged (0.44 -> 0.45).
- **Alternatives:** composition and intrinsic aging change together (inflammaging), so removing one removes part
  of the other.
- **Separating test:** sorted cells (R44): in pure monocytes clocks read age (Zhang 0.92) and contamination explains
  under 2 % of acceleration.
- **Status:** refuted as the main explanation; composition is a minor part of PhenoAge.

## C10 — Partial reprogramming does not restore the shield

- **If restoration, we should see:** treated mice with a stronger shield and promoter CpGs closer to young mice.
- **Observed:** shield stronger in muscle, weaker in spleen, unchanged in four tissues; treated mice no closer to
  young at promoter CpGs.
- **Alternatives:** the regimen did not rejuvenate promoter methylation at all, so the test had little to see.
- **Separating test:** a regimen that measurably rejuvenates methylation (one OSKM cycle, GSE156557).
- **Since:** one cycle in 1-year-old mice (R62) moved too little to test. Transient reprogramming of human
  fibroblasts (R65, from IDATs) about doubles promoter drift, and essential promoters
  keep the same shield share as before (F unchanged, p 0.25-0.35): the shield holds through a reset. No young donors,
  so restoration toward youth stays untested.
- **Status:** weak (restoration untested; the shield's persistence under reprogramming supported).

## C11 — Chromatin accessibility gives no readout of the shield

- **If true, we should see:** essential promoters spread less with age in blood ATAC; consistent in brain cohorts.
- **Observed:** blood weak (−0.05 SD after cell mix); cortex reverses; hippocampus flips with adjustment.
- **Alternatives:** sample quality (promoter read share) dominates single-nucleus pseudobulk at these sizes.
- **Separating test:** a cohort with per-sample quality metrics; sorted bulk ATAC.
- **Status:** uninformative (2026-11-24). Blood −0.05 SD after cell mix; in cortex the spread of log counts rose faster at essential promoters, but with counting noise removed no cell type shows a gap (within ±0.012 SD); that second test lacks the first stage's covariates and has little power.

## C12 — Drift at unprotected promoters in blood and later breast cancer: an association that depends on preprocessing

- **If true, we should see:** higher B in women later diagnosed with breast cancer, not weaker with more years
  before diagnosis; robust to chip, cell mix and global methylation; replicated in a second cohort.
- **We should not see:** the effect vanish with adjustment, shrink with lag (a tumour present at the draw), or
  hinge on one batch.
- **Observed:** EPIC-Italy (R46, R46b): odds ratio per SD 1.43 (all), 1.62 (over 2 years), 1.66 (over 5 years);
  adjusted for mean beta, 11 cell fractions and chip 1.44 (p 6e-4); balanced over 72 chips; the shield share F
  does not predict; clocks' signals do not survive adjustment; B keeps 1.44 with DunedinPACE and PhenoAge in the model
  (r with DunedinPACE 0.02). In SJLIFE deaths (R48) B adds nothing beyond DunedinPACE: breast-specific, not mortality.
  Matched case-control (R84b): 1.71 age-adjusted, 1.76 fully adjusted. **On arrays rebuilt from raw IDATs (R96) the
  age-adjusted odds ratio holds (1.84, 1.37-3.48) and the adjusted one vanishes (1.11, 0.69-2.18)**: what this claim
  said we should not see.
- **Alternatives:** (a) a cell type outside EpiDISH's 12 or a rare clone; (b) a cohort-specific artefact, since
  van Veldhoven's global hypomethylation did not replicate in NOWAC; (c) reproductive or hormonal factors that
  shift blood methylation and raise breast-cancer risk.
- **Separating test:** a second prospective cohort (NOWAC, Breakthrough Generations, controlled access); sorted
  cells; hormonal covariates.
- **Status:** weak (one cohort); the adjusted association did not survive the rebuild from raw IDATs (R96: 1.76 → 1.11). A second series
  (GSE283951, 32 cases, R113) gives 1.11 (0.71 to 1.73): no support, too small to refute.

