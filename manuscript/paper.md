# Promoters of essential genes drift less with age, in step with their expression and with cell division

<!-- Author list and affiliations are for the authors to fill. -->
Anton Kulaga, …

## Abstract

DNA methylation drifts with age, and epigenetic clocks read that drift. Whether drift strikes every CpG alike has
been suspected but never measured with a fair comparison: promoters of essential genes sit at unmethylated CpG islands, which
move differently from other sites whatever genes they serve. We matched each promoter CpG of essential and
housekeeping genes with CpGs of the same island status and starting level, and measured drift as the distance of
methylation from its young state. In most human tissues, in most mouse organs and in 88 % of species-tissue groups of
65 mammals, essential promoters drift less than their matches: they are shielded. No control we built (placebo gene
sets, cell composition, probe design, raw-data reprocessing) produces the shield. It follows how strongly a promoter
is used, and in culture it accrues with cell division. Six clocks that count cell divisions, among them one built on CpGs in partially methylated domains that shares none
with the epiTOC clocks, call people whose housekeeping promoters drift less than their look-alikes older for their age
in nearly every non-brain tissue where they could be scored. The association extends to matched promoters outside the
housekeeping set and to matched CpGs outside promoters, and it is strongest at housekeeping promoters (epiTOC2: median
partial r −0.49 at housekeeping promoters, −0.34 at other promoters and −0.42 at non-promoter CpGs, at a given background
deviation), so these clocks track how far a person's methylome as a whole deviates from their peers, with a modest
additional share at the shield. In sorted neurons, which do not
divide, the two available series disagree, and pace-of-ageing clocks such as DunedinPACE show no link.

![Graphical abstract](../docs/figures/forest_series.png)

**Graphical abstract.** The shield in 42 independent series: housekeeping promoters minus matched CpGs, in SD of the
drift rate; below zero, the promoters drift less (Box 1 shows how the measure is built).

## Introduction

DNA methylation changes with age across mammalian tissues (Lu et al. 2023), and clocks built from a few hundred CpGs predict
chronological age closely (Horvath 2013; Hannum et al. 2013). Later clocks were trained on phenotypic age
(Levine et al. 2018) or on the pace of ageing (Belsky et al. 2022), and clocks built on the same arrays
need not agree about who is ageing fast. What they read is drift, and Meyer and Schumacher (2024) showed that random
maintenance errors at sites bounded between 0 and 100 % methylation are enough to produce an age predictor. Their
basic model gives every CpG the same maintenance efficiency, although they also fitted site-specific rates estimated from data. Whether drift is the same at every CpG is an old question.
Teschendorff, West and Beck (2013) suggested that genes doing core housekeeping functions are more protected from drift.
West, Widschwendter and Teschendorff (2013) showed that age-associated drift falls preferentially on genes of low connectivity in the protein interaction network, sparing highly connected ones.
Day et al. (2013) linked age-related methylation change to tissue expression and chromatin, and age-related gain and variability of methylation
at Polycomb targets are well established (Teschendorff et al. 2010; Rakyan et al. 2010; Slieker et al. 2016).

The idea that essential genes are protected is therefore not new; it has lacked a quantitative
measurement that separates a gene set's own behaviour from the properties that travel with it. Essential promoters
are mostly unmethylated CpG islands: in our 27k reference set, 93 % of core-essential CpGs sit in islands near 0 %,
against 33 % of non-essential CpGs. A site near 0 % cannot drift down and moves differently from a site at 50 %,
whatever gene it belongs to. A comparison that does not match on island status and starting level measures mostly
that difference.

Two broad explanations of a real shield make different predictions. Selection among cells would purge cells that
corrupt an essential promoter; it needs cell turnover and should accumulate with divisions. Chromatin maintenance
would hold active promoters unmethylated in every cell, divide or not; it should follow the tissue's own chromatin
and act on a fixed share of the errors. A third possibility concerns removal: Krepelova et
al. (2025) showed that age-related drift in the mouse intestine is driven by impaired TET activity, arises
cell-intrinsically in stem cells and spreads through crypt clonality. That finding points to the removal side of methylation turnover.

Here we measure how far each CpG drifts with age and ask whether CpGs in essential promoters drift less than
comparable CpGs. Drift at a CpG is measured as relative entropy from the young state: in every sample, how far the
methylation level has moved from its level in young people, counting a move up or down alike and weighting a move
away from 0 % or 100 % more, because chance variation is smallest there. Its slope on age is the drift rate of that
CpG. For a gene set we compare these drift rates with those of matched CpGs, the CpGs outside the set that have the
same CpG-island status and the same young level, so that a set made of unmethylated islands is compared with other
unmethylated islands. The difference, in standard deviations of the drift rate over all CpGs, is the gap; a gap below
zero means the set drifts less than comparable CpGs, and throughout the paper "shield" means a negative gap (Box 1
lists the measures and how to read them). Binary entropy, the usual measure, instead counts how close a level is to
50 %, so a loss of methylation at a low-methylated site reads as a gain in order; because essential promoters lose
methylation faster than matched CpGs, it roughly doubles the gap, and all sizes reported here are on relative
entropy.

We measure the gap across human and mouse tissues, cultured cells, read-level bisulfite data and 65 mammal
species, and test it against placebo gene sets, cell composition, probe design and preprocessing. We then ask how the
shield is produced, whether it is visible within one person over time, what it is not, whether drift outside it
carries health information, and which clocks read it. The shield turns out to follow promoter activity, to accrue
with division where batch cannot make the contrast, and to be read most strongly by a clock of cell division (Figs. 7, 8).

## Results

**Box 1. How to read the drift measures.** At each CpG, a tissue sample gives a methylation level between 0 % (no cell
methylated) and 100 % (every cell methylated). With age the level moves, and people come to differ from each other.
We summarise this per CpG as an age slope of one of four measures, then ask whether the CpGs of a gene set change
less than comparable CpGs (the gap).

| Measure | What it counts | Higher slope means | Use it for |
|---|---|---|---|
| Relative entropy (headline) | How far a sample has moved from the young level at that CpG, up or down alike; a move away from 0 % or 100 % counts more, as chance variation is smallest there | The CpG leaves its young state faster | All main comparisons, across tissues and species |
| Binary entropy | How close the level is to 50 % (most mixed) | The level moves toward 50 % | Comparison with earlier work only: a CpG falling from 2 % to 0 % reads as more ordered, which overstated our gaps |
| Dispersion | How much people differ from each other at that CpG | People diverge faster | Random, person-to-person drift |
| Absolute mean change | How much the average level shifts | The shared shift is faster | Directed change, the kind that clocks read |

The gap is the gene set's slope minus that of matched CpGs (same CpG-island status and young level), in standard
deviations of the slope over all CpGs. In every figure, a gap below zero means the gene set drifts less than
comparable CpGs (protected), above zero more. A gap of −0.1 SD is a modest shift of the whole distribution,
detectable because thousands of CpGs are averaged. Gaps from relative entropy and dispersion read as
"drifts less"; on binary entropy a negative gap can also come from CpGs pinned at 0 %, which is why we test CpGs
starting between 10 and 90 % separately ("off the floor").

![Box 1 figure](../docs/figures/box1_schematic.png)

**Box 1 figure. From one CpG to a gap (illustrative, simulated values).** (a) The methylation level of one CpG in
people of three ages; the dashed line is its young level. (b) Relative entropy of each sample's level from the young
level, against age; the slope is the CpG's drift rate, smaller for a CpG in an essential promoter (blue) than for a
matched CpG (orange). (c) Drift rates of all CpGs of a gene set and of matched CpGs, in SD over all CpGs; the gap is
the difference of their means, here drawn larger than the real gaps (−0.06 to −0.26 SD) for clarity. Below zero, the
set drifts less than comparable CpGs.

### Essential promoters drift less than matched CpGs in human blood and cortex

We compared every promoter CpG of three gene sets (core-essential genes from CRISPR screens, broadly expressed
housekeeping genes, and non-essential genes) with CpGs of the same island status and young-adult methylation decile
(matched CpGs, or look-alikes). The drift rate of a CpG is the age slope of its relative entropy from the young state,
and the gap is a set's drift rate minus that of its matched CpGs, in SD over all CpGs (Box 1; Methods).

**In blood and cortex, essential and housekeeping promoters drift less with age than matched CpGs.** In 656 blood
donors aged 19-101 (Hannum et al. 2013), housekeeping promoter CpGs drifted 0.15 SD less than matched CpGs (95 %
interval −0.23 to −0.09) and core-essential CpGs 0.09 SD less, while non-essential CpGs drifted 0.13 SD more. In
prefrontal cortex of 213 adult controls (Jaffe et al. 2016), the housekeeping and core-essential gaps were −0.06 and
−0.07 SD (Fig. 1a). The housekeeping gap was larger in blood than in cortex by 0.09 SD; the two studies differ in
pipeline and age range, so this difference is descriptive (Fig. 1b; Supplementary Note 5).

**The gap does not come from the 0 % floor or from a residual difference in starting level.** Matched one by one on
young level, which leaves no level difference, the blood housekeeping gap was −0.12 SD (−0.18 to −0.07) and the cortex
gap −0.06; among blood CpGs starting above 5 % it was −0.16. The other drift measures gave the same signs (Fig. 1a).
In blood the gap does not extend to CpGs of intermediate methylation: among CpGs starting between 10 and 90 %
it was −0.10 SD (−0.20 to −0.04), and between 20 and 80 % it was 0.00 (Supplementary Note 5).

**Part of the gap is already present in young adults as a lower spread between people.** Matched also on the spread
across young donors, the Hannum gap shrank from −0.17 to −0.08 SD with one young-adult reference (GSE73103) and from
−0.20 to −0.14 with another (E-Risk). The lower housekeeping spread is present by age 18 and nearly absent in
childhood. If it is itself drift held back, matching on it removes part of the effect it measures, and the two
young-adult cohorts bound that share between a third and about two thirds (Supplementary Note 5).

**The cortex gap replicates in further brain series.** In three brain regions of about 300 donors (GSE349373), with
chip intercepts, the housekeeping gap was −0.081 SD in prefrontal cortex, −0.070 in amygdala and −0.069 in
hippocampus, each donor interval excluding zero; two smaller cortex series gave small gaps of the same sign. In blood
and four brain regions of the same donors (Lunnon et al. 2014), dispersion was lower at housekeeping promoters in
every tissue, and blood exceeded each brain region by 0.07-0.10 SD (Fig. 1c, d); in that series tissue goes with
array slide, so the contrast stays confounded with batch (Supplementary Note 5).

![Figure 1](../docs/figures/tissue_contrast.png)

**Figure 1. Essential and housekeeping promoters drift less than matched CpGs in human blood and cortex.** (a) Set
minus matched CpGs (same island status and young-level decile), in SD of four drift measures (binary entropy,
dispersion, |mean change| and relative entropy, each as an age slope), Hannum blood (656 donors) and Jaffe cortex
(213 adult controls); 95 % donor-bootstrap intervals. (b) Blood minus cortex for each set and measure; grey marks a
difference whose interval includes zero. (c) Same donors (Lunnon): between-person dispersion gap in blood and four
brain regions. (d) Blood minus each brain region. Sizes in the text are the relative-entropy rows; binary entropy
overstates the gap. Gap as in Box 1: below zero, the set drifts less than comparable CpGs.

### The gap is not made by the matching, the cell mix, the array or its preprocessing

**Placebo gene sets do not produce a shield.** We passed 200 random gene sets of the same sizes, drawn from genes
outside all three sets, through the same matching. Their means sat at +0.01 to +0.05 SD, and none of the 200 draws
reached any essential set's gap, in blood or cortex, on any of four measures (Fig. 2).

**Cell composition does not make the gap.** Holding 11 of 12 reference-based blood-cell fractions left the blood
housekeeping gap unchanged (−0.152 → −0.152 SD). The gap was present inside sorted CD14+ monocytes of 1,202 people
(−0.10 SD) and small in CD4+ T cells (−0.015 SD), so its size varies between cell types (Supplementary Note 6).

**Probe design and preprocessing do not make it either.** Masking unreliable probes moved no essential-set gap by more
than 0.012 SD. Rebuilding Jaffe's cortex series from its raw arrays strengthened the housekeeping gap (−0.064 deposited
against −0.081 rebuilt), so a gap's size carries a few hundredths of an SD of preprocessing uncertainty. In
whole-genome bisulfite reads, discordant reads accumulated more slowly with age at housekeeping promoters than at
look-alikes (white blood cells −0.059 SD), so the shield is not an averaging artefact of arrays. Our claims rest on
intervals that resample donors, animals or cultures and on the placebo sets; the set-label p-values in the result
tables do not test an association with age (Supplementary Note 6).

![Figure 2](../docs/figures/placebo_sets.png)

**Figure 2. Placebo gene sets do not produce a shield.** For each gene set, 200 random gene sets of the same size,
drawn from genes outside all three sets, were passed through the same
island × young-level matching in (a) Hannum blood and (b) Jaffe cortex. Grey: mean and central 95 % of the 200 placebo gaps; blue: the real set's gap, for core-essential, housekeeping and non-essential genes on four drift measures. Gap as in Box 1: below zero, the set drifts less than comparable CpGs.

### The shield across tissues, platforms and species

**The shield is present in most tissues and species tested.** Across 56 independent cohort-tissue series on one
measure (37 human, 19 mouse), the housekeeping gap was negative in 45; 27 intervals over donors or animals lie below
zero and none above it (Supplementary Fig. S22).

**Among human tissues, the gap varies in size and does not follow turnover.** In nine GTEx tissues it ranged from
−0.18 SD in colon and −0.13 in whole blood to about 0 in skeletal muscle and testis, the tissue that renews fastest.
Tissues rebuilt from raw arrays agreed: normal colon of 206 people carried the gap (−0.17, −0.27 to −0.09), while
three breast cohorts carried little of it (−0.05 to +0.00), and retina and neuronal nuclei showed none
(Supplementary Note 7).

**The shield is weaker in diseased lung.** Disease-free lungs carried a strong gap (−0.26 SD, −0.45 to −0.13). Tissue
next to lung tumours (−0.07 to −0.11) and lungs with idiopathic pulmonary fibrosis (−0.08, −0.22 to +0.05) carried a
weaker one. Smoking does not account for the difference: within disease-free lungs the gap was −0.26 in never-smokers
and −0.19 in ever-smokers (Supplementary Note 7).

**Mouse tissues carry the shield on several platforms.** By reduced-representation bisulfite sequencing (RRBS), six
tissues gave −0.08 to −0.24 SD (Thompson et al. 2018) and whole blood −0.30 (Petkovich et al. 2017), and BXD liver on
the mammalian array gave −0.30. In 11 tissues of the same mice (Huang et al. 2025), renewing tissues appeared more
shielded than post-mitotic ones, but the ordering vanished once array chip was held (+0.02, −0.06 to +0.19)
(Supplementary Note 7).

**Across 65 mammals the shield is the rule.** In 139 species-tissue groups of the Mammalian Methylation Consortium,
the housekeeping gap was negative in 88 % (mean −0.12 SD), and in 73 % among CpGs whose young level lies between 10
and 90 % (Fig. 3).

![Figure 3](../docs/figures/species_shield.png)

**Figure 3. The shield across 65 mammals.** (a) The housekeeping gap (relative-entropy slope) of each species
within each tissue, tissues with at least four species shown separately and the rest pooled; black bars are tissue
medians, labels give the number of species and the share below zero (Mammalian Methylation Consortium array). (b)
All 139 species-tissue groups: 88 % lie below zero. (c) Change of the gap per natural-log unit of maximum lifespan,
weight and tissue held (95 % interval); the housekeeping coefficient (+0.031, or +0.071 per tenfold lifespan; p 0.04)
vanishes off the 0 % floor (+0.004, p 0.83; Supplementary Fig. S7). Gap as in Box 1: below zero, the set drifts less than comparable CpGs.

### Chromatin accounts for most of the shield in blood and less in cortex

**Active chromatin accounts for most of the gap in blood and for 25 to 44 % in cortex.** In blood, 80-85 % of
essential and housekeeping CpGs sit in active TSS states, against 38 % of background CpGs. Adding the tissue's own
reference chromatin state (Roadmap chromHMM) to the matching removed 83-91 % of the blood housekeeping gap and 25 % of
the cortex gap. In cortex, sorted neuron and glia accessibility together with the state removed 56 %, and with the
gene's expression decile also held the gap fell to −0.019 SD (77 % removed) (Fig. 4; Supplementary Note 8). This
matching may be partly circular, because active chromatin and an unmethylated promoter can both be outcomes of the
same protection.

**Essentiality itself adds little once chromatin and expression are held.** Regressing drift on a gene's DepMap
essentiality left no remainder in blood (−0.007 SD per unit) and a small one in cortex (+0.022) (Supplementary
Fig. S15).

**Drift concentrates where the shield is absent.** Among the 5 % of CpGs whose between-person spread rises fastest
with age, Polycomb-repressed CpGs in blood carried 2.1 times their expected share and housekeeping promoters 0.42×; in
cortex every class lay between 0.71× and 1.32× (Supplementary Fig. S2).

![Figure 4](../docs/figures/chromatin_match.png)

**Figure 4. Chromatin state accounts for most of the gap in blood and less in cortex.** Housekeeping and
core-essential gaps (SD) matched on island × young level, then with the tissue's own Roadmap chromHMM state, the
other tissue's state, blood's second map (neutrophils, E030) and, in cortex, sorted neuron and glia accessibility.
(a) State composition of set and background promoter CpGs in blood (E062). (b) Hannum blood and Jaffe cortex,
relative-entropy slope. (c) Lunnon's tissues of the same donors, between-person dispersion (no age slope).
(d) Share of the housekeeping relative-entropy gap removed by the own state, sorted accessibility and both. 95 %
intervals resample the set's genes; all shares are listed in Supplementary Table S2. Gap as in Box 1: below zero, the set drifts less than comparable CpGs.

### The shield follows promoter expression measured in the same samples

**Where expression and methylation come from the same samples, the gene's own expression accounts for most of the
housekeeping gap.** Adding the decile of each gene's expression to the matching removed 82 % of the gap in sorted
monocytes of 1,202 people (−0.099 → −0.017 SD), 72 % in fibroblasts grown for up to 79 population doublings (−0.102 →
−0.028) and 71 % in epidermis on both array types (−0.106 and −0.105 → −0.031). It removed all of the core-essential
gap in each (Fig. 5a; Supplementary Note 9).

**Genes outside every gene set are shielded in step with their expression.** Among the 11,678 such genes in
monocytes, drift relative to matched CpGs fell from +0.07 SD in the lowest expression decile to −0.20 in the highest,
and drift fell with expression in fibroblasts and epidermis as well (Fig. 5b). In these cells the shield follows how
strongly a promoter is used, whether or not the gene is essential. CD4+ T cells, which have almost no gap, show no
such gradient.

**The pattern repeats between single cells.** In muscle stem cells of three young and three old mice, age added less
cell-to-cell variation at housekeeping promoters than at matched ones (−0.056 SD), about half of it accounted for by
the gene's expression in those cells. With three mice per age this is a first indication (Supplementary Note 9).

![Figure 5](../docs/figures/expression_shield.png)

**Figure 5. The shield follows expression measured in the same samples.** (a) Housekeeping promoter CpGs minus
matched CpGs (SD of the relative-entropy slope; 95 % intervals from resampling the set's genes), with CpGs matched
on island status and starting level (grey) and with the decile of the gene's own expression in the same samples
added (orange); the share of the gap removed is printed. Slopes are on age in monocytes and epidermis and on
population doublings in fibroblasts. (b) Genes outside every gene set: drift of their promoter CpGs relative to
matched CpGs, by decile of the gene's expression in the same samples (mean and 95 % interval). Gap as in Box 1: below zero, the set drifts less than comparable CpGs.

### Essential promoters lose methylation faster and rest lower

**Essential island promoters lose methylation faster than look-alikes and so rest at a lower level.** In a two-state
model of gain and loss (Methods), pooled per gene set in blood, the housekeeping loss rate was +0.0018 per decade
higher than that of look-alikes (+0.0009 to +0.0026) and the gain rate 0.0012 lower; in cortex the loss rate was
+0.0042 higher. The faster loss persisted among promoters in the active-TSS state, while the lower resting level was
largely chromatin: adding the state to the matching shrank it by about four fifths in blood (Supplementary Note 10;
Supplementary Fig. S24).

### The shield goes with cell division

**Where batch cannot make the contrast, the shield is larger in dividing cells.** In one mouse cohort whose colon and
hippocampus ran on the same flowcells, the housekeeping gap was −0.19 SD in colon and −0.08 in hippocampus (difference
−0.11, −0.22 to −0.09), and off the 0 % floor only colon kept it (−0.30 against +0.00) (Fig. 6). In nuclei sorted
from human cortex, NeuN−/SOX10− glia exceeded neurons of the same 65 donors by −0.055 (−0.121 to −0.007). The
oligodendrocyte lineage did not differ from neurons on arrays or by whole-genome sequencing, so the glial excess rests
on one fraction of one series (Supplementary Note 11).

**Neurons carry at most a small gap.** In sorted neuronal nuclei it was −0.021 SD in one series and −0.030 with chip
intercepts in a second (GSE112179), and in both it cannot be told from zero once chip is held and donors are
resampled (Supplementary Note 11).

**In culture the shield accrues with division, and without division there is no drift to shield.** In fibroblasts
driven to replicative senescence on shared chips, essential and housekeeping promoters carried less than half the
squared drift of matched CpGs (share −0.58, −0.60 to −0.55), and a second series of fibroblasts and stromal cells
repeated this (−0.39). Fibroblasts held confluent for six months showed no drift, and no gap exceeded 0.02 SD. A
fibroblast line immortalised with telomerase, which divides without approaching senescence, carried a housekeeping
gap of −0.134 SD per doubling, and passaged fetal astrocytes −0.102. The mortal cells of the telomerase line gave
only −0.029, which we cannot explain (Fig. 6; Supplementary Note 11).

**Division-linked loss of methylation spares housekeeping promoters.** At the 678 solo-WCGW CpGs of HypoClock, which
lose methylation with each division, loss rose with population doublings in all six culture series (1.86 percentage
points per 10 doublings in seven primary lines, 1.56 in five fibroblast lines), and arrested cultures lost none (−0.06
per 10 days). Housekeeping solo-WCGWs lost less than matched ones, with replication timing matched (−0.35 and −0.22
points per 10 doublings in the two series; below zero = less loss), and part of their advantage comes from
replicating early (Supplementary Note 11).

**Across tissues, the size of the gap does not order by turnover.** Testis and muscle in GTEx and Huang's mouse
tissues within chip break any ranking, and among renewing tissues of the same adults no ordering was resolved once
chip was held. None of these contrasts separates selection among dividing cells from maintenance coupled to
replication (Supplementary Note 11).

![Figure 6](../docs/figures/division_shield.png)

**Figure 6. The housekeeping gap in dividing and non-dividing cells.** Housekeeping promoter CpGs minus matched CpGs
(SD of the relative-entropy slope; 95 % intervals), in series where the compared groups share chips or flowcells.
Blue: cells that divide; orange: cells that do not. Mouse colon and hippocampus of one cohort (mice resampled);
NeuN−/SOX10− glia and neurons sorted from the same human cortices (donors resampled together) and neurons of a
second series with chip intercepts (donors resampled); the oligodendrocyte lineage and neurons of the same cortices
by whole-genome bisulfite sequencing (donors resampled together); cells in culture (cultures resampled within line,
except untreated fibroblasts, whose interval resamples genes); confluent fibroblasts kept from dividing (the two
donors whose arrays are not ordered by time along the chip; genes resampled). Slopes are on age in tissues and
nuclei, on population doublings in culture and on months in confluent cultures, so sizes are compared within a
block. The glial excess is not seen in the oligodendrocyte lineage by either platform. Gap as in Box 1: below zero, the set drifts less than comparable CpGs.

### The shield within one person over time

Per person, we scored drift B at look-alike promoters (each person against everyone else), the shield share F (the
share of that drift that essential promoters avoid; more negative means a stronger shield) and the signed shift S
(Methods).

**Within the same people followed for up to 20 years, housekeeping CpGs change less in direction than look-alikes.**
In SATSA blood rebuilt from 1,072 raw arrays of 444 people, the within-person housekeeping gap in directed change was
−0.14 SD. The shield share F fell by 0.08 per decade within a person (−0.18 to +0.02), against −0.26 between people,
so the size within a person is not settled; its direction agrees with every cross-sectional cohort (Supplementary
Note 12; Supplementary Fig. S25).

### Mitotic clock scores are associated with methylation deviation across the methylome, most at housekeeping promoters

**Published clocks agree only partly on who is ageing fast.** Across 60 rebuilt tissue groups we scored 44 clocks
that keep at least 90 % of their weight measured. Horvath's pan-tissue clock tracked age in nearly every group (median
r 0.86), but once age was removed the valid clocks of a group agreed only partly (median correlation of accelerations
0.48; Supplementary Fig. S23).

**Clocks that count cell divisions call people with a stronger shield older for their age in nearly every non-brain
tissue.** In 57 rebuilt tissue groups from 28 studies, with every CpG any mitotic clock reads left out of B and F,
each of six mitotic clocks went with a stronger shield: epiTOC1 in all 31 groups where it passed coverage, epiTOC2 in
33 of 34 (median r −0.51), and HypoClock, which shares no CpG with the epiTOC clocks, in 24 of 27 (+0.31, read in its
own direction, since its score falls with division) (Fig. 7). With clock, B and F adjusted alike for array signal,
chip and global methylation, the median r for the three epiTOC clocks was −0.52 to −0.53.

**These clocks track how far a person's methylome deviates from their peers, most of all at housekeeping promoters.**
At a given background deviation, epiTOC2 was related to the deviation of housekeeping promoter CpGs, other promoter
CpGs and non-promoter CpGs with median partial r −0.49, −0.34 and −0.42; housekeeping minus other promoters was
−0.071 (−0.113 to −0.029). HypoClock showed no housekeeping margin (Supplementary Note 13).

**Pace-of-ageing clocks show no link.** Across tissue groups, DunedinPACE (median r −0.07) and Horvath's clock (−0.10)
were weakly linked, and trait predictors used as negative controls sat at −0.01. In the women of EPIC-Italy,
accelerations agreed only within clock generation; first-generation clocks went with a stronger shield (r −0.23 to
−0.36), epiTOC1 tracked it closely (r −0.63), and GrimAge and DunedinPACE were unrelated to it (|r| ≤ 0.09; Fig. 8).
In sorted neurons, which do not divide, the two available series disagreed. Clocks retrained on simulated change keep
70-80 % of their accuracy from each CpG's direction and 0-10 % from undirected noise (Supplementary Note 13).

![Figure 7](../docs/figures/clock_drift.png)

**Figure 7. What clocks read of drift, tissue by tissue.** Each dot is one clock in one rebuilt tissue group (57
groups): the correlation of the clock's acceleration (prediction minus the age trend in the group) with each person's
shield share F (a) and drift at look-alike promoters B (b), both scored against everyone else in the group; clocks
coloured by generation, bars at the median. How to read: a dot below zero in a means the clock calls people with a
stronger shield older for their age in that tissue. Correlations of ±1 come from clocks that are constant or nearly
so in small groups.

![Figure 8](../docs/figures/clock_panel.png)

**Figure 8. Clocks of four generations in the same women (EPIC-Italy, arrays rebuilt without the design-flag
mask, failed arrays left out).** a, correlation between clocks' accelerations (prediction minus the age trend), clocks
ordered by clustering, generation in the side strip. b, each clock's acceleration against drift at look-alike
promoters (B), the shield share (F) and the absolute gap (P). c, odds ratio per SD for breast cancer diagnosed over 2
years after the draw: circles, the clock alone (coloured by generation); squares, the shield share F once that clock
and B are in the model (filled for the pre-specified PhenoAge); 109 matched sets, 95 % intervals over matched sets.
d, per woman, how far the adult clocks disagree (SD of their standardised accelerations) against B and F. How to read:
a red block in a is a group of clocks that call the same women old for their age; a blue cell in b means the clock
calls women with a stronger shield old for their age.

### Further analyses

**Heterozygous loss of Tet3 weakens the shield in mouse brain.** Against same-chip wild types, the housekeeping shield
share F rose toward zero by +0.17 in cortex and +0.25 in striatum, and essential promoters gained methylation. Tet1
knockout, in a separate study on another array, strengthened the shield (F −0.11 to −0.17). Each is one study of eight
mutants per tissue in bulk tissue (Supplementary Note 14; Supplementary Figs. S3, S4).

**Further tests bound what the shield is.** It persisted through transient reprogramming (F −0.016, p 0.25), showed no
resolved relation to species lifespan off the 0 % floor (+0.004 per log-unit, −0.036 to +0.044), and had no clear
counterpart in the variability of expression. Within single DNA molecules, the entropy of four-CpG epialleles rose
more slowly with age at housekeeping promoters (white blood cells −0.20 SD). The tests of selection among cells
(clones, culture trajectories, clonal haematopoiesis, transplantation, caloric restriction) were inconclusive
(Supplementary Note 15).

**Drift at unprotected promoters was not robustly associated with later breast cancer.** In EPIC-Italy, 127 arrays
whose raw signal had failed, all in the breast part of the study, drove an apparent association. Without them (718
people), the adjusted odds ratio per SD of look-alike drift B for breast cancer diagnosed over 2 years after the draw
was 1.14 (0.91-1.44) on the authors' processed data and 1.01 (0.75-1.36) on arrays rebuilt from raw files
(Supplementary Note 16; Supplementary Fig. S26).

## Discussion

Age-related methylation drift is not uniform. With island status and starting level matched, essential promoters
drift less than look-alike CpGs in most tissues and species tested, by a modest margin (about 0.15 SD in blood, 0.06
SD in cortex, near zero in some tissues and cell types) that the matching, cell composition, probe design and
normalisation do not produce.

The qualitative suggestion belongs to Teschendorff, West and Beck (2013), who drew on the finding of West et al.
(2013) that drift falls on genes of low network connectivity, and Day et al. (2013) already linked age-related
methylation change with tissue-specific expression and chromatin state. Matched on island status and starting level,
the protection becomes a size that can be compared across tissues and species and tested against a null. That size
follows how strongly a promoter is used and whether the cells divide, and clocks of cell division read it.

**The shield belongs to active promoters.** In sorted monocytes, in epidermis and in cultured fibroblasts, three
systems from different laboratories, matching on the decile of the gene's own expression removed 71 to 82 % of the
housekeeping gap and all of the core-essential one, and genes that belong to no gene set were shielded in step with
their expression. Essential and housekeeping
genes are therefore shielded in proportion to their expression, and a gene set adds little beyond promoter activity;
whether expression causes the protection or only marks it is not shown. This is close to what Day et al. (2013)
described; the matched design adds the share explained and the gradient outside the sets. Drift concentrates in the
mirror image: in blood the CpGs whose spread rises fastest are Polycomb targets, the known age-hypermethylated
programme (Teschendorff et al. 2010; Rakyan et al. 2010; Slieker et al. 2016), so calling blood drift "stochastic"
fits only the part outside that programme. The kinetic fits add a direction: essential island promoters lose
methylation faster than look-alikes, also among promoters that share the active-TSS state, and so rest lower.

**The shield is larger in some dividing cells and tissues.** In series where batch cannot make the contrast, the gap
is more than twice as large in colon as in hippocampus of the same mouse cohort, larger in glia than in the same
donors' neurons, large in fibroblasts driven to replicative senescence, and absent, with drift itself, in cultures
kept from dividing for six months. It accrues per doubling in fibroblasts immortalised with telomerase, so the
approach to senescence is not needed. Vaidya et al. (2023) tie methylation entropy to stem-cell division across mouse
tissues, which points the same way. Division is no general rule, though: human testis, which renews fastest, shows no
gap, and the ordering of Huang's 11 mouse tissues vanishes within chip. Two readings fit the contrasts that hold.
Cells whose active promoters have drifted may be lost from a dividing population (selection), or maintenance at
active promoters may be coupled to replication. Nothing in hand separates the two: steady selection per doubling and replication-coupled maintenance both
predict a constant gap per doubling, and the series that track lineages or clone sizes are under controlled access.
Expression may mark the promoters at which either process acts.

**Tet3.** Halving Tet3 in mouse brain makes essential promoters gain methylation and weakens the shield against
same-chip wild types, while losing Tet1 in another study does not. Krepelova et al. (2025) showed that impaired TET
activity drives intestinal drift; our data are consistent with it and place the effect at essential promoters in
bulk brain tissue. Faster removal that needs replication to dilute methylation would be one form of
replication-coupled maintenance; we have not tested this.

**Mitotic clocks track overall deviation, most at the shield.** Six mitotic clocks called people whose housekeeping
promoters drifted less than their look-alikes older for their age in nearly every non-brain tissue where they could
be scored, including HypoClock, whose CpGs lie in partially methylated domains and share none with the epiTOC clocks.
Matched promoters outside the housekeeping set and matched CpGs outside promoters carried the association more
weakly, so these clocks follow how far a person's methylome as a whole deviates from their peers, with a modest
additional share at housekeeping promoters. Pace-of-ageing clocks such as DunedinPACE showed no such link, and in one
cohort clock accelerations agreed only within generation. Which part of drift a clock reads is therefore one source
of the disagreement between clocks. Whether these clocks fail to read the shield in cells that no longer divide is
unsettled, since the two sorted-neuron series disagree.

**Further results.** Off the 0 % floor no relation of the shield to species lifespan is resolved, in line with
Crofts et al. (2026); the shield persists through transient reprogramming and has no clear RNA counterpart. In
EPIC-Italy, an association of drift at look-alike promoters with later breast cancer came largely from arrays whose
raw signal had failed. Without them the adjusted estimate was 1.14 (0.91 to 1.44) on the authors' processed data and
1.01 on rebuilt arrays, so drift B is not a marker of breast-cancer risk on this evidence.

**Limits.** (i) Processing moves results of this size. Effects of 0.02 to 0.1 in a gap are near the ±0.05 SD
preprocessing uncertainty, a shield in one cultured series vanished on rebuilt arrays, and the breast-cancer
association came from arrays with failed signal that the usual detection check passes. Every array series with
public raw IDATs was therefore rebuilt; Hannum, Lunnon, GTEx, MESA and the mammalian consortium keep the authors'
processing (Supplementary Note 4). (ii) Array chip, the slide on which samples are hybridised together, confounds
several contrasts; those that chip fully determines are reported as unidentifiable, and the evidence for division
rests on the series where it does not. (iii) Each line of that evidence is narrow: two tissues of one mouse strain,
one glial fraction of two, one immortalised line and astrocytes of two donors. (iv) Matching on chromatin or
expression may be circular, since an active, unmethylated promoter and its chromatin state may both be outcomes of
the same protection. (v) The Tet3 result is one study of 16 mice per tissue on one array; the Tet1 comparison uses
another array and homozygous mutants. (vi) Cell mix, body mass index, smoking and batch confound per-person
methylation outlier burdens (Seeboth et al. 2020); our within-sample contrast removes about half of the slide-batch
excess, so batch must be held in every per-person use. (vii) Most tissues have only the gap itself: chromatin
state, expression from the same samples and gain and loss rates were available in a few systems, and read-level
epiallele entropy in one atlas (Supplementary Table S5). (viii) Bisulfite arrays and RRBS read
5-hydroxymethylcytosine as methylation. It is abundant in neurons and is the product of the TET enzymes, so the Tet1
and Tet3 shifts, the loss rates in cortex and the neuron-glia difference cannot be assigned to 5-methylcytosine
alone.

In sum, promoters of essential and housekeeping genes drift less with age than matched CpGs by a modest,
reproducible margin. Most of that margin is what the promoter's own activity predicts. It is larger where cells
divide, small and unresolved in neurons and absent, with drift itself, in cultures kept from dividing. Clocks of cell
division read it in nearly every non-brain tissue tested; pace-of-ageing clocks do not. Whether selection among
dividing cells or maintenance coupled to replication produces it is the question the next experiment should answer,
with lineage-tracked or clonal cultures in which promoter activity is measured in the same cells.

## Methods

### Analysis practices

The same rules apply to every series; the subsections below give the details.

- **Raw data, one preprocessing.** Every array series with public raw (IDAT) files is rebuilt from them with one
  pinned SeSAMe recipe; deposited beta values are used only where no raw files are public (GTEx, whose raw arrays are
  under controlled access, and the older cohorts listed under Preprocessing), and such results are labelled as
  deposited wherever they appear.
- **One platform per estimate.** Arrays of different platforms (450k, EPIC, EPIC v2, mouse and mammalian arrays) are
  never pooled; a study measured on several platforms is analysed as separate series. EPIC v2 replicate probes are
  averaged per CpG.
- **Sample and CpG quality.** Arrays detected below 90 % are excluded, and so are arrays whose mean signal is below a
  quarter of the series median (a failed hybridisation can still pass detection); one array per donor and group (the first when a
  donor was arrayed more than once); only CpGs measured in every array of a group are used, so nothing is imputed and
  the set and its controls share one quality-passing universe.
- **Batch and chip.** Batch, centre and other technical variables are held where given; every age slope is fitted a
  second time with chip intercepts, and how far age is confounded with chip is tabulated for every series. A contrast
  that chip fully determines is reported as unidentifiable.
- **Matching and scale.** Each gene set is compared with CpGs of the same island status and young-level decile, in SD
  of the drift measure over all CpGs; results are also given off the measurement floor (CpGs starting between 10 and
  90 %), on the all-CpG scale.
- **Uncertainty.** Intervals resample donors (or animals, or cultures), each resample scaled by the full sample's
  spread; an interval is not given when fewer than half the resamples leave enough degrees of freedom. A second interval
  resamples genes. Claims rest on the donor intervals. P-values that permute or cluster set labels over CpGs or genes
  hold the samples fixed; they reached small values with ages shuffled, so they do not test an association with age
  and are not used as evidence.
- **One analysis for all series.** The age-slope series run through one shared program driven by a description file
  per dataset (sample fields, covariates, groups), so no series is processed its own way.
- **Controls and review.** Random gene sets of the same size go through the same matching (placebo sets); code and
  claims were reviewed by independent agents of two model families before results were relied on.
- **Epigenetic clocks.** Clocks are scored on a lighter preprocessing of the same raw files, without detection masking,
  so that no clock CpG is dropped and imputed; the share of each clock's weight that is measured is reported, EPIC v2
  uses shared-probe clocks, and clock ages are compared as acceleration within a series, never across platforms.

### Datasets

All data are public; Supplementary Table S1 lists every dataset with its accession, platform, whether deposited
or rebuilt values were used, and the analyses that read it. The main human cohorts are Hannum blood (GSE40279, 450k,
656 donors aged 19-101), Jaffe prefrontal cortex (GSE74193, 450k, 213 adult controls aged 21-85), Lunnon blood and
four brain regions (GSE59685), GTEx nine tissues (GSE213478, EPIC), SATSA (E-MTAB-7309), EPIC-Italy (GSE51032) and
SJLIFE (GSE314261; Eulalio et al. 2026); read-level WGBS is from GSE186458. Series added from the repository search, all rebuilt from
raw files, are epidermis with RNA-seq of the same women (E-MTAB-8993, E-MTAB-8992, E-MTAB-8995), fibroblasts with
and without telomerase (GSE268145), four tissues of the same adults (GSE280465; Apsley et al. 2025), orbitofrontal cortex (GSE254293; Fröhlich et al. 2024),
passaged astrocytes (GSE202554; Higgins-Chen et al. 2022), astrocytes immortalised with telomerase (GSE226079; Minteer et al. 2023), three brain regions of about 300 donors (GSE349373), sorted cortical neurons
(GSE112179; Pai et al. 2019) and senescent fibroblasts and stromal cells (GSE227160; Kwiatkowska et al. 2023). Further series are sorted cortical nuclei
(GSE279509, Walker et al. 2025; GSE66351, Gasparoni et al. 2018), a second cortex series (GSE252501; White et al. 2024), fibroblasts made senescent in three ways (GSE197723),
arrested fibroblasts (E-MTAB-15859), mouse colon and hippocampus by RRBS (GSE233734, Olecka et al. 2024; GSE304754), MESA monocytes and
T cells with expression (GSE56046, GSE56045, GSE56581, GSE56580), fibroblast cultures with RNA-seq (GSE179847,
GSE179848; Sturm et al. 2022) and a breast case-control series (GSE283951; Sokolowska et al. 2025). Mouse and mammal data are the Mammalian Methylation Consortium
(GSE223748), Huang et al. 2025 (GSE279437), RRBS series GSE80672, GSE120132 and GSE121141, and BXD liver on the mammalian array
(GSE199979; Mozhui et al. 2022); Tet1 mutants are
GSE271375. Chromatin references are Roadmap 15-state chromHMM (E062, E030, E073) and sorted neuron and glia ATAC
(GSE96614). SHA-256 checksums of all 753 downloaded archive files are kept in the repository.

### Gene sets and promoter CpGs

Promoter windows, annotation sources, genome builds and the SATSA quality rules are given after Supplementary Table S1. Core-essential (CEGv2; Hart et al. 2017) and non-essential (NEGv1; Hart et al. 2014) genes are from the Hart lab's
CRISPR screen reference sets, matched by Entrez
ID; housekeeping genes from Eisenberg and Levanon (2013), matched by RefSeq accession, then symbol. Mouse genes were
reached through MGI orthologs. For the 450k cohorts each tissue used about 109,000 autosomal promoter CpGs: every
CpG in a promoter of a gene in the three sets (6,891 core-essential, 42,173 housekeeping and 4,945 non-essential in cortex; 6,884, 42,133 and 4,935 in blood) and a
fixed random background of 60,000 promoter CpGs. Placebo, hotspot and composition analyses used all autosomal
promoter CpGs. For DepMap essentiality we used the mean CRISPR gene effect (DepMap 24Q4 Public, CRISPRGeneEffect.csv) among genes at 1+ TPM in 50+ of 54
GTEx v8 tissues (gene median TPM).

### Preprocessing

Every array series with raw IDAT files on GEO is rebuilt with one pinned recipe (SATSA and Gill earlier with methylprep 1.7.1), R SeSAMe 1.24.0 (R 4.4.3,
sesameData 1.24.0): `prepSesame("QCDPB")` for human arrays (the mouse and mammalian arrays use SeSAMe's recipes for those platforms, TQCDPB and SHCDPB), that is the quality mask, channel-switch inference, non-linear dye-bias
correction, pOOBAH detection masking and noob background correction (Triche et al. 2013; Zhou et al. 2017, 2018);
samples detected below 90 % are excluded (counts per series in Supplementary Note 3). Three series were first rebuilt with methylprep 1.7.1 in
SeSAMe-like mode; on Jaffe's cortex the two implementations agreed within 0.004 SD. Results from cohorts with no
raw IDATs on GEO (Hannum, Lunnon, GTEx, the sorted-cell MESA series, GSE41037 and the mammalian consortium's
superseries) rest on the authors' processing and are marked as not rebuilt wherever they are reported; their
normalisation is the authors' (GTEx noob and BMIQ; SATSA functional normalisation). Rebuilt arrays receive only
SeSAMe's per-sample steps, with no between-sample normalisation (no quantile, BMIQ or functional normalisation);
each sample's beta distribution is compared with its series' median (R103). Effects are estimated
within one dataset and platform, with two exceptions that pool platforms inside one study with a term for it:
SATSA's 450k and EPIC waves (a chip-change term per pair of draws; the 450k-only rebuild is reported beside it) and
the transplant series' batches (batch terms; each donor-recipient pair within one batch). Supplementary Table S4 lists,
for every analysis, the platform, processing, the source of any second track (chromatin, expression, outcome) and
whether it comes from the same samples, the same study or another study. Quality control follows one written practice (Supplementary Note 4): every series has a sample flow from deposited
samples to IDAT pairs, QC and model rows; arrays are excluded on detection, with the bisulfite-conversion index,
intensities and each sample's beta distribution recorded beside it; set and background CpGs share one quality-passing
universe fixed before any group comparison, so missingness cannot differ between them; within each series the leading
principal components are decomposed by chip, row and position, and each design variable's confounding with chip is
measured; a contrast that chip fully determines is reported as unidentifiable and left unadjusted. Technical covariates were removed in every age slope (blood: plate, site, sex, ancestry; cortex: plate,
sex, ancestry, neuron fraction; other cohorts as available). RRBS CpGs were kept when covered at least 10 times in 90 %
of a tissue's samples.

### Drift measures

No differentially methylated positions or regions are called. For each CpG we fitted, with covariates, the age slope of (i) relative entropy from the young state, (ii) binary
entropy H(m) = −m log2 m − (1−m) log2(1−m), (iii) between-individual dispersion |residual| / sqrt(m̄(1−m̄)), and (iv)
the absolute age slope of the mean. Relative entropy is the Kullback-Leibler divergence KL(x ‖ m_young), in bits,
between a sample's methylation level x and the young reference level m_young at the same CpG, treated as Bernoulli
probabilities: KL = x log2(x / m_young) + (1 − x) log2((1 − x) / (1 − m_young)); its age slope ("kl_slope") is the headline measure. The young reference m_young is the mean of the youngest fifth of donors by age in each cohort; these donors stay in the slope fit, and the same reference sets the young-level deciles used for matching. Relative entropy counts a move up or down alike, assumes no
destination, weighs a move away from an extreme level more, as binomial sampling does, and is close to the squared
standardised deviation, so it carries both mean change and spread. Binary entropy was the first measure used; because
it reads a loss of methylation at a low-methylated site as a gain in order, it overstated the gaps
(Supplementary Note 1, Table S2). Every analysis whose headline rested on entropy was rerun with all four measures side by side
on the same seeds.

### Matched comparison

Each set's CpGs were compared with all other CpGs in the same stratum of CpG-island status (fixed by sequence) and
young-reference methylation decile, the matched control CpGs ("look-alikes"). With s_k the set's CpGs in stratum k,
c_k the controls there, n_k = |s_k| and v̄ a mean of the per-CpG measure v (an age slope), the gap is
G = Σ_k n_k (v̄(s_k) − v̄(c_k)) / (Σ_k n_k · SD(v)), SD(v) taken over all CpGs analysed. P-values computed with the samples fixed, by permuting set labels among CpGs or by summing residuals per gene with a
cluster-robust error, measure how consistently a set differs from its look-alikes and say nothing on whether the
difference comes with age: with ages randomly shuffled they still reached small values (field mouse liver, five shuffles, p from
3·10⁻¹⁷ to 0.012). They are therefore not used as evidence; every claim rests on intervals that resample donors,
animals or cultures. Intervals came from 200 donor bootstraps, each resample divided by the full sample's
spread (an earlier version divided by each resample's own spread and drew intervals toward zero). Series run through the shared program carry both a donor (or animal) interval and a gene-resampling interval; the expression-matched analyses resample the set's genes 200 times with the samples held fixed, which shows stability over genes, not the sampling of donors. For the three per-doubling series without expression data, a second interval resamples cultures within each line (200 resamples). Donors are resampled, both arrays of a donor together, in the glia-neuron and tissue-pair contrasts (400 resamples), and mice in colon and hippocampus (200 per tissue, independently). For blood minus
brain, the two lifespan cohorts were resampled independently and Lunnon's tissues with the same resampled donors.
Probe design (type I/II), reference chromatin state, or cell-type accessibility quartiles were added to the strata
where stated. Effects across tissues and species were compared only on size-matched resamples where group sizes
differed (GTEx: 32 donors per resample). Tissues were grouped by cell turnover as renewing (mouse: white blood cells, colon, spleen; GTEx: whole blood, colon, testis), slowly renewing (mouse: liver, kidney, adipose; GTEx: lung, kidney, breast, prostate, ovary) and post-mitotic (mouse: skeletal muscle, heart, frontal cortex, hippocampus, hypothalamus; GTEx: skeletal muscle).

### Per-person scores

For a sample and a reference state m (the young controls, or the other people in the contrast), each CpG's deviation
is d = |x − m| / sqrt(m(1−m)). With the same strata weights as above, P = Σ_k n_k (d̄(s_k) − d̄(c_k)) / Σ_k n_k is the
set's deviation minus its matched controls' in the same sample; B = Σ_k n_k d̄(c_k) / Σ_k n_k is the matched controls'
deviation; F = P / B is the shield share (negative: the set deviates less); S is the same weighted difference of the
signed deviation (x − m) / sqrt(m(1−m)) (positive: the set gained methylation against its controls). Strata holding no
set CpG or no control CpG are dropped. Reliability was estimated by
resampling the set's genes. Group differences in per-sample scores (consortium interventions including Tet3, Tet1, Dnmt3a, chromatin-writer syndromes) were estimated by ordinary least squares with group and covariates, with two-sided t-test p-values. In the reprogramming series, p came from permuting labels within donors. In culture, squared deviations from the earliest samples minus the replicate-culture
noise floor were used, and the gap was regressed on drift and drift × population doublings. Within SATSA, each
person's change between consecutive draws was split into the cohort-wide directed change and the person's departure
from it, whose square was regressed on the interval between draws (slope: divergence per year; intercept: measurement
floor). Within-person slopes of B, F and S carry intervals from 1,000 bootstraps that resample people. The within-person gaps' p-values take genes as units, as for the cross-sectional gaps, and neither they nor the bootstraps resample twin pairs together.

### Gain and loss rates

In the two-state model a CpG gains methylation at rate k_gain and loses it at k_loss, relaxing toward
z = k_gain / (k_gain + k_loss). Pooled per set, the age slopes of donors outside the youngest fifth were regressed on
the young levels (youngest fifth): the intercept estimates k_gain and the negative slope k_gain + k_loss; sets were
compared with look-alikes of the same island status, with 95 % intervals from 200 donor resamples. Per CpG,
m(t) = z + (m0 − z) e^(−λt) was fitted with z in [0, 1] on a log grid of λ (z and m0 by linear least squares at each
λ); CpGs whose fit fixed λ (76-84 %) were compared within island × young-level strata. To hold chromatin, the pooled
fit was repeated on active-TSS CpGs (state 1_TssA of E062 or E073), and the per-CpG strata were extended with the state.

### Chromatin matching and essentiality gradient

Each promoter CpG received its tissue's Roadmap 15-state chromHMM state (blood E062, second blood reference E030,
cortex E073); for cortex, accessibility quartiles (or no peak) in sorted NeuN+ and NeuN− nuclei were added. The share
removed is 1 − (matched gap / island × level gap), with intervals from resampling genes. The essentiality gradient
regressed promoter CpG drift on DepMap gene effect with island status and level held, then chromatin state, then
expression level and breadth (200 gene resamples).

### Expression, division and culture analyses

Expression matching added to the strata the decile of the gene's mean expression in the same samples (monocytes:
the expression-array probe with the highest mean; fibroblasts: mean log2(TPM + 1) over the untreated RNA-seq samples
of the same lines; epidermis: the depositors' TPM table, per array group); CpGs of genes without expression formed
their own class. Outside the gene sets, each gene's mean slope relative to its stratum was correlated with its
decile across genes (Spearman, two-sided). In culture, slopes were fitted on population doublings with a line, donor
or trajectory intercept. Chip intercepts, one term per array slide, were added to every slope as a sensitivity
analysis. For colon and hippocampus, mice were resampled within each tissue. For glia minus neurons, donors with
both fractions were used with sex held; the bootstrap p is two-sided. In the series with four treatments on every
chip (GSE197723), each culture was scored against its chip's two untreated cultures on squared deviations minus a
noise floor estimated from that untreated pair, giving one value per chip and treatment, with a t interval and an
exact sign-flip test over the 12 chips. In the series with every donor on every chip (GSE227160), methylation was
regressed per CpG on donor, chip and treatment, and the squared treatment coefficient minus its squared standard
error estimated the squared change without array noise. In the arrested cultures (E-MTAB-15859), the mean squared
slope per month was compared, per donor, with its value under every reordering of the months. The EPIC-Italy
analysis on arrays processed from raw files matched each case to cancer-free women within 3 years of age, on the
same chip where possible, and used conditional logistic regression with intervals from resampling matched sets.

### Placebo sets, cell composition and multiple testing

Placebo sets drew random genes with a promoter CpG on the array and in none of the three sets, as many as each real set,
200 draws per set and tissue, and passed them through the same matching. Twelve blood-cell fractions per donor were
estimated with EpiDISH's cent12CT450k reference (Teschendorff et al. 2017; Luo et al. 2023) by Houseman projection
(Houseman et al. 2012), and 11 were added to the covariates of every
age slope. Where no reference exists, leading principal components of background CpGs were used, and only for
residual-based measures, since components orthogonal to age cannot change an age slope. No study-wide false-discovery correction is reported: most tabulated p-values are set-label tests with the samples
fixed (see Matched comparison), and resampling intervals carry the inference.

### Outcome models

Incident cancer (EPIC-Italy) and death (SJLIFE) were modelled by logistic regression per SD of each score, with age and
sex (SJLIFE: diagnosis and four treatment exposures), then with mean methylation over all array CpGs, 11 cell fractions
and the score centred within chip. Lag analyses restricted cases to diagnoses over 2 or 5 years after the draw. In EPIC-Italy, controls were the participants without a cancer diagnosis. As a check on the breast-cancer result, the models were also fitted in women only. Arrays whose mean intensity was below a quarter of the series median among arrays passing detection were left out of every analysis, deposited or rebuilt (127 EPIC-Italy arrays; none in any other series).

### Software and reproducibility

The analysis is a Python 3.13 package with dependencies pinned in its lock file (the IDAT reprocessing runs as a separate script under Python 3.11 with methylprep 1.7.1). Every figure and table is regenerated by one command
per figure with seed 42, except the joint outcome models of Supplementary Table S3, which were fitted from the per-person tables. It includes a reimplementation of Meyer and Schumacher's (2024) stochastic clock model, which
reproduces their noise-trained clock on blood (r 0.88 against 0.87). Published clock coefficients come from biolearn
at commit 0d714f5 (each file checked against its hash).

## Ethics

This study reanalyses public, de-identified data. Ethical approval and consent were obtained by the original
studies; no new samples were collected.

## Data and code availability

All datasets are public; GTEx raw array files are under controlled access and were not used. Accessions are listed in Methods and Supplementary Table S1, and Supplementary Table S3 traces each claim to its run and output table. Code, result tables and
figures are at https://github.com/longevity-genie/entropy-age (AGPL-3.0; ported functions of Meyer and Schumacher's
MIT-licensed code keep their attribution). The series descriptions, gap estimates, per-person drift scores and
clock summaries are released as a dataset at https://huggingface.co/datasets/longevity-genie/entropy-age-atlas
(CC BY 4.0). To protect donors, it gives human ages in 5-year bins capped at 90 and holds no per-person clock
predictions.

## References

Apsley AT, et al. 2025. Cross-tissue comparison of epigenetic aging clocks in humans. Aging Cell 24:e14451. doi:10.1111/acel.14451.

Basrai S, et al. 2026. Blood-based epigenetic instability linked to human aging and disease. Nat Commun 17:2754. doi:10.1038/s41467-026-69430-z.

Belsky DW, et al. 2022. DunedinPACE, a DNA methylation biomarker of the pace of aging. eLife 11:e73420. doi:10.7554/eLife.73420.

Bertucci-Richter EM, Parrott BB. 2023. The rate of epigenetic drift scales with maximum lifespan across mammals. Nat Commun 14:7731. doi:10.1038/s41467-023-43417-6.

Browder KC, et al. 2022. In vivo partial reprogramming alters age-associated molecular changes during physiological aging in mice. Nat Aging 2:243-253. doi:10.1038/s43587-022-00183-2.

Catching A, et al. 2026. Single-nucleus multiome analysis in the human prefrontal cortex identifies gene expression and cis-regulatory elements associated with aging. Cell Rep 45:117110. doi:10.1016/j.celrep.2026.117110. Data: Zenodo, doi:10.5281/zenodo.18394349.

Chondronasiou D, et al. 2022. Multi-omic rejuvenation of naturally aged tissues by a single cycle of transient reprogramming. Aging Cell 21:e13578. doi:10.1111/acel.13578.

Crofts SJC, Latorre-Crespo E, Chandra T. 2024. DNA methylation rates scale with maximum lifespan across mammals. Nat Aging 4:27-32. doi:10.1038/s43587-023-00535-6.

Crofts SJC, et al. 2026. A unifying model of stem cell dynamics explains age-related methylation patterns across mammals. Nat Aging 6:1319-1329. doi:10.1038/s43587-026-01125-y.

Day K, et al. 2013. Differential DNA methylation with age displays both common and dynamic features across human tissues that are influenced by CpG landscape. Genome Biol 14:R102. doi:10.1186/gb-2013-14-9-r102.

Durso DF, et al. 2017. Acceleration of leukocytes' epigenetic age as an early tumor and sex-specific marker of breast and colorectal cancer. Oncotarget 8:23237-23245. doi:10.18632/oncotarget.15573.

Eisenberg E, Levanon EY. 2013. Human housekeeping genes, revisited. Trends Genet 29:569-574. doi:10.1016/j.tig.2013.05.010.

Duran-Ferrer M, et al. 2020. The proliferative history shapes the DNA methylome of B-cell tumors and predicts clinical outcome. Nat Cancer 1:1066-1081. doi:10.1038/s43018-020-00131-2.

Endicott JL, et al. 2022. Cell division drives DNA methylation loss in late-replicating domains in primary human cells. Nat Commun 13:6659. doi:10.1038/s41467-022-34268-8.

Eulalio T, et al. 2026. Epigenome-wide analysis identifies DNA methylation mediators of treatment-related cardiometabolic risk in survivors of childhood cancer. Nat Commun 17:1979. doi:10.1038/s41467-026-68689-6.

Foong YH, et al. 2024. TET1 displays catalytic and non-catalytic functions in the adult mouse cortex. Epigenetics 19:2374979. doi:10.1080/15592294.2024.2374979.

Fröhlich AS, et al. 2024. Single-nucleus transcriptomic profiling of human orbitofrontal cortex reveals convergent effects of aging and psychiatric disease. Nat Neurosci 27:2021-2032. doi:10.1038/s41593-024-01742-z.

Gasparoni G, et al. 2018. DNA methylation analysis on purified neurons and glia dissects age and Alzheimer's disease-specific changes in the human cortex. Epigenetics Chromatin 11:41. doi:10.1186/s13072-018-0211-3.

Gill D, et al. 2022. Multi-omic rejuvenation of human cells by maturation phase transient reprogramming. eLife 11:e71624. doi:10.7554/eLife.71624.

Haghani A, et al. 2023. DNA methylation networks underlying mammalian traits. Science 381:eabq5693. doi:10.1126/science.abq5693.

Hannum G, et al. 2013. Genome-wide methylation profiles reveal quantitative views of human aging rates. Mol Cell 49:359-367. doi:10.1016/j.molcel.2012.10.016.

Hart T, et al. 2014. Measuring error rates in genomic perturbation screens: gold standards for human functional genomics. Mol Syst Biol 10:733. doi:10.15252/msb.20145216.

Hart T, et al. 2017. Evaluation and design of genome-wide CRISPR/SpCas9 knockout screens. G3 (Bethesda) 7:2719-2727. doi:10.1534/g3.117.041277.

Heyn P, et al. 2019. Gain-of-function DNMT3A mutations cause microcephalic dwarfism and hypermethylation of Polycomb-regulated regions. Nat Genet 51:96-105. doi:10.1038/s41588-018-0274-x.

Higgins-Chen AT, et al. 2022. A computational solution for bolstering reliability of epigenetic clocks: implications for clinical trials and longitudinal tracking. Nat Aging 2:644-661. doi:10.1038/s43587-022-00248-2.

Holland P. 2024. DNA methylation data of hematopoietic transplantation patients. Mendeley Data, version 1. doi:10.17632/j5krtjfj6y.1.

Hollmann J, et al. 2020. Genetic barcoding reveals clonal dominance in iPSC-derived mesenchymal stromal cells. Stem Cell Res Ther 11:105. doi:10.1186/s13287-020-01619-5.

Holzscheck N, et al. 2020. Multi-omics network analysis reveals distinct stages in the human aging progression in epidermal tissue. Aging (Albany NY) 12:12393-12409. doi:10.18632/aging.103499.

Horvath S. 2013. DNA methylation age of human tissues and cell types. Genome Biol 14:R115. doi:10.1186/gb-2013-14-10-r115.

Horvath S, et al. 2018. Epigenetic clock for skin and blood cells applied to Hutchinson Gilford Progeria Syndrome and ex vivo studies. Aging 10:1758-1775. doi:10.18632/aging.101508.

Houseman EA, et al. 2012. DNA methylation arrays as surrogate measures of cell mixture distribution. BMC Bioinformatics 13:86. doi:10.1186/1471-2105-13-86.

Huang J, et al. 2025. Body-wide multi-omic counteraction of aging with GLP-1R agonism. Cell Metab 37:2362-2380.e8. doi:10.1016/j.cmet.2025.10.014.

Jaffe AE, et al. 2016. Mapping DNA methylation across development, genotype and schizophrenia in the human frontal cortex. Nat Neurosci 19:40-47. doi:10.1038/nn.4181.

Jin SG, et al. 2016. Tet3 reads 5-carboxylcytosine through its CXXC domain and is a potential guardian against neurodegeneration. Cell Rep 14:493-505. doi:10.1016/j.celrep.2015.12.044.

Krepelova A, et al. 2025. Iron homeostasis and cell clonality drive cancer-associated intestinal DNA methylation drift in aging. Nat Aging 5:2432-2448. doi:10.1038/s43587-025-01021-x.

Kwiatkowska KM, et al. 2023. Heterogeneity of cellular senescence: cell type-specific and senescence stimulus-dependent epigenetic alterations. Cells 12:927. doi:10.3390/cells12060927.

Levine ME, et al. 2018. An epigenetic biomarker of aging for lifespan and healthspan. Aging 10:573-591. doi:10.18632/aging.101414.

Loyfer N, et al. 2023. A DNA methylation atlas of normal human cell types. Nature 613:355-364. doi:10.1038/s41586-022-05580-6.

Lu AT, et al. 2023. Universal DNA methylation age across mammalian tissues. Nat Aging 3:1144-1166. doi:10.1038/s43587-023-00462-6.

Lunnon K, et al. 2014. Methylomic profiling implicates cortical deregulation of ANK1 in Alzheimer's disease. Nat Neurosci 17:1164-1170. doi:10.1038/nn.3782.

Luo Q, et al. 2023. A meta-analysis of immune-cell fractions at high resolution reveals novel associations with common phenotypes and health outcomes. Genome Med 15:59. doi:10.1186/s13073-023-01211-5.

Meer MV, et al. 2018. A whole lifespan mouse multi-tissue DNA methylation clock. eLife 7:e40675. doi:10.7554/eLife.40675.

Meyer DH, Schumacher B. 2024. Aging clocks based on accumulating stochastic variation. Nat Aging 4:871-885. doi:10.1038/s43587-024-00619-x.

Minteer CJ, et al. 2023. More than bad luck: cancer and aging are linked to replication-driven changes to the epigenome. Sci Adv 9:eadf4163. doi:10.1126/sciadv.adf4163.

Morandini F, et al. 2024. ATAC-clock: an aging clock based on chromatin accessibility. GeroScience 46:1789-1806. doi:10.1007/s11357-023-00986-0.

Mozhui K, et al. 2022. Genetic loci and metabolic states associated with murine epigenetic aging. eLife 11:e75244. doi:10.7554/eLife.75244.

Olecka M, et al. 2024. Nonlinear DNA methylation trajectories in aging male mice. Nat Commun 15:3074. doi:10.1038/s41467-024-47316-2.

Oliva M, et al. 2023. DNA methylation QTL mapping across diverse human tissues provides molecular links between genetic variation and complex traits. Nat Genet 55:112-122. doi:10.1038/s41588-022-01248-z.

Pai S, et al. 2019. Differential methylation of enhancer at IGF2 is associated with abnormal dopamine synthesis in major psychosis. Nat Commun 10:2046. doi:10.1038/s41467-019-09786-7.

Petkovich DA, et al. 2017. Using DNA methylation profiling to evaluate biological age and longevity interventions. Cell Metab 25:954-960.e6. doi:10.1016/j.cmet.2017.03.016.

Rakyan VK, et al. 2010. Human aging-associated DNA hypermethylation occurs preferentially at bivalent chromatin domains. Genome Res 20:434-439. doi:10.1101/gr.103101.109.

Reynolds LM, et al. 2014. Age-related variations in the methylome associated with gene expression in human monocytes and T cells. Nat Commun 5:5366. doi:10.1038/ncomms6366.

Rizzardi LF, et al. 2019. Neuronal brain-region-specific DNA methylation and chromatin accessibility are associated with neuropsychiatric trait heritability. Nat Neurosci 22:307-316. doi:10.1038/s41593-018-0297-8.

Roadmap Epigenomics Consortium, Kundaje A, et al. 2015. Integrative analysis of 111 reference human epigenomes. Nature 518:317-330. doi:10.1038/nature14248.

Sarni D, et al. 2026. A progeria syndrome links DNA hypermethylation to age-related pathology. Nat Genet 58:1632-1642. doi:10.1038/s41588-026-02633-8.

Seeboth A, et al. 2020. DNA methylation outlier burden, health, and ageing in Generation Scotland and the Lothian Birth Cohorts of 1921 and 1936. Clin Epigenetics 12:49. doi:10.1186/s13148-020-00838-0.

Slieker RC, et al. 2016. Age-related accrual of methylomic variability is linked to fundamental ageing mechanisms. Genome Biol 17:191. doi:10.1186/s13059-016-1053-6.

Sokolowska KE, et al. 2025. Synergic effect of arsenic exposure related methylation changes in three cohorts exposed to levels of this toxicant. Int Arch Occup Environ Health 98:515-523. doi:10.1007/s00420-025-02147-6.

Sturm G, et al. 2022. A multi-omics longitudinal aging dataset in primary human fibroblasts with mitochondrial perturbations. Sci Data 9:751. doi:10.1038/s41597-022-01852-y.

Sturm G, et al. 2023. OxPhos defects cause hypermetabolism and reduce lifespan in cells and in patients with mitochondrial diseases. Commun Biol 6:22. doi:10.1038/s42003-022-04303-x.

Teschendorff AE. 2020. A comparison of epigenetic mitotic-like clocks for cancer risk prediction. Genome Med 12:56. doi:10.1186/s13073-020-00752-3.

Teschendorff AE, et al. 2010. Age-dependent DNA methylation of genes that are suppressed in stem cells is a hallmark of cancer. Genome Res 20:440-446. doi:10.1101/gr.103606.109.

Teschendorff AE, West J, Beck S. 2013. Age-associated epigenetic drift: implications, and a case of epigenetic thrift? Hum Mol Genet 22:R7-R15. doi:10.1093/hmg/ddt375.

Teschendorff AE, Breeze CE, Zheng SC, Beck S. 2017. A comparison of reference-based algorithms for correcting cell-type heterogeneity in Epigenome-Wide Association Studies. BMC Bioinformatics 18:105. doi:10.1186/s12859-017-1511-5.

Thompson MJ, et al. 2018. A multi-tissue full lifespan epigenetic clock for mice. Aging 10:2832-2854. doi:10.18632/aging.101590.

Tong H, et al. 2024. Quantifying the stochastic component of epigenetic aging. Nat Aging 4:886-901. doi:10.1038/s43587-024-00600-8.

Triche TJ, et al. 2013. Low-level processing of Illumina Infinium DNA Methylation BeadArrays. Nucleic Acids Res 41:e90. doi:10.1093/nar/gkt090.

Vaidya H, et al. 2023. DNA methylation entropy as a measure of stem cell replication and aging. Genome Biol 24:27. doi:10.1186/s13059-023-02866-4.

van Veldhoven K, et al. 2015. Epigenome-wide association study reveals decreased average methylation levels years before breast cancer diagnosis. Clin Epigenetics 7:67. doi:10.1186/s13148-015-0104-2.

Walker EM, et al. 2025. Guidance for the design and analysis of cell-type-specific DNA methylation epidemiology studies. Brief Bioinform 26:bbaf427. doi:10.1093/bib/bbaf427.

Wang Y, et al. 2018. Epigenetic influences on aging: a longitudinal genome-wide methylation study in old Swedish twins. Epigenetics 13:975-987. doi:10.1080/15592294.2018.1526028.

West J, Widschwendter M, Teschendorff AE. 2013. Distinctive topology of age-associated epigenetic drift in the human interactome. Proc Natl Acad Sci USA 110:14138-14143. doi:10.1073/pnas.1307242110.

White JD, et al. 2024. Alcohol use disorder-associated DNA methylation in the nucleus accumbens and dorsolateral prefrontal cortex. Biol Psychiatry Glob Open Sci 4:100375. doi:10.1016/j.bpsgos.2024.100375.

Yang Z, et al. 2016. Correlation of an epigenetic mitotic clock with cancer risk. Genome Biol 17:205. doi:10.1186/s13059-016-1064-3.

Ying K, et al. 2024. Causality-enriched epigenetic age uncouples damage and adaptation. Nat Aging 4:231-246. doi:10.1038/s43587-023-00557-0.

Zhang Q, et al. 2019. Improved precision of epigenetic clock estimates across tissues and its implication for biological ageing. Genome Med 11:54. doi:10.1186/s13073-019-0667-1.

Zhou W, Laird PW, Shen H. 2017. Comprehensive characterization, annotation and innovative use of Infinium DNA methylation BeadChip probes. Nucleic Acids Res 45:e22. doi:10.1093/nar/gkw967.

Zhou W, Dinh HQ, Ramjan Z, et al. 2018. DNA methylation loss in late-replicating domains is linked to mitotic cell division. Nat Genet 50:591-602. doi:10.1038/s41588-018-0073-4.

Zhou W, et al. 2018. SeSAMe: reducing artifactual detection of DNA methylation by Infinium BeadChips in genomic deletions. Nucleic Acids Res 46:e123. doi:10.1093/nar/gky691.
