# Supplementary results

Detailed results behind each section of the main Results: intervals, robustness variants, alternative references,
rebuild variants and per-series numbers. Each note carries the heading of the main-text section it supports.
Gaps are housekeeping (or the named set) minus matched CpGs, in SD of the drift rate over all CpGs; below zero, the
set drifts less than comparable CpGs (Box 1 of the main text). Supplementary Notes 1-4 are in `supplement.md`.

## Supplementary Note 5. Essential promoters drift less than matched CpGs in human blood and cortex

**In blood and cortex, CpGs in essential and housekeeping promoters drift less with age than CpGs of the same island
status and starting level.** We compared every promoter CpG of three gene sets (core-essential genes from CRISPR
screens, broadly expressed housekeeping genes, and non-essential genes) with CpGs in the same stratum of island
status and young-adult methylation decile (matched CpGs, or look-alikes), and expressed the difference in standard deviations (SD) of the drift
measure across CpGs (Methods). The drift measure is the age slope of each CpG's relative entropy from the young state,
which counts a move up or down alike.

In 656 blood donors aged 19-101 (Hannum et al. 2013), housekeeping promoter CpGs drifted 0.15 SD less than matched
CpGs and core-essential CpGs 0.09 SD less; non-essential CpGs drifted 0.13 SD more (95 % intervals from resampling donors: −0.23 to −0.09, −0.14 to −0.04
and +0.06 to +0.21;
Fig. 1a). In prefrontal cortex of 213 adult controls (Jaffe et al. 2016), the housekeeping and core-essential gaps
were −0.06 and −0.07 SD, and non-essential CpGs did not differ from their look-alikes (−0.00; −0.06 to +0.07). The
housekeeping gap was 0.09 SD more negative in blood than in cortex (95 % interval −0.19 to −0.02); for core-essential
genes the difference was not resolved (−0.02, −0.09 to +0.04; Fig. 1b). These are two studies, processed by different
pipelines, over different age ranges (19-101 and 21-85 years), with neuron fraction held in cortex but no cell fractions
in blood; the difference is therefore descriptive. Restricted to the ages both cohorts cover and with blood-cell
fractions held, it is −0.07 (−0.13 to −0.01); with the cortex arrays rebuilt from raw files, −0.07 (−0.15 to +0.01).

Essential promoters start near 0 % methylation, where there is little room to drift, so a set that still starts lower than its look-alikes could drift less for that reason alone. After island × decile matching, housekeeping CpGs started 0.10 percentage points lower than their look-alikes in blood (95 % interval 0.09 to 0.12) and in cortex (0.08 to 0.12). Matched one by one on young level within island status and probe design, which leaves no level difference, the housekeeping gap (below zero = drifts less) was −0.12 SD (−0.18 to −0.07) in blood, −0.06 (−0.09 to −0.02) in cortex and −0.07 (−0.11 to −0.03) in cortex rebuilt from raw files; cutting the lowest decile into 20 or 50 level bins moved the gap by at most 0.003 SD beyond the shift that probe design alone brings (blood +0.025, +0.015 to +0.037). Among CpGs starting above 2 % and above 5 % the blood gap was −0.17 (−0.26 to −0.11) and −0.16 (−0.25 to −0.09), and the lowest decile on its own carried little of it (−0.02, −0.04 to −0.01), so the floor inside that decile does not make the gap.

Matched also on the spread across young donors, the blood gap halved (−0.07, −0.12 to −0.05; cortex −0.05, −0.08 to −0.02). The halving remains when the young level and spread come from another 450k blood cohort, so that no donor enters both the matching and the drift (on the 74,886 CpGs measured in all five cohorts): with EPIC-Italy's youngest fifth (34 to 47 years) as reference, the Hannum gap was −0.16 SD (−0.24 to −0.10) matched on level and −0.10 (−0.16 to −0.06) on level and spread, and in EPIC-Italy with Hannum's youngest fifth as reference −0.17 (−0.24 to −0.10) and −0.11 (−0.15 to −0.06). Two young-adult references disagree on how much the spread removes. With the 216 healthy donors aged 18 to 30 of GSE73103 (betas normalised by their depositors with BMIQ), the Hannum gap went from −0.17 (−0.25 to −0.11) on level to −0.08 (−0.12 to −0.05) on level and spread, and the EPIC-Italy gap from −0.21 (−0.30 to −0.12) to −0.11 (−0.15 to −0.06). With E-Risk (924 twins aged 18, one per family, betas normalised by their depositors with dasen), the Hannum gap went from −0.20 (−0.30 to −0.13) to −0.14 (−0.20 to −0.09) and the EPIC-Italy gap from −0.24 (−0.33 to −0.14) to −0.17 (−0.23 to −0.10), a reduction of about a third. With children as reference (124 controls of GSE97362, 2 to 19 years) the spread removed almost nothing (Hannum −0.19, −0.29 to −0.12, on level and −0.18, −0.28 to −0.12, on level and spread; EPIC-Italy −0.23 and −0.22). After island × decile matching, housekeeping CpGs varied between donors less than their look-alikes by 0.03 percentage points in children (0.02 to 0.04), by 0.06 (0.06 to 0.07) in E-Risk, by 0.18 (0.16 to 0.20) in GSE73103 and by 0.11 to 0.16 in the adult youngest fifths. Drawn down to 100 donors each, every reference kept its value within 0.03 percentage points (95 % of draws), so these differences do not come from unequal sample sizes.

Rebuilding both young-adult cohorts from their raw arrays with the one SeSAMe pipeline used elsewhere (185 GSE73103 donors aged 18 to 30 and 923 E-Risk twins passing its quality control) leaves them apart. On the same donors and the 82,285 CpGs all four versions measure, GSE73103's housekeeping spread lay below E-Risk's by 0.11 percentage points (0.09 to 0.12) with the deposited betas and by 0.12 (0.10 to 0.13) with the rebuilt ones, a change of −0.006 (−0.011 to +0.001) on rebuilding; rebuilding lowered both cohorts' values by about 0.03 percentage points (GSE73103 −0.19, −0.21 to −0.17; E-Risk −0.08, −0.08 to −0.07). With every cohort rebuilt (EPIC-Italy drift, Hannum having no raw arrays), matching on spread took the EPIC-Italy gap from −0.19 SD (−0.28 to −0.12) to −0.07 (−0.11 to −0.04) with GSE73103 as reference, from −0.21 (−0.32 to −0.14) to −0.14 (−0.21 to −0.09) with E-Risk, and from −0.21 (−0.31 to −0.13) to −0.19 (−0.28 to −0.12) with children. A lower housekeeping spread is therefore present by age 18 and nearly absent in childhood, and its size in young adults differs between the two cohorts themselves: the Swedish donors aged 18 to 30 and the British twins aged 18 differ in the same direction whichever normalisation reads them. If the lower spread is itself drift held back, matching on it removes part of the effect it measures; the two young-adult cohorts bound that share between a third and about two thirds. Children's blood differs in cell mix, which limits the comparison with them.

On one common scale (the
SD over all CpGs), the blood housekeeping gap among CpGs starting between 10 and 90 % was −0.10 SD (−0.20 to −0.04),
and between 20 and 80 % it was 0.00 (−0.08 to +0.07). In cortex the same bands gave −0.08 (−0.14 to +0.00) and −0.06
(−0.14 to +0.07): the estimate keeps its size, but neither interval excludes zero. The blood gap therefore does not
extend to CpGs of intermediate methylation, and the cortex gap off the floor is not resolved. Other drift measures gave the same signs: the absolute
age slope of the mean (blood housekeeping −0.16 SD, cortex −0.05) and between-person dispersion (−0.29, −0.07).

Further cortex series gave housekeeping gaps of the same sign. A second cortex series (GSE252501; dorsolateral prefrontal cortex of 52 donors on the EPIC array, processed from
raw files, depression diagnosis held) gave −0.005 SD (−0.017 to +0.006), and −0.013 (−0.024 to −0.003) with chip
intercepts. A third cortex series, bulk orbitofrontal cortex of 90 people aged 24 to 84 on the EPIC array (GSE254293, rebuilt
from raw files, diagnosis held), gave a small housekeeping gap of the same sign: −0.017 SD (−0.030 to −0.008), and
−0.010 (−0.022 to −0.001) with chip intercepts, a separate term for each array slide (chip) on which samples were hybridised together, which removes differences between slides (Supplementary Note 3). The largest replication is a fourth series of three brain
regions from about 300 donors aged 16 to 80 (GSE349373; EPIC, processed from raw files; controls and donors with
depression or post-traumatic stress disorder, diagnosis held; donors of the first cortex cohort left out). With chip intercepts the housekeeping gap was −0.081 SD in prefrontal cortex (−0.119 to −0.052 resampling
donors; 294 donors), −0.070 in amygdala (−0.098 to −0.047; 297) and −0.069 in hippocampus (−0.094 to −0.043; 300); in the about 100 controls of each region it was −0.043, −0.036 and −0.078, each donor interval excluding zero. Between 10 and 90 % starting methylation the three gaps were −0.061,
−0.055 and −0.045, each interval excluding zero.

In blood and four brain regions from the same donors (Lunnon et al. 2014; 71-80 donors per tissue), between-person
dispersion was lower at housekeeping promoters than at matched CpGs in every tissue (blood −0.15 SD, brain regions
−0.04 to −0.07), and the blood gap was 0.07-0.10 SD more negative than each brain region's, every interval excluding zero (Fig. 1c, d).
A per-person version of the comparison (Methods) found the same donor's blood more shielded than each brain region
in 86-91 % of donors. In this series tissue cannot be separated from array batch: the blood arrays sit on slides
that hold only blood, the authors normalised each tissue separately, and blood was drawn in life (70-99 years) while
brain was taken at death (71-105). The separate normalisation did not make the difference: with all 531 arrays
normalised together from the deposited raw intensities, the blood gap was 0.08-0.10 SD more negative than each brain region's (frontal
cortex −0.105, 95 % interval −0.127 to −0.081, against −0.092 on the authors' values). Slide still goes with tissue,
so the contrast stays confounded with batch.

## Supplementary Note 6. The gap is not made by the matching, the cell mix, the array or its preprocessing

**Placebo gene sets, held cell fractions, probe design and reprocessing from raw array files (IDATs) leave the gap
in place.**
We drew 200 random gene sets of the same sizes from genes outside all three sets and ran them through the same
matching on all autosomal promoter CpGs (192,719 in blood, 192,998 in cortex). Placebo sets came out at or slightly
above zero (means +0.01 to +0.05 SD); none of 200 draws reached any essential set's gap, in blood or cortex, on any
of four measures (Fig. 2). Measured from the placebo mean, the blood housekeeping gap is −0.143 SD against +0.019
(95 % of placebos −0.001 to +0.036) and the cortex gap −0.053 against +0.013 (−0.001 to +0.028).

In a composition check on Hannum's blood, 11 of 12 reference-based blood-cell fractions (EpiDISH; Houseman projection)
were added to the covariates of each CpG's age slope; the headline gap holds none. They left the blood housekeeping gap
unchanged on relative entropy (−0.147 → −0.146 SD) and on the absolute age
slope (−0.159 → −0.177). Only the dispersion gap shrank, by a third (−0.29 → −0.20), as expected when people differ
in cell mix (Supplementary Fig. S5). In sorted CD14+ monocytes of 1,202 people (MESA; Reynolds et al. 2014), the housekeeping gap was −0.10 SD; in CD4+ T cells of
214 people it was small (−0.015 SD, −0.024 to −0.006 over genes; no donor resampling interval computed; Supplementary Fig. S10). The shield is therefore present inside a single cell type, but its
size varies between cell types. Whether its size follows promoter activity is tested below with expression from the same samples.

Adding probe design to the matching changed no sign, and masking unreliable probes moved no essential-set gap by more
than 0.012 SD (Supplementary Fig. S13). Rebuilding Jaffe's cortex series from its raw arrays did not weaken the gap. On the same 208 donors and the
89,446 CpGs measured in every donor by every route, R SeSAMe and methylprep agreed within 0.004 SD. Both strengthened the gap over the deposited values: the
housekeeping gap on relative entropy was −0.064 (95 % interval −0.091 to −0.034) deposited against −0.081 (−0.125 to
−0.046) rebuilt, and on spread −0.072 against −0.119 (paired difference
−0.047, −0.081 to −0.003; Supplementary Note 3). Judging from this rebuild, a gap's
size carries a few hundredths of an SD of preprocessing uncertainty, in the direction of a weaker gap in the
deposited data.

In whole-genome bisulfite reads (Loyfer et al. 2023), the share of discordant reads rose more slowly with age at
housekeeping and core-essential promoters than at look-alikes, in white blood cells of 23 donors (−0.059, −0.034 SD)
and within 27 purified cell-type groups (−0.060, −0.029; no resampling interval computed; Supplementary Fig. S11). The shield is therefore not an averaging artefact of
arrays.

Island status and starting level are a coarse description of a CpG, so we also matched on an outside, data-driven one:
the 23 methylation classes of Wreath (Mao et al. 2026), which group the genome's 100-bp bins by their methylation across
296 whole-genome bisulfite profiles of over 90 tissues and cell types, with no ages. Housekeeping and core-essential
promoter CpGs on the 450k array are 43 to 51 % in Wreath's "consistently hypomethylated" promoter class (C41), against
26 % of all promoter CpGs, and C41 itself drifts less than its matched CpGs (blood −0.204 SD, 95 % interval −0.277 to
−0.148; cortex −0.060, −0.085 to −0.041). With the class added to island × decile, the housekeeping gap on relative
entropy was −0.112 SD (−0.161 to −0.077) in blood and −0.041 (−0.065 to −0.018) in cortex, against −0.147 and −0.058
without it; core-essential −0.064 (−0.102 to −0.035) and −0.057 (−0.083 to −0.030). About a quarter of the gap thus goes
with the class (paired change +0.014 to +0.034 SD, every interval above zero) and the rest does not. The gap is largest
inside Wreath's "variably hypomethylated" promoter class (C17; housekeeping −0.232 SD in blood, −0.061 in cortex) and
small inside C41 (−0.034 and −0.018, both intervals below zero). Intervals resample donors (200 resamples per cohort;
`data/output/wreath_classes/`).

The p-values in the result tables are mostly set-label tests computed with the samples fixed, which do not test an
association with age (Methods); a false-discovery correction over them would count the wrong tests, so claims rest
instead on intervals that resample donors, animals or cultures, and on the placebo sets above.

## Supplementary Note 7. The shield across tissues, platforms and species

**The shield is present in most tissues and species tested.** Across 56 independent cohort-tissue series on one
measure (37 human, 19 mouse; Supplementary Fig. S22), the housekeeping gap was negative in 45; 27 intervals over
donors or animals lie below zero and none above it. An apparent
ordering by cell turnover in mouse cannot be separated from array chip.

In nine GTEx tissues on the EPIC array (Oliva et al. 2023; 47-224 donors per tissue, ages in decade bins; deposited values, since the raw arrays are under controlled access), the housekeeping gap was −0.13 SD
in whole blood, −0.18 in colon, −0.08 in lung and kidney, about 0 in skeletal muscle (−0.003) and testis (+0.001; Supplementary Fig. S8). On
binary entropy, breast and ovary were as weakly protected as muscle. Two breast cohorts rebuilt from raw arrays agree
that breast carries little of the gap: −0.04 SD (−0.11 to −0.01) in 100 healthy donors aged 18 to 82 (GSE88883) and
+0.00 (−0.05 to +0.04) in 119 cancer-free women aged 17 to 76 (GSE101961), chip intercepts held. Normal kidney of 30 adults aged
18 to 78 (GSE79100, one array per kidney of three) gave −0.10 (−0.26 to +0.07), the size GTEx kidney shows (−0.08) but
not resolved at this sample size. Which tissues lack the gap does not follow turnover in humans: testis renews fastest. Two further human tissue series,
processed from raw files with chip intercepts and intervals from resampling donors, came from tissue next to a tumour.
In normal colon mucosa of 146 colorectal-cancer patients aged 22 to 89 (GSE101764) the housekeeping gap was −0.13 SD
(−0.25 to −0.01), and −0.17 (−0.32 to −0.00) off the floor.

Lung carried the gap in every source. Lung of post-mortem GTEx donors gave −0.08, and 143 donor and other
non-diseased lungs aged 14 to 88 (GSE175458, EPIC, rebuilt) gave −0.26 (−0.45 to −0.13, chip held), a strong gap of
the usual sign. Tissue resected next to adenocarcinoma in 114 non-smokers aged 39 to 82 (GSE314841, 450k part) gave
−0.11 (−0.24 to −0.02, chip held), and the same study's 31 lungs on the EPIC array −0.05 (−0.11 to −0.00). Tissue
next to a tumour can carry the tumour's methylation changes; leaving out the CpGs whose mean level differs between
TCGA lung adenocarcinomas and TCGA normal lung kept the gap: −0.07 (−0.16 to −0.01) without the 24,287 CpGs that
differ by at least 0.2 in beta, and −0.05 (−0.13 to −0.01) without the 86,809 that differ by at least 0.1.

**The shield weakens in diseased lung.** Normal tissue resected next to lung tumours carried a weaker gap than lung
without disease: in TCGA, rebuilt from the raw arrays with ages from the GDC, −0.07 (−0.17 to −0.01) next to squamous
carcinomas (42 donors) and −0.09 (−0.19 to −0.02) next to adenocarcinomas (32), and −0.11 in GSE314841, against
−0.26. Smoking does not account for it. Within the disease-free lungs of GSE175458 the gap was −0.26 (−0.42 to −0.12)
in 83 never-smokers and −0.19 (−0.32 to −0.10) in 56 ever-smokers, and the GSE314841 donors next to a tumour had never
smoked. The same
series' 344 lungs with idiopathic pulmonary fibrosis, from the same centres, carried a gap of −0.08 (−0.22 to +0.05),
as weak as tissue next to a tumour. Elsewhere the tissue next to a tumour kept the gap of its healthy counterpart:
breast −0.01 (96 donors; healthy −0.04 and +0.00), colon −0.08 (38; mucosa −0.13) and kidney −0.13 (160; normal
kidney −0.10). In lung, disease goes with the loss of the shield and smoking does not; whether fibrosis and the tumour
field share a cause is not tested here.

Human post-mortem tissues on the mammalian array (GSE184211; heart, muscle, liver, kidney, lung, spleen, fat, blood; 32 to
112 per tissue) cover only about 1,400 promoter CpGs and resolve no tissue. Myometrium, a smooth muscle that renews slowly,
showed no gap: in 62 women aged 29 to 52 on the EPIC array (GSE296589; fibroid-free and fibroid-associated specimens,
condition held) the housekeeping gap was +0.00 SD (−0.05 to +0.03), and +0.03 (−0.02 to +0.05) in the 30 fibroid-free
women alone; this narrow and young age range gives slopes over 23 years only. The study's 30 women on EPIC v2 did not
resolve the gap (−0.01, −0.08 to +0.07).

Ten further human series, found by a repository search and rebuilt from raw files, extend the comparison. Dividing
tissues carried the gap: normal colon of 206 and 103 people (GSE132804, EPIC and 450k parts, after leaving out 25
arrays that are the same physical arrays as GSE101764's) gave −0.17 (−0.27 to −0.09) and −0.14 (−0.33 to −0.05),
epidermis sampled by tape-lift −0.13 (−0.26 to −0.03; 40 of 119 arrays passed detection) and liver biopsies of 86
adults with alpha-1 antitrypsin deficiency −0.07 (−0.13 to −0.03, fibrosis stage held). Two smaller colon series leaned
the same way without resolving it (GSE199057, −0.09 in healthy colon and next to a tumour; GSE166427, −0.06 healthy and
−0.01 next to a tumour), and cancer-free breast of 231 women gave −0.05 (−0.17 to +0.03), as weak as the other breast
cohorts; breast next to a tumour did not resolve, with chip and age entangled in that series. Tissues of slow or no
turnover showed no gap: parietal NeuN+ nuclei of 84 donors −0.00 (−0.06 to +0.05), superior temporal gyrus of 88
donors −0.03 (−0.06 to −0.00), retina of 106 donors +0.01 (−0.04 to +0.05) and airway epithelium of 115 adults −0.00
(−0.05 to +0.03).

On the mammalian array, relative entropy separated 11 tissues of the same male C57BL/6 mice sharply (GSE279437;
Huang et al. 2025). The mice were the untreated young and aged controls of an exenatide and rapamycin study, compared as aged minus young because GEO gives no numeric ages. The housekeeping gap was negative in the three renewing tissues and in kidney and liver (−0.05 to −0.19 SD) and
positive in four of five post-mitotic tissues and in adipose tissue (+0.03 to +0.09); the hypothalamus, with four
aged controls, was the exception (−0.08; values per tissue in Supplementary Note 3). Renewing tissues (blood cells, colon, spleen) minus post-mitotic tissues was −0.19 SD (−0.45 to −0.07; Supplementary Fig. S6), and slowly renewing liver, kidney and adipose tissue minus post-mitotic −0.10 (−0.20 to −0.02). Neither contrast holds once array chip is held. Aged and young controls shared no chip in spleen and adipose and one in colon and kidney, so in those tissues age cannot be separated from chip (Supplementary Note 3). Restricted to animals on chips shared by both ages, and with a chip intercept, the renewing contrast was +0.02 (−0.06 to +0.19) and the slowly renewing one +0.03 (−0.04 to +0.18). White blood cells were the one renewing tissue left, and their gap moved from −0.08 to +0.04. On the same tissues without the chip terms the renewing contrast was −0.13 (−0.94 to +0.08), so losing tissues widens the interval and holding chip moves the estimate to zero. In post-mitotic tissues, essential
promoters still shifted their mean less (|mean change| −0.05 to −0.09 SD) but scattered more between animals. By
reduced-representation bisulfite sequencing (RRBS), which covers far more promoter CpGs, cortex kept a small shield (−0.07 SD, interval excluding zero) and heart
−0.07, against −0.22 in liver and −0.15 in lung (Meer et al. 2018; about 20 mice; the heart, liver and lung intervals
include zero; Supplementary Fig. S9). Other RRBS series gave −0.08 (adipose, blood) to −0.24 SD (lung) in six tissues (Thompson et al. 2018) and −0.30
in whole blood (Petkovich et al. 2017), and the mammalian array gave −0.30 in BXD liver (Mozhui et al. 2022; −0.28, −0.45 to −0.14, re-processed from the IDATs). In a further RRBS series of the same mice at 3, 15 and 24 months, with sex and sequencing lane held and every
lane mixing the ages (GSE225166; 30 to 32 mice per tissue), on the CpGs covered at least 10 times in every library, the housekeeping gap was −0.09 SD in lung (−0.14 to −0.02;
28,727 CpGs), −0.05 in heart (−0.13 to +0.01; 30,312) and −0.01 in cortex (−0.08 to +0.13; 12,335; intervals from
resampling mice); liver kept only 518 such CpGs and gives no estimate. Off the floor (10-90 %, all-CpG scale) none of the four was
resolved: lung −0.08 (−0.19 to +0.00), heart +0.05 (−0.04 to +0.12), cortex +0.02 (−0.24 to +0.16). These are different platforms and CpG sets, so they are reported side by side and not ranked against one another; within Meer's four tissues the shield is smaller in cortex and heart, and in Thompson's six tissues muscle (−0.10) matched blood (−0.08). Meer's RRBS and the array disagree on whether post-mitotic tissue keeps a little of
the shield or none. Two further mouse series on the MM285 mouse array, rebuilt from raw files with sex held and islands taken
from the genome's island map, differed. Hearts of 36 young and old mice (GSE280472; treatment held) carried the gap:
−0.10 (−0.16 to −0.07), −0.09 (−0.14 to −0.05) with chip intercepts. Livers of 90 mice aged 26 to 532 days, most
kept in an outdoor enclosure (GSE269932), did not: −0.01 (−0.07 to +0.04), +0.01 (−0.01 to +0.03) with chip
intercepts. The liver null reflects its ages: the median mouse was 135 days old and only 7 of 90 were older than
302 days, so the slopes mostly cover maturation; restricted to mice up to 10 months, BXD liver also shows no gap
(−0.01, against −0.30 over 6 to 33 months). Run through the same program, BXD liver gave −0.28 (−0.44 to −0.13),
matching its own analysis (−0.28), so the program reproduces a known mouse result.

Across mammals (Mammalian Methylation Consortium, GSE223748; Lu et al. 2023; Haghani et al. 2023), 139
species-tissue groups of 65 species had at least 15 animals spanning 15 % of the species' maximum lifespan. The
housekeeping gap was negative in 88 % of groups (mean −0.12 SD; Fig. 3a). Conserved array CpGs at essential promoters
sit near 0 %, where drift is floored; with only CpGs whose young level lies between 10 and 90 %, the gap stayed
negative in 73 % of groups (−0.10 SD; Supplementary Fig. S7).

## Supplementary Note 8. Chromatin accounts for most of the shield in blood and less in cortex

**Matching on a reference chromatin state removes 83-91 % of the gap in blood and 25 to 44 % in cortex
(deposited values and arrays processed from raw files), where the reference acts as a generic label of promoter
activity.** We added each promoter CpG's 15-state chromHMM state (Roadmap Epigenomics Consortium 2015) to the matching. In blood,
80-85 % of essential and housekeeping CpGs sit in active TSS states against 38 % of background CpGs. On relative
entropy, blood's own state (E062 mononuclear cells, or E030 neutrophils) removed 83-91 % of the housekeeping gap;
cortex's state removed only 28 % of blood's gap (Fig. 4). The reverse did not hold: blood's state removed as much of the cortex gap as cortex's own (29 % against 25 %). In Lunnon's brain regions, each matched with its nearest Roadmap brain map (frontal cortex E073, superior temporal
gyrus E072, entorhinal cortex E071; the cerebellum, which has no map, left out), the region's own state removed 5-10 %
of the dispersion gap and blood's state 25-27 % (12-18 % and 35-40 % with the tissues normalised together). Blood's reference is mononuclear cells (E062), which lack the
neutrophils that make up most of whole blood; E030 (neutrophils) is the second blood reference, and with both maps
held at once 96 % of the housekeeping gap was removed (−0.006 SD left, interval reaching zero). The gain and loss rates, the drift hotspots and
the essentiality gradient in blood read the same with the neutrophil map in place of the mononuclear one
(Supplementary Note 3). In cortex, the bulk state removed 25 % (44 % on the arrays processed from raw files, from −0.082 to −0.046 SD) and sorted neuron
and glia accessibility (Rizzardi et al. 2019) together with the state 56 %. With the decile of the gene's expression in GTEx frontal cortex also held, on the
arrays processed from raw files, the gap fell from −0.082 to −0.019 SD (−0.030 to −0.005; 77 % removed). On dispersion, the shares were 83-88 %
in blood and 22-46 % in cortex.

To test for a remainder beyond chromatin, we regressed each promoter CpG's drift on its gene's DepMap essentiality among broadly
expressed genes, holding chromatin state, expression in the tissue and expression breadth. On relative entropy no
remainder was left in blood (−0.007 SD per unit, −0.021 to +0.008 over genes; no donor resampling interval computed); in cortex a small one was (+0.022,
+0.009 to +0.040; Supplementary Fig. S15). Matching on chromatin may be partly circular, because active chromatin and an unmethylated
promoter can both be outcomes of the same protection, and the reference epigenomes come from other people.

Where drift concentrates is the mirror image of the shield. Among the 5 % of autosomal CpGs whose between-person
spread rises fastest with age, Polycomb-repressed CpGs in blood carried 2.1 times their expected share (bivalent promoters 2.0×, bivalent
enhancers 1.5×), active states a fifth to three fifths of theirs, and housekeeping and core-essential promoters 0.42×
and 0.46× (Supplementary Fig. S2). In cortex every class lay between 0.71× and 1.32×, the largest deficit again at
essential promoters. Rising spread in cortex is close to uniform; in blood it is concentrated in the known Polycomb
programme and kept out of active chromatin, of which the shield is the essential-gene side.

## Supplementary Note 9. The shield follows promoter expression measured in the same samples

**Where expression and methylation come from the same samples, the gene's own expression accounts for 71 to 82 % of
the housekeeping gap, and genes outside every gene set are shielded in step with their expression (Fig. 5).** Reference
chromatin maps come from other people's cells. Three data sets carry both layers from the same material: sorted
monocytes, cultured fibroblasts and epidermis. The CD14+ monocytes of 1,202 people (MESA; Reynolds et al. 2014) have
expression arrays of the same samples. Adding the decile of each gene's own expression to the matching
removed 82 % of the monocyte housekeeping gap (−0.099 → −0.017 SD; 77 to 91 % resampling people; the gap itself −0.12
to −0.08) and all of the core-essential one
(−0.035 → +0.020, interval including zero). Among the 11,678 genes outside every gene set, drift relative to
matched CpGs fell step by step with expression, from +0.07 SD in the lowest decile to −0.20 in the highest (rank
correlation −0.12 over genes; no resampling interval computed). In these cells the shield follows how strongly a promoter is used, whether or not
the gene is essential. CD4+ T cells of 214 of the same people, which have almost no gap on this measure (−0.015 SD; −0.05 to +0.02 resampling people), show no
such gradient (Supplementary Note 3). In fibroblasts grown for up to 79 population doublings (Sturm et al. 2022;
89 untreated cultures of six healthy lines, arrays rebuilt from raw files, RNA-seq of the same cultures), drift per
doubling showed the monocyte pattern: the housekeeping gap of −0.102 SD fell to −0.028 with the expression decile
in the matching (72 % removed; 68 to 76 % resampling cultures within line), the core-essential gap from −0.055 to −0.006, and outside the gene sets drift
relative to matched CpGs fell with expression (rank correlation −0.06 over genes; no resampling interval computed). With chip intercepts in the
slopes the numbers were the same (−0.102 to −0.024; a third of the spread in doublings is left within line and chip).
In epidermis of healthy women aged 21 to 79 (Holzscheck et al. 2020; 117 arrays rebuilt from raw files, RNA-seq of
the same samples), analysed as two groups by array type (56 women on 450k; 61 on EPIC three years later, up to 31
of them women of the first group measured again, so the two groups are not independent), the housekeeping gap was −0.106 and
−0.105 SD and fell to −0.031 in both with the expression decile in the matching (71 % removed; 64 to 80 % on 450k and
60 to 84 % on EPIC resampling women); the core-essential
gap went from −0.058 and −0.054 to zero, and outside the gene sets drift fell with expression (rank correlation
−0.07 and −0.09). The chromatin state of keratinocytes removed about half of the gap (51 % and 47 %), expression and
state together 82 % and 80 %. Chip intercepts changed nothing (−0.102 to −0.028; −0.110 to −0.034).

Between single cells the pattern repeats. In muscle stem cells of three young and three old mice, with methylation
and RNA from the same cells (GSE121437), age added less cell-to-cell variation at housekeeping promoters than at
matched promoters (−0.056 SD, −0.094 to −0.027 resampling cells within mice, an interval conditional on these six mice;
−0.03 to −0.09 leaving out one mouse at a time; −0.085 with old cells' reads thinned to the young depth), about half of it accounted for by the gene's expression in those cells (−0.031, −0.062 to +0.005).
With three mice per age this is a first indication.

## Supplementary Note 10. Essential promoters lose methylation faster and rest lower

**Essential island promoters rest at a lower methylation level than look-alikes, and in pooled fits they lose
methylation faster.** Binary entropy assumes every site drifts toward 50 %. To read direction, we fitted the two-state model in which a
site gains methylation at rate k_gain and loses it at rate k_loss, relaxing toward its own resting level
z = k_gain / (k_gain + k_loss) (Methods). Pooled per gene set in island promoters, the gain rate of core-essential and
housekeeping CpGs in blood was 0.0012 per decade lower than look-alikes' (95 % −0.0017 to −0.0008), and their loss
rate higher (core-essential +0.0025, +0.0012 to +0.0037; housekeeping +0.0018, +0.0009 to +0.0026). In cortex the
gain rates hardly differed (−0.0002) and the loss rates were higher (+0.0054, +0.0034 to +0.0077; +0.0042, +0.0025
to +0.0060). Non-essential island promoters showed the opposite: faster gain (blood +0.0039, cortex +0.0014; Supplementary Fig. S24).

Per CpG, matched on island status and young level, the fitted resting level was lower at essential promoters (blood
−0.24 SD core-essential, −0.33 housekeeping; cortex −0.08, −0.15) and closer to where the site started (blood −0.28,
−0.42; cortex −0.03, −0.11; 95 % donor intervals blood −0.31 to −0.12 and −0.47 to −0.17, cortex −0.11 to −0.02 and −0.16 to −0.07). Per CpG, the loss rate was higher at essential promoters in blood (+0.07 core-essential, +0.11 housekeeping SD; +0.02 to +0.10 and +0.05 to +0.15) but not in cortex (−0.02 and −0.02; 95 % donor intervals −0.05 to +0.05 and −0.03 to +0.04), where only the pooled fit shows faster loss. The fits identified a resting level for
76-84 % of CpGs.

To ask whether this is only a property of active chromatin, we refitted the rates on CpGs in the active-TSS state
of each tissue's own reference epigenome (set and look-alikes alike). Within active TSS, essential island promoters
still lost methylation faster than other active promoters: blood core-essential +0.0063 per decade (+0.0031 to
+0.0097), housekeeping +0.0015 (+0.0001 to +0.0034); cortex +0.0070 (+0.0041 to +0.0097) and +0.0057 (+0.0034 to
+0.0083). The lower resting level, by contrast, was largely chromatin: adding the state to the per-CpG strata shrank
it by about four fifths in blood (housekeeping −0.335 → −0.060 SD; core-essential −0.243 → −0.062) and by half in cortex
(housekeeping −0.145 → −0.071).

![Supplementary Figure S24](../docs/figures/equilibrium_drift.png)

**Supplementary Figure S24. Gain and loss rates by gene set.** Pooled two-state model fits in Hannum blood (a, b) and Jaffe cortex
(c, d): age slope regressed on young level per set, giving the gain rate (intercept) and loss rate, for CpG-island
(blue) and non-island (orange) promoter CpGs of each set and of look-alikes. Rates are fitted estimates and can fall below zero; the text compares each set with its look-alikes. Per decade; 95 % intervals from 200
donor resamples. How to read: a gain rate is how fast unmethylated copies of a CpG become methylated, a loss rate the reverse, per decade from the fitted two-state model; a set is compared with its matched CpGs, and a higher loss rate with a lower gain rate keeps a promoter nearer 0 % (Box 1).

## Supplementary Note 11. Division paces drift at matched CpGs, and the shield holds without it

**Where batch cannot make the contrast, the shield goes with division: the housekeeping gap is larger in colon than
in hippocampus of one mouse cohort and in one glial fraction than in paired neurons of one human cohort, and a gap
per doubling recurs in cultured cells (Fig. 6).** The series in this section provide raw data, use one platform per contrast and spread the contrast
across chips or flowcells (Supplementary Table S4); the array series were processed from raw files, except the
mammalian consortium's, which has none.

*A renewing and a post-mitotic tissue.* Colon and hippocampus of one cohort of male C57BL/6J mice aged 3 to 28 months
(82 and 83 animals; RRBS) ran on the same four flowcells, each holding every age (a fifth held colon only). The housekeeping gap was −0.19 SD
in colon (−0.29 to −0.17) and −0.08 in hippocampus (−0.09 to −0.07): a difference of −0.11 (−0.22 to −0.09). The
core-essential gap differed likewise (−0.17 against −0.07), and non-essential promoters drifted more than their
matched CpGs in both, most in colon (+0.54 against +0.16). Off the 0 % floor the two tissues part further: among
CpGs starting between 10 and 90 % (on the all-CpG scale, mice resampled), the housekeeping gap was −0.30 in colon
(−0.61 to −0.23; 35,349 CpGs) and +0.00 in hippocampus (−0.05 to +0.05; 40,712). The hippocampal gap lies entirely
at CpGs near the floor; the colon gap does not. On the mammalian consortium's array, a different series from the 11 tissues above, with chip
intercepts in every age slope, mouse tissues separated brain from the other tissues, though not by turnover class: lung −0.49, spleen −0.45, liver −0.35, blood −0.32
and skin −0.22, against cortex −0.06, heart −0.04, kidney −0.04, hippocampus +0.03, cerebellum +0.04 and striatum
+0.10 (19 to 903 animals per tissue). Across tissues, the measured gaps do not follow a consistent turnover ranking.

*Glia and neurons of the same brains.* In nuclei sorted from human cortex (EPIC; ages 18-95), the shield replicated
in unsorted nuclei (housekeeping −0.053 SD, −0.062 to −0.043; 148 donors) and was −0.077 in NeuN−/SOX10− glia
(−0.086 to −0.068; 89 donors), −0.034 in the oligodendrocyte lineage (−0.045 to −0.020; 127) and −0.021 in neurons
(−0.032 to −0.009; 130), where it was not distinguishable from zero once chip was held (−0.008, −0.019 to +0.003). In the
65 donors with both fractions, the glial gap was more negative than the neurons' (difference −0.055, −0.121 to −0.007; donor bootstrap of both fractions together, p 0.025); the oligodendrocyte lineage's was not (difference −0.003). A second sorted series on the 450k array (31 donors, only two under 60) gave −0.044 (−0.108 to +0.015). By whole-genome bisulfite
sequencing of NeuN+ and OLIG2+ nuclei of the same 41 prefrontal cortices (GSE107729; aged 25 to 85; diagnosis held;
reduced to the 450k probe positions), both fractions carried a housekeeping gap (oligodendrocyte lineage −0.049,
−0.132 to −0.020; neurons −0.076, −0.183 to −0.012; donors resampled) and they did not differ (+0.027, −0.081 to
+0.116). This agrees with the oligodendrocyte lineage on arrays; the larger glial gap is confined to the NeuN−/SOX10−
fraction of one series. A third series holds neurons only: NeuN+ nuclei from the
frontal cortex of 82 donors aged 23 to 77 (GSE112179; EPIC; one array per donor; 28 controls, the others with
schizophrenia or bipolar disorder, diagnosis held). Their housekeeping gap was −0.051 SD (−0.060 to −0.042), and
−0.030 (−0.040 to −0.020) with chip intercepts; the core-essential gap, −0.043, was not distinguishable from zero
with chip held (−0.009, −0.028 to +0.014). Those intervals resample genes. Resampling donors, the gap without chip intercepts stays below zero (−0.091 to
−0.008), but with chip intercepts it is not resolved (−0.102 to +0.037). Neurons therefore show a small gap that
cannot be separated from chip in this series. In the 28 controls alone, age is largely fixed by chip (18 % of
its variance is left within chips), so their gap cannot be estimated with chip held.

*Division against arrest in culture.* In fibroblasts laid out so that each of 12 chips held untreated cultures and
cultures made senescent by replication, by X-rays and by oncogenic RAS, replicative senescence moved matched CpGs far
from the untreated state, and essential and housekeeping promoters carried less than half of that squared drift
(share −0.58, −0.60 to −0.55, on 12 of 12 chips, after subtracting a noise floor estimated from each chip's untreated
pair). The X-ray and RAS cultures showed no drift beyond that floor, so no shield could be measured in them. A second
series repeats this in other cells: skin fibroblasts of two donors and mesenchymal stromal cells of four, each as a
young culture, in replicative senescence and made senescent early by irradiation or doxorubicin, with every donor
on each of 8 chips (GSE227160; one model per CpG with donor and chip held). Squared drift from the young state,
with array noise removed, was 0.014 in replicative senescence against 0.0006 after irradiation and none after
doxorubicin, and in replicative senescence housekeeping promoters carried 39 % less of it than matched CpGs (share
−0.39; −0.36 to −0.46 with each donor left out in turn). In a
separate series, fibroblasts held confluent and non-dividing were sampled monthly for six months: the two donors
whose arrays were not ordered by time along the chip showed no drift (0.88 and 0.86 of the value under reordered
months), and no gap exceeded 0.02 SD. The approach to senescence is not needed. Two further cultured series gave a housekeeping gap per doubling of the same sign as untreated fibroblasts (−0.102 SD; see the section on expression) and of similar size: −0.134 SD (95 % interval −0.141 to −0.127) in a foreskin fibroblast line immortalised with telomerase (GSE268145, 21 cultures), which divides without approaching senescence, and −0.102 (−0.111 to −0.094) in fetal astrocytes (GSE202554, 45 cultures of two donors, 37 from one, over 15 doublings); chip intercepts left the astrocytes' gap unchanged (−0.101). Those intervals resample genes with the cultures held fixed; resampling cultures within each line gives −0.150 to −0.079 for the telomerase line and −0.128 to −0.052 for the astrocytes. The one exception, which we cannot explain, is the mortal cells of the telomerase line: 14 cultures on the same chips and an earlier batch on other chips both gave −0.029 (−0.038 to −0.020). Astrocytes immortalised with telomerase (GSE226079; 43 cultures in three
replicate lines, 29 to 72 doublings) gave −0.083 (−0.092 to −0.074; −0.089 to −0.080 resampling cultures), and −0.084 with chip
intercepts; 81 % of the
spread in doublings lies within line and chip. None of the three series has an arrested control, and each is one cell line, three replicate lines of one immortalisation, or two donors (Supplementary Note 3).

*Mitotic loss at solo-WCGW CpGs follows doublings; housekeeping promoters escape it, partly by replicating early.* Solo-WCGW CpGs (A or T on
both sides, no other CpG within 35 bp) lose methylation with each division, most in partially methylated domains
(Zhou, Dinh et al. 2018). In six culture series rebuilt from IDATs, loss from each culture's earliest arrays at the
678 such CpGs of HypoClock rose with population doublings in every series: per 10 doublings, 1.86 percentage
points in seven primary lines (Endicott et al. 2022, GSE197512; 1.64 to 2.48 resampling lines; positive in 7 of 7;
1.55 with chip intercepts), 1.56 in five fibroblast lines (Sturm et al. 2022, GSE179847; 1.05 to 2.06; 5 of 5; 0.80 with chip intercepts), 1.03
to 1.08 in mortal and 1.50 in telomerase-immortalised BJ fibroblasts, and 0.33 in immortalised astrocytes (three
lines, −0.13 to 0.78). Over all autosomal solo-WCGWs on the array the rates were smaller (0.67 and 0.46). Days
without division added none. With doublings and days in one model, Sturm's 149 arrays in 21 arms (41 of them
contact-inhibited) lost 2.09 points per 10 doublings (1.60 to 2.37) and −0.13 per 10 days (−0.18 to −0.04). Across
13 arrested arms (mitomycin C, contact inhibition, six months confluent) the loss was −0.06 points per 10 days
(−0.21 to 0.09), against 1.52 (1.18 to 1.86) in the nine dividing arms of the same cultures at the same oxygen.
The loss is particular to solo-WCGWs: CpGs with a CpG neighbour (WCGW) or C or G on both sides (SCGS),
re-weighted to the solo-WCGWs' island relation, starting level and replication timing, lost −0.02 to 0.10 points per
10 doublings against 0.70 and 0.48 for solo-WCGWs (Endicott's and Sturm's lines; difference −0.61, −0.68 to −0.48,
and −0.47, −0.53 to −0.35, for WCGW with a neighbour; −0.67 and −0.50 for SCGS; every leave-one-line-out fit at or below
−0.43). Solo-WCGWs in housekeeping promoter regions (1,069 CpGs of 841 genes) did not take part: their loss per 10
doublings stayed between −0.29 and 0.00 points (higher = more loss) in every replication-timing class and domain
below. Part of their difference from other solo-WCGWs is replication timing (Repli-seq of BJ and IMR-90 fibroblasts):
housekeeping promoters replicate early (wave signal 66.6 against 61.3 for solo-WCGWs matched on island relation and
starting-level decile), and in early-replicating domains matched solo-WCGWs do not lose either (−0.12 and −0.23
points per 10 doublings, Endicott and Sturm). With timing quintiles added to the matching, the gap (housekeeping
minus matched loss per 10 doublings; below zero = the housekeeping CpGs lose less) fell from −0.51 to −0.35 in
Endicott's lines (−0.50 to −0.27 resampling lines, −0.45 to −0.25 resampling genes as blocks; leave-one-line-out
−0.45 to −0.31; 7 of 7 lines; −0.39 with chip intercepts) and from −0.40 to −0.22 in Sturm's (−0.33 to +0.01;
leave-one-line-out −0.27 to −0.13; 4 of 5); −0.20 in telomerase BJ cells and −0.38 in immortalised astrocytes.
Within the early-replicating third of solo-WCGWs the gap was −0.16 in Endicott's lines (−0.29 to −0.11; 6 of 7)
and −0.03 in Sturm's (−0.10 to +0.12), and within common highly methylated domains (Zhou, Dinh et al. 2018) −0.14
(−0.26 to −0.10) and −0.09 (−0.14 to +0.09). Where matched solo-WCGWs do lose, the gap stays wide: −0.82 (−0.97 to
−0.69) and −0.57 (−0.87 to −0.26) in the late-replicating third, where housekeeping solo-WCGWs lost −0.15 and 0.00
against 0.67 and 0.57, and −0.62 and −0.28 outside common highly methylated domains. Common partially methylated
domains hold 11 to 16 housekeeping solo-WCGWs per culture, too few to read. In the other contexts the sign turns:
housekeeping WCGW-with-neighbour and SCGS CpGs gained less methylation per division than matched ones (+0.10 to
+0.17), so the housekeeping difference appears only where division removes methylation. Matching to promoter
solo-WCGWs of other genes gave the same (−0.36 and −0.29 with timing; −0.19 and −0.09 within early domains). In
arrested arms the gap did not open (+0.05 per 10 days, +0.02 to +0.07). Solo-WCGWs at non-essential promoters lost
more than matched ones with timing quintiles in the matching (above zero = they lose more; per 10 doublings, Endicott
+0.91, 0.77 to 1.19 over lines; Sturm +1.16, 0.48 to 1.41), within early-replicating domains, where matched
solo-WCGWs barely lost (+0.03 and −0.15), +1.01 (0.78 to 1.82) and +1.28 (−0.10 to +1.76), and in the late third
+0.52 (0.20 to 0.72) and +1.10 (0.46 to 1.46). In Sturm's lines, where nearly every array has a
chip of its own, chip intercepts leave 5 % of the spread in doublings (21 arrays on 10 shared chips), and the gap's
direction is unresolved with them (+0.11, and +0.24 with timing; the line intervals span zero). Timing was matched on two fibroblast
lines' Repli-seq; matching on timing quintiles left the common-PMD share unequal (0.02 against 0.14 in Endicott's
lines), which the domain-restricted fits address.

*Renewing tissues of the same adults.* Among tissues that all renew, no ordering was resolved. Buccal swabs, dried
blood spots and blood mononuclear cells of the same adults aged 19 to 70 (GSE280465, EPIC v2, rebuilt; tissues of
a person spread over shared chips; saliva left out, 16 of 37 arrays failing detection) had housekeeping gaps on
between-person dispersion of −0.04 to −0.11 SD. Without chip in the model, the gap of mononuclear cells was more negative than that of buccal swabs (buccal minus mononuclear cells +0.064, +0.012 to +0.095; 43 donors), but with chip intercepts no pair differed (+0.012, +0.042 and
+0.039, every interval including zero; 32 to 43 donors per pair). Swabs mix epithelial cells and leukocytes in
proportions that were not held.

*Discordant reads in passaged fibroblasts.* GSE253985 (Moqri et al. 2024; BioProject PRJNA1068062): enzymatic
whole-genome methylation sequencing of a neonatal foreskin and an 86-year-old dermal fibroblast line at passages 2,
5 and 8, aligned with Bismark (median depth 15 to 24 at about 190,000 promoter CpGs of the 450k design per
comparison). The first three bases of read 2 and its base 150 were left out in every run: in all seven runs they read
2, 24, 60 and 100 % methylated against about 66 % inside the read, a trace of library preparation. With these bases
kept, the discordant-read gaps below differ by at most 0.003 SD for housekeeping and core-essential CpGs and by at most
0.013 SD for non-essential ones. Per CpG, the discordant-read share is the fraction of read pairs carrying four or more CpGs whose calls
disagree. Each set's change from passage 2 was compared with CpGs matched on island status, level decile and depth
tertile, and the gap is given in SD of the matched CpGs' change, with 1,000 shuffles of set labels within strata as
the null. Stratified on each line's own passage-2 level, level change and relative entropy show gaps of −0.06 to
−0.11 SD, but so does the technical null (the old line's two passage-2 runs against each other; −0.07 to −0.11,
p 0.001). That is regression to the mean: a set that truly sits low regresses less than controls picked by a noisy
low reading. Stratified instead on the other line's passage-2 level, the level and relative-entropy nulls shrink
only part way (housekeeping −0.081 and −0.058, p 0.001), so those two measures stay unreadable, as a true difference
in level predicts. The discordant-read null stays near zero for housekeeping (−0.012, p 0.21) and core-essential CpGs (+0.032, p 0.06),
and the discordant-read gap remains: housekeeping −0.041 (P5) and
−0.099 (P8) in the neonatal line, −0.099 and −0.164 in the old line; core-essential −0.033, −0.088, −0.102 and
−0.139; non-essential +0.070, +0.152, +0.108 and +0.152 (all p at most 0.002).

DNA variants of the donors do not make this gap. A C-to-T variant reads as an unmethylated cytosine, so a second pipeline
listed the CpGs of one run per line that look like variants (at least a quarter of five or more reads on the opposite
strand show another base than G). Of the 192,997 promoter probes, 1,385 sit on such a CpG in the neonatal line and 823 in
the old line. Without every probe that has a flagged CpG within 500 bases, the length of the longest read pairs, the
housekeeping gaps are −0.045 (P5) and −0.104 (P8) in the neonatal line and −0.098 and −0.162 in the old line. The
core-essential gaps move by at most 0.003 SD, and the non-essential ones stay between +0.09 and +0.18 (all p at most
0.005). The housekeeping null is −0.022 on these fewer probes (p 0.05), small against the gaps at passage 8.
In the old line's run, about 5 % of the promoter probes had fewer than five reads on each strand, so a variant there
could not be flagged.

Limits: two lines, three passages, and a null at depth 6. Tables: `data/output/culture_epialleles/gaps.csv`,
`variant_gaps.csv`, `variant_counts.csv`, `variant_lists.csv`; code `culture_epialleles`.

In these series promoter drift in culture follows the division rate, and part of it accrues with time at
a fixed number of doublings (between about a fifth and a half, depending on the model; Supplementary Note 17), and where there is drift the shield is mostly there. Testis is the
exception: in GTEx its promoters outside the gene sets drift faster than blood's (relative-entropy pace 3.8 × 10⁻⁵
against 2.1 × 10⁻⁵ per year; `tissue_pace/paces.csv`) with no housekeeping gap (+0.001). It was larger in the dividing member of each contrast, but across all tissue series of this paper its size
does not order by turnover (testis and muscle in GTEx, muscle and blood in Thompson's series, Huang's tissues
within chip). Each has limits (two tissues of one strain; one glial fraction of two
separating from neurons; replicative and arrested cultures from different experiments, with donors and doublings
not recorded; one immortalised line and two astrocyte donors). The tests of Supplementary Note 17 find no signature of
selection among dividing cells, a shield as large in post-mitotic as in renewing sorted cell types, and housekeeping
drift that does not follow replication timing at a given expression: division paces drift at the look-alikes, and the
shield does not need it.

*Figure 6, series and intervals.* Mouse colon and hippocampus of one cohort (mice resampled);
NeuN−/SOX10− glia and neurons sorted from the same human cortices (donors resampled together) and neurons of a
second series with chip intercepts (donors resampled); the oligodendrocyte lineage and neurons of the same cortices
by whole-genome bisulfite sequencing (donors resampled together); cells in culture (cultures resampled within line,
except untreated fibroblasts, whose interval resamples genes); confluent fibroblasts kept from dividing (the two
donors whose arrays are not ordered by time along the chip; genes resampled).

## Supplementary Note 12. The shield within one person over time

**Within the same people followed for up to 19 years, housekeeping CpGs change less in direction than look-alikes.**
SATSA (E-MTAB-7309; Wang et al. 2018) drew blood from the same Swedish twins up to five times. The deposited betas had cell counts and
batch regressed out, and on them the cross-sectional shield almost vanished (|mean change| +0.00 SD). We therefore rebuilt the
series from its 1,072 raw arrays (444 people, 628 consecutive within-person pairs). Each person's change between two
draws was split into the change everyone makes and the person's own departure from it (Methods). Housekeeping CpGs
changed less in direction than look-alikes (−0.14 SD; deposited betas −0.002), sat closer to the
measurement floor (−0.073) and diverged slightly more slowly (−0.014; Supplementary Fig. S25). Across people, the rebuilt
series showed a cross-sectional shield like other blood cohorts (relative entropy −0.22 SD, dispersion −0.36,
|mean| −0.11). On the deposited betas, the per-person shield share F fell by 0.14 per decade within a person
(−0.23 to −0.05), matching the between-person slope (−0.13). On the rebuilt betas it fell by 0.08 (−0.18 to +0.02), against
−0.26 between people. On the deposited series, which pools the 450k and EPIC waves with a chip-change term, the within-person slope matches the between-person one; on the rebuilt series it is smaller (−0.08 against −0.26)
and not resolved, so a cohort or survivor effect is not excluded. Processing and the pairs retained both differ between versions, so the size within a person is not
settled; its direction agrees with every cross-sectional cohort.

![Supplementary Figure S25](../docs/figures/satsa_idats.png)

**Supplementary Figure S25. Change within one person in SATSA.** (a) Within-person gaps in the series rebuilt from raw arrays: core-essential, housekeeping and non-essential CpGs minus look-alikes (SD) for directed change, divergence per year and the measurement floor. (b) Per-person drift B, shield share F and signed shift S per decade of age, within a person (circles, 95 % interval) and between people (squares), rebuilt series. How to read: each point is a gene set's gap, its CpGs' drift rate (age slope of relative entropy unless the panel says otherwise) minus that of matched CpGs of the same island status and young level, in SD of the drift rate over all CpGs; below zero = the set drifts less than comparable CpGs (Box 1).

## Supplementary Note 13. Mitotic clock scores are associated with methylation deviation across the methylome, most at housekeeping promoters

**Clocks that count cell divisions call people whose housekeeping promoters drift less than their look-alikes older
for their age in non-brain tissues; matched non-housekeeping promoters and matched non-promoter CpGs carry the association
more weakly, the links in neurons are inconsistent, and pace-of-ageing clocks do not show it (Figs. 7, 8).**

**Published clocks agree only partly on who is ageing fast.** Across 60 rebuilt tissue groups we scored 44 clocks that keep at least 90 % of their weight measured.
They are every clock in the biolearn gallery that does so on every rebuilt series with donor ages (scored on the clock track, without the design-flag mask; clocks taken outside the tissue
they were trained on kept as negative controls; Supplementary Fig. S23). The pan-tissue clock of Horvath tracked age in
nearly every group (median r 0.86, up to 0.96; median error 5.2 years) and failed only in retina (r −0.07 and +0.03). Blood clocks taken into solid tissues still ranked donors by age (PhenoAge median r
0.68, Hannum 0.80) but missed their age by a median 24 and 8 years. Once age was removed, the valid clocks of a group
agreed only partly on who was ageing fast: the median correlation between their accelerations was 0.48 (0.84 in heart;
0.04 in liver).

*Clocks by generation in the same women.* On arrays rebuilt without the design-flag probe mask (which removes a
fifth of GrimAge's weight; clocks scored both ways agree at r ≥ 0.997), 44 published clocks kept at least 90 % of their
weight measured; 22 are age clocks of four kinds (Fig. 8): chronological (first generation: Horvath, Hannum, Lin,
Weidner and others), phenotypic and mortality (second: PhenoAge, GrimAge v1 and v2, Zhang, the Ying causal clocks),
pace of ageing (third: DunedinPACE, DunedinPoAm38), and mitotic and stochastic clocks. Their accelerations agreed
only within generation: the first-generation clocks formed one block, GrimAge, DunedinPACE and Zhang another (Fig.
8a). What each generation read of drift differed (Fig. 8b): first-generation accelerations went with a stronger
shield share (r −0.23 to −0.36 for both versions of Horvath's clock, Hannum, Lin and Weidner, five clocks) and three more weakly (Bocklandt, Garagnani and
Vidal-Bralo, r −0.05 to −0.13), the mitotic clock epiTOC1 tracked it closely
(r −0.63), while GrimAge and DunedinPACE were unrelated to it (|r| ≤ 0.09). How far the clocks disagreed in a woman
went with her look-alike drift B when accelerations were adjusted for age alone (r 0.44) or also for chip, signal
intensity, detection and cell mix (0.28), and was unrelated to it once her mean methylation level was held as well
(r 0.07 with B, −0.03 with F; Supplementary Fig. S27b); across 33 non-overlapping tissue groups the median was 0.16. For breast cancer over 2 years after the draw,
no clock and no generation added the shield: given any clock and B, F had odds ratios of 0.77 to 0.83, none resolved
(Supplementary Fig. S27a). Of 45 clocks and scores, three had intervals above one on their own (epiTOC1 2.51, 1.41-6.02; Hannum 1.53,
1.04-2.42; Ying adaptation 1.85, 1.03-3.71), as expected by chance among this many exploratory tests; the
pre-specified PhenoAge did not (1.12, 0.81-1.59).

*Across tissues.* In 58 rebuilt tissue groups with ages from 29 studies (the series above, the TCGA tissues next to tumours and the
mammalian-array human tissues), we scored each person's drift at look-alike promoters (B) and shield share (F)
against everyone else in the group, with every CpG any mitotic clock reads left out of both, and correlated them,
within each group, with each clock's acceleration (its prediction minus the group's age trend). Six mitotic clocks were
scored: epiTOC1 (Yang et al. 2016), epiTOC2 (Teschendorff 2020) and its successor epiTOC3 (EpiMitClocks R package, https://github.com/aet21/EpiMitClocks, commit 2c236cd), which estimate cumulative
stem-cell divisions from promoter CpGs that gain methylation; epiCMIT (Duran-Ferrer et al. 2020); RepliTali (Endicott
et al. 2022), a replicative-age model measured only on the EPIC array; and HypoClock (Teschendorff 2020; its CpGs from Zhou, Dinh et al. 2018), the mean
methylation of 678 solo-WCGW CpGs in partially methylated domains, which falls with division and shares no CpG with
the epiTOC clocks. Outside neural tissue every one went with a stronger shield: epiTOC1 in all 32 groups where it passed
coverage (21 studies; median r −0.50, from −0.08 in Hertfordshire skeletal muscle to −0.88 in prostate next to a tumour), epiTOC2 in
34 of 35 (−0.51), epiTOC3 in 35 of 36 (−0.44), epiCMIT in 31 of 33 (−0.45), RepliTali in 14 of 15 (−0.41; eight
studies), and HypoClock, read in its own direction, in 24 of 28 (+0.30). Medians taken per study were similar (−0.42 to
−0.50; RepliTali −0.27; HypoClock +0.22). In bulk brain regions and retina the links were weaker and mixed (−0.38 to
+0.16 for the epiTOC clocks). Sorted cortical neurons, which do not divide, gave opposite answers in the two series available. In
frontal-cortex NeuN+ nuclei (GSE112179) the epiTOC clocks reversed (+0.25 to +0.50) and so did HypoClock in the 82-donor
group (−0.31); RepliTali did not (−0.21 and −0.43), and epiCMIT reversed in one group only (+0.26 and −0.02). In
parietal NeuN+ nuclei of 84 older donors (GSE267937, aged 53 to 95, half with Parkinson's disease) none reversed:
epiTOC1 −0.33 (−0.17 in the 38 controls), epiCMIT −0.44, RepliTali −0.40. Neurons therefore show no consistent link. Clocks of other kinds went the same way more weakly:
Hannum (median −0.19 outside neural tissue, negative in 75 % of 52 groups) and PhenoAge (−0.21, 83 % of 58). Horvath's
pan-tissue clock (−0.10, 66 % of 58) and DunedinPACE (−0.07, 76 % of 46) showed weaker links, and trait predictors used as
negative controls (body-mass index, smoking and the like) sat at −0.01. These are within-group associations of
age-adjusted scores; where a series has a pooled and a stratified group, both are shown. Three checks address whether a
shared array effect, or drift in general, could move a clock and F together. All use one primary group per study
outside the brain, chosen by donor count before any clock was read (19 to 24 groups per clock). First,
with clock, B and F all adjusted alike for age, log intensity, detection, chip where it is recorded and estimable (not
in the TCGA groups) and two global measures taken on 20,000 CpGs that no scored clock reads, including the probes
DunedinPACE uses to normalise (mean level and compression of betas toward the middle), the links held: median adjusted
r with F −0.52 to −0.53 for the three epiTOC clocks and +0.30 for HypoClock, whose score falls with division. The clocks
also predicted housekeeping deviation at a given look-alike deviation (epiTOC2 −0.50). Cell composition was not
estimated in these tissue groups, so no cell fractions entered the adjustment; mean level and compression stand in only
for a change of cell mix that moves the whole array, and composition remains a possible shared source. Second, against placebo sets of non-housekeeping
promoters sampled one CpG per gene and matched on island status, baseline level, variability across people and probe
chemistry, each scored with the same background and stratum weights as a gene-balanced housekeeping subset, the median
housekeeping advantage in r was 0.08 to 0.09 for the epiTOC clocks and 0.04 for HypoClock; it was positive in 16 to 17
of 22 to 24 groups for the epiTOC clocks, and beyond the placebos' 95th percentile in 8 to 10 of them and in 2 of 19 for
HypoClock. Third, the absolute deviation of three matched classes, housekeeping promoter CpGs, other promoter CpGs and
non-promoter CpGs, at most one CpG per linked gene and each draw scored against its own disjoint background, was related
to the clock at a given background deviation. For epiTOC2 the median partial r was −0.49, −0.34 and −0.42 across 23
groups; housekeeping minus other promoters was −0.071 (95 % interval −0.113 to −0.029; −0.123 to −0.019 with a
small-study correction; −0.055, −0.103 to −0.006, when donors were resampled and every score rebuilt), and other
promoters minus non-promoters +0.050 (0.026 to 0.074). EpiTOC1 and epiTOC3 gave the same pattern; HypoClock showed no
housekeeping margin (+0.022, −0.010 to +0.055). In these cross-sectional data, a person whom an epiTOC clock calls older
for their age deviates less from their peers across the methylome, and most of all at housekeeping promoters. Clocks were scored on the
clock track (protocol change 4); drift on the standard rebuild. In Fig. 7 the mitotic and stochastic column pools epiTOC1, epiTOC2, epiTOC3, epiCMIT, RepliTali, HypoClock and the three
stochastic clocks across all groups, brain included.

*What clocks read in simulation.* Retrained on simulated change, clocks read directed change and are largely blind
to a shield simulated as damped undirected noise, which suggests that the first-generation clocks' link to the shield
in people (Fig. 8b) comes from directed change at shielded promoters: they keep 70-80 % of their accuracy from each CpG's direction alone and 0-10 % from undirected noise
(Supplementary Note 3).

## Supplementary Note 14. Tet3 loss weakens the shield in mouse brain; Tet1 loss, in another study, does not

**Heterozygous loss of Tet3 weakens the shield in cortex and striatum; in a separate study on another array, Tet1
knockout strengthens it.** If faster
removal maintains the shield, losing the remover should make essential promoters gain methylation and lose their
advantage. We scored the consortium's Tet3 heterozygous mice against eight same-age wild types that
shared their array chips (GEO does not record litters) (8 against 8 per tissue). For housekeeping genes, the per-animal shield share F (set deviation as a share of look-alike deviation from the
controls; Methods) rose toward zero by +0.17 in cortex (p 0.006) and +0.25 in striatum (p 9·10⁻⁶). Essential promoters gained methylation against their look-alikes (signed shift S
+0.012 and +0.014), also with each animal's array compression held fixed (Supplementary Note 3). Drift at look-alike
CpGs (B, their deviation from the controls) also rose against the same-chip wild types (housekeeping look-alikes, B +0.009 in cortex, p 0.0008, and +0.005 in striatum, p 2·10⁻⁵, on control means of 0.021 and 0.022). Part of the rise in F therefore comes from its denominator; the signed shift S does not depend on it. The samples are bulk cortex and striatum, so the
change cannot be assigned to neurons: glia, some of which divide, and a shift in the neuron-glia mix were not held.

Tet1 knockout and Tet1 catalytic-dead cortex (Foong et al. 2024; eight per genotype) did the opposite. Both drifted
more overall (look-alike drift +0.03 to +0.04), but essential promoters kept or strengthened their shield (F −0.11 to
−0.17, p ≤ 3·10⁻⁵) and lost methylation against look-alikes (S −0.021 and −0.018, p < 10⁻⁷). The remover at essential
promoters in brain tissue is therefore consistent with Tet3, whose full-length CXXC isoform binds unmethylated CpGs and sits at transcription start sites in neuronal cells (Jin
et al. 2016); the Tet1 study, on another array and with homozygous mutants, does not exclude Tet1. These are single studies on different arrays (Tet3 heterozygous on the mammalian array, Tet1 homozygous on
the mouse array), each with eight mutants per tissue, and a knockout shows a state, which says nothing of a rate. The result agrees with
Krepelova et al. (2025), who found impaired TET activity driving drift in the mouse intestine; our data add
that the effect falls on essential promoters specifically, against same-chip wild types (Supplementary Figs. S3, S4).
Re-processed from the raw IDATs, five of the 24 Tet1 arrays fail detection; on the remaining six or seven animals
per genotype the Tet1 result holds (F −0.09 to −0.17, p ≤ 0.002; S −0.015 to −0.020). The two arrays share only 150
CpG positions in the mouse genome (42 at promoters), so the two models cannot be compared on the same CpGs. Scored
on the 314 genes with promoter CpGs on both arrays, the signs stay opposite: housekeeping F −0.19 in both Tet1 arms
(p ≤ 3·10⁻⁵) against +0.17 in Tet3 heterozygous cortex and +0.25 in striatum (p ≤ 0.009).

Because F is a ratio, a perturbation of the look-alikes moves it as much as one of the set, and two other
perturbations act on the look-alikes. A DNMT3A gain-of-function mutation (W326R; Sarni et al.
2026), which retargets methylation to Polycomb-marked regions (Heyn et al. 2019), moved essential sets' look-alikes
(F about −0.6 in bone marrow, intestine and liver; −0.54 to −0.68 re-processed from the IDATs). Children with constitutional variants in chromatin writers
(NSD1, EZH2, KMT2D, CHD7) drifted more while keeping the shield share (Supplementary Note 3; Supplementary Fig. S21).
In both syndrome series the arrays' bisulfite-conversion index differs between cases and controls, a sign that they
were not processed alike; the effects do not change when the index is held (Supplementary Note 4).

## Supplementary Note 15. Further tests that bound what the shield is

**The shield is not reset by transient reprogramming, has no clear counterpart in RNA and shows no resolved relation
to species lifespan. The selection tests in this section detect no selection among cells, and the tests of
Supplementary Note 17 agree: culture shows no selection signature, the shield holds in post-mitotic cells, and
replication timing does not move housekeeping drift at a given expression.**

*Single-cell clones.* In two strains of human fetal fibroblasts cloned from single cells and grown about 20
doublings each (Flunkert et al. 2018; GSE112812, GSE112873; rebuilt), housekeeping promoter CpGs of the untreated
clones stayed closer to their starting culture than matched CpGs: −0.08 SD (−0.10 to −0.06; 12 clones) and −0.06
(−0.07 to −0.06; 20 clones), resampling clones, while the two arrays of each starting culture differed 25 to 30
times less than the clones did. A clone carries its founder cell's own state, which selection before cloning may
have shaped, and only clones that grew out were arrayed, so this shows the gap inside lineages without separating
maintenance from selection; that needs sister branches of the same founders followed over doublings with their
abundance, which no open dataset provides.

*Selection among cells.* Selection among cells should accumulate with divisions, so the shield's share of drift
should grow along a culture. In seven primary human cell lines passaged to senescence (Endicott et al. 2022), with the
replicate-culture noise floor removed, set CpGs drifted about half as much as matched CpGs once drift was well above the floor. The change of this
share with population doublings was −0.14 per 10 doublings (95 % interval −0.33 to +0.06, seven lines; negative means stronger protection; one line reached 136 doublings),
and −0.055 (−0.21 to +0.10, five lines) in a second study (Sturm et al. 2022, 2023; Supplementary Fig. S14). Neither differs detectably from zero, but the intervals also admit changes of the size selection could produce, so they do not show the share to be constant. With batch intercepts the first estimate is −0.14 (−0.34 to +0.05). In the second study, plate adjustment is possible in four lines, which give −0.003 unadjusted and +0.003 adjusted (intervals about ±0.08); all five of its baseline lines used a pooled noise floor. Rebuilt from raw IDATs and scored on the same
samples, Endicott's lines lose their shield at the reference (housekeeping coupling −0.20 deposited, −0.00
rebuilt) and the change per 10 doublings becomes −0.18 (−0.39 to +0.04), the direction selection predicts; Sturm's
four lines with enough samples keep their shield (−0.37) and show no change (−0.025, −0.08 to +0.03). The culture
test is therefore sensitive to processing and does not separate the two accounts.
Selection would make the share grow, although steady selection per doubling could also keep it constant in long-term cultures that lose clonal diversity,
as mesenchymal stromal cells and iPSCs do (Hollmann et al. 2020). Clonal haematopoiesis, a form of selection in living
blood, did not move the shield (64 patients of Basrai et al. 2026, any clone, DNMT3A or TET2; |F| ≤ 0.022, p ≥ 0.15; re-processed from the IDATs |F| ≤ 0.031, p ≥ 0.19), although clones
without allele fractions are diluted in bulk blood. Across a stem-cell transplant (92 transplants, up to 23 years; Holland 2024),
essential and non-essential promoters moved alike (F −0.058, −0.039, −0.057 for core-essential, housekeeping and
non-essential): a bottleneck did not protect essential promoters specifically (Supplementary Fig. S17). Caloric restriction slows
haematopoietic proliferation. It weakened the shield in one mouse blood series, by less once blood-cell chromatin
openness was matched, and the effect was absent in liver. A second, short series in young mice pointed the other way without reaching significance once
the test reassigned treatment within array chips and refitted each animal's reference (core-essential shield share
−0.09, p 0.16; on arrays rebuilt from IDATs −0.08, p 0.36; Supplementary Note 3); its start and end controls sat on different chips, so its 12-week aging
contrast cannot be told from chip. The turnover ordering in Huang's 11 mouse tissues, which a selection account would predict, did not hold once array
chip was held (section on tissues, platforms and species). None of the observations in this paragraph favours selection and none excludes it; the
contrasts in which the shield goes with division are those of the section on cell division.

*Tuning to lifespan.* Long-lived species drift less at unprotected CpGs, as found for epigenetic disorder and methylation rates
(Bertucci-Richter and Parrott 2023; Crofts et al. 2024): the look-alikes' dispersion rate fell as
about lifespan^−1.15 (weight and tissue held). But a relation of the gap itself to lifespan was not resolved off the 0 % floor (relative
entropy +0.004 per log-unit, 95 % interval −0.036 to +0.044, p 0.83). A phylogenetic generalised least-squares fit, run on the binary-entropy and dispersion slopes, gave no lifespan relation
either. The shield's share of drift does not grow with lifespan on relative entropy either (+0.59, p 0.29). This agrees with Crofts et al. (2026),
whose model of blood stem cells in 11 mammals suggests that stem-cell dynamics drive the lifespan scaling of methylation rates, with no change in maintenance efficiency needed.

*Restoration by reprogramming.* Transient OSKM reprogramming of fibroblasts from three donors (Gill et al. 2022;
rebuilt from IDATs) about doubled promoter drift against cells that failed to reprogram (housekeeping look-alike drift
+0.045, p 0.0002), and essential promoters' share of it did not change detectably (F −0.016, p 0.25; core-essential −0.015, p 0.35; Supplementary Fig. S16). A large
reset of the methylome respected the shield, as aging does; the series has no young donors, so restoration toward a
young shield is untested.

*Within single molecules.* Whole-genome bisulfite reads give the methylation pattern of each DNA fragment across
four neighbouring CpGs (GSE186458; white blood cells and plasma cell-free DNA of 23 donors aged 21 to 75, and 101 sorted
samples of 27 cell types aged 19 to 83). The Shannon entropy of these epialleles had a lower age slope in housekeeping
promoter windows than in windows matched on island status and young level: −0.20 SD (95 % interval −0.25 to −0.10) in
white blood cells, −0.16 (−0.21 to −0.06) in cell-free DNA and −0.17 (−0.20 to −0.08) in sorted cells, where age was
fitted within each cell type. In blood and plasma, housekeeping entropy fell with age while matched windows' rose; in
sorted cells both rose, housekeeping less. The gap was larger than the same windows' gap in mean methylation (−0.12,
−0.11, −0.09), was the same when every window was rarefied to 10 or 20 fragments, averaged over 20 independent
rarefactions (white blood cells −0.20 and −0.19, cell-free DNA −0.16 and −0.13, sorted cells −0.16 and −0.17; spread
across rarefactions at most 0.009), and in sorted cells held when samples were resampled in putative donor clusters
(−0.23 to −0.07) and when any one cell type was left out (−0.18 to −0.12). Leukocyte composition explains little of
it: white-blood-cell samples rebuilt as mixtures of the sorted blood cell types in each donor's estimated proportions,
with no change inside any cell type and scored on the same windows, gave −0.03 (−0.09 to +0.04), about 13 % of the
observed gap in bits per CpG per year (−34 % to +32 %); changing proportions at a fixed depth gave −0.03 and changing
depth at fixed proportions −0.005. Adjusting the white-blood-cell fit for estimated proportions left −0.16 (−0.20 to
−0.08). Core-essential promoters showed the same pattern more weakly (−0.13, −0.12, −0.09),
and non-essential promoters the reverse.

*A transcriptional counterpart.* Housekeeping genes gained less between-individual expression spread with age than
expression-matched genes outside brain in a large mouse atlas, but the rat signal was weak, GTEx showed no turnover
effect, and in Tabula Muris Senis bulk RNA the gap's interval included zero in 15 of 17 organs (turnover-class
contrasts in Supplementary Fig. S19). In the same GTEx
donors, unusual promoter methylation was barely reflected in expression (mean |r| above a permutation null by
0.015-0.022). Chromatin accessibility gave no counterpart either. In single-nucleus data of human prefrontal cortex (121 to 348
donors per cell type), the spread of log counts rose faster with age at essential promoters than at matched ones,
but that measure depends on read depth; between-donor variation in excess of counting noise showed no difference in
any of seven cell types (gaps within ±0.012 SD; Supplementary Note 3). Across 93 Tabula Muris Senis FACS tissue and cell-type
groups (full-length sequencing, cells thinned to a common read depth), the mean difference in age-related change in
residual read-count variability between housekeeping genes and genes matched on expression and dropout was +0.02 SD
(mouse-resampling interval −0.03 to +0.05) for 3 months against pooled 18 to 24 months; core-essential genes gave +0.02
(−0.05 to +0.06), and between-mouse estimates were near zero (positive values mean more added variability at the
essential genes). A planted increase of 0.1 SD at housekeeping genes came back as +0.09 (+0.05 to +0.11), so the design
detects an effect of that size. The estimate held with one-to-one MGI orthologs (+0.02), with depth matched on all
reads (+0.02), and with each of the 19 mice left out in turn (+0.006 to +0.042). The age contrasts split: 3 against 18
months gave −0.02 (−0.05 to +0.01), and males at 3 against 24 months, four mice per age, gave +0.07 (+0.04 to +0.10),
more added variability at housekeeping genes, the opposite of the methylation pattern. Read-count variability in these data includes
amplification noise, so this bounds a counterpart in measured expression variability without testing intrinsic
transcriptional noise.

*Muscle identity.* Skeletal muscle has little shield (GTEx −0.003). To ask whether ageing muscle instead loses its identity toward fat, we placed each person's muscle methylome on an axis from myofibre to isolated adipocyte (7,108 CpGs
scored with each platform's own adipocyte reference; muscle and fat of the same six bodies sit at 0.09 to 0.11 and 0.91
to 0.94). No cohort moved toward fat with age: 78 men aged 68 to 83 (GSE154980) −0.012 per decade (−0.068 to +0.051),
Gene SMART +0.002, GTEx −0.023 and post-mortem muscle −0.022; only 13 obese donors whose age is fixed by chip showed a
positive slope. Relative entropy at muscle-identity genes rose faster than at matched CpGs in one cohort (Gene SMART,
+0.26 SD, 0.01 to 0.51) and in no other. Sarcopenia measures for the Hertfordshire men are not public.

*Exercise training.* In thigh muscle of 67 young adults before and after 4 weeks of interval training (GSE171140;
person and chip held), the squared change from baseline beyond array noise was about a hundredth of that in replicative
senescence (0.0001 against 0.014). Within it, housekeeping promoters carried a fifth less than matched CpGs (share
−0.22; −0.29 to −0.16 leaving one person out), but a control period without training gave a similar share (−0.15),
so the pattern is not specific to training. In eight men after loading, unloading and reloading (GSE114763), the
change was too small to give a share.

## Supplementary Note 16. Drift at unprotected promoters and incident breast cancer: no robust association

**In one prospective cohort, drift at look-alike promoters in blood was not robustly associated with breast cancer
diagnosed years later: an apparent association came largely from arrays whose raw signal had failed, and what remains
depends on preprocessing.**
EPIC-Italy (GSE51032; Durso et al. 2017) holds prospectively collected blood from 845 people. In the raw files, 127 arrays
read at about a tenth of the series' median signal yet passed the usual detection check; all 127 belong to the breast
part of the study (61 women later diagnosed with breast cancer, 64 without cancer, on 15-16 chips), so breast cases
carry a failed array twice as often as controls (Methods, "Analysis practices"; Supplementary Note 4).
These arrays drove an odds ratio of 4.5 per SD for drift B when cases were matched to controls on the same chip, and
none of it remained on chips with normal signal. We leave them out of every analysis. That leaves 718 people: 358
later diagnosed with cancer (174 breast, 166 colorectal; median 5.2 years after the draw) and 360 without a cancer
diagnosis, 113 of the breast cancers more than 2 years after the draw. Per person we scored drift B at look-alike
promoter CpGs (each person against everyone else), the shield share F and published clocks.

On the authors' processed data, B for breast cancer over 2 years after the draw had an odds ratio of 1.29 per SD
(1.04-1.60) with age and sex held, and 1.14 (0.91-1.44) with mean methylation, 11 cell fractions and chip held. In
women matched on age (within 3 years, same chip first; 113 sets) the adjusted odds ratio was 1.49 (1.04-2.69). On the
same arrays rebuilt from the raw files with one SeSAMe recipe, B gave 1.01 (0.75-1.36) adjusted, and the shield share F
0.79 (0.60-1.05). DunedinPACE (1.01) and PhenoAge (1.19, 0.93-1.53) did not predict breast cancer either, and B had no
colorectal signal (0.92). On the rebuilt arrays, with controls taken only from the case's own chip (conditional
logistic regression within chip, failed arrays out), B gave 1.59 (1.06-2.38) over all 142 matched sets with mean
methylation and 11 cell fractions held. For cases diagnosed over 2 years after the draw it gave 1.59 (1.09-2.32) with
age only and 1.49 (0.93-2.39) adjusted (93 sets). The shield measures stayed null: S core-essential 0.70 (0.40-1.24) and
F 0.77 (0.54-1.10) (`data/output/cancer_matched_rsesame/odds_ratios_same_chip.csv`). Drift at unprotected promoters
thus goes with later breast cancer within chip but not in the chip-adjusted cohort model, so the association depends on
how chip is handled. We do not count it as robust; a cohort with cases and controls run on shared chips by design would
decide it.

In another cohort, of childhood-cancer survivors (SJLIFE, 277 deaths among 4,518), B added nothing to DunedinPACE for death (odds ratio per SD 1.01, 95 % interval 0.90-1.13; Supplementary Fig. S20), and the same held on the arrays rebuilt from raw IDATs (1.08, 0.98-1.19; 4,512 first draws). Genome-wide hypomethylation before breast cancer reported in EPIC-Italy (van
Veldhoven et al. 2015) did not replicate in NOWAC; B survives adjustment for mean methylation, but a cohort-specific
finding remains possible until a second prospective cohort is tested. A second series, not prospective (GSE283951; 32 cases
and 53 controls on the EPIC array, rebuilt from raw files, scores centred within chip; blood not shown to precede
diagnosis), gave an odds ratio of 1.11 per SD of B (0.71 to 1.73): no association, with an interval too wide to
refute the first (Supplementary Table S4).

![Supplementary Figure S26](../docs/figures/incident_cancer.png)

**Supplementary Figure S26. Incident cancer in EPIC-Italy, arrays with failed signal left out.** Odds ratio per SD of the shield share F, look-alike drift B and the
signed shift S (core-essential and housekeeping sets) and of published clocks, for any cancer (358 cases), breast
(174) and colorectal cancer (166). Blue circles: all cases, age and sex held. Orange squares: cases diagnosed over 2 years after
the draw (274, 113 and 146 cases), with mean methylation, 11 blood-cell fractions and chip held. 95 % intervals; log scale. How to read: an odds ratio above 1 means people with a higher value of the measure (per SD) were more often later diagnosed with cancer; B is drift at comparable promoters, F the share of it that essential promoters avoid (more negative = stronger shield), S their signed shift (Box 1).

![Supplementary Figure S27](../docs/figures/clock_panel_cancer.png)

**Supplementary Figure S27. The published clocks beside the shield in the breast-cancer models of EPIC-Italy (arrays
rebuilt without the design-flag mask, failed arrays left out).** a, odds ratio per SD for breast cancer diagnosed over
2 years after the draw: circles, the clock alone (coloured by generation); squares, the shield share F once that clock
and B are in the model (filled for the pre-specified PhenoAge); 109 matched sets, 95 % intervals over matched sets,
odds ratios on a log scale; clocks in the order of Fig. 8. b, per woman, how far the adult clocks disagree (SD of
their standardised accelerations) against look-alike drift B and the shield share F. How to read: an odds ratio above
1 means women with a higher value (per SD) were more often later diagnosed with breast cancer; a more negative F is a
stronger shield.

## Supplementary Note 17. Tests of what keeps essential promoters clean

**Ten tests on data already in hand asked where the shield comes from: from Polycomb targets among the matched
CpGs, from cell composition, from a gene's current activity in one tissue, from replication, or from selection among
dividing cells. The shield belongs to promoters unmethylated in every cell type, holds in cells that do not divide,
shows no signature of selection, and sits in the directed part of change within a person.** Unless a paragraph says
otherwise, a gap is the age slope of relative entropy at set CpGs minus that at look-alikes of the same CpG-island
status and young-level decile, in SD of the slope over the paper's CpGs; below zero, the set drifts less (Box 1).
Supplementary Fig. S30 shows all explanations and predictions we tested, with those that failed.

**Look-alikes drawn only from inactive chromatin without a Polycomb mark nearly double the blood gap.** In Hannum
blood (GSE40279) and Jaffe cortex (GSE74193), both on deposited betas, each set CpG kept its island × young-level
stratum, and its look-alikes were drawn only from CpGs of that stratum in one Roadmap chromHMM pool: inactive without
a Polycomb mark (quiescent, heterochromatin, ZNF/repeats), Polycomb only (Polycomb repressed and weak Polycomb
repressed), or every state without H3K27me3. Unmethylated inactive islands are rare among promoter CpGs, so a pool
could also draw on other autosomal island CpGs of the array. Intervals come from 200 donor resamples. With the blood
map (E062), the housekeeping gap was −0.147 SD (−0.225 to −0.088) against all look-alikes and −0.257 (−0.438 to
−0.124) against inactive non-Polycomb look-alikes, a paired change of −0.110 (−0.229 to −0.028); it stayed there with
at least 20 look-alikes per stratum (−0.260) and with the lowest decile cut into five level bins (−0.288, −0.502 to
−0.145). Against Polycomb-only look-alikes it grew to −0.511 (−0.764 to −0.324). The neutrophil map (E030) gave the
same order (inactive non-Polycomb −0.285, −0.468 to −0.156; Polycomb only −0.452), and so did core-essential promoters
(−0.085 against all look-alikes, −0.247 against inactive non-Polycomb, −0.536 against Polycomb only). The gap closed
only against the pool of every state without H3K27me3 (housekeeping −0.021, −0.050 to −0.000; core-essential −0.013,
−0.042 to +0.011), which is mostly active promoter chromatin and so repeats the chromatin matching of Supplementary
Note 8. In cortex (E073) the housekeeping gap was −0.058 (−0.088 to −0.025) against all look-alikes, −0.067 (−0.198 to
+0.024) against inactive non-Polycomb ones, −0.082 (−0.176 to −0.014) with at least 20 per stratum, and −0.154 (−0.210
to −0.098) against Polycomb only. On the signed age slope of methylation (above zero, a gain), Polycomb-only
look-alikes gained 0.47 SD more than the plain look-alikes in blood and 0.52 SD more in cortex, while inactive
non-Polycomb look-alikes gained about as much as the plain ones in blood (−0.03). The Polycomb programme is real and
widens the gap where its targets are among the look-alikes, and inactive islands without it still drift more than
essential promoters. Caveats: in the lowest decile the inactive pool is thin (3 to 7 look-alikes in the stratum that
holds most set CpGs); with both blood maps jointly, the rule of at least 20 per stratum keeps 13,525 of 42,133
housekeeping CpGs and gives −0.199 (−0.349 to −0.083); donor resampling keeps the look-alike CpGs fixed; chromHMM states
come from reference epigenomes of other donors, and "inactive" means without a TSS, enhancer or Polycomb state.

**Matching on how much a CpG varies between cell types removes most of the gap, as much in sorted monocytes as in
bulk tissue.** Each promoter CpG's variability was the SD of its methylation across the 33 sorted cell-type groups of
the Loyfer atlas (GSE186458; reads pooled per group, the probe's own CpG), added as a quintile with fixed atlas cut
points to the island × young-level matching in Hannum blood (656 donors), Jaffe cortex (213) and MESA CD14+ monocytes
(GSE56046, 1,202), on the 89,027 of 109,137 promoter CpGs the atlas measures. Each gap is paired with the plain
matching on the same set CpGs; intervals come from 200 donor resamples. Housekeeping promoters vary far less between
cell types than other promoters (median SD 0.017 against 0.038). The gap fell from −0.168 (−0.237 to −0.104) to −0.059
(−0.090 to −0.028) in Hannum, 65 % removed (60 to 74 %); from −0.060 (−0.085 to −0.016) to −0.019 (−0.036 to +0.006) in
Jaffe, 69 % (53 to 115 %); and from −0.109 (−0.130 to −0.091) to −0.025 (−0.034 to −0.019) in monocytes, 77 % (73 to
82 %). The bulk-minus-monocyte share removed, which a composition source of the gap would put well above zero, was
−0.12 in Hannum (−0.19 to −0.02) and −0.08 in Jaffe (−0.24 to +0.39). Inside the lowest variability quintile the gap
was near zero in every cohort (Hannum −0.007, Jaffe −0.001, monocytes −0.004, against −0.227, −0.085 and −0.136 for the
same CpGs under plain matching). A variability decile, a 20-bin young level, the CpGs common to all cohorts and Jaffe
without its neuron fraction gave the same picture. The tissue's chromatin state alone removed 87 % in Hannum, 94 % in
monocytes and 30 % in Jaffe, and variability added beyond the state moved each remainder by +0.020 to +0.027 SD.
Core-essential promoters agreed in blood and kept more of their gap in cortex (−0.074 to −0.043). Because the gap
shrinks as much within one sorted cell type, where the cell mix cannot change, what the variability match removes
acts within cells: within one cell type, promoters unmethylated in every cell type drift less than promoters whose
methylation is cell-type specific. Caveats: variability and activity are entangled, so this match partly removes the
quantity of interest, and only the bulk-against-sorted contrast is decisive; the 33 groups weigh every cell type
equally, and cortex has only two (neurons, oligodendrocytes); atlas values come from other donors and leave 18 % of
promoter CpGs unmeasured; MESA has no chip term.

**Genes highly expressed in only one tissue show no shield there.** In GTEx (GSE213478, deposited EPIC values) lung
(223 donors), transverse colon (224), ovary (164) and prostate (123), with GTEx v10 RNA-seq of the same donors and
tissue (161, 98, 133 and 62), a gene was specific to a tissue when its median log2(CPM + 1) there was at least 4 and
at least four-fold above each of the other three: 265 lung, 111 colon, 137 ovary and 113 prostate genes outside the
paper's sets, scored on the 146,455 promoter CpGs measured in all four tissues; intervals resample donors and genes
(200 resamples). The housekeeping gap in the same run was negative in every tissue (colon −0.151, −0.244 to −0.059;
lung −0.069; ovary −0.080; prostate −0.104). Averaged over the four tissues, the tissue-specific genes' gap in their
own tissue was +0.111 SD (−0.085 to +0.402), and own tissue minus the other tissues (below zero if they are more
shielded where expressed) was +0.009 (−0.178 to +0.293). Only lung leaned that way (own minus elsewhere −0.218, −0.509
to +0.024; colon +0.039, ovary +0.215, prostate +0.001). In the tissues where they were expressed less, the same genes
drifted slightly more than their look-alikes (+0.102, +0.039 to +0.169). Stricter sets (eight-fold and at least 5:
+0.032, −0.310 to +0.551; at most 1 CPM in every other tissue: +0.104, −0.308 to +0.854) agreed. Across the four tissues
a CpG's matched drift did not fall with its gene's expression (+0.004 SD per log2 unit, −0.043 to +0.079; below zero,
less drift where the gene is more expressed), and adding the own-tissue expression decile to the matching left the
contrast at +0.083 (−0.095 to +0.346). Against housekeeping promoters of the same tissue, tissue-specific promoters
were less shielded (+0.212, +0.001 to +0.527). Binary entropy leaned slightly toward a shield in the own tissue (own
minus elsewhere −0.087, −0.182 to +0.002). Caveats: these promoters are mostly CpG-poor (27-44 % island CpGs, 57 % for
housekeeping) and partly methylated (mean young level 0.25-0.49 against 0.15-0.17), where blood shows no gap either,
so this null is weaker than one at unmethylated islands; GTEx ages come in decade bins, and ovary and prostate each
carry one sex.

**At a given expression, replication timing hardly moves housekeeping drift, while late-replicating look-alikes drift
more in renewing tissue.** Per promoter CpG of the paper's set with one gene, the age slope of relative entropy was
regressed on lateness of replication (BJ and IMR-90 Repli-seq; per SD later), with island × young-level decile and the
gene's own-tissue GTEx expression decile as fixed effects and expression breadth as a covariate, in Hannum blood (656
donors), GTEx whole blood (54) and transverse colon (224), Jaffe cortex (213) and GTEx skeletal muscle (47); intervals
from 200 resamples of donors and 1 Mb genomic blocks. Within housekeeping promoters (above zero, later ones drift
more), the slope was +0.018 SD per SD later in Hannum (+0.002 to +0.041), +0.004 in GTEx blood (−0.022 to +0.039),
+0.016 in colon (−0.011 to +0.036), +0.008 in cortex (−0.014 to +0.033) and +0.005 in muscle (−0.046 to +0.041), and no
renewing tissue differed from cortex (Hannum +0.010, −0.021 to +0.038; GTEx blood −0.004, −0.045 to +0.031; colon
+0.009, −0.030 to +0.037). Later replication raised drift at background promoter CpGs in renewing tissue (Hannum
+0.062, +0.041 to +0.091; GTEx blood +0.049, +0.009 to +0.119; colon +0.109, +0.045 to +0.169) and hardly at all in
cortex (+0.001) or muscle (+0.011). The housekeeping-minus-background interaction (above zero would mean a shield that
weakens at late timing) was therefore below zero in renewing tissue: −0.044 in Hannum (−0.078 to −0.012), −0.045 in
GTEx blood (−0.111 to +0.004) and −0.093 in colon (−0.156 to −0.024), against +0.007 in cortex (−0.023 to +0.036) and
−0.007 in muscle. Holding island relation, probe design and common-PMD status as well halved it (Hannum −0.020, −0.047
to +0.007; colon −0.053, −0.097 to −0.008). The plain tertile gaps look weaker at late timing (blood −0.152 early,
−0.113 late; colon −0.183 and −0.142), but late housekeeping genes are less expressed (log2 TPM 2.9 against 4.1 in
blood) and ten times as often in common PMDs, and the difference goes with expression. Division-linked drift is real
in renewing tissue, and it falls on the look-alikes. Caveats: timing comes from fibroblasts; all betas are deposited
ones; GTEx blood and muscle have about 50 donors, and bulk muscle holds dividing satellite, stromal and vessel cells;
the interaction became a co-primary reading after a smoke run's point estimates had been seen.

**Across culture agents, drift at look-alikes is paced by division, and within Sturm's experiments the shield keeps a
constant share of it.**
The two culture series rebuilt with R SeSAMe were scored per sample against each experiment's earliest day: Sturm
fibroblasts (GSE179847; 56 arms of 9 lines, the 5-azacytidine and regrowth arms left out) and Endicott primary cells
(GSE197512, without its TERT arms). Look-alike drift was read as C, the squared deviation net of the array floor; the
gap as P (below zero when set CpGs drift less); the share as gap per doubling over look-alike drift per doubling (more
negative, a stronger shield). Within an experiment, look-alike drift per day followed the division rate with an
elasticity of 1.00 (0.62 to 1.15; leave one line out 0.86 to 1.06; 44 dividing arms in 12 experiments, intervals from
2,000 resamples of lines); 1 means drift per doubling is fixed, 0 drift paced by time alone. Drift per doubling did
not move with the rate (+0.0008 per doubling of the rate, −0.0047 to +0.0024, on a mean of 0.0099 per 10 doublings).
The gap per doubling shrank slightly in faster arms (+0.0014 per doubling of the rate, +0.0006 to +0.0025, on a mean
gap of −0.0060 per 10 doublings), which the squared measure did not repeat (+0.0002, −0.0004 to +0.0009). The share
moved by +0.07 per doubling of the rate (−0.06 to +0.09), inside the margin of ±0.10 set before the run, and by +0.08
on absolute deviations (+0.03 to +0.13, undecided); core-essential promoters agreed (elasticity 1.00, share +0.03).
Part of the drift accrues with time: a joint fit gives C +0.0091 per 10 doublings and +0.0079 per 100 days at fixed
doublings (+0.0018 to +0.0094), about a fifth of look-alike drift at the median rate of 0.30 doublings a day.
The size of that part depends on the model. We refitted the two series whose arms separate doublings from days, chosen
by a rule on their design (Sturm and Endicott, 640 arrays of 16 lines). Fitted over arrays, C rose +0.0091 per 100 days
at fixed doublings (+0.0056 to +0.0126), which is 23 % of the drift at the median rate in Sturm and 17 % in Endicott.
Fitted over the 73 arms, as drift per day against division rate, the intercept at rate 0 was 26 % of the drift at the
median rate (8 to 45 %) when long arms weigh most. It was 46 % (19 to 63 %) when the weights include the scatter
between arms, and 43 % (17 to 61 %) with equal weights. The contact-inhibited arms themselves drifted +0.0066 per 100 days
(+0.0052 to +0.0089), about half of the fitted intercepts, though the difference was not resolved (+0.0071, −0.0008 to
+0.0124, with the scatter between arms included). Endicott's intercept is an extrapolation, since its arrested arms cover
only 7 days. The housekeeping gap at rate 0 was 33 to 52 % of the look-alikes' intercept (the set drifts less), and its
intervals reached 0; in the fit over arrays the gap's share per day was resolved (−0.61, −0.89 to −0.12). Tables:
`data/output/culture_pace_primary/`.
Contact-inhibited Sturm arms, dividing at under 2 % of their sister arms' rate, kept 29 % of their drift per day (20 to
93 %, five contrasts; descriptive, since each arm is fitted over its own span), and mitomycin-arrested Endicott arms
kept 5 % (−1 to 11 %) over the 7 days both arms cover. Ambient against 3 % oxygen raised look-alike drift per 10
doublings in Endicott's one foreskin line (+0.0080, +0.0010 to +0.0148, on 0.0072); in Sturm's three lines it did
not (−0.0009, −0.0059 to +0.0065), and the share stayed unchanged within wide intervals in both; the deposited betas give the
same readings (elasticity 0.96). Caveats: agents can change methylation by routes other than growth, so each agent
contrast is an association; oxygen rests on three lines and one; resampling samples within an arm treats time points
of one culture as independent (Supplementary Fig. S29).

**Essentiality beyond expression does not grow with doublings and persists in part under arrest.** Per promoter CpG
of about 8,150 broadly expressed genes (71,000 to 76,000 CpGs per series), the drift rate was regressed on the gene's
DepMap essentiality with island status, starting level and the culture's own expression decile held; above zero, more
essential genes drift less (SD of the per-CpG rate per unit of DepMap gene effect). On binary entropy, more essential
genes drifted less beyond expression in both dividing series: +0.042 per 10 doublings in Sturm's fibroblasts (genes
resampled +0.028 to +0.058; lines +0.023 to +0.050; +0.035 with chip intercepts) and +0.039 in Endicott's four
fibroblast lines (+0.025 to +0.054; +0.016, −0.007 to +0.036, with chip intercepts). The expression decile removed about
half of the coefficient held only on island and level (+0.077 in Sturm), and expression as a continuous value with
breadth left +0.030 (+0.012 to +0.045). The effect did not grow with doublings (late minus early at the median
doubling −0.002 in Sturm, −0.027 to +0.025, and −0.002 in Endicott, −0.035 to +0.028). Under arrest it shrank without
vanishing: mitomycin-C arms carried −0.006 per 100 days (−0.021 to +0.011) beside +0.029 in their dividing sisters
(difference −0.035, −0.053 to −0.017), and Sturm's contact-inhibited arms kept +0.015 per 100 days (+0.011 to +0.019)
beside +0.038 (over the days both arms share, difference −0.011, −0.029 to +0.006). Relative entropy showed no
essentiality effect beyond expression in either series (Sturm −0.005, −0.022 to +0.013; Endicott +0.005, −0.010 to
+0.021), and dispersion gave +0.016 and +0.021, which turned negative with chip intercepts. Selection among dividing
cells predicts an effect beyond expression that grows with doublings and is absent in arrest; that signature is not
seen. Caveats: the RNA is a culture mean unpaired with the arrays, so the binary-entropy residual may be residual
confounding by expression; entropy's slope also falls when a CpG moves toward 0 or 1.

**Across passages, epiallele diversity rises at look-alike promoters and rises less at housekeeping promoters.** In the
two passaged fibroblast lines of GSE253985 (neonatal foreskin and an 86-year-old donor's dermis, passages 2, 5 and 8;
the discordant-read paragraph of Supplementary Note 11), each promoter probe opened a window of four consecutive CpGs,
and each read pair calling all four gave one epiallele; the fragments per window were cut by rarefaction to 4 (and, as
a check, 8) in every sample, with the same bases of read 2 left out, and diversity was the Shannon entropy of the epialleles in bits per CpG (higher, more
diverse). Intervals come from 200 resamples of 1 Mb genomic blocks, and two nulls carry no biology: each sample's read
pairs split in two and compared on the same windows, and the old line's two runs of one passage-2 library. Selection
among dividing cells predicts that clones sweeping through the culture lower the diversity of the look-alikes. In
both lines look-alike diversity rose from passage 2 to 8, by +3.1 × 10⁻³ bits per CpG in the neonatal line (+2.5 to +3.8 ×
10⁻³) and +2.3 × 10⁻³ in the old line (+1.6 to +3.1 × 10⁻³), with split-half nulls between −0.4 and +0.2 × 10⁻³. Only
in the old line did the windows already diverse at passage 2 lose diversity, from passage 5 to 8 (−13.9 × 10⁻³, −16.4 to
−11.9 × 10⁻³; nulls reaching −5.2 × 10⁻³), and over the same interval they gained methylation (+0.017 in mean level), a
directed change that lowers diversity as a sweep would. Housekeeping windows, matched on island status, the other
line's passage-2 level decile and fragment count, gained less diversity than their look-alikes (below zero, the set
gains less): −2.3 × 10⁻³ in the neonatal line (−3.0 to −1.6 × 10⁻³) and −4.7 × 10⁻³ in the old line (−5.7 to −3.9 ×
10⁻³), against nulls of −1.4 to +0.3 × 10⁻³. The largest null, between the two halves of the neonatal passage-5 reads,
itself excludes zero (−1.4, −2.4 to −0.4 × 10⁻³), so the neonatal gap stands out from noise less clearly than the old
line's. The gap held at 8 fragments (−3.3 and −5.7 × 10⁻³, where the nulls are wider, −3.5 to +3.3 × 10⁻³), with the
other line's passage-2 diversity added to the matching, and in the old line without its smaller passage-2 run. In the
old line it accrued in both three-passage intervals (−2.2 and −2.6 × 10⁻³). In the neonatal line it accrued by passage
5 (−1.9 × 10⁻³), and the later interval is unresolved (−0.4, −1.1 to +0.3 × 10⁻³). Whether the amount per interval is
constant could not be decided (housekeeping, second interval over the first, 0.21, −0.11 to 0.64, and 1.17, 0.58 to
2.28). Caveats: two lines, one culture each, so the intervals
resample windows; the steps are passages, with no counted doublings; the old line's late loss of diversity at diverse
windows is consistent with a narrowing to fewer clones as well as with the methylation gain, which this design cannot
tell apart. Table: `data/output/culture_windows/`; code `culture_windows`.

**The read-level gap is as large in post-mitotic as in renewing sorted cell types.** In sorted cells of the Loyfer
atlas (GSE186458, whole-genome bisulfite reads), 4-CpG windows at 450k promoter probes were scored for the Shannon
entropy of their epialleles (bits per CpG), and each window's age slope was fitted per class with the cell-type group
as a fixed effect, so that only age differences within a cell type count; housekeeping windows were compared with
windows of the same island status and young-level decile. The post-mitotic class (neurons 10, cardiomyocytes 6,
pancreatic alpha, beta and delta cells 3 each, adipocytes 3) held 28 samples in 6 groups from 19 putative donors; the
renewing class (colon epithelium 5, stomach antrum, body and fundus epithelium 3 each, palatine tonsil epithelium 3,
three sorted T-cell types 3 each) 26 samples in 8 groups from 15 putative donors. Below zero, housekeeping windows gain
less entropy with age. The gap was −0.090 SD (−0.116 to −0.049) in the post-mitotic class, −1.6 × 10⁻⁴ bits per CpG
per year (−4.1 to −1.1 × 10⁻⁴), with matched windows gaining +1.9 × 10⁻⁴ (+0.3 to +8.3 × 10⁻⁴) and housekeeping windows
+0.3 × 10⁻⁴ (−1.4 to +4.7 × 10⁻⁴), and −0.090 SD (−0.113 to −0.045) in the renewing class, −1.3 × 10⁻⁴ (−3.2 to
−1.3 × 10⁻⁴), with matched windows gaining +1.5 × 10⁻⁴ (−0.2 to +4.1 × 10⁻⁴). Post-mitotic minus renewing (below zero, a
larger gap in post-mitotic cells) was −0.3 × 10⁻⁴ bits per CpG per year (−2.4 to +1.5 × 10⁻⁴) and −0.001 SD (−0.048 to
+0.044). The windows both classes measure (−0.2 × 10⁻⁴, −2.1 to +1.7 × 10⁻⁴), reads rarefied to 10 fragments per
window (−0.6 × 10⁻⁴, −3.4 to +1.3 × 10⁻⁴), resampling putative donors (−0.090 SD in each class; −0.129 to −0.030 and
−0.117 to −0.017) and leaving out each donor-sharing block (post-mitotic −0.086 to −0.102 SD; renewing −0.074 to
−0.101) agreed, as did core-essential windows (−0.067 and −0.043 SD) and epipolymorphism (−0.101 and −0.094). Read
depth showed no gap. Because the slopes compare adults within a cell type, the gap accrues during adult life in cells
that do not divide, and the matched windows gained entropy at least as fast in post-mitotic as in renewing cells.
Caveats: few donors per class, with age information concentrated in neurons and cardiomyocytes on one side and colon
and T cells on the other; donors are inferred, since the atlas gives no donor identifiers; class ages differ
(cardiomyocytes 54-83 years, stomach and tonsil mostly under 45); all renewing samples come from one laboratory;
adipocytes and adult beta cells are slowly replaced, so the class is low-turnover more than strictly post-mitotic,
though leaving out the adipocytes or the islet cells keeps the gap (−0.102 and −0.100 SD); the two classes are each
matched against their own look-alikes (Supplementary Fig. S28).

**Within a person, in a second longitudinal cohort, the shield again sits in directed change once chip is held.**
SJLIFE (GSE314261, rebuilt EPIC arrays, PBMC): 372 survivors with two to five arrays (365 with draws on different days, the people analysed; the other 7 have same-day replicates only), 422 consecutive pairs of distinct
draws (median 4.7 years apart) and 365 first-to-last spans (median 5.5 years), on 85,663 drift CpGs measured in every
array. SATSA (E-MTAB-7309, rebuilt 450k waves, 287 people in 172 twin pairs, 628 pairs, median span 10.2 years) was run
again with the same code. Gaps are housekeeping promoters minus look-alikes in SD of each per-CpG change measure, below
zero when the set changes less, with 200 resamples of people (SATSA: twin pairs). Beside the two measures of
Supplementary Note 12, the absolute directed slope |b| and the divergence slope q of consecutive pairs, two estimators
free of noise and leverage bias were read: the squared directed slope from the product of two independent halves of
the people, and the divergence per year from one leverage-corrected span per person. SATSA repeated Note 12 (|b|
−0.142, −0.197 to −0.096; q −0.015, −0.070 to +0.041), and the corrected estimators placed its shield in directed change
(squared directed slope −0.070, −0.126 to −0.021; span divergence +0.049, −0.017 to +0.117). SJLIFE as first specified,
without a batch term, showed no shield in either part (|b| +0.004, −0.017 to +0.019; squared directed slope +0.018,
+0.014 to +0.021, the set changing slightly more; q −0.016, −0.038 to +0.016; span divergence −0.020, −0.048 to +0.026):
every pair of draws crosses array chips, and the median directed slope at housekeeping CpGs was 2.1 × 10⁻⁴ per year
against 0.3 × 10⁻⁵ in SATSA. With each CpG's chip effect removed (estimated with age held on all 4,997 blood arrays,
each array left out of its own chip's mean), SJLIFE turned to SATSA's pattern: |b| −0.132 (−0.214 to −0.033), signed
directed slope −0.147 (−0.205 to −0.087, the set gaining less), squared directed slope −0.049 (−0.138 to +0.006), q
+0.024 (−0.015 to +0.081) and span divergence +0.010 (−0.044 to +0.085). Holding 11 cell fractions, restricting to the
54,142 CpGs both cohorts measure, and adding same-day replicate arrays changed neither cohort; core-essential promoters
agreed at about half the size. On one common scale, the mean-square change over the median span, no part carried a
resolved shield (SATSA directed −2.9 × 10⁻⁶, −5.2 to −0.9 × 10⁻⁶; divergent +4.4 × 10⁻⁵, −1.5 to +10.5 × 10⁻⁵), since
over five to ten years most of a CpG's mean-square change is divergence. Wherever the shield shows within a person it
is in the directed change all people share; the divergence between people is no smaller at housekeeping promoters
in either cohort. Caveats: in SJLIFE the result rests on the chip term, a descriptive adjustment that can also remove
real change shared by a batch's draws, and the prespecified variant without it shows nothing; divergence over five to
ten years is small against the measurement floor, so a modest divergence shield cannot be excluded; SATSA's twins'
spans are treated as independent; the cell fractions come from a whole-blood reference applied to PBMC.

**With blood-cell fractions held, epiTOC2's link to the shield share shrinks by a tenth to a third and stays clearly
negative; HypoClock's link is mostly cell mix.** In four blood cohorts, Hannum (deposited betas, 656 people), EPIC-Italy
(GSE51032, rebuilt, 712), SJLIFE (rebuilt, first PBMC draws, 4,511) and SATSA (rebuilt, first draws, 434), the
per-person shield share F and look-alike drift B of the housekeeping set were scored with every mitotic-clock CpG and
every EpiDISH marker CpG left out, and 11 of the 12 EpiDISH fractions (cent12CT450k) were held beside age, sex and
chip. A negative partial r means people the clock calls further divided have a stronger shield. epiTOC2's link with F
was −0.47 in Hannum, −0.68 in EPIC-Italy, −0.65 in SJLIFE and −0.70 in SATSA; with the fractions it was −0.38 (−0.44 to
−0.31), −0.62 (−0.66 to −0.56), −0.54 (−0.56 to −0.52) and −0.46 (−0.55 to −0.37), a move toward zero of +0.10, +0.06,
+0.11 and +0.23 (bootstrap intervals of the change all above zero). Squared fractions added as well left −0.38, −0.65,
−0.53 and −0.48. The fractions explained 59 to 72 % of epiTOC2's variance at a given age and sex and 18 to 36 % of F's,
so the clock carries far more composition than the shield share does. epiTOC3 repeated epiTOC2, and RepliTali, scored
in SJLIFE only, fell from −0.46 to −0.25. HypoClock, whose value falls with division (here above zero means a stronger
shield in people it calls further divided), went from +0.23 to +0.05 (−0.03 to +0.12) in Hannum and from +0.38 to +0.10
(+0.02 to +0.18) in EPIC-Italy; epiCMIT went from −0.31 to −0.07 (−0.15 to +0.01) in Hannum and kept −0.43 in
EPIC-Italy. epiTOC2's positive link with B (higher, more look-alike drift) shrank and stayed positive (Hannum +0.41 to
+0.23, EPIC-Italy +0.31 to +0.19, SJLIFE +0.55 to +0.45, SATSA +0.35 to +0.23). In blood, then, the agreement across
clocks built on different CpGs rests on epiTOC2, epiTOC3 and, in SJLIFE, RepliTali. Caveats: the fractions are
estimated from the same arrays with a whole-blood reference (applied to PBMC in SJLIFE), so some composition stays
unremoved and the surviving link is an upper bound on what is free of cell mix; in the SATSA rebuild the fractions rest
on 249 of the 600 reference CpGs; HypoClock and epiCMIT fail the 90 % coverage rule in the SJLIFE and SATSA rebuilds.

**Later refuting tests qualify three of these readings.** Each ran on data already in hand, as a module
function with tests (Software and reproducibility).
- *Use in the cell rather than breadth.* In MESA monocytes, CpGs of top-decile expressed genes outside every set that
  are unmethylated in fewer than 15 of the 33 atlas groups were shielded at −0.310 (−0.423 to −0.177; 620 CpGs), more
  than housekeeping promoters under the same matching (−0.101). Atlas variability, added after expression, took the
  housekeeping gap from −0.026 to +0.011, and breadth took it to +0.008. Narrow-breadth CpGs of core-essential genes
  went the other way (+0.31, 122 CpGs). On binary entropy the narrow-breadth gap vanishes (+0.008). Intervals resample
  genes only (`data/output/mesa_breadth/gaps.csv`).
- *A fixed share in culture depends on the model.* Fitting gap = k × B + c across arms, the gap per 10 doublings has
  an intercept (Sturm c −0.0042, p 0.0005, with k −0.12; Endicott c −0.0071, p 0.004). Per 100 days, the share grows
  with the division rate (k × doublings per day −0.53, SE 0.13 in Sturm; −0.54, SE 0.15 in Endicott). Across the 139
  species-tissue groups, on relative entropy, the same fit has no intercept and k = −0.53 (SE 0.09), unchanged by
  lifespan or weight (`data/output/fraction_law/fits.csv`).
- *The essential promoters' own deviation is a person trait.* In 62 SJLIFE same-day replicate pairs run on different
  chips, the deviation of essential promoters at a given look-alike drift was reliable: 0.56 for housekeeping (0.26 to
  0.80) and 0.68 for core-essential (0.42 to 0.87). It went with anthracyclines (+0.26 to +0.31 SD), alkylating
  agents (−0.24 to −0.25), epiTOC2 (−0.56 to −0.61) and death (odds ratio 0.83 to 0.85). Replicates share the
  person's cell mix, so part of this may be composition (`data/output/sjlife_deaths_rsesame/replicates.csv`).

**Taken together**, the tests leave one account that fits them all. The gap does not depend on Polycomb targets among
the look-alikes or on the cell mix. It follows how strongly a promoter is used in the cells measured, and among such
promoters it marks those unmethylated in every cell type. It holds in post-mitotic cells, shows no signature of selection in culture, and does not follow
replication timing at a given expression. Division paces drift at the look-alikes, part of that drift accrues with
time, and within a person the shield lies in the shared directed change. Each analysis is a module of the repository:
`polycomb_match`, `celltype_variability`, `own_tissue_genes`, `timing_tissues`, `culture_arms`,
`essentiality_culture`, `read_entropy_classes`, `within_person_split` and `clock_composition`, each run as
`entropy-age figures <module> --scale paper --seed 42`.

![Supplementary Figure S28](../docs/figures/read_entropy_classes.png)

**Supplementary Figure S28. The read-level gap in post-mitotic and renewing sorted cell types.** Sorted cells of the
Loyfer atlas (GSE186458): post-mitotic class (neurons, cardiomyocytes, pancreatic islet cells, adipocytes; blue) and
renewing class (colon, stomach and tonsil epithelium, T cells; orange). (a) Age slope of the Shannon entropy of
4-CpG epialleles, housekeeping windows minus matched windows, in SD, with cell-type group held; rows: all reads, putative
donors resampled, reads rarefied to 10 fragments per window, and the windows both classes measure. (b) The same gaps in
bits per CpG per year. 95 % bootstrap intervals. How to read: below zero, housekeeping windows gain less entropy with
age than matched windows; equal bars in the two colours mean the gap does not depend on cell division.

![Supplementary Figure S29](../docs/figures/culture_arms.png)

**Supplementary Figure S29. Drift per day and per doubling under culture agents and oxygen.** Sturm fibroblasts
(GSE179847) and Endicott primary cells (GSE197512), rebuilt with R SeSAMe. (a) Look-alike drift C per 100 days against
the division rate, one point per arm (crosses: 5-azacytidine and regrowth arms, left out of the fits). (b) Housekeeping
gap P per 10 doublings against the division rate (below zero, set CpGs drift less). (c) Arrested arms as a fraction of
their dividing sister arm: drift C per day (circles, 95 % intervals) and division rate (squares). (d) Look-alike drift
C per 10 doublings at 3 % and ambient oxygen, one line per control or dexamethasone pair. How to read: in (a), drift
rising with the division rate means division paces drift; in (c), a circle above its square means an arrested arm
drifts more than its division rate allows.

![Supplementary Figure S30](../docs/figures/theory_table.png)

**Supplementary Figure S30. Every explanation and prediction we tested, with those that failed.** (a) Seven
explanations of why active promoters drift less, against twelve tests. Gene use: an active promoter is kept clean in
proportion to its use. Repair at division: errors are put right after each copying of the DNA. Loss of bad cells: cells
with a damaged essential promoter die out. Active erasure: enzymes such as TET remove methylation faster than it is
added. Polycomb gain: the matched CpGs include Polycomb targets, which gain methylation with age. Division history: the
per-person score reflects how often a person's cells have divided. Cell mix, artefact: composition or the array makes
the gap. Green, the result the explanation predicted; red, not the result it predicted; grey, the test does not decide.
(b) Twenty-six predictions. For each, the result that would refute it was written down before its verdict; some verdicts
were read from tables that already existed. A prediction that held up is not proven: the one result that would have
refuted it was not seen. "Held weakly" means that the test could barely have refuted it, or that its interval or
neighbouring tissues leave the refuting result possible. Gaps are in SD; below zero, the set drifts less than its
look-alikes. How to read: a column in (a) with much red is an explanation the data speak against.
