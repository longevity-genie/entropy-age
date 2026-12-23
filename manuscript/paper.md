# Active promoters drift less with age across human tissues and mammals

<!-- Affiliation and funding are for the author to fill (desk #48 default: single author). -->
Anton Kulaga

## Abstract

**Background:** DNA methylation drifts with age, and epigenetic clocks read that drift. That drift spares some CpGs has
been suspected, but earlier comparisons did not separate a gene set from the island status and starting level of its CpGs: promoters of essential genes sit at unmethylated CpG islands, which
move differently from other sites whatever genes they serve.

**Methods:** We matched each promoter CpG of essential and
housekeeping genes with CpGs of the same island status and starting level, and measured drift as the distance of
methylation from its young state.

**Results:** In most human tissues, in most mouse organs and in 88 % of species-tissue groups of
65 mammals (83 % for core-essential genes), housekeeping promoters drift less than these matched CpGs: they are shielded. Random placebo gene
sets show no shield, and holding cell composition in blood, masking unreliable probes or reprocessing the raw data of all but one rebuilt series does not remove it. In three systems where expression was measured in the same samples, matching on it removes most of the housekeeping gap, so in these cells the shield follows how strongly a promoter
is used there. In sorted monocytes, highly expressed genes whose promoter CpGs are unmethylated in few other cell types are shielded too, and matching on how little a CpG varies between cell types removes what expression leaves. Across the 65 mammals, the gap was proportional to the drift at matched CpGs: housekeeping promoters accrued about half of it, whatever the species' lifespan or size. Division sets the pace of drift at the matched CpGs (across 44 culture arms, drift per day rose in proportion to the division rate), but the shield does not need division: in a single-read atlas of sorted human cell types it was as large in neurons, cardiomyocytes and other post-mitotic cells as in renewing ones, although array contrasts in mouse colon and in one glial fraction show a larger gap in dividing cells. Six clocks that count cell divisions call people whose housekeeping promoters (those of broadly expressed genes) drift less than their matched CpGs older for their age, in nearly every non-brain tissue where they could be scored. One of them, HypoClock, shares no CpG with three of the others, the epiTOC clocks, so the association holds for clocks built on different CpGs; in blood, though, HypoClock's link is mostly cell mix, while epiTOC2's keeps most of its size with 11 cell fractions held. The association extends to matched promoters outside the housekeeping set and to matched CpGs outside promoters, so a person these clocks call older deviates less from their peers across the methylome as a whole, with a modest additional share at housekeeping promoters. In sorted neurons, which do not
divide, the two available series disagree on whether these clocks track the shield. Pace-of-ageing clocks such as DunedinPACE show at most a weak link to it.

**Keywords:** DNA methylation; Epigenetic drift; Ageing; Epigenetic clocks; Mitotic clocks; Essential genes; Housekeeping genes; CpG islands; Cell division

![Graphical abstract](../docs/figures/forest_series.png)

**Graphical abstract.** The shield in 56 independent series: housekeeping promoters minus matched CpGs, in standard deviations of the
drift rate; below zero, the promoters drift less (Box 1 shows how the measure is built).

## Background

DNA methylation changes with age across mammalian tissues (Lu et al. 2023), and clocks built from a few hundred CpGs predict
chronological age closely (Horvath 2013; Hannum et al. 2013). Later clocks were trained on phenotypic age
(Levine et al. 2018) or on the pace of ageing (Belsky et al. 2022), and clocks built on the same arrays
need not agree about who is ageing fast. What they read may be largely drift: Meyer and Schumacher (2024) showed in simulations that random
maintenance errors at sites bounded between 0 and 100 % methylation are enough to produce an age predictor. Their
basic model gives every CpG the same maintenance efficiency, although they also fitted site-specific rates estimated from data. Whether drift is the same at every CpG is an old question.
Teschendorff, West and Beck (2013) suggested that genes doing core housekeeping functions are more protected from drift. Rud et al. (2021) found that essential genes keep their methylation better than other genes between replicate cell lines and between colon crypts of one person, and attributed this to selection among cells.
West, Widschwendter and Teschendorff (2013) showed that age-associated drift falls preferentially on genes of low connectivity in the protein interaction network.
Day et al. (2013) linked age-related methylation change to tissue expression and chromatin, and age-related gain and variability of methylation
at Polycomb targets are well established (Teschendorff et al. 2010; Rakyan et al. 2010; Slieker et al. 2016).

Earlier work therefore proposed that essential genes are protected, without a quantitative measurement that
separates a gene set's own behaviour from the properties that travel with it. Essential promoters
are mostly unmethylated CpG islands: in our 27k reference set, 93 % of core-essential CpGs sit in islands near 0 %,
against 33 % of non-essential CpGs. A site near 0 % cannot drift down and moves differently from a site at 50 %,
whatever gene it belongs to. A comparison that does not match on island status and starting level measures mostly
that difference.

Two broad explanations of a real shield make different predictions. Selection among cells would purge cells that
corrupt an essential promoter; it needs cell turnover and should accumulate with divisions. Chromatin maintenance
would hold active promoters unmethylated in every cell, divide or not; it should follow the tissue's own chromatin
and act on a fixed share of the errors. A third possibility concerns removal: Krepelova et
al. (2025) showed that an age-related gain of methylation at hundreds of promoters in the mouse intestine is driven by impaired TET activity, arises
cell-intrinsically in stem cells and spreads through crypt clonality. That finding points to the removal side of methylation turnover.

Here we measure how far each CpG drifts with age and ask whether CpGs in essential promoters drift less than
comparable CpGs. Drift at a CpG is measured as relative entropy from the young state: in every sample, how far the
methylation level has moved from its level in young people, counting a move up or down alike and weighting a move
away from 0 % or 100 % more, because chance variation is smallest there. Its slope on age is the drift rate of that
CpG. For a gene set we compare these drift rates with those of matched CpGs, the CpGs outside the set that have the
same CpG-island status and the same young level, so that a set made of unmethylated islands is compared with other
unmethylated islands. The difference, in standard deviations (SD) of the drift rate over all CpGs, is the gap; a gap below
zero means the set drifts less than comparable CpGs, and throughout the paper "shield" means a negative gap (Box 1
lists the measures and how to read them). Binary entropy, the usual measure, counts how close a level is to
50 %, so a loss of methylation at a low-methylated site reads as a gain in order; because essential promoters lose
methylation faster than matched CpGs, it roughly doubles the gap, and all sizes reported here are on relative
entropy.

This matched gap is, to our knowledge, the first measure of drift protection that compares a gene set with CpGs of
the same island status and starting level. It lets the size of the protection be compared across human tissues,
mouse organs and mammals, and tied to promoter expression measured in the same samples. Per-person scores on the same
design link clocks of cell division to how far a person's methylome as a whole deviates from their peers. The
per-person drift scores, gap estimates and clock summaries are public as a dataset (Availability of data and
materials).

We measure the gap across human and mouse tissues, cultured cells, read-level bisulfite data and 65 mammal
species, and test it against placebo gene sets, cell composition, probe design and preprocessing. We then ask how the
shield is produced, whether it is visible within one person over time, which clocks read it, which further tests
bound it, and whether drift at the unshielded matched CpGs carries health information. The shield follows promoter activity and accrues
with cell division in culture. Clocks of cell division follow how far a person's methylome as a whole deviates from their peers, with a modest additional share at housekeeping promoters, and the two series of sorted neurons disagree on whether these clocks read the shield.

## Results

**Box 1. How to read the drift measures.** At each CpG, a tissue sample gives a methylation level between 0 % (no cell
methylated) and 100 % (every cell methylated). With age the level moves, and people come to differ from each other.
We summarise this per CpG as an age slope of one of four measures (table), then ask whether the CpGs of a gene set change
less than comparable CpGs (the gap).

| Measure | What it counts | Higher slope means | Use it for |
|---|---|---|---|
| Relative entropy (headline) | How far a sample has moved from the young level at that CpG, up or down alike; a move away from 0 % or 100 % counts more, as chance variation is smallest there | The CpG leaves its young state faster | All main comparisons, across tissues and species |
| Binary entropy | How close the level is to 50 % (most mixed) | The level moves toward 50 % | Comparison with earlier work only: a CpG falling from 2 % to 0 % reads as more ordered, which overstates the gaps |
| Dispersion | How much people differ from each other at that CpG | People diverge faster | Random, person-to-person drift |
| Absolute mean change | How much the average level shifts | The shared shift is faster | Directed change, the kind that clocks read |

The gap is the mean age slope of a gene set's CpGs on one measure minus that of matched CpGs. Matched CpGs share the set's CpG-island status and young level, the mean level of the youngest fifth of donors. The gap is expressed in standard deviations of the slope over all CpGs. In every figure, a gap below zero means the gene set drifts less than comparable CpGs (protected; we call this the shield), above zero more. A gap of −0.1 SD is a modest shift of the whole distribution,
detectable because thousands of CpGs are averaged. Gaps from relative entropy and dispersion read as
"drifts less"; on binary entropy a negative gap can also come from CpGs pinned at 0 %, which is why we test CpGs
starting between 10 and 90 % separately ("off the floor").

![Box 1 figure](../docs/figures/box1_schematic.png)

**Box 1 figure. From one CpG to a gap (illustrative, simulated values).** (a) The methylation level of one CpG in
people of three ages; the dashed line is its young level. (b) Relative entropy of each sample's level from the young
level, against age; the slope is the CpG's drift rate, smaller for a CpG in an essential promoter (blue) than for a
matched CpG (orange). (c) Drift rates of all CpGs of a gene set and of matched CpGs, in SD over all CpGs; the gap is
the difference of their means, here drawn larger than most real gaps (mostly −0.06 to −0.30 SD) for clarity.

### Essential promoters drift less than matched CpGs in human blood and cortex

We compared every promoter CpG of three gene sets with matched CpGs, or look-alikes, of the same island status and
young level (Box 1; Methods). The sets are core-essential genes, which CRISPR screens find needed in nearly
every cell line, broadly expressed housekeeping genes, and non-essential genes, the screens' reference set of
dispensable genes.

**In blood and cortex, essential and housekeeping promoters drift less with age than matched CpGs.** In 656 blood
donors (Hannum et al. 2013), housekeeping promoter CpGs drifted 0.15 SD less than matched CpGs on relative entropy;
core-essential CpGs also drifted less and non-essential CpGs more, and the other drift measures gave the same signs.
In prefrontal cortex of adult controls (Jaffe et al. 2016) the housekeeping gap was smaller (−0.06 SD; Fig. 1a).

**The gap was more negative in blood than in cortex, a difference that stays descriptive.** The two studies differ
in pipeline and age range (Fig. 1b; Supplementary Note 5). Dispersion showed the same difference between blood and
four brain regions of the same donors (Lunnon et al. 2014; Fig. 1c, d), but there tissue goes with array slide (chip), so
the contrast stays confounded with batch.

**The gap does not come from the floor at zero methylation or from a residual difference in starting level.**
Matched one by one on young level, which leaves no level difference, the blood housekeeping gap was −0.12 SD; among
blood CpGs starting between 10 and 90 %, off the floor, it was −0.10 SD, with an interval excluding zero. Among those
starting between 20 and 80 % it was absent, so in blood the gap does not extend to CpGs of intermediate methylation
(Supplementary Note 5). In cortex the gap off the floor kept its size but was not resolved.

**Part of the gap is already present in young adults as a lower spread between people.** Matching also on that
spread removed between a third and about two thirds of the blood gap, depending on the young-adult reference cohort
(GSE73103 or the E-Risk twins; Supplementary Note 5). If the lower spread is itself drift held back, this matching
removes part of the effect the gap measures.

**The cortex gap replicates in further brain series.** In three brain regions of about 300 donors (GSE349373), the
housekeeping gap was −0.081 SD in prefrontal cortex and of similar size in amygdala and hippocampus. Each interval
over resampled donors excluded zero, and two smaller cortex series gave small gaps of the same sign (Supplementary
Note 5).

![Figure 1](../docs/figures/tissue_contrast.png)

**Figure 1. Essential and housekeeping promoters drift less than matched CpGs in human blood and cortex.** (a) Set
minus matched CpGs, in SD of four drift measures (binary entropy,
dispersion, |mean change| and relative entropy, each as an age slope), Hannum blood (656 donors) and Jaffe cortex
(213 adult controls); 95 % donor-bootstrap intervals. (b) Blood minus cortex for each set and measure; grey marks a
difference whose interval includes zero. (c) Same donors (Lunnon): between-person dispersion gap in blood and four
brain regions. (d) Blood minus each brain region. Sizes in the text are the relative-entropy rows; binary entropy
overstates the gap. Below zero, the set drifts less (Box 1).

### The gap is not made by the matching, the cell mix, the array or its preprocessing

**Placebo gene sets do not produce a shield.** Of 200 random gene sets of the same sizes passed through the same
matching, none reached any essential set's gap, in blood or cortex, on any of four measures; their means sat slightly
above zero (Fig. 2).

**Cell composition does not make the gap.** Holding 11 of 12 reference-based blood-cell fractions left the blood
housekeeping gap unchanged at −0.15 SD. Within single sorted cell types the gap was present in monocytes and small
in CD4+ T cells, so its size varies between cell types (Supplementary Note 6).

**Probe design and preprocessing do not make it either.** Masking unreliable probes (the probe mask of Zhou et al. 2017) moved no essential-set gap by
more than 0.012 SD, and rebuilding Jaffe's cortex series from its raw arrays strengthened the housekeeping gap, so a
gap's size carries a few hundredths of an SD of preprocessing uncertainty (Supplementary Note 6;
Methods, Uncertainty).

**The shield is also seen within single DNA molecules.** In whole-genome bisulfite reads, each from one DNA
molecule, discordant reads (some CpGs methylated, some not) accumulated more slowly with age at housekeeping promoters
than at look-alikes (white blood cells −0.059 SD), with no averaging over cells (Supplementary Note 6).

![Figure 2](../docs/figures/placebo_sets.png)

**Figure 2. Placebo gene sets do not produce a shield.** For each gene set, 200 random gene sets of the same size,
drawn from genes outside all three sets, were passed through the same
island × young-level matching in (a) Hannum blood and (b) Jaffe cortex. Grey: mean and central 95 % of the 200 placebo gaps, whose means lie at +0.01 to +0.05 SD; blue: the real set's gap, for core-essential, housekeeping and non-essential genes on four drift measures. Below zero, the set drifts less (Box 1).

### The shield across tissues, platforms and species

**The shield is present in most tissues and species tested.** On relative entropy the housekeeping gap was negative in
45 of 56 cohort-tissue series of human and mouse, and its interval over donors or animals lay below zero in 27 and
above zero in none (Supplementary Fig. S22).

**Among human tissues, the gap varies in size and does not follow turnover.** In nine tissues of the Genotype-Tissue Expression (GTEx) project it ranged from
−0.18 SD in colon to about 0 in skeletal muscle and in testis, which renews fastest. Tissues rebuilt from raw arrays
agreed: normal colon carried the gap, three breast cohorts little of it, and retina and neuronal nuclei none
(Supplementary Note 7).

**The shield is weaker in diseased lung.** Disease-free lungs carried a strong gap (−0.26 SD), and tissue next to
lung tumours and lungs with idiopathic pulmonary fibrosis carried a weaker one. Smoking does not account for the
difference: among disease-free lungs, never-smokers and ever-smokers both carried a stronger gap than diseased lungs
(Supplementary Note 7). Holding composition components cannot test this contrast, since they remove the gap in
disease-free lungs as well.

**Mouse tissues carry the shield on several platforms.** Six tissues and whole blood measured by
reduced-representation bisulfite sequencing (Thompson et al. 2018; Petkovich et al. 2017) and liver of BXD recombinant inbred mice
on the mammalian array all carried the gap, from −0.08 to −0.30 SD. In 11 tissues of the
same mice (Huang et al. 2025), renewing tissues appeared more shielded than post-mitotic ones, but the ordering
vanished once array chip was held (Supplementary Note 7).

**Across 65 mammals the shield is the rule.** In the species-tissue groups of the Mammalian Methylation Consortium,
the housekeeping gap was negative in 88 %, and in 73 % off the floor; the core-essential gap was negative in 83 % (Fig. 3).

**Housekeeping promoters accrue about half of the local drift.** Across the 139 species-tissue groups the housekeeping
gap in relative-entropy slope was proportional to the slope of the matched CpGs, with no intercept: gap = −0.53 ×
matched slope (−0.71 to −0.35; intercept −0.03 of a typical gap, p 0.91; species clustered). The ratio did not change
with maximum lifespan or adult weight (p 0.37 and 0.65). In culture the
housekeeping shortfall in squared drift is of the same size (−0.43 to −0.60 of the matched CpGs' drift, per doubling
and per day, in a model across the Sturm and Endicott series), although there a fit allowing an intercept does not
support a fixed ratio (see below). On binary entropy the ratio is larger (−0.77) and the intercept is not
zero, so the proportionality holds on the paper's main measure, not on every measure (Supplementary Note 7).

![Figure 3](../docs/figures/species_shield.png)

**Figure 3. The shield across 65 mammals.** (a) The housekeeping gap (relative-entropy slope) of each species
within each tissue, tissues with at least four species shown separately and the rest pooled; black bars are tissue
medians, labels give the number of species and the share below zero (Mammalian Methylation Consortium array). (b)
All 139 species-tissue groups: 88 % lie below zero. (c) Change of the gap per natural-log unit of maximum lifespan,
weight and tissue held (95 % interval); the housekeeping coefficient (+0.031, or +0.071 per tenfold lifespan; p 0.04)
vanishes off the 0 % floor (+0.004, p 0.83; Supplementary Note 15). Below zero, the set drifts less (Box 1).

### Chromatin accounts for most of the shield in blood and less in cortex

**Active chromatin accounts for most of the gap in blood and for less of it in cortex.** Adding the tissue's own
reference chromatin state (Roadmap chromHMM) to the matching removed 83-91 % of the blood housekeeping gap and 25 %
of the cortex gap (Fig. 4; Supplementary Note 8). In cortex, the state together with sorted neuron and glia
accessibility and the gene's expression decile removed 77 %. This matching may be partly circular, because active
chromatin and an unmethylated promoter can both be outcomes of the same protection.

**Essentiality itself adds little once chromatin and expression are held.** Regressing drift on a gene's DepMap essentiality left no remainder in blood (−0.007 SD per unit of CRISPR gene effect) and a small one in cortex (+0.023) (Supplementary
Fig. S15).

**Drift concentrates where the shield is absent.** Among the 5 % of CpGs whose between-person spread rises fastest
with age, Polycomb-repressed CpGs in blood carried 2.1 times their expected share and housekeeping promoters 0.42
times; cortex was closer to even (Supplementary Note 8; Supplementary Fig. S2).

**The gap does not come from Polycomb targets among the matched CpGs.** Drawing the matched CpGs of each stratum only
from inactive chromatin without a Polycomb mark nearly doubled the blood housekeeping gap (−0.257 SD, −0.438 to
−0.124, against −0.147 with all matched CpGs; cortex −0.067 against −0.058), and drawing them only from Polycomb
chromatin gave −0.511. The gap closed only against active chromatin (Supplementary Note 17). Polycomb targets gain
methylation and widen the gap where they are among the matched CpGs, and inactive islands without them still drift
more than essential promoters.

![Figure 4](../docs/figures/chromatin_match.png)

**Figure 4. Chromatin state accounts for most of the gap in blood and less in cortex.** Housekeeping and
core-essential gaps (SD) matched on island × young level, then with the tissue's own Roadmap chromHMM state, the
other tissue's state, blood's second map (neutrophils, E030) and, in cortex, sorted neuron and glia accessibility.
(a) State composition of set and background promoter CpGs in blood (E062). (b) Hannum blood and Jaffe cortex,
relative-entropy slope. (c) Lunnon's tissues of the same donors, between-person dispersion (no age slope).
(d) Share of the housekeeping relative-entropy gap removed by the own state, sorted accessibility and both (dotted
line: half the gap). Each matching has its own colour and marker. 95 % intervals resample the set's genes; all shares in Supplementary Note 8. Below zero, the set drifts less (Box 1).

### The shield follows promoter expression measured in the same samples

**Where expression and methylation come from the same samples, the gene's own expression accounts for most of the
housekeeping gap.** Adding the decile of each gene's expression to the matching removed 71 to 82 % of the gap in
sorted monocytes, cultured fibroblasts and epidermis (Fig. 5a), and all of the core-essential gap in each
(Supplementary Note 9).

**Genes outside every gene set are shielded in step with their expression.** Among such genes in monocytes, drift
relative to matched CpGs fell from +0.07 SD in the lowest expression decile to −0.20 in the highest, and drift fell
with expression in fibroblasts and epidermis as well (Fig. 5b). In these cells the shield follows how strongly a
promoter is used, whether or not the gene is essential. CD4+ T cells, which have almost no gap, show no such
gradient. The pattern repeats between single cells: in muscle stem cells of three young and three old mice, age added
less cell-to-cell variation at housekeeping promoters, partly in step with the gene's expression in those cells. With
three mice per age this is a first indication (Supplementary Note 9).

**Use in the cell, more than breadth across cell types, carries the shield.** In sorted monocytes, CpGs of the most
highly expressed genes outside every gene set were shielded more strongly when they were unmethylated in fewer than
15 of 33 cell types of a sorted-cell atlas (−0.31 SD, −0.42 to −0.18; 620 CpGs) than housekeeping promoters were
(−0.10). Highly expressed genes specific to a cell type are therefore shielded in that cell type (Supplementary Note 17).
Adding to the
matching how much a CpG's methylation varies between cell types in a sorted-cell atlas removed 65 % of the
housekeeping gap in Hannum blood, 69 % in cortex and 77 % in sorted monocytes, where the cell mix cannot vary; among
the CpGs that vary least between cell types the gap was close to zero. In monocytes, adding this variability after
expression removed what expression left of the gap (−0.026 to +0.011 SD; Supplementary Note 17). Genes highly expressed
in only one of four GTEx tissues (lung, transverse colon, ovary, prostate; 103 to 244 genes each with measured promoter CpGs) showed no shield in
their own tissue (+0.111 SD, −0.085 to +0.402) and drifted as much there as in the tissues where they were expressed at least four-fold less (+0.009, −0.178
to +0.293), although housekeeping promoters in the same tissues kept their gap (−0.07 to −0.15). Promoters of
tissue-specific genes are mostly CpG-poor and partly methylated, where blood shows no gap either, so this null is
weaker than one at unmethylated islands would be. In bulk tissue, too, only some of the tissue's cells may express such a
gene, which the monocyte result suggests is what matters.

![Figure 5](../docs/figures/expression_shield.png)

**Figure 5. The shield follows expression measured in the same samples.** (a) Housekeeping promoter CpGs minus
matched CpGs (SD of the relative-entropy slope; 95 % intervals from resampling the set's genes), with CpGs matched
on island status and starting level (grey) and with the decile of the gene's own expression in the same samples
added (orange); the share of the gap removed is printed. Slopes are on age in monocytes and epidermis and on
population doublings in fibroblasts. (b) Genes outside every gene set: drift of their promoter CpGs relative to
matched CpGs, by decile of the gene's expression in the same samples (mean and 95 % interval). Below zero, the set drifts less (Box 1).

### Essential promoters lose methylation faster and rest lower

**Essential island promoters lose methylation faster than look-alikes and so rest at a lower level.** In a two-state
model of gain and loss pooled per gene set (Methods), the housekeeping loss rate, the share of methylated copies that
lose methylation per decade, exceeded that of look-alikes by 0.0018 in blood and by 0.0042 in cortex. Near zero methylation, faster
loss holds a promoter near its young level, so it goes with less drift. The faster loss
persisted among promoters in the active transcription-start-site state. The lower resting level was largely
explained by chromatin: adding the state to the matching shrank it by about four fifths in blood (Supplementary Note
10; Supplementary Fig. S24).

### Division paces drift at matched CpGs, and the shield holds without it

**Where batch cannot make the contrast, the shield is larger in dividing cells.** In one mouse cohort whose colon and
hippocampus ran on the same flowcells, the housekeeping gap was −0.19 SD in colon and −0.08 in hippocampus, and off
the floor only colon kept it (Fig. 6). In nuclei sorted from human cortex, the gap of NeuN−/SOX10− glia (nuclei
neither neuronal nor of the oligodendrocyte lineage) minus that of neurons of the same 65 donors was −0.055 (Supplementary
Note 11): the glia drifted less. The other glial fraction of the same donors, the oligodendrocyte lineage, did not differ from neurons on arrays or by whole-genome
sequencing, so the glial excess rests on one fraction of one series.

**Neurons carry at most a small negative gap**, which in both sorted series cannot be told from zero once chip is
held and donors are resampled (Supplementary Note 11).

**In culture the shield accrues with division, and cultures kept from dividing drift far less.** In fibroblasts
driven to replicative senescence on shared chips, essential and housekeeping promoters carried less than half the
squared drift of matched CpGs (share −0.58, the set's shortfall as a fraction of the matched CpGs' squared drift; Fig. 6; Methods). A second series of fibroblasts and stromal cells showed
a smaller shortfall of the same sign. A fibroblast line immortalised with telomerase, which divides without
approaching senescence, and passaged fetal astrocytes carried a housekeeping gap of the same sign, here a
difference of drift slopes on population doublings. In the two donors whose arrays were not ordered by time along the chip,
fibroblasts held confluent for six months showed no drift: the housekeeping gap stayed within +0.01 SD, and no set's gap exceeded 0.05. The same fibroblast line without telomerase,
whose cells stay mortal, carried only a small gap, which we cannot explain (Supplementary Note 11).

**On single reads, the shield grows with passage.** Moqri et al. (2024) sequenced two fibroblast lines (neonatal
foreskin; dermis of an 86-year-old donor) at passages 2, 5 and 8 by enzymatic whole-genome methylation sequencing.
In these data we counted, at each promoter CpG, the share of reads covering four or more CpGs whose CpGs disagree
(discordant reads). Housekeeping promoter CpGs gained discordant reads more slowly from passage 2 than CpGs matched
on island status and level, with the level read in the other line so that the matching does not share the noise of
the change. The gap was −0.04 SD by passage 5 and −0.10 by passage 8 in the neonatal line, and −0.10 and −0.16 in the
old line (each outside 1,000 within-stratum shuffles). Non-essential promoters gained discordant reads faster (+0.07
to +0.15). Two sequencing runs of one sample, compared the same way, gave −0.015 (p 0.12). The study has two lines, and
its technical null runs at lower depth (6 reads against 15 to 19 in the passage comparisons), so we read it as a first read-level indication that
the shield builds within molecules as cells divide (Supplementary Note 11).

**Division-linked loss of methylation spares housekeeping promoters.** The mitotic clock HypoClock reads solo-WCGW
CpGs (isolated CpGs flanked by A or T on both sides), which lose methylation with each division. At these CpGs, loss
rose with population doublings in all six culture series, and arrested cultures
lost none. Housekeeping solo-WCGWs lost less than matched ones with replication timing matched (−0.35 and −0.22
percentage points per 10 doublings in two series of primary lines), and part of their advantage comes from
replicating early (Supplementary Note 11).

**Across tissues, the size of the gap does not order by turnover** (Supplementary Notes 7 and 11).

**Division sets the pace of drift at matched CpGs in one fibroblast study.** Across 44
dividing arms in 12 experiments of one fibroblast study (Sturm et al. 2022), compared within each experiment, drift per day at
matched CpGs rose in proportion to the division rate (elasticity 1.00, 0.62 to 1.15; 1 means drift per doubling is
fixed, 0 would mean drift driven by time alone). The share of that drift that housekeeping promoters avoided changed
by +0.07 per doubling of the rate (−0.06 to +0.09). A fit across arms of the gap on the matched CpGs' drift, which allows a gap
without drift, does not support a fixed share. In such a fit the gap per 10 doublings carries an intercept (Sturm
−0.0042, p 0.0005; Endicott −0.0071, p 0.004). The gap per 100 days grows faster than drift with the division rate.
Whether the share is fixed in culture therefore depends on the model (Supplementary Note 17). About a fifth of the drift at the median rate accrued with time at
a fixed number of doublings (Supplementary Note 17). In tissue the division-linked drift also falls on the matched
CpGs: late-replicating background promoters drifted more in blood and colon (Hannum +0.062 SD per SD later
replication, +0.041 to +0.091) and stayed flat in cortex and muscle, while housekeeping drift at a given expression hardly
followed replication timing in any tissue (Hannum +0.018, +0.002 to +0.041).

**The shield holds in cells that do not divide.** In sorted cell types of a whole-genome bisulfite atlas (Loyfer et
al. 2023), with age slopes fitted within each cell type, the entropy of the methylation patterns of four neighbouring
CpGs on single fragments rose more slowly with age at housekeeping promoters than at matched windows, by the same
margin in post-mitotic cells (neurons, cardiomyocytes, pancreatic islet cells and adipocytes; −0.090 SD, −0.116 to
−0.049) as in renewing ones (colon and stomach epithelium, tonsil and T cells; −0.090, −0.113 to −0.045; difference
−0.001, −0.048 to +0.044). The shield therefore builds up during adult life without division. The matched windows
gained entropy in the post-mitotic cells at least as fast as in the renewing ones (Supplementary Note 17). The array
contrasts above, where the gap was larger in mouse colon than in hippocampus and in one glial fraction than in
neurons, differ from this one in platform, measure and donors, and we report them side by side.

**Culture shows no signature of selection among dividing cells.** Selection against cells whose essential promoters
drifted predicts an effect of essentiality that grows with doublings and vanishes in arrest. In two fibroblast series
more essential genes drifted less beyond their expression on one entropy measure (+0.042 SD per unit of DepMap gene
effect per 10 doublings in Sturm's lines, +0.028 to +0.058), but the effect did not grow with doublings (late minus
early −0.002 in both series), and contact-inhibited cells kept part of it (Supplementary Note 17). On single reads,
epiallele diversity at matched promoters rose with passage in both lines, and housekeeping promoters gained less of
it; only windows already diverse in the old line lost diversity late, alongside a methylation gain (Supplementary
Note 17). Together with the flat housekeeping drift across replication timing and the shield in post-mitotic cells, this leaves the shield without need of selection or of maintenance coupled to replication.

![Figure 6](../docs/figures/division_shield.png)

**Figure 6. The housekeeping gap in dividing and non-dividing cells.** Housekeeping promoter CpGs minus matched CpGs
(SD of the relative-entropy slope; 95 % intervals), in series where the compared groups share chips or flowcells.
Blue: cells that divide; orange: cells that do not. Slopes are on age in tissues and nuclei, on population doublings in culture and on
months in confluent cultures, so sizes are compared within a block. Supplementary Note 11 lists the series in the figure and how each interval resamples. Below zero, the set drifts less (Box 1).

### The shield within one person over time

Per person, we scored drift B at look-alike promoters (each person against everyone else) and the shield share F, the share of that drift that essential promoters avoid; more negative means a stronger shield (Methods).

**Within the same people followed for up to 19 years, housekeeping CpGs change less in direction than look-alikes.**
In blood of the Swedish Adoption/Twin Study of Aging (SATSA), rebuilt from raw arrays of 444 people, the
within-person housekeeping gap was −0.14 SD in directed change, the part of each person's change that the whole
cohort shares (Supplementary Note 12). The shield share F also fell within a person, but less steeply than between
people and with an interval that includes zero. Its size within a person is therefore not settled; its direction
agrees with every cross-sectional cohort (Supplementary Fig. S25).

**A second cohort repeats this once chip is held.** In 365 childhood-cancer survivors of the St. Jude Lifetime cohort
(SJLIFE) with two to five blood draws over a median 5.5 years, a person's draws always lay on different chips, and chip
batch dominated their change. With each CpG's chip effect removed, the housekeeping gap in the size of directed change was −0.13 SD (−0.21 to −0.03), as in SATSA (−0.14, −0.20 to −0.10); on an estimator free of measurement noise it was −0.049 (−0.138 to +0.006), against −0.070 (−0.126 to −0.021) in SATSA. Neither cohort showed a gap in the part of change that
diverges between people (SATSA −0.015, −0.070 to +0.041; SJLIFE +0.024, −0.015 to +0.081). Without the chip term
SJLIFE showed no gap, so this replication rests on a descriptive adjustment (Supplementary Note 17). Within a person,
essential promoters are kept from a gain that all people share; their random divergence is not smaller.

### Mitotic clock scores are associated with methylation deviation across the methylome, most at housekeeping promoters

**Clocks that count cell divisions call people with a stronger shield older for their age in nearly every non-brain
tissue.** With every CpG any mitotic clock reads left out of B and F, each of six mitotic clocks, epiTOC1, epiTOC2,
epiTOC3, epiCMIT, RepliTali and HypoClock (Yang et al. 2016; Teschendorff 2020; Duran-Ferrer et al. 2020; Endicott
et al. 2022), went with a stronger shield (Fig. 7; Supplementary Note 13). Of these, epiTOC2 did so in 34 of 35
tissue groups (median r −0.51), and so did HypoClock, which shares no CpG with the epiTOC clocks and whose score falls
with division. In sorted neurons, which do not divide, the two available series disagreed on the mitotic clocks.
In four blood cohorts, holding 11 estimated cell fractions moved epiTOC2's link toward zero by a tenth to a third and
left it between −0.38 and −0.61, while HypoClock's fell to near zero (Hannum +0.05, −0.03 to +0.12; EPIC-Italy +0.10,
+0.02 to +0.18), so in blood the HypoClock link is mostly cell mix (Supplementary Note 17). Outside blood no cell
fractions were estimated, and composition could contribute there.

**These clocks track how far a person's methylome deviates from their peers, most of all at housekeeping promoters.**
With the deviation of each class's own matched background CpGs held, epiTOC2 was related to the deviation of
housekeeping promoter CpGs (median partial r −0.49), other promoter CpGs (−0.34) and non-promoter CpGs (−0.42). For
epiTOC2 the margin of housekeeping over other promoters had an interval excluding zero; HypoClock showed no such
margin. Retrained on simulated change, clocks read mostly directed change (Supplementary Note 13).

**Pace-of-ageing clocks show at most a weak link.** Across non-brain tissue groups, DunedinPACE (median r −0.07) and Horvath's
age clock (−0.10) were weakly linked, close to the trait predictors (body-mass index, smoking) used as
negative controls. In the women of EPIC-Italy, a prospective cohort, five first-generation clocks, which
predict chronological age (two versions of Horvath's, Hannum's, Lin's and Weidner's), went with a stronger shield, and
three others more weakly. epiTOC1 tracked the shield closely, and GrimAge and DunedinPACE were unrelated to it (Fig.
8; Supplementary Note 13).

![Figure 7](../docs/figures/clock_drift.png)

**Figure 7. What clocks read of drift, tissue by tissue.** Each dot is one clock in one rebuilt tissue group (58
groups): the correlation of the clock's acceleration (prediction minus the age trend in the group) with each person's
shield share F (a) and drift at look-alike promoters B (b); clocks
coloured by generation, bars at the median. How to read: a dot below zero in a means the clock calls people with a
stronger shield older for their age in that tissue. HypoClock's score falls with division, so its points lie above
zero when it goes with a stronger shield. Column contents and per-clock counts and medians are in Supplementary Note 13.

![Figure 8](../docs/figures/clock_panel.png)

**Figure 8. Clocks of four generations in the same women (EPIC-Italy, arrays rebuilt without the design-flag
mask, failed arrays left out).** a, correlation between clocks' accelerations (prediction minus the age trend), clocks
ordered by clustering, generation in the side strip. b, correlation of each clock's acceleration with drift at
look-alike promoters (B), the shield share (F) and the absolute gap (P), clocks in the same order. How to read: a red
block in a is a group of clocks that call the same women old for their age; a blue cell in b means the clock calls
women with a stronger shield old for their age. The same clocks in the breast-cancer models, and how far they disagree
in each woman, are in Supplementary Fig. S27.

### Further analyses

Each analysis below rests on few series (Supplementary Notes 14 to 16).

**Heterozygous loss of Tet3 weakens the shield in mouse brain.** Against same-chip wild types, the housekeeping shield
share F rose toward zero by +0.17 in cortex and +0.25 in striatum, and essential promoters gained methylation. Tet1
knockout, in a separate study on another array, strengthened the shield. Each is one study of eight mutants per
tissue in bulk tissue (Supplementary Note 14; Supplementary Figs. S3, S4).

**Further tests bound what the shield is.** It persisted through transient reprogramming, showed no resolved relation
to species lifespan off the floor, and had no clear counterpart in the variability of expression. On single DNA
fragments, the entropy of the methylation patterns of four neighbouring CpGs rose more slowly with age at
housekeeping promoters (white blood cells −0.20 SD). Culture left no signature of selection among dividing cells (Supplementary Notes 15 and 17).

**Drift at unprotected promoters was not robustly associated with later breast cancer.** In EPIC-Italy, arrays
whose raw signal had failed, all in the breast part of the study, drove an apparent association. Without them, the
adjusted odds ratio per SD of look-alike drift B for breast cancer diagnosed more than 2 years after the draw was 1.01
on arrays rebuilt from raw files. Its interval included 1 on the authors' processed data as well. With controls taken
from each case's own chip it was 1.49 (0.93 to 2.39), and 1.59 (1.06 to 2.38) over all cases, so a link through chip
handling is not excluded (Supplementary Note 16; Supplementary Fig. S26).

## Discussion

Age-related methylation drift is not uniform. With island status and starting level matched, essential promoters
drift less than look-alike CpGs in most tissues and species tested, by a modest margin (about 0.15 SD in blood, 0.06
SD in cortex, near zero in some tissues and cell types) that the matching, cell composition, probe design and
normalisation do not produce.

The qualitative suggestion belongs to Teschendorff, West and Beck (2013), who drew on the finding of West et al.
(2013) that drift falls on genes of low network connectivity, and Day et al. (2013) already linked age-related
methylation change with tissue-specific expression and chromatin state. Matched on island status and starting level,
the protection becomes a size that can be compared across tissues and species and tested against a null. That size follows how strongly a promoter is used in the cells measured, is about half of the local drift across mammals, holds in cells that do not divide, and clocks of cell division read it as part of a deviation across the whole methylome.

**The shield belongs to active promoters.** In sorted monocytes, in epidermis and in cultured fibroblasts, three
systems from different laboratories, matching on the decile of the gene's own expression removed 71 to 82 % of the
housekeeping gap and all of the core-essential one, and genes that belong to no gene set were shielded in step with
their expression. Essential and housekeeping
genes are therefore shielded in proportion to their expression, and a gene set adds little beyond promoter activity;
whether expression causes the protection or only marks it is not shown. The use that counts is use in the cells
measured: in sorted monocytes, highly expressed genes specific to monocytes were shielded more strongly than
housekeeping genes, while in bulk tissue genes highly expressed in one tissue only were not shielded, perhaps because
few of its cells express them. Matching on how little a CpG varies between cell types removed what expression left of
the gap, so among active promoters the shield marks those kept unmethylated in every cell type. This is close to what Day et al. (2013)
described; the matched design adds the share explained and the gradient outside the sets. Drift concentrates in the
mirror image: in blood the CpGs whose spread rises fastest are Polycomb targets, the known age-hypermethylated
programme (Teschendorff et al. 2010; Rakyan et al. 2010; Slieker et al. 2016), so calling blood drift "stochastic"
fits only the part outside that programme. The shield is not that programme seen from the other side, though:
against inactive islands without Polycomb marks the blood gap nearly doubles. The kinetic fits add a direction: essential island promoters lose
methylation faster than look-alikes, also among promoters that share the active transcription-start-site (TSS) state, and so rest lower.

**Division paces drift at matched CpGs, and the shield holds without it.** In series where batch cannot make the
contrast, the gap is larger in colon than in hippocampus of the same mouse cohort and in glia than in the same donors'
neurons, it is large in fibroblasts driven to replicative senescence, and cultures kept from dividing drift far less.
Vaidya et al. (2023) tie methylation entropy to stem-cell division across mouse tissues. Division is no general rule
for the shield, though: human testis, which renews fastest, shows no gap, the ordering of Huang's 11 mouse tissues
vanishes within chip, and in sorted human cell types read molecule by molecule the gap was as large in post-mitotic as
in renewing cells and built up within adult life. What division sets is the pace of drift at the matched CpGs: across
the agents of one fibroblast study drift per day rose in proportion to the division rate, late-replicating background promoters
drifted more only in renewing tissues, and within one study the share that housekeeping promoters avoided stayed the same
at every division rate, although a fit across arms that allows a gap without drift does not support a fixed share. Selection against cells whose active promoters drifted and maintenance coupled to replication would both tie the shield to division, and the data give neither a role: essentiality beyond expression did not grow
with doublings, housekeeping drift did not follow replication timing at a given expression, and the gap held in
post-mitotic cells. The account that fits all of these is that active promoters, and among them those kept unmethylated in every cell type, are held
unmethylated whether or not the cell divides, while the matched CpGs collect drift that division mostly paces and that
partly accrues with time alone. The array contrasts that order with turnover and the atlas contrast that does not
differ in platform, measure and donors, and we cannot yet reconcile them.

**Tet3.** Halving Tet3 in mouse brain makes essential promoters gain methylation and weakens the shield against
same-chip wild types, while losing Tet1 in another study does not. Krepelova et al. (2025) showed that impaired TET
activity drives intestinal drift; our data are consistent with it and place the effect at essential promoters in
bulk brain tissue. Within a person the shield sits in the change all people share, in SATSA and, with chip held, in SJLIFE, while divergence between people is as large at essential promoters as at matched CpGs: essential promoters are kept from a directed gain, and nothing shows that they shed random errors
faster. Removal by TET at active promoters would give that pattern, and since the gap holds in post-mitotic cells such
removal would not need replication to dilute methylation.

**Mitotic clocks track overall deviation, most at the shield.** Six mitotic clocks called people whose housekeeping
promoters drifted less than their look-alikes older for their age in nearly every non-brain tissue where they could
be scored, including HypoClock, whose CpGs lie in partially methylated domains and share none with the epiTOC clocks.
Matched promoters outside the housekeeping set and matched CpGs outside promoters carried the association more
weakly, so a person these clocks call older deviates less from their peers across the methylome as a whole, with a modest
additional share at housekeeping promoters. Cell composition contributes to this link: in blood, holding 11 cell fractions shrinks epiTOC2's link by a tenth to
a third and HypoClock's to +0.05 to +0.10, so there the agreement across clocks rests on epiTOC2, epiTOC3 and, in SJLIFE, RepliTali;
outside blood no fractions were estimated. Pace-of-ageing clocks such as DunedinPACE showed at most a weak link. In one
cohort, clock accelerations agreed only within generation. Which part of drift a clock reads is therefore one source
of the disagreement between clocks. Whether these clocks fail to read the shield in cells that no longer divide is
unsettled, since the two sorted-neuron series disagree.

**Further results.** Off the 0 % floor no relation of the shield to species lifespan is resolved, in line with
Crofts et al. (2026), whose model ties the lifespan scaling of methylation rates to stem-cell dynamics and needs no change in maintenance efficiency. The shield persists through transient reprogramming and has no clear RNA counterpart. In
EPIC-Italy, an association of drift at look-alike promoters with later breast cancer came largely from arrays whose
raw signal had failed. Without them the adjusted estimate's interval included 1 on the authors' processed data and on rebuilt arrays.
Two matched models kept an interval above 1: age-matched sets on the processed data (1.49, bootstrap interval 1.04-2.69) and, on rebuilt
arrays, controls from each case's own chip over all cases (1.59, 1.06-2.38). For cases over 2 years after the draw
the latter fell to 1.49 (0.93-2.39) (Supplementary Note 16). The estimate thus moves with processing and with how chip
is handled, so on this evidence drift B is not an established marker of breast-cancer risk; a cohort with cases and
controls on shared chips by design would decide it.

**Limits.** (i) Processing moves results of this size. Effects of 0.02 to 0.1 in a gap are near the ±0.05 SD
preprocessing uncertainty. One cultured series (Endicott et al. 2022) shows a shield on deposited values and none
on rebuilt arrays (Supplementary Table S4). The breast-cancer
association came from arrays with failed signal that the usual detection check passes. Every array series with
public raw array files (IDATs) was therefore rebuilt; Hannum, Lunnon, GTEx, the Multi-Ethnic Study of Atherosclerosis (MESA) and the mammalian consortium keep the authors'
processing (Supplementary Note 4). (ii) Array chip, the slide on which samples are hybridised together, confounds
several contrasts; those that chip fully determines are reported as unidentifiable, and the evidence for division
rests on the series where it does not. (iii) Each line of that evidence is narrow: two tissues of one mouse strain,
one glial fraction of two, one immortalised line and astrocytes of two donors. The atlas contrast of post-mitotic
and renewing cells rests on few donors per cell type, inferred because the atlas gives no donor identifiers, with all
renewing cells from one laboratory; the within-person replication in SJLIFE rests on a chip adjustment; the culture
agents can change methylation by routes other than growth. (iv) Matching on chromatin or
expression may be circular, since an active, unmethylated promoter and its chromatin state may both be outcomes of
the same protection. (v) The Tet3 result is one study of 16 mice per tissue on one array; the Tet1 comparison uses
another array and homozygous mutants. (vi) Cell mix, body mass index, smoking and batch confound per-person
methylation outlier burdens (Seeboth et al. 2020); our within-sample contrast (set against matched CpGs in the same sample) removes about half of the slide-batch
excess (Supplementary Note 3), so batch must be held in every per-person use. (vii) Most tissues have only the gap itself: chromatin
state, expression from the same samples and gain and loss rates were available in a few systems, and read-level
epiallele entropy in one atlas (Supplementary Table S5). (viii) Bisulfite arrays and RRBS read
5-hydroxymethylcytosine as methylation. It is abundant in neurons and is the product of the TET enzymes, so the Tet1
and Tet3 shifts, the loss rates in cortex and the neuron-glia difference cannot be assigned to 5-methylcytosine
alone.

## Conclusions

Promoters of essential and housekeeping genes drift less with age than matched CpGs by a modest,
reproducible margin. Most of that margin is what the promoter's own activity predicts. Across 65 mammals housekeeping promoters accrue about half of the drift of matched CpGs, whatever the species' lifespan or size. In sorted monocytes, genes highly expressed only in that cell type are shielded too, while in bulk tissue genes expressed in one tissue only drift as much as matched CpGs. Division paces drift at the matched CpGs, but in a single-read atlas the shield is as large in post-mitotic as in renewing sorted
cells, and within a person it protects against a gain that all people share.
Clocks of cell division call people with a stronger shield older for their age in nearly every non-brain tissue
tested, and they follow how far a person's methylome as a whole deviates from their peers, with a modest additional
share at housekeeping promoters. The two series of sorted neurons disagree on these clocks, and pace-of-ageing clocks
show at most a weak link. Culture shows no signature of selection among dividing cells, and replication timing does not move housekeeping drift at a given expression. What
keeps always-active promoters unmethylated without division, and whether TET removal does it, is the question the next
experiment should answer, by perturbing TET or transcription in post-mitotic cells and reading single molecules.

## Methods

### Analysis practices

The same rules apply to every series; the subsections below give the details.

- **Raw data, one preprocessing.** Every array series with public raw (IDAT) files is rebuilt from them with one
  pinned recipe of the R package SeSAMe; deposited beta values are used only where no raw files are public (GTEx, whose raw arrays are
  under controlled access, and the older cohorts listed under Preprocessing), and such results are labelled as
  deposited wherever they appear.
- **One platform per estimate.** Arrays of different platforms (450k, EPIC, EPIC v2, mouse and mammalian arrays) are
  not pooled, except in the two studies named under Preprocessing, which carry a term for it; a study measured on several platforms is analysed as separate series. EPIC v2 replicate probes are
  averaged per CpG.
- **Sample and CpG quality.** Arrays detected below 90 % are excluded, and so are arrays whose mean signal is below a quarter of the series median (a failed hybridisation can still pass detection; the failed arrays found read at about a tenth of the median); one array per donor and group is used (the first when a donor was arrayed more than once). CpGs missing in more than 5 % of a group's arrays are dropped (10 % for RRBS and Gill's transient-reprogramming series). In the dedicated analyses (below), the remaining sporadic missing values are filled with that CpG's median, alike for set and background, so the set and its controls share one quality-passing universe. The series run through the shared age-slope program (below) use only CpGs measured in every array of a group, so nothing is filled there. Rerun on complete CpGs, the headline gaps agree to the third decimal (Supplementary Note 4).
- **Batch and chip.** Batch, centre and other technical variables are held where given; every age slope is fitted a
  second time with chip intercepts, and how far age is confounded with chip is tabulated for every series. A contrast
  that chip fully determines is reported as unidentifiable.
- **Matching and scale.** Each gene set is compared with CpGs of the same island status and young-level decile, in SD
  of the drift measure over all CpGs; results are also given off the measurement floor (CpGs starting between 10 and
  90 %), on the all-CpG scale.
- **Uncertainty.** Intervals resample donors (or animals, or cultures). Each resampled gap is divided by the full sample's SD, so the scale stays the same across resamples. An interval is not given when fewer than half the resamples leave enough degrees of freedom to fit the age slope. A second interval
  resamples genes. Claims about the size of a gap rest on the donor intervals. The shares of the gap removed by chromatin or expression matching, and series without donor resampling (Supplementary Table S5), carry gene-resampling intervals. These measure stability over genes with the donors held fixed. P-values that permute set labels over CpGs, or sum residuals per gene with a
  cluster-robust error, hold the samples fixed. They reached small values with ages shuffled, so they do not test an association with age
  and are not used as evidence.
- **One program for the series with a description file.** The age-slope series that each have a description file run through one
  shared program driven by that file (sample fields, covariates, groups), so none of them is processed its own way. The other analyses,
  among them the blood and cortex discovery cohorts, use dedicated code with the quality rules above.
- **Controls and review.** Random gene sets of the same size go through the same matching (placebo sets); code and
  claims were reviewed by independent AI agents, built on language models of two families, before results were relied on.
- **Epigenetic clocks.** Clocks are scored on a lighter preprocessing of the same raw files, without detection masking,
  so that no clock CpG is dropped and imputed; the share of each clock's weight that is measured is reported, EPIC v2
  uses shared-probe clocks (scored only on the clock CpGs present on that array, without imputation), and clock ages are compared as acceleration within one series and one platform.
  The scores are indices computed on our matrices with each clock's published coefficients, without each clock's own
  normalisation or missing-value rule (Supplementary Note 4).

### Datasets

All data are public; Supplementary Table S1 lists every dataset with its accession, platform, whether deposited
or rebuilt values were used, and the analyses that read it. The main human cohorts are Hannum blood (GSE40279, 450k,
656 donors aged 19-101), Jaffe prefrontal cortex (GSE74193, 450k, 213 adult controls aged 21-85), Lunnon blood and
four brain regions (GSE59685), GTEx nine tissues (GSE213478, EPIC), SATSA (Swedish twins, repeated draws; E-MTAB-7309), EPIC-Italy (a prospective cohort; GSE51032) and the St. Jude Lifetime cohort (SJLIFE) of childhood-cancer survivors (GSE314261; Eulalio et al. 2026); read-level whole-genome bisulfite sequencing (WGBS) is from GSE186458. Series found by a later search of the public repositories, all rebuilt from
raw files, are epidermis with RNA-seq of the same women (E-MTAB-8993, E-MTAB-8992, E-MTAB-8995), fibroblasts with
and without telomerase (GSE268145), four tissues of the same adults (GSE280465; Apsley et al. 2025), orbitofrontal cortex (GSE254293; Fröhlich et al. 2024),
passaged astrocytes (GSE202554; Higgins-Chen et al. 2022), astrocytes immortalised with telomerase (GSE226079; Minteer et al. 2023), three brain regions of about 300 donors (GSE349373), sorted cortical neurons
(GSE112179; Pai et al. 2019) and senescent fibroblasts and stromal cells (GSE227160; Kwiatkowska et al. 2023). Further series are sorted cortical nuclei
(GSE279509, Walker et al. 2025; GSE66351, Gasparoni et al. 2018), a second cortex series (GSE252501; White et al. 2024), fibroblasts made senescent in three ways (GSE197723),
arrested fibroblasts (E-MTAB-15859), mouse colon and hippocampus by RRBS (GSE233734, Olecka et al. 2024; GSE304754), monocytes and T cells of MESA with expression (GSE56046, GSE56045, GSE56581, GSE56580), fibroblast cultures with RNA-seq (GSE179847,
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
CpG in a promoter of a gene in the three sets, which overlap (6,891 core-essential, 42,173 housekeeping and 4,945 non-essential in cortex, 49,137 distinct; 6,884, 42,133 and 4,935 in blood) and a
fixed random background of 60,000 promoter CpGs. Placebo, hotspot and composition analyses used all autosomal
promoter CpGs. For DepMap essentiality we used the mean CRISPR gene effect (DepMap 24Q4 Public, CRISPRGeneEffect.csv) among broadly expressed genes, those at 1+ TPM in 50+ of 54 GTEx v8 tissues (gene median TPM).

### Preprocessing

Every array series with raw IDAT files on GEO is rebuilt with one pinned recipe in R SeSAMe 1.24.0 (R 4.4.3, sesameData 1.24.0); SATSA and Gill's transient-reprogramming series are rebuilt with methylprep 1.7.1 in SeSAMe-like mode. The recipe is `prepSesame("QCDPB")` for human arrays (the mouse and mammalian arrays use SeSAMe's recipes for those platforms, TQCDPB and SHCDPB): the quality mask, channel-switch inference, non-linear dye-bias correction, pOOBAH detection masking and noob background correction (Triche et al. 2013; Zhou et al. 2017; Zhou, Triche et al. 2018);
samples detected below 90 % are excluded (counts per series in Supplementary Note 3). On Jaffe's cortex, rebuilt both ways, the two implementations agreed within 0.004 SD
(Supplementary Note 2). Results from cohorts with no
raw IDATs on GEO (Hannum, Lunnon, GTEx, the sorted-cell MESA series, GSE41037 and the mammalian consortium's
superseries) rest on the authors' processing and are marked as not rebuilt wherever they are reported; their
normalisation is the authors' (GTEx: noob and BMIQ). SATSA, which was rebuilt, also has deposited betas with functional normalisation, reported beside its rebuild. Rebuilt arrays receive only
SeSAMe's per-sample steps, with no between-sample normalisation (no quantile, BMIQ or functional normalisation);
each sample's beta distribution is compared with its series' median (Supplementary Note 4). Effects are estimated
within one dataset and platform, with two exceptions that pool platforms inside one study with a term for it:
SATSA's 450k and EPIC waves (a chip-change term per pair of draws; the 450k-only rebuild is reported beside it) and
the stem-cell transplant series' batches (Supplementary Table S1) (batch terms; each donor-recipient pair within one batch). Supplementary Table S4 lists,
for every analysis, the platform, processing, the source of any second track (chromatin, expression, outcome) and
whether it comes from the same samples, the same study or another study. Quality control (QC) follows one written practice (Supplementary Note 4): every series has a sample flow from deposited
samples to IDAT pairs, QC and model rows; arrays are excluded on detection, with the bisulfite-conversion index,
intensities and each sample's beta distribution recorded beside it; set and background CpGs share one quality-passing
universe fixed before any group comparison, so missingness cannot differ between them; within each series the leading
principal components are decomposed by chip, row and position, and each design variable's confounding with chip is
measured; a contrast that chip fully determines is reported as unidentifiable and left unadjusted. Technical covariates were removed in every age slope (blood: plate, site, sex, ancestry; cortex: plate,
sex, ancestry, neuron fraction; other cohorts as available). RRBS CpGs were kept when covered by at least 10 reads in 90 %
of a tissue's samples.

### Drift measures

No differentially methylated positions or regions are called. For each CpG we fitted, with covariates, the age slope of (i) relative entropy from the young state, (ii) binary
entropy H(m) = −m log2 m − (1−m) log2(1−m), (iii) between-individual dispersion |residual| / sqrt(m̄(1−m̄)), and (iv)
the absolute age slope of the mean. Relative entropy is the Kullback-Leibler divergence KL(x ‖ m_young), in bits,
between a sample's methylation level x and the young reference level m_young at the same CpG, treated as Bernoulli
probabilities: KL = x log2(x / m_young) + (1 − x) log2((1 − x) / (1 − m_young)); its age slope ("kl_slope") is the headline measure. The young reference m_young is the mean of the youngest fifth of donors by age in each cohort; these donors stay in the slope fit, and the same reference sets the young-level deciles used for matching. Relative entropy counts a move up or down alike, assumes no
destination, weighs a move away from an extreme level more, as binomial sampling does, and is close to the squared
standardised deviation, so it carries both mean change and spread. Binary entropy reads a loss of methylation at a
low-methylated site as a gain in order and so overstates the gaps; every analysis whose headline rested on entropy is
computed on all four measures side by side, on the same seeds (Supplementary Notes 1 and 2, Table S2).

### Matched comparison

Each set's CpGs were compared with all other CpGs in the same stratum of CpG-island status (fixed by sequence) and
young-reference methylation decile, the matched control CpGs ("look-alikes"). With s_k the set's CpGs in stratum k,
c_k the controls there, n_k = |s_k| and v̄ a mean of the per-CpG measure v (an age slope), the gap is
G = Σ_k n_k (v̄(s_k) − v̄(c_k)) / (Σ_k n_k · SD(v)), SD(v) taken over all CpGs analysed. P-values computed with the samples fixed, by permuting set labels among CpGs or by summing residuals per gene with a
cluster-robust error, measure how consistently a set differs from its look-alikes and say nothing on whether the
difference comes with age: with ages randomly shuffled they still reached small values (liver of mice kept in an outdoor enclosure, five shuffles, p from
3·10⁻¹⁷ to 0.012). They are therefore not used as evidence; every claim rests on intervals that resample donors,
animals or cultures. Intervals came from 200 donor bootstraps unless stated otherwise. Each resampled gap was divided by SD(v) of the full sample (Supplementary Note 2). Series run through the shared program carry both a donor (or animal) interval and a gene-resampling interval; the expression-matched analyses resample the set's genes 200 times with the samples held fixed, which measures stability over genes alone. For the three per-doubling series without expression data, a second interval resamples cultures within each line (200 resamples). Donors are resampled, both arrays of a donor together, in the glia-neuron and tissue-pair contrasts (400 resamples), and mice in colon and hippocampus (200 per tissue, independently). For blood minus
brain, the two lifespan cohorts (Hannum blood and Jaffe cortex) were resampled independently and Lunnon's tissues with the same resampled donors.
Probe design (type I/II), reference chromatin state, or cell-type accessibility quartiles were added to the strata
where stated. Effects across tissues and species were compared only on size-matched resamples where group sizes
differed (GTEx: 32 donors per resample). The change of the gap with species lifespan (Fig. 3c) was fitted by ordinary least squares over species-tissue groups. The model regressed the gap on log maximum lifespan and log adult weight with a term per tissue. Its model-based standard errors treat the groups of one species as independent, and the relative-entropy coefficient shown in Fig. 3c comes from this fit. A phylogenetic generalised least-squares fit, which allows for shared ancestry, was run on the binary-entropy and dispersion slopes alone (Supplementary Note 15). Tissues were grouped by cell turnover as renewing (mouse: white blood cells, colon, spleen; GTEx: whole blood, colon, testis), slowly renewing (mouse: liver, kidney, adipose; GTEx: lung, kidney, breast, prostate, ovary) and post-mitotic (mouse: skeletal muscle, heart, frontal cortex, hippocampus, hypothalamus; GTEx: skeletal muscle).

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
floor). Within-person slopes of B, F and S carry intervals from 1,000 bootstraps that resample people. The within-person gaps' p-values take genes as units, as for the cross-sectional gaps, and neither they nor the bootstraps resample SATSA's twin pairs together.

### Gain and loss rates

In the two-state model a CpG gains methylation at rate k_gain and loses it at k_loss, relaxing toward
z = k_gain / (k_gain + k_loss). Pooled over a set's CpGs, each CpG's age slope, fitted on the donors outside the youngest fifth, was regressed on
its young level (the mean of the youngest fifth): the intercept estimates k_gain and the negative slope k_gain + k_loss. Sets were
compared with look-alikes of the same island status, with 95 % intervals from 200 donor resamples. Per CpG,
m(t) = z + (m0 − z) e^(−λt) was fitted with z in [0, 1] on a log grid of λ (z and m0 by linear least squares at each
λ). CpGs whose fit identified a resting level (76-84 % of CpGs) were compared within island × young-level strata. To hold chromatin, the pooled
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
slope per month was compared, per donor, with its value under every reordering of the months.

The tests of mechanism in Supplementary Note 17 reuse these matchings. Polycomb matching drew look-alikes from Roadmap
chromHMM pools within each island × young-level stratum. Between-cell-type variability was the SD of each CpG's mean methylation across the 33 cell-type groups of the
GSE186458 atlas (single-molecule reads), added to the strata as quintiles with fixed atlas cut points. Post-mitotic and renewing cell
types of that atlas were compared on read-level Shannon entropy of 4-CpG windows, with cell-type intercepts and
resampling of samples and of inferred donors. Within-person change was split into a directed part (the slope of each CpG's change on
the years between draws, which the cohort shares) and a divergent part (the squared remainder above the measurement
floor), with people (SATSA: twin pairs) resampled. Culture arms were compared within
experiments, as drift per day regressed on the division rate on a log scale, net of each array's noise floor. Each
analysis is a module of the repository (Software and reproducibility), with its run recorded in the run log.

### Placebo sets, cell composition and multiple testing

Placebo sets drew random genes with a promoter CpG on the array and in none of the three gene sets (core-essential, housekeeping, non-essential), as many as each real set,
200 draws per set and tissue, and passed them through the same matching. Twelve blood-cell fractions per donor were
estimated with EpiDISH's cent12CT450k reference (Teschendorff et al. 2017; Luo et al. 2023), read from the package's GitHub repository, by our implementation of the Houseman projection
(Houseman et al. 2012): non-negative least squares per sample, rescaled so the fractions sum to one. In the composition checks 11 fractions were added to the covariates of the blood age slopes, since the twelfth is fixed by the others. The headline blood gap is fitted without cell fractions (Supplementary Table S4). Where no reference exists, leading principal components of background CpGs were used, and only for
measures built on residuals, such as dispersion: components orthogonal to age cannot change the age slope of the mean, so they matter only through the residuals. No study-wide false-discovery correction is reported: most tabulated p-values are set-label tests with the samples
fixed (see Matched comparison), and resampling intervals carry the inference. The few p-values quoted in the text and figure legends (the species lifespan coefficient, transient reprogramming, the intervention contrasts) are nominal.

### Outcome models

Incident cancer (EPIC-Italy) and death (SJLIFE) were modelled by logistic regression per SD of each score, with age and
sex (SJLIFE: diagnosis and four treatment exposures), then with mean methylation over all array CpGs, 11 cell fractions
and the score centred within chip. Lag analyses left out cases diagnosed soon after the draw, keeping diagnoses over 2 or 5 years after it. In EPIC-Italy, controls were the participants without a cancer diagnosis. As a check on the breast-cancer result, the models were also fitted in women only. The odds ratios in Results come from these models. For Fig. 8c, on arrays processed from raw files, each breast case was matched to cancer-free women whose age differed by at most 3 years, on the same chip where possible, and conditional logistic regression was used, with intervals from resampling matched sets. Arrays whose mean intensity was below a quarter of the series median among arrays passing detection were left out of every analysis, deposited or rebuilt (127 EPIC-Italy arrays; none in any other series).

### Software and reproducibility

The analysis is a Python 3.13 package with dependencies pinned in its lock file (the IDAT reprocessing runs as a separate script under Python 3.11 with methylprep 1.7.1). Every figure and table is regenerated by one command
per figure with seed 42, except the joint outcome models of Supplementary Table S3, which were fitted from the per-person tables. It includes a reimplementation of Meyer and Schumacher's (2024) stochastic clock model, which
reproduces their noise-trained clock on blood (r 0.88 against 0.87). Published clock coefficients come from biolearn
at commit 0d714f5 (each file checked against its hash).

## Declarations

### Ethics approval and consent to participate

This study reanalyses public, de-identified data. Ethical approval and consent were obtained by the original
studies; no new samples were collected.

### Availability of data and materials

All datasets are public; GTEx raw array files are under controlled access and were not used. Accessions are listed in Methods and Supplementary Table S1, and Supplementary Table S3 traces each claim to its run and output table. Code, result tables and
figures are at https://github.com/longevity-genie/entropy-age (AGPL-3.0; ported functions of Meyer and Schumacher's
MIT-licensed code keep their attribution). The series descriptions, gap estimates, per-person drift scores and
clock summaries are released as a dataset at https://huggingface.co/datasets/longevity-genie/entropy-age-atlas
(CC BY 4.0). To protect donors, it gives human ages in 5-year bins capped at 90 and holds no per-person clock
predictions.

### Use of artificial intelligence

The analyses, the code and the text were produced by AI agents (Claude, Anthropic) directed by the author, who
checked the results. Code and claims were also reviewed by AI agents built on a second family of language models
(Methods, Analysis practices).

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

Flunkert J, Maierhofer A, Dittrich M, Müller T, Horvath S, Nanda I, Haaf T. 2018. Genetic and epigenetic changes in clonal descendants of irradiated human fibroblasts. Exp Cell Res 370:322-332. doi:10.1016/j.yexcr.2018.06.034.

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

Jeffries AR, et al. 2019. Growth disrupting mutations in epigenetic regulatory molecules are associated with abnormalities of epigenetic aging. Genome Res 29:1057-1066. doi:10.1101/gr.243584.118.

Jin SG, et al. 2016. Tet3 reads 5-carboxylcytosine through its CXXC domain and is a potential guardian against neurodegeneration. Cell Rep 14:493-505. doi:10.1016/j.celrep.2015.12.044.

Krepelova A, et al. 2025. Iron homeostasis and cell clonality drive cancer-associated intestinal DNA methylation drift in aging. Nat Aging 5:2432-2448. doi:10.1038/s43587-025-01021-x.

Kwiatkowska KM, et al. 2023. Heterogeneity of cellular senescence: cell type-specific and senescence stimulus-dependent epigenetic alterations. Cells 12:927. doi:10.3390/cells12060927.

Levine ME, et al. 2018. An epigenetic biomarker of aging for lifespan and healthspan. Aging 10:573-591. doi:10.18632/aging.101414.

Loyfer N, et al. 2023. A DNA methylation atlas of normal human cell types. Nature 613:355-364. doi:10.1038/s41586-022-05580-6.

Lu AT, et al. 2023. Universal DNA methylation age across mammalian tissues. Nat Aging 3:1144-1166. doi:10.1038/s43587-023-00462-6.

Lunnon K, et al. 2014. Methylomic profiling implicates cortical deregulation of ANK1 in Alzheimer's disease. Nat Neurosci 17:1164-1170. doi:10.1038/nn.3782.

Luo Q, et al. 2023. A meta-analysis of immune-cell fractions at high resolution reveals novel associations with common phenotypes and health outcomes. Genome Med 15:59. doi:10.1186/s13073-023-01211-5.

Meer MV, et al. 2018. A whole lifespan mouse multi-tissue DNA methylation clock. eLife 7:e40675. doi:10.7554/eLife.40675.

Mao W, Chen KM, et al. 2026. A framework for genome-wide characterization of DNA methylation and variant effect prediction. Nat Genet 58:2859. doi:10.1038/s41588-026-02807-4.

Martin-Herranz DE, et al. 2019. Screening for genes that accelerate the epigenetic aging clock in humans reveals a role for the H3K36 methyltransferase NSD1. Genome Biol 20:146. doi:10.1186/s13059-019-1753-9.

Meyer DH, Schumacher B. 2024. Aging clocks based on accumulating stochastic variation. Nat Aging 4:871-885. doi:10.1038/s43587-024-00619-x.

Minteer CJ, et al. 2023. More than bad luck: cancer and aging are linked to replication-driven changes to the epigenome. Sci Adv 9:eadf4163. doi:10.1126/sciadv.adf4163.

Moqri M, et al. 2024. PRC2-AgeIndex as a universal biomarker of aging and rejuvenation. Nat Commun 15:5956. doi:10.1038/s41467-024-50098-2.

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

Rud D, Marjoram P, Siegmund K, Shibata D. 2021. Functional human genes typically exhibit epigenetic conservation. PLoS One 16:e0253250. doi:10.1371/journal.pone.0253250.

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
