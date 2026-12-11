"""The theories of run 01, written by hand (Workflow 5). Evidence cites records by their tags in
records_own.py and records_lit.py; build.py swaps each tag for the record's store uuid and refuses an
unknown tag. Sign convention everywhere: a gap below zero means the gene set drifts less than CpGs of
the same island status and young level (a shield); the shield share F is more negative when the shield
is stronger; B is a person's drift at look-alike promoters, higher = more drift.
"""


def ev(text, *tags):
    return {"text": text, "uuids": list(tags)}


def law(name, statement, scope, support, contra=(), special=(), kind="qualitative"):
    out = {"statement_name": name, "theory_statement": statement, "domain_scope": scope,
           "special_cases": list(special), "supporting_evidence": list(support), "qual_or_quant": kind}
    if contra:
        out["contradicting_evidence"] = list(contra)
    return {"law": out}


THEORIES = [
    # ------------------------------------------------------------------ T1
    {
        "theory_name": "T1 Activity-coupled maintenance",
        "theory_name_plain_language": "Promoters that are in use are kept clean in every cell, in proportion to how much they are used",
        "theory_description": (
            "The machinery of an active promoter (H3K4 methylation, CXXC proteins that bind unmethylated CpG, transcription "
            "itself and TET-mediated removal recruited there) erases methylation errors in place, cell by cell, so a promoter "
            "drifts less the more strongly it is used. Essential and housekeeping genes are shielded because they are broadly "
            "and highly expressed, and a gene outside these sets is shielded to the degree it is expressed in that cell type. "
            "Explains: the expression gradient outside the gene sets, the 71-82 % of the gap removed by same-sample expression, "
            "chromatin matching removing most of the blood gap, the shield in sorted monocytes, within single molecules and in "
            "65 mammals, its persistence through reprogramming and in writer syndromes, the small remainder for essentiality. "
            "Does not explain on its own: why non-dividing cultures show no drift at all, why the gap is larger in colon than "
            "hippocampus or in one glial fraction than neurons, why CD4+ T cells have almost no gap, why testis and muscle have "
            "none, or the person-level link to mitotic clocks."),
        "theory_statements": [
            law("Expression sets the protection",
                "Within a cell type, a promoter CpG's drift relative to matched CpGs falls monotonically with the gene's expression in that cell type; once expression is matched, gene-set membership and essentiality add little.",
                "Island promoter CpGs on arrays and bisulfite sequencing, in cell types or tissues where expression is measured in the same samples.",
                [ev("Same-sample expression removes 71-82 % of the housekeeping gap and all of the core-essential gap in monocytes, fibroblasts and epidermis.", "P_expression", "S_mesa", "S_fibro"),
                 ev("Genes outside every set are shielded in step with expression: +0.07 SD in the lowest decile to -0.20 in the highest (monocytes).", "P_gradient", "U_mesadetail"),
                 ev("DepMap essentiality leaves -0.007 SD per unit in blood once chromatin and expression are held.", "P_depmap"),
                 ev("Single-cell muscle stem cells: about half the housekeeping single-cell gap goes with expression.", "S_musc"),
                 ev("Prior work: age CGs fall on poorly expressed genes; expression may protect; resistance to methylation tracks histone marks.", "L3_expressed", "L18_epipoly")],
                contra=[ev("CD4+ T cells: almost no gap (-0.015 SD) and no gradient with expression on relative entropy.", "S_mesa"),
                        ev("Vaidya 2023: ageing changes in intestinal stem cells correlate weakly with expression.", "L6_stem")],
                special=["CD4+ T cells are the exception: no gradient on relative entropy, though one appears on the entropy slope."],
                kind="mixed"),
            law("Chromatin state is a proxy of activity",
                "Matching on a reference active-chromatin state removes most of the gap where the reference matches the cell mix (blood) and less where it does not (bulk cortex), where any tissue's map acts as a generic activity label.",
                "Bulk tissues with Roadmap reference epigenomes.",
                [ev("Own chromatin state removes 83-91 % in blood, 25 % in cortex; state, accessibility and expression together 77 % in cortex.", "P_chromatin"),
                 ev("In cortex blood's state removes as much as cortex's own (29 % vs 25 %).", "S_lunnonstate")],
                contra=[ev("Chromatin and expression matching may be circular: an unmethylated active promoter and its state can both be outcomes of protection.", "P_chromatin", "P_limits")]),
            law("Activity protection does not need selection",
                "Because the correction happens inside each cell, the shield is present inside lineages, survives a reset of the methylome and does not depend on clonal dynamics or bottlenecks.",
                "Cultured clones, reprogrammed fibroblasts, transplant and clonal-haematopoiesis blood.",
                [ev("Fibroblast clones keep housekeeping promoters closer to the starting culture (-0.08, -0.06 SD).", "S_clones"),
                 ev("Transient OSKM doubles drift with the share unchanged (F -0.016, p 0.25).", "S_reprog"),
                 ev("Clonal haematopoiesis and a transplant bottleneck do not move the shield specifically.", "S_selection"),
                 ev("Writer syndromes raise drift and keep or strengthen the share (Sotos F -0.043).", "U_syndromes")]),
            law("A conserved, lifelong property of active promoters",
                "Because promoter activity is conserved, the shield is present in most tissues and mammals from early life and is not tuned to lifespan.",
                "Human and mouse tissues; 65 mammal species.",
                [ev("Blood -0.15, three brain regions about -0.07 to -0.08, 45 of 56 series negative.", "P_blood", "P_brain3", "P_series"),
                 ev("88 % of 139 species-tissue groups negative, 73 % off the floor; no lifespan slope off the floor.", "P_species", "S_lifespan"),
                 ev("Housekeeping CpGs gain noise more slowly from early life (0.14 vs 0.28).", "U_onset")],
                contra=[ev("Tissues with no gap: testis, muscle, retina, airway, myometrium.", "P_gtex", "S_slow"),
                        ev("Accessibility gives no readout of the shield (cortical snATAC +0.07 to +0.23).", "U_atac", "C_c11")]),
        ],
        "new_predictions_likely": [
            "[Data in hand] GTEx lung, colon, ovary and prostate with same-donor RNA (161, 139, 133, 62 donors): tissue-specific genes highly expressed in one tissue are shielded in that tissue and not in tissues where they are silent, with the gap following the gene's own-tissue expression decile (rna_gtex + gtex_tissues + the expression-decile matching of mesa_expression).",
            "[Data in hand] Sturm fibroblasts with same-culture RNA: at fixed expression decile, DepMap essentiality adds no drift reduction per doubling (essentiality_gradient on the sturm_expression strata).",
            "[Data in hand] Loyfer read-level atlas (GSE186458): the epiallele-entropy gap of each sorted cell type scales with the expression of the housekeeping genes in that cell type, and is present in post-mitotic cell types in the atlas as well as dividing ones (read_entropy per cell type).",
        ],
        "new_predictions_unknown": [
            "Whether genes silenced in a disease (for example epithelial genes lost in fibrotic lung) lose their shield in step with their expression loss.",
            "Whether CD4+ T cells lack the shield because their housekeeping promoters are already at the floor or because their activity coupling differs.",
        ],
        "negative_experiments": [
            "At matched expression decile, a residual essentiality effect that grows with population doublings would argue for selection over activity coupling.",
            "A tissue-specific highly expressed gene set with no shield in its own tissue (same-donor expression) would refute expression as the driver.",
        ],
        "unaccounted_for": [
            ev("No drift and no gap in arrested cultures over six months: activity is present but nothing to correct accumulates.", "P_culture"),
            ev("Colon more shielded than hippocampus, glia than neurons, testis and muscle unshielded.", "P_colonhippo", "P_glia", "P_gtex"),
        ],
        "special_cases": ["Tissues whose bulk mix lacks a matching reference map (cortex) show the weakest chromatin share."],
    },
    # ------------------------------------------------------------------ T2
    {
        "theory_name": "T2 Replication-coupled restoration",
        "theory_name_plain_language": "Methylation errors are made when DNA is copied, and active promoters are put right after each copy",
        "theory_description": (
            "Drift is generated mostly at DNA replication (incomplete maintenance by DNMT1/UHRF1 behind the fork, and "
            "late-replicating loss), so cells that do not divide hardly drift. Active, early-replicating promoters are restored "
            "after each S phase (by de novo or removal activity that needs the replication window), so the gap per doubling is "
            "roughly constant and the shield is largest where division is frequent. Explains: no drift and no shield in arrested "
            "or confluent cultures, a gap per doubling in telomerase lines and astrocytes, solo-WCGW loss per doubling that spares "
            "housekeeping promoters partly by early replication, colon over hippocampus, glia over neurons, the per-person link "
            "between mitotic clocks and a stronger shield. Does not explain: testis and muscle without a gap, the Huang ordering "
            "that vanishes within chip, consortium heart and kidney near brain values, Tet3's effect in brain, the weaker shield in "
            "diseased lung, where repair divisions should strengthen it."),
        "theory_statements": [
            law("No division, no drift",
                "Drift at look-alike promoter CpGs accrues per cell division; cells kept from dividing neither drift nor open a gap.",
                "Cultured human cells; renewing versus post-mitotic tissues of the same animals on shared batches.",
                [ev("Confluent fibroblasts over six months: no drift, no gap above 0.02 SD; irradiation and doxorubicin arrest: drift 0.0006 or none vs 0.014 in replicative senescence.", "P_culture", "S_senes2"),
                 ev("Solo-WCGW loss rises per doubling in six series and not in 13 arrested arms; replication drives PMD loss (Endicott 2022).", "P_solo", "S_solorates", "L5_solo"),
                 ev("Entropy change follows stem-cell division rate across mouse tissues (Vaidya 2023); solo-WCGW loss tracks mitotic history (Zhou 2018).", "L6_turnover", "L12_pmd"),
                 ev("Slow or non-renewing tissues show no gap (retina, airway, myometrium, parietal neurons); colon keeps -0.30 off the floor where hippocampus has +0.00; solo-WCGW loss in blood and not cortex.", "S_slow", "S_colonfloor", "P_neurons", "U_solo_blood")],
                contra=[ev("Krepelova 2025: intestinal TET-driven drift is cell-intrinsic and non-mitotic.", "L16_tet"),
                        ev("Rapamycin narrows the noisy part in hippocampus as in colon (5 mice per tissue).", "X_rapa"),
                        ev("Bulk cortex and purified neurons still carry small gaps.", "P_cortex", "S_nuclei")]),
            law("Restoration per S phase is constant",
                "Active promoters are restored after each replication, so the shield is a constant fraction of drift per doubling and favours early-replicating promoters.",
                "Dividing cells; promoter CpGs grouped by replication timing.",
                [ev("Gap per doubling -0.134 (hTERT BJ), -0.102 (astrocytes), -0.083 (hTERT astrocytes).", "S_htert"),
                 ev("Housekeeping solo-WCGWs replicate early; timing matching shrinks their gap from -0.51 to -0.35, but the late third keeps -0.82.", "P_solo", "S_solotiming"),
                 ev("Share change per 10 doublings not distinguishable from zero (-0.14, -0.33 to +0.06).", "S_selection")],
                contra=[ev("The Sturm solo-WCGW housekeeping gap is lost with chip intercepts (+0.11).", "L_sturmchip"),
                        ev("Mortal BJ cells carry only -0.029 against -0.134 in their telomerase counterparts.", "S_htert")]),
            law("Division history reads as a stronger shield",
                "People whose cells divided more carry more look-alike drift with promoters still held, so mitotic clocks call people with a stronger shield older.",
                "Non-neural human tissue groups with mitotic clock scores.",
                [ev("epiTOC2 in 34 of 35 groups (median r -0.51), HypoClock likewise, robust to intensity, chip, mean level and compression.", "P_mitotic", "S_clockchecks"),
                 ev("epiTOC2 tracks stem-cell division rates (r 0.92).", "L13_epitoc2", "L11_epitoc")],
                contra=[ev("Sorted neurons, which do not divide, give opposite answers in two series.", "S_clockchecks")]),
        ],
        "new_predictions_likely": [
            "[Data in hand] Hannum, Jaffe, GTEx colon and blood: among housekeeping promoters matched on expression, late-replicating ones (Repli-seq timing already joined in solo_wcgw_culture.timing_shield) carry a weaker shield in renewing tissues and no timing difference in cortex.",
            "[Data in hand] Sturm arms (19 agents): agents that slow division (contact inhibition, dexamethasone) lower drift per day and keep the gap per doubling unchanged (culture_rates + passaged_cells_sturm).",
            "[Data in hand] Endicott 3 % versus ambient oxygen: higher oxygen raises look-alike drift per doubling without changing the housekeeping share.",
        ],
        "new_predictions_unknown": [
            "Whether early-replicating but lowly expressed promoters are shielded as much as early, highly expressed ones.",
        ],
        "negative_experiments": [
            "A clear housekeeping gap growing over months in non-dividing cells (read-level, so free of chip) would refute division as the source.",
            "No timing effect among expression-matched housekeeping promoters in blood or colon would weaken the replication-coupled part.",
        ],
        "unaccounted_for": [
            ev("Testis renews fastest and has no gap; GTEx muscle none; consortium heart and kidney near brain.", "P_gtex", "S_consortiummouse"),
            ev("Tet3 heterozygosity weakens the shield in bulk brain.", "P_tet3"),
            ev("Diseased lung, where repair divisions are frequent, carries a weaker shield (IPF -0.08 vs -0.26), where this theory expects a stronger one.", "P_lung", "S_lungsmoke"),
        ],
        "special_cases": ["Within one renewing tissue (buccal, blood spots, mononuclear cells) no ordering is resolved once chip is held."],
    },
    # ------------------------------------------------------------------ T3
    {
        "theory_name": "T3 Purifying selection among dividing cells",
        "theory_name_plain_language": "Cells that scramble an essential promoter grow worse and are outcompeted",
        "theory_description": (
            "Drift is generated uniformly, but cells whose essential or highly used promoters gain methylation lose fitness and "
            "are removed from dividing populations, so the shield grows with divisions and depends on clonal competition. "
            "Explains: the larger gap in renewing tissues of shared-batch contrasts (colon, one glial fraction), the gap in "
            "dividing cultures, the absence of drift and gap in arrest (no competition), the mitotic-clock link. Does not explain: "
            "the expression gradient among non-essential genes, the shield inside single-cell clones, the unchanged shield in "
            "clonal haematopoiesis and across a transplant bottleneck, the near-zero essentiality remainder, the per-doubling share "
            "that does not grow, and the gap in neurons and in post-mitotic mouse tissues on RRBS. It remains the main competitor "
            "of T2 because the culture data cannot separate a constant per-doubling selection from replication-coupled repair."),
        "theory_statements": [
            law("Protection grows with divisions",
                "The shield share becomes more negative as divisions accumulate, and selection sets a mutation-selection balance (order mu/(s x turnover)) at constrained promoters.",
                "Dividing cell populations with clonal competition.",
                [ev("Model: a constrained site settles at a mutation-selection balance with small change.", "M_selection"),
                 ev("Rebuilt Endicott share change -0.18 per 10 doublings (-0.39 to +0.04), the direction selection predicts.", "S_selection"),
                 ev("Long-term cultures lose clonal diversity (Hollmann 2020).", "L9_clonal", "N_contra")],
                contra=[ev("No detectable growth of the share in either culture study; Sturm -0.025 rebuilt.", "S_selection"),
                        ev("No lifespan tuning of the gap; SCARLET attributes lifespan scaling to stem-cell dynamics.", "S_lifespan", "L19_scarlet"),
                        ev("Caloric restriction, which slows proliferation, weakened the shield in one blood series only (F +0.025), mostly with openness, and not in liver.", "U_cr")]),
            law("Fitness sets the target",
                "Selection protects promoters of genes needed for cell fitness more than equally expressed dispensable genes.",
                "Proliferating cells.",
                [ev("Drift falls on low-connectivity network genes (West 2013).", "L2_periphery"),
                 ev("Cortex keeps a small essentiality remainder (+0.022 per unit).", "P_depmap")],
                contra=[ev("Expression gradient outside the essential sets; essentiality adds nothing in blood.", "P_gradient", "P_depmap"),
                        ev("Clonal haematopoiesis and a bottleneck leave the shield; clones carry the gap inside lineages.", "S_selection", "S_clones")]),
        ],
        "new_predictions_likely": [
            "[Data in hand] GSE253985 reads (R197 aligning): at look-alike promoters epiallele diversity falls between passages 2 and 8 as clones sweep, while housekeeping promoters lose discordant epialleles faster than matched ones (read_entropy on the aligned reads).",
        ],
        "new_predictions_unknown": [
            "[Data in hand] Sturm and Endicott with same-culture RNA: whether, at fixed expression, DepMap-essential promoters drift less per doubling than non-essential ones, and whether that difference grows with doublings (selection) or is constant.",
        ],
        "negative_experiments": [
            "A shield of equal size in arrested-then-released cells before any competition, or in non-dividing neurons by read-level data, would remove the need for selection.",
            "No growth of the share over 100+ doublings with tight intervals would refute selection that accumulates.",
        ],
        "unaccounted_for": [
            ev("Expression gradient among genes no screen calls essential.", "P_gradient"),
            ev("Small gaps in neurons and post-mitotic mouse tissues on RRBS.", "S_nuclei", "P_colonhippo"),
        ],
        "special_cases": ["Caloric restriction weakened the shield in one blood series only (F +0.025), mostly explained by openness."],
    },
    # ------------------------------------------------------------------ T4
    {
        "theory_name": "T4 Removal-dominated kinetics at active promoters",
        "theory_name_plain_language": "Active promoters sit low because methylation is actively removed there faster than it is added",
        "theory_description": (
            "The shield is a kinetic equilibrium: at essential island promoters the loss rate (TET-driven oxidation and passive "
            "dilution) exceeds the gain rate, so they rest near 0 % and any gain is pulled back. Drift there is mostly a directed "
            "gain that removal counters, and the shield weakens when removal is impaired: TET loss, iron dysregulation or "
            "inflammation. Explains: faster loss rates at essential promoters also within active-TSS chromatin, Tet3 "
            "heterozygotes gaining methylation at essential promoters and losing the shield, the opposite Tet1 result as "
            "isoform specificity, the within-person shield lying in directed change (-0.14) more than divergence (-0.014), the "
            "large gap in variably methylated promoter class C17 and the small one in constant C41, the weaker shield in diseased "
            "lung if inflammation lowers TET activity. Does not explain: why a reset by reprogramming keeps the share, or the "
            "division dependence in culture unless removal itself is replication-dependent (passive dilution)."),
        "theory_statements": [
            law("Faster removal holds the promoter",
                "Essential island promoters lose methylation faster than look-alikes and rest lower; their age drift is pulled back toward the floor.",
                "Island promoter CpGs in blood and cortex; two-state kinetic fits.",
                [ev("Loss rate +0.0018 (blood), +0.0042 (cortex) per decade; faster loss within active TSS (+0.0063, +0.0070 core-essential).", "P_kinetics", "S_kinetics"),
                 ev("In blood and plasma housekeeping epiallele entropy fell with age while matched windows rose.", "S_epiallele"),
                 ev("The gap is largest in the variably hypomethylated class C17 (-0.232 blood) and small in constant C41 (-0.034).", "L_wreath")],
                kind="quantitative"),
            law("Impaired removal breaks the shield",
                "Reducing TET activity makes essential promoters gain methylation and the shield weaken, in dividing and non-dividing cells.",
                "Mouse brain with Tet3 haploinsufficiency; intestine with impaired TET; possibly inflamed or fibrotic tissue.",
                [ev("Tet3+/- F +0.17 cortex, +0.25 striatum; core-essential S +0.012, +0.014, holding with compression held.", "P_tet3", "S_tet", "C_c4alt"),
                 ev("Krepelova 2025: inflammation and low Wnt impair TET via iron and drive intestinal drift.", "L16_tet"),
                 ev("Diseased lung (IPF -0.08; tumour-adjacent -0.07 to -0.11) is less shielded than disease-free lung (-0.26), and smoking does not account for it; tumour-adjacent breast, colon and kidney keep their gap.", "P_lung", "S_lungsmoke", "S_lungtcga", "S_adjacent")],
                contra=[ev("Tet1 knockout strengthens the shield (F -0.11 to -0.17).", "S_tet"),
                        ev("The lung weakening is not yet shown to be a gain of methylation; it is only a smaller gap.", "S_lungsmoke"),
                        ev("Part of the Tet3 F rise is the denominator (B rose too).", "S_tet")]),
            law("The shield is in directed change",
                "Within a person the shield shows mainly as less directed change, and only slightly as less divergence.",
                "Longitudinal blood.",
                [ev("SATSA within-person directed gap -0.14 SD; divergence -0.014.", "P_satsa", "S_satsaF"),
                 ev("Post-mitotic mouse tissues: essential promoters shift their mean less but scatter more.", "S_huangpost")]),
        ],
        "new_predictions_likely": [
            "[Data in hand] GSE175458 lungs: in IPF against disease-free lungs, housekeeping promoters show a positive signed shift S (gain of methylation relative to look-alikes) in addition to any rise in spread (series_lung_* with per_person S).",
            "[Data in hand] SJLIFE people with 2-5 draws: within-person change at housekeeping promoters is smaller mainly in the directed component, as in SATSA (within_person / satsa_idats methods on GSE314261).",
        ],
        "new_predictions_unknown": [
            "Whether chronic inflammation markers (CRP is not on disk) or iron indices would track the shield across people.",
        ],
        "negative_experiments": [
            "IPF lungs with a weaker shield and no gain of methylation at housekeeping promoters (S near zero) would remove TET impairment as the lung explanation.",
            "A Tet3 knockout on the same platform with no essential-promoter gain.",
        ],
        "unaccounted_for": [ev("Shield share unchanged through transient reprogramming.", "S_reprog")],
        "special_cases": ["Arrays read 5hmC as methylation, so TET effects in brain mix 5mC and 5hmC."],
    },
    # ------------------------------------------------------------------ T5
    {
        "theory_name": "T5 Polycomb programme mirror",
        "theory_name_plain_language": "Most 'drift' is a directed gain at Polycomb promoters, and active promoters simply sit outside that programme",
        "theory_description": (
            "Age-related change at island promoters is dominated by a directed hypermethylation programme at Polycomb (PRC2, "
            "bivalent) targets, the programme epiTOC reads as divisions. Matched look-alikes of essential promoters are drawn "
            "partly from these islands, so the gap is mostly the absence of that programme at active promoters. Explains: drift "
            "hotspots at Polycomb in blood (2.1x) and the deficit at housekeeping promoters (0.42x), the large blood chromatin "
            "share, non-essential promoters drifting more, the dominance of directed change within a person, epiTOC's link to the "
            "shield (epiTOC CpGs are PRC2 targets gaining per division), Dnmt3a W326R moving look-alikes, cortex being closer to "
            "uniform. Does not explain: the gradient among active promoters (top decile -0.20 vs middle deciles near -0.10), "
            "HypoClock (a solo-WCGW loss clock with no Polycomb CpGs) also tracking the shield, or the single-molecule entropy gap within "
            "sorted cells."),
        "theory_statements": [
            law("Look-alikes carry the Polycomb gain",
                "The gap equals the difference between a housekeeping promoter's small drift and the directed Polycomb gain present among its look-alikes; matching look-alikes to non-Polycomb inactive islands removes most of it in blood.",
                "Island promoter CpGs in blood; less so in cortex.",
                [ev("Polycomb 2.1x and housekeeping 0.42x among the fastest-spreading CpGs in blood; cortex near even.", "P_hotspots"),
                 ev("Polycomb targets gain methylation with age (OR 5.3); aVMPs at PRC2 islands; age gains target developmental genes.", "L14_pcgt", "L4_avmp", "L1_thrift", "L3_chromatin"),
                 ev("Dnmt3a W326R retargets methylation to Polycomb regions and moves the look-alikes (F about -0.6).", "S_dnmt3a")],
                contra=[ev("Expression gradient among active promoters outside the sets.", "P_gradient"),
                        ev("Epiallele entropy gap within 27 sorted cell types (-0.17).", "S_epiallele")]),
            law("Clocks read the programme",
                "Mitotic clocks built on Polycomb-target gains rise with the directed programme, so they correlate with a stronger shield because the denominator grows.",
                "Human tissue groups.",
                [ev("epiTOC is built on Polycomb-target promoter CpGs.", "L11_epitoc"),
                 ev("Clocks read each CpG's direction (0.70-0.80 of R2) and keep almost none from undirected noise; stochastic simulations make clocks only with a bounded ground state.", "U_simclock", "C_c8", "L8_sim", "M_bound", "L7_stoch"),
                 ev("Clock acceleration is shared across a donor's organs while B and F are not; pace clocks barely track the shield (DunedinPACE -0.07); clocks agree only partly (median 0.48).", "X_organ", "P_pace", "S_clockagree", "U_equaldrift"),
                 ev("Age gains at developmental genes are aggravated in cancer and precursors.", "L1_cancer")],
                contra=[ev("HypoClock, a solo-WCGW loss clock sharing no CpG with epiTOC, also tracks the shield (24 of 28 groups).", "P_mitotic")]),
        ],
        "new_predictions_likely": [
            "[Data in hand] Hannum and Jaffe: with look-alikes restricted to quiescent or heterochromatin islands (no ReprPC, TssBiv, EnhBiv states in E062/E073), the blood housekeeping gap shrinks to a fraction of -0.15 SD, while against Polycomb-only look-alikes it grows; in cortex both change little (chromatin_match + drift_hotspots strata).",
        ],
        "new_predictions_unknown": [
            "Whether the HypoClock-shield link survives once Polycomb-gain CpGs are removed from B and F.",
        ],
        "negative_experiments": [
            "A blood housekeeping gap undiminished against non-Polycomb inactive look-alikes would refute the mirror as the main source.",
        ],
        "unaccounted_for": [ev("Gap inside the constant-hypomethylated class C41 (-0.034, interval below zero).", "L_wreath")],
        "special_cases": ["Cortex: rising spread is near uniform across classes, so the mirror should matter little there."],
    },
    # ------------------------------------------------------------------ T6
    {
        "theory_name": "T6 Per-person shield as a proliferative-history readout",
        "theory_name_plain_language": "A person's 'stronger shield' mostly means more drift elsewhere from more cell divisions",
        "theory_description": (
            "The per-person shield share F is a ratio whose denominator is look-alike drift B. Whatever raises B in a person "
            "(cumulative stem-cell divisions, regenerative stress after chemotherapy, clonal expansion) makes F more negative "
            "while the housekeeping numerator changes little. Person-level associations of F therefore read proliferative "
            "history. Explains: mitotic clocks calling people with a stronger shield older, F's paradoxical association with "
            "death in SJLIFE (OR 0.76; stronger shield, more deaths) that vanishes beside DunedinPACE, alkylating agents raising B "
            "and lowering F while anthracyclines do the opposite, F being partly B's mirror (r -0.45), the per-mouse shield share "
            "growing with age, and the null of F for breast cancer. Does not explain: the clocks' association with the "
            "housekeeping class at a given background deviation (partial r -0.49), unless the numerator also moves, nor the "
            "cohort-level gaps, which compare CpG slopes and contain no ratio."),
        "theory_statements": [
            law("F follows its denominator",
                "Across people, variation in F is driven mainly by variation in B, so F and B move in opposite directions under exposures that change division.",
                "Per-person scores in cross-sectional cohorts and interventions.",
                [ev("F is partly B's mirror (r -0.45); B tracks DunedinPACE (r 0.31).", "X_sjlife_alone"),
                 ev("Alkylating agents B +0.15, F -0.16; anthracyclines B -0.22, F +0.21.", "U_chemo"),
                 ev("Tet3: part of the F rise comes from B; Dnmt3a W326R moves F through look-alikes.", "S_tet", "S_dnmt3a"),
                 ev("The per-mouse share grows with age (-0.052 per 10 months) and much of it goes with composition components in BXD (-0.28 to -0.055).", "U_mouseage")]),
            law("Stronger shield marks more divisions and more risk",
                "Because division history raises B, a stronger F shows up with older mitotic age and higher mortality, and adds nothing beyond a pace-of-ageing clock.",
                "Blood of adults and childhood-cancer survivors; non-neural tissues.",
                [ev("SJLIFE: F alone OR 0.76 for death; rebuilt core-essential F 0.83 (0.73-0.95), B 1.22; beside DunedinPACE B 1.01, F 1.00.", "X_sjlife_alone", "L_sjlife_rebuild", "S_sjlife"),
                 ev("Mitotic clocks go with a stronger shield in nearly every non-brain tissue.", "P_mitotic"),
                 ev("CHIP accelerates clocks and goes with mortality (Nachun 2021); SCARLET ties acceleration to stem-cell pool over division rate.", "L17_chip", "L19_scarlet")],
                contra=[ev("Mitotic clocks also relate to the housekeeping class itself at a given background deviation (partial r -0.49), so the numerator moves too.", "P_deviation"),
                        ev("On rebuilt SJLIFE arrays F beside PhenoAge is null (1.02).", "L_sjlife_joint")]),
        ],
        "new_predictions_likely": [
            "[Data in hand] SJLIFE per_person table: replacing F by the absolute housekeeping deviation (numerator) and B (denominator) separately, death and epiTOC2 associate with B, and the numerator carries no independent association once B is held (sjlife_deaths.joint_rows + clock_drift_controls scoring).",
            "[Data in hand] SJLIFE 378 people with 2-5 draws: people who received alkylating agents show a within-person rise in B between draws with an unchanged numerator.",
        ],
        "new_predictions_unknown": [
            "Whether the numerator itself falls with mitotic age (which would mean protection that improves with divisions, as T3 predicts).",
        ],
        "negative_experiments": [
            "A numerator (housekeeping deviation) that predicts death or mitotic age with B held would show the person-level shield carries its own information.",
        ],
        "unaccounted_for": [ev("Cohort-level gaps compare CpG slopes, contain no ratio and are untouched by this argument.", "P_series"),
                            ev("In nonagenarians neither F nor the mortality clocks predicted death, so that cohort cannot test it.", "X_v90")],
        "special_cases": ["In sorted neurons the clock-shield signs disagree between two series."],
    },
    # ------------------------------------------------------------------ T7
    {
        "theory_name": "T7 Deflationary: technical and compositional artefacts",
        "theory_name_plain_language": "Part of the shield, and most of the small differences between tissues, come from how arrays measure and from cell mix",
        "theory_description": (
            "A promoter that is unmethylated in every cell type cannot move when the cell mix shifts, and sits where array "
            "compression, the 0 % floor and probe design act; look-alikes matched only on island status and mean level include "
            "cell-type-variable CpGs that do move. Chip, batch and preprocessing add +/-0.05 SD. On this reading the shield's "
            "size, its tissue ordering and its person-level links are partly measurement and composition. Honest scorecard: this "
            "theory explains the CD4+ T-cell near-null, the absence at 20-80 % methylation in blood, the third to two thirds "
            "removed by matching the young spread, the quarter removed by Wreath class, the Endicott shield lost on rebuild, the "
            "Sturm solo-WCGW gap lost with chip, the Huang turnover order lost with chip, the EPIC-Italy breast signal made by "
            "failed arrays, and the open possibility that composition drives the mitotic-clock link. It fails to explain the gap "
            "within sorted monocytes, within 27 sorted cell types on single molecules (composition mixtures give 13 %), in "
            "clonal cultures and single-cell clones, in read-level WGBS free of arrays, its survival of 11 blood fractions, "
            "placebo sets, probe masks and chip intercepts in 65 mammals, and the same-sample expression gradient."),
        "theory_statements": [
            law("Cell-type-variable look-alikes",
                "In bulk tissue, look-alikes that differ between cell types move with age-related composition shifts while ubiquitously unmethylated promoters do not, inflating the gap.",
                "Bulk tissues with changing cell mix; arrays and bisulfite sequencing.",
                [ev("CD4+ T cells: -0.015; the gap varies between sorted cell types.", "P_composition", "S_mesa"),
                 ev("About a quarter of the gap goes with the Wreath methylation class.", "L_wreath"),
                 ev("Composition confounds outlier burden (Seeboth 2020); PhenoAge's COVID-19 acceleration is non-stochastic and in Hannum 11 fractions explain 15.5 % of it.", "L10_outliers", "L7_covid", "C_c9"),
                 ev("Fibrotic and tumour-adjacent lung change their cell mix, and only lung loses the gap among tumour-adjacent tissues.", "S_lungsmoke", "S_adjacent")],
                contra=[ev("11 of 12 fractions held: -0.15 unchanged; mixtures of sorted types give 13 % of the read-level gap; the gap holds within sorted cells and clones.", "P_composition", "S_epiallele", "S_clones")]),
            law("Floor, compression and processing",
                "Near-0 % CpGs and preprocessing choices move gaps by a few hundredths of an SD, enough to make or remove effects of 0.02 to 0.1.",
                "Array data, especially series not rebuilt from raw files.",
                [ev("Absent at 20-80 % in blood; young-spread matching removes a third to two thirds.", "P_floor", "P_youngspread", "L_youngsd"),
                 ev("Endicott shield on deposited values, none rebuilt; +/-0.05 SD preprocessing uncertainty.", "P_limits"),
                 ev("Binary entropy overstated gaps 1.7-3.6x.", "C_metric")],
                contra=[ev("Read-level WGBS discordance and epiallele entropy show the gap with no array.", "P_reads", "S_epiallele"),
                        ev("Probe masking moved no gap by more than 0.012; placebo sets sit at +0.01 to +0.05.", "P_probes", "P_placebo")]),
            law("Chip makes contrasts",
                "Where age or tissue is confounded with array chip, contrasts of the gap are not identifiable, and several division contrasts are of this kind.",
                "Multi-tissue array series and cultures with few shared chips.",
                [ev("Huang ordering vanishes with chip; Sturm solo-WCGW gap +0.11 with chip; buccal vs blood difference vanishes with chip.", "P_mouse", "L_sturmchip", "S_huangpost"),
                 ev("EPIC-Italy breast association driven by 127 failed arrays; SJLIFE's B beside PhenoAge moves from 1.13 deposited to 1.06 rebuilt.", "S_epicitaly", "P_breast", "L_sjlife_joint"),
                 ev("Human tissues on the mammalian 40k array resolve no tissue; platform changes which promoter CpGs are read.", "F_platform")],
                contra=[ev("Species shield unchanged by chip intercepts (86 % of 122 groups); colon vs hippocampus on shared flowcells.", "P_species", "P_colonhippo")]),
        ],
        "new_predictions_likely": [
            "[Data in hand] Hannum, Jaffe and GTEx: adding between-cell-type variability of each CpG (from the Loyfer sorted atlas already summarised in read_entropy windows_atlas) to the matching shrinks bulk-tissue gaps more than gaps in sorted monocytes (wreath_classes as the template for an added matching variable).",
            "[Data in hand] GSE175458 lungs: the weaker IPF gap moves toward the disease-free value once epithelial, fibroblast and immune proportions are held (a lung reference is not on disk; blood EpiDISH reference only, so components or a reference fetch are needed).",
            "[Data in hand] Clock-shield link in blood groups with EpiDISH fractions held: epiTOC2-F correlation shrinks but stays negative.",
        ],
        "new_predictions_unknown": [
            "How much of the glia-neuron difference is chip once a third sorted series exists.",
        ],
        "negative_experiments": [
            "A gap unchanged by cell-type-variability matching in bulk tissue would leave composition with a minor share.",
        ],
        "unaccounted_for": [ev("Shield within single molecules of sorted cell types and within clonal cultures.", "S_epiallele", "S_clones"),
                            ev("Same-sample expression gradient outside the sets.", "P_gradient")],
        "special_cases": ["Series on deposited values (Hannum, Lunnon, GTEx, MESA, consortium) cannot be rebuilt and carry this risk permanently."],
    },
]
