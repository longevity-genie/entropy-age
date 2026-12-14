"""Records of run 02, slice C: R69-R109b (2026-11-14 to 11-19): rebuilt-array reruns, brain cell types, joint cortex test, mouse chip audit, floor, placebo, per-CpG rates, culture rates, syndromes, cancer, hotspots."""
from schema import rec

GAP = "below zero = the gene set drifts less than its matched look-alike CpGs (same island status and young level)"

RECORDS = {
    "run_log": [
        rec("C_cortex_rebuilt_main", "Cortex gap on rebuilt arrays",
            "Jaffe cortex shield gaps in the main tissue comparison, deposited against R SeSAMe rebuilt betas",
            "With Jaffe cortex rebuilt from IDATs (208 donors) the housekeeping and core-essential gaps grow or hold on "
            "both relative entropy and dispersion; non-essential stays near zero.",
            system="human prefrontal cortex (Jaffe, adult controls)",
            data_source="GSE74193, 450k, R SeSAMe rebuild from IDATs; Hannum and Lunnon deposited in the same run",
            measure="matched gap on relative-entropy and dispersion age slopes, SD",
            comparison="gene set against island x level matched CpGs; deposited -> rebuilt",
            effect="housekeeping relative entropy -0.058 -> -0.082, dispersion -0.075 -> -0.118; core-essential -0.072 "
                   "-> -0.073 and -0.081 -> -0.099; non-essential 0.00 -> +0.03 (p 0.11)",
            direction_meaning=GAP, result_kind="descriptive", n="208 donors", axis="processing",
            mitotic_context="post-mitotic", robustness="rebuild from raw files strengthens the gap",
            caveats="intervals for the rebuilt main gaps not given in this entry",
            run_id="R102", file_path="docs/RUN_LOG.md, R102"),
        rec("C_blood_minus_cortex", "Blood minus cortex, matched",
            "Blood-minus-cortex shield difference with ages matched, blood cell fractions held, and with rebuilt cortex",
            "Blood is more shielded than cortex for housekeeping genes by about -0.07 SD after age matching and 11 cell "
            "fractions; with rebuilt cortex the interval touches zero; core-essential shows no difference.",
            system="human whole blood (Hannum) against prefrontal cortex (Jaffe)",
            data_source="Hannum GSE40279 and Jaffe GSE74193 450k, deposited (R105) or Jaffe rebuilt (R102)",
            measure="difference of matched gaps, relative entropy and dispersion, SD",
            comparison="blood gap minus cortex gap; unmatched vs ages 20.8-85.2 matched with 11 EpiDISH fractions held",
            effect="R105 housekeeping relative entropy -0.067 (-0.134 to -0.014; unmatched -0.093), dispersion -0.103 "
                   "(-0.169 to -0.038; unmatched -0.209); core-essential +0.001 and -0.023 (intervals across zero). "
                   "R102 rebuilt cortex: housekeeping -0.066 (-0.145 to +0.005), core-essential -0.017 (-0.084 to +0.051)",
            direction_meaning="below zero = blood's gap more negative (more shielded) than cortex's",
            result_kind="mixed", n="616 blood, 213 cortex donors (R105); 208 cortex (R102)", axis="tissue",
            mitotic_context="mixed", robustness="age matching and cell fractions remove a third to a half of the difference",
            caveats="cross-study contrast of two cohorts; mixed processing in R102; source: 'Not a finding'",
            run_id="R105, R102", file_path="docs/RUN_LOG.md, R102, R105, R109b"),
        rec("C_joint_cortex_dispersion", "Joint cortex test, dispersion",
            "Cortex dispersion gap with expression, chromatin state and sorted accessibility held together",
            "On dispersion, holding expression, chromatin state and accessibility shrinks the cortex housekeeping gap "
            "to about a third; off the 0 % floor the dispersion gap is absent already under base matching.",
            system="human prefrontal cortex (Jaffe)", data_source="GSE74193 450k, R SeSAMe rebuild",
            measure="matched gap on dispersion slope, SD",
            comparison="island x level matching -> + expression + state + sorted ATAC; all CpGs and 10-90 % band",
            effect="all CpGs housekeeping -0.118 -> -0.041 (-0.053 to -0.029), core-essential -0.099 -> -0.059; 10-90 % "
                   "under base matching -0.027 and +0.014",
            direction_meaning=GAP, result_kind="mixed", n="208 donors", axis="chromatin",
            mitotic_context="post-mitotic", robustness="floor band removes it",
            caveats="reference tracks come from other people than the methylation",
            run_id="R108", file_path="data/output/joint_cortex_rsesame/gaps.csv"),
        rec("C_cr_blood_corrected", "CR blood, corrected randomisation",
            "Caloric restriction against controls in mouse blood with within-chip refitting randomisation, deposited and rebuilt",
            "With treatment reassigned within chips and scores refitted, CR's shield-share effects lose significance on "
            "deposited (R91) and rebuilt (R98) betas; TLS arms null.",
            system="mouse blood, C57BL/6J ~5-6 months, 12 weeks CR", data_source="GSE282661, deposited (R91) and R SeSAMe QCDPB (R98)",
            measure="shield share F, drift B, signed shift S; permutation p",
            comparison="CR against controls; 720 exact within-chip assignments",
            effect="R91 (3 components): core-essential F -0.090, p 0.0065 -> 0.161; housekeeping F -0.027, 0.026 -> 0.235; "
                   "B +0.002 (p 0.16-0.17). R98 rebuilt: core-essential F -0.078 (p 0.36), housekeeping F -0.037 (p 0.46); "
                   "TLS+CR and long-term TLS all p >= 0.40",
            direction_meaning="F below zero = CR's changes fall less on set promoters than on look-alikes",
            result_kind="null", n="8 CR, 8 controls", axis="intervention", mitotic_context="renewing tissue",
            robustness="fails corrected permutation and rebuild",
            caveats="12-week aging contrast has no chip overlap, no p; R56's CR finding withdrawn. Rebuilt CSV gives "
                    "core F -0.0770 p_perm 0.40 (0 components) and -0.0725 p_perm 0.1625 (3 components), not -0.078 p 0.36",
            run_id="R91, R98", file_path="data/output/cr_blood_replication_rsesame/effects.csv"),
        rec("C_qc_chip_confounding", "Chip share and design confounding",
            "Share of leading-component variance explained by chip, design confounding with chip, and rebuilt against deposited",
            "Chip explains up to 0.79 of the 10 leading components (Endicott); Endicott's doublings, days and line are "
            "0.77-0.81 chip; Jaffe rebuilt agrees with deposited per sample (r 0.990) but only r 0.815 per probe.",
            system="15 rebuilt series (human and mouse, culture and tissue)", data_source="R SeSAMe rebuilds, 450k/EPIC/mouse arrays",
            measure="share of variance explained by chip; per-probe and per-sample correlation rebuilt vs deposited",
            comparison="chip against design variables; rebuilt against deposited",
            effect="chip share: Endicott 0.79, Browder 0.61, EPIC-Italy 0.55, Jaffe 0.51, GSE74432 0.41, CH 0.25, BXD 0.20, "
                   "Huang 0.20, Sturm 0.15; Endicott doublings 0.77, days 0.81, line 0.81, batch date 1.00; Jaffe group "
                   "0.77; EPIC-Italy sex 0.62. Rebuilt vs deposited: Huang r 1.000, Endicott 0.999, Sturm 0.976, Jaffe "
                   "per-sample 0.990, per-probe 0.815 (mean |difference| 0.05)",
            direction_meaning="higher share = design more confounded with chip",
            result_kind="descriptive", n="15 series", axis="processing", mitotic_context="mixed",
            caveats="outlier flags recorded, not used to exclude",
            run_id="R103b", file_path="data/output/preprocessing_qc/design_confounding.csv"),
        rec("C_browder_oskm", "Cyclic OSKM in mouse tissues",
            "Browder cyclic OSKM mice against untreated old mice, per tissue, on rebuilt arrays",
            "OSKM weakens the shield share in spleen and strengthens it in muscle (p 0.066 on the mouse recipe); young "
            "against old skin differs; directions hold across processing, spleen and muscle weaken.",
            system="mouse spleen, muscle, skin (Browder 2022)", data_source="GSE190665 mammalian array; R SeSAMe QCDPB (R100) and SHCDPB species masks (R106)",
            measure="shield share F; p",
            comparison="OSKM-treated against untreated old mice; young against old",
            effect="R106: spleen core-essential F +0.171 (p 0.007), housekeeping +0.109 (p 0.068); muscle housekeeping "
                   "-0.107 (p 0.066; deposited -0.115, p 0.019). R100: young - old skin -0.122 (p 0.004)",
            direction_meaning="F above zero = weaker shield in treated mice",
            result_kind="mixed", n="4-14 mice per group", axis="intervention", mitotic_context="mixed",
            robustness="spleen holds on both rebuilds; muscle falls above 0.05",
            caveats="small groups; three durations pooled; skin measure for young - old not named in the entry",
            run_id="R106, R100", file_path="data/output/reprogramming_rsesame/effects.csv"),
        rec("C_tet1_ko", "Tet1 knockout cortex",
            "Tet1 knockout and catalytic-dead cortex against wild types on rebuilt arrays",
            "Both Tet1 mutants show a stronger shield share and set CpGs shifted down against look-alikes, on rebuilt "
            "arrays as on deposited.",
            system="mouse adult cortex, Tet1 KO and HxD", data_source="GSE271375 mouse array (bisulfite), R SeSAMe rebuild",
            measure="shield share F; signed shift S",
            comparison="mutant against wild type, raw / 3 components",
            effect="KO F core-essential -0.169/-0.128, housekeeping -0.128/-0.094; Hxd -0.136/-0.134 and -0.123/-0.116; "
                   "all F p <= 0.002; S -0.015 to -0.020 (p < 10^-5); R106: F -0.12 to -0.17 (p < 0.001)",
            direction_meaning="F below zero = stronger shield in mutants; S below zero = set CpGs lower than look-alikes",
            result_kind="clear", n="6 KO, 6 Hxd, 7 wild type (19 of 24 arrays)", axis="genotype",
            mitotic_context="post-mitotic", robustness="holds on two rebuild recipes",
            caveats="one study; ages not in GEO; 5 arrays fail detection",
            run_id="R99, R106", file_path="data/output/tet1_cortex_rsesame/effects.csv"),
        rec("C_dnmt3a_w326r", "Dnmt3a W326R gain of function",
            "Dnmt3a W326R/+ mice against littermates in bone marrow, intestine and liver on rebuilt arrays",
            "Large negative shield share for essential and housekeeping sets in all three tissues with raised look-alike "
            "drift, unchanged by rebuild.",
            system="mouse bone marrow, intestine, liver", data_source="GSE324160 mouse array, R SeSAMe rebuild",
            measure="shield share F; drift B",
            comparison="W326R/+ against littermates",
            effect="F core-essential -0.68, -0.54, -0.56 (bone marrow, intestine, liver; deposited -0.60, -0.53, -0.61), "
                   "housekeeping -0.65, -0.54, -0.57; B +0.065 to +0.093; R106 F -0.54 to -0.65",
            direction_meaning="F below zero = set moves less than look-alikes",
            result_kind="clear", n="72 arrays", axis="genotype", mitotic_context="mixed",
            robustness="holds across processing",
            caveats="extension.md reads it as the writer methylating the look-alikes (Polycomb valleys), not a stronger "
                    "shield against noise",
            run_id="R99, R106", file_path="data/output/dnmt3a_gain_rsesame/effects.csv"),
        rec("C_ch_null", "Clonal haematopoiesis",
            "CH carriers against non-carriers in blood on rebuilt arrays",
            "No CH arm (any CH, DNMT3A, TET2) moves drift or the shield share, raw or with composition components.",
            system="human blood, cardiogenic-shock patients", data_source="GSE315366 EPIC, R SeSAMe rebuild",
            measure="shield share F, B, S", comparison="CH carriers against non-carriers, raw and 5 components",
            effect="|F| <= 0.031, p >= 0.19 for any CH, DNMT3A and TET2 (deposited |F| <= 0.022, p >= 0.15)",
            direction_meaning="F below zero = stronger shield in carriers",
            result_kind="null", n="64 patients", axis="genotype", mitotic_context="renewing tissue",
            caveats="no allele fractions; clones diluted in sample; acutely ill patients",
            run_id="R99", file_path="data/output/chip_methylation_rsesame/effects.csv"),
        rec("C_region_matched_chromatin", "Region-matched brain chromatin maps",
            "Share of each brain region's housekeeping dispersion gap removed by matching on chromatin state",
            "A brain region's own Roadmap map removes only 5-10 % of its gap, blood's map 25-27 %; blood's own maps "
            "remove 83-91 %.",
            system="human brain regions (Lunnon), blood, Jaffe cortex", data_source="450k deposited; Roadmap E071-E073, E062, E030; BA9 sorted ATAC",
            measure="share of the housekeeping gap removed by chromatin-state matching",
            comparison="gap with island x level matching against + chromatin state",
            effect="frontal cortex 5 % (E073), superior temporal gyrus 8 % (E072), entorhinal cortex 10 % (E071); by "
                   "E062 25-27 %; blood E062 91 %, E030 83 % (relative entropy); Jaffe E073 25 %, sorted ATAC 45 %, both 56 %",
            direction_meaning="higher = more of the gap explained by chromatin state",
            result_kind="descriptive", n="Lunnon regions, Hannum, Jaffe", axis="chromatin", mitotic_context="mixed",
            caveats="deposited betas; cerebellum left out (no Roadmap map)",
            run_id="R104", file_path="data/output/chromatin_match/matched_gaps.csv"),
        rec("C_muscle_fibres", "Whole muscle against pure fibres",
            "Whole muscle minus pure muscle fibres housekeeping gap, before and after 12 weeks training, rebuilt",
            "No difference between non-dividing fibres and whole muscle; intervals cross or touch zero.",
            system="human skeletal muscle, whole and fibre", data_source="GSE304045 EPIC, R SeSAMe rebuild",
            measure="difference of housekeeping gaps, SD", comparison="whole muscle minus type 1 / type 2 fibres",
            effect="pre WM - T1 +0.008 (0.000 to +0.016), WM - T2 -0.006 (-0.013 to 0.000); 12 weeks +0.007 and +0.002, "
                   "intervals across zero (deposited +0.004, -0.006, +0.001, +0.007)",
            direction_meaning="above zero = whole muscle drifts more than fibres",
            result_kind="null", n="12 people pre, 11 at 12 weeks", axis="cell type", mitotic_context="post-mitotic",
            caveats="small n", run_id="R101", file_path="data/output/muscle_fibres_rsesame/contrasts.csv"),
        rec("C_cancer_matched_rebuilt", "Breast cancer matched design, rebuilt",
            "EPIC-Italy matched case-control on R SeSAMe rebuilt arrays",
            "On rebuilt arrays the age-only drift odds ratio holds but vanishes once mean beta and cell fractions are "
            "held; an F signal appears that was not seen before.",
            system="human blood, women (EPIC-Italy)", data_source="GSE51032 450k, R SeSAMe rebuild",
            measure="odds ratio per SD", comparison="deposited R84b -> rebuilt",
            effect="B housekeeping > 2 y: age only 1.71 -> 1.84 (1.37-3.48, p 1e-4); adjusted 1.76 -> 1.11 (0.69-2.18, "
                   "p 0.66); all cases 1.46 -> 1.52 (age only), 1.48 -> 1.15 (adjusted); F adjusted 1.02 -> 0.69 "
                   "(0.49-0.95, p 0.015); DunedinPACE 1.26 -> 1.19, PhenoAge 1.27 -> 1.18, n.s. Deposited R84b also: "
                   "B all cases 1.46 (1.19-1.90), > 2 y adjusted 1.76 (1.37-2.94), core-essential look-alikes 1.80 and "
                   "1.82, F 1.02-1.07 across 1",
            direction_meaning="odds ratio above 1 = higher value, more cancer",
            result_kind="mixed", n="163 sets", axis="processing",
            mitotic_context="renewing tissue", robustness="fails adjustment on rebuilt arrays",
            caveats="F signal not claimed; lead downgraded; the tracked CSV was later rewritten (see results_tables)",
            run_id="R96", file_path="docs/RUN_LOG.md, R96"),
        rec("C_sex_mammals", "Sex across mammals",
            "Female/male look-alike drift rate and shield gap across species-tissue groups",
            "No sex difference in drift rate or the shield across 73 mammal species-tissue groups.",
            system="73 species-tissue groups of 38 mammals", data_source="GSE223748 mammalian array",
            measure="log ratio of look-alike drift rate; shield gap female minus male",
            comparison="females against males within group",
            effect="median log ratio +0.03 to +0.06, share higher in females 0.52-0.54, Wilcoxon p 0.77-0.90; gap female "
                   "- male -0.01 to -0.02, p 0.29-0.38 (core dispersion -0.035, p 0.07)",
            direction_meaning="above zero = females drift more", result_kind="null", n="73 groups, 38 species",
            axis="sex", mitotic_context="mixed", run_id="R85", file_path="docs/RUN_LOG.md, R85"),
        rec("C_syndrome_drift_shield", "Writer syndromes, B and F rebuilt",
            "Chromatin-writer syndrome carriers' look-alike drift and shield share, deposited against rebuilt",
            "Carriers of Sotos, NSD1, Weaver, Kabuki and CHARGE drift more at look-alikes; F for NSD1/EZH2 arms is more "
            "negative on rebuilt arrays; other arms near zero.",
            system="human blood, children with writer syndromes", data_source="GSE74432, GSE97362 450k, deposited and R SeSAMe",
            measure="look-alike drift B; shield share F, housekeeping",
            comparison="carriers against controls (controls leave one out); deposited -> rebuilt",
            effect="B Sotos +0.018 -> +0.019, NSD1 variants +0.013 -> +0.014, Weaver +0.012 -> +0.014, Kabuki +0.009, "
                   "CHARGE +0.007 (all p < 0.001); F Sotos -0.051 -> -0.069, NSD1 variants -0.067 -> -0.079, Weaver "
                   "-0.063 -> -0.078 (all p <= 0.02); others within +/-0.02, n.s.",
            direction_meaning="B above zero = carriers drift more; F below zero = set moves less than look-alikes",
            result_kind="clear", n="8-38 carriers, 52-125 controls", axis="genotype", mitotic_context="renewing tissue",
            robustness="holds on rebuilt arrays",
            caveats="run log calls the NSD1/EZH2 F result 'shield loss'; extension.md reads negative F as shield holding "
                    "or growing; GSE74432 has no ages",
            run_id="R95", file_path="data/output/syndromes_rsesame/effects.csv"),
        rec("C_culture_rates_methylated", "Methylated strata per day or per division",
            "Drift at look-alikes of non-essential promoters per 10 doublings and per 10 days",
            "Methylated strata (non-essential-matched) drift per day in Endicott but per division in Sturm; unresolved.",
            system="human fibroblast cultures (Endicott, Sturm)", data_source="GSE197512, GSE179847 EPIC, deposited scores",
            measure="look-alike drift B slope", comparison="joint regression on doublings and days, one intercept per experiment",
            effect="Endicott non-essential-matched 0.000 (0.004) per 10 doublings, +0.0127 (0.0022) per 10 days; Sturm "
                   "+0.0319 / +0.0013",
            direction_meaning="above zero = drift rises", result_kind="mixed", n="354 and 440 samples",
            axis="doublings", mitotic_context="dividing culture",
            caveats="doublings and days correlated r 0.97 in Endicott; values in parentheses are SE",
            run_id="R89", file_path="data/output/culture_rates/rates.csv"),
        rec("C_kl_fix", "Relative entropy fix impact",
            "Headline gaps under old (reference-only clipping) against fixed relative entropy",
            "The fix moves headline gaps by at most 0.005 SD; 15.6 % of blood housekeeping CpGs start below 1 %.",
            system="human blood (Hannum), cortex (Jaffe)", data_source="450k deposited",
            measure="matched gap on relative entropy, SD", comparison="old function -> fixed",
            effect="blood housekeeping -0.146 -> -0.141, core-essential -0.084 -> -0.082, non-essential +0.135 -> +0.133; "
                   "cortex -0.056 -> -0.056, -0.070 -> -0.070, -0.000 -> -0.001; every p unchanged",
            direction_meaning=GAP, result_kind="descriptive", n="656 and 213 donors", axis="processing",
            mitotic_context="mixed", run_id="R81", file_path="docs/RUN_LOG.md, R81"),
        rec("C_metric_audit_mouse", "Mouse gaps on relative entropy",
            "Housekeeping aging gaps in mouse cohorts, entropy against relative entropy",
            "Every mouse aging gap keeps its sign on relative entropy and shrinks, most in adipose (-0.195 -> -0.028).",
            system="mouse blood, lung, kidney, liver, adipose, muscle, cortex, heart", data_source="GSE80672, BXD GSE199979, RRBS GSE120132, Meer",
            measure="housekeeping aging gap, SD", comparison="entropy -> relative entropy",
            effect="GSE80672 -0.350 -> -0.304; BXD -0.524 -> -0.320; RRBS blood -0.160 -> -0.077, lung -0.268 -> -0.210, "
                   "kidney -0.327 -> -0.184, liver -0.257 -> -0.131, adipose -0.195 -> -0.028, muscle -0.160 -> -0.080; "
                   "Meer cortex -0.092 -> -0.064, heart -0.100 -> -0.071, liver -0.356 -> -0.220, lung -0.290 -> -0.138",
            direction_meaning=GAP, result_kind="descriptive", axis="tissue", mitotic_context="mixed",
            caveats="no intervals in the entry", run_id="R73", file_path="data/output/meer_tissues/aging_gaps.csv"),
        rec("C_rna_tms", "RNA turnover in Tabula Muris Senis",
            "Housekeeping gene expression spread slope against expression-matched genes across 17 mouse organs",
            "No RNA shield and no turnover order: 15 of 17 organ intervals include 0; only slow - brain passes.",
            system="17 mouse organs, 3-27 months", data_source="GSE132040 bulk RNA-seq",
            measure="spread slope gap, housekeeping against expression-matched", comparison="organ class contrasts",
            effect="small intestine -0.52 to -0.16, pancreas +0.08 to +0.46; renewing - brain +0.20 (p 0.21), slow - brain "
                   "+0.27 (p 0.02), others p >= 0.25",
            direction_meaning="below zero = housekeeping expression spread rises less", result_kind="null",
            n="831 samples; subsample 31 animals", axis="tissue", mitotic_context="mixed",
            caveats="contrasts lean the other way from the larger mouse atlas (renewing - brain -0.33 there)",
            run_id="R75", file_path="data/output/rna_tms/contrasts.csv"),
        rec("C_satsa_idats", "SATSA within-person, rebuilt",
            "SATSA housekeeping gaps within person and across people, deposited against rebuilt from IDATs",
            "Rebuilt from IDATs, directed within-person change at housekeeping promoters is smaller than at look-alikes "
            "and the cross-sectional shield reappears.",
            system="human blood, Swedish twins (SATSA), longitudinal", data_source="E-MTAB-7309 450k, deposited (R52) -> methylprep from IDATs",
            measure="set - look-alikes, SD: within-person divergence, directed change, floor; cross-sectional dispersion, |mean|, relative entropy",
            comparison="deposited -> IDATs",
            effect="divergence -0.017 -> -0.014 (p 0.016); directed change -0.002 (p 0.67) -> -0.140 (p 0.001); floor "
                   "-0.029 -> -0.073; cross-sectional dispersion -0.12 -> -0.36, |mean| +0.00 -> -0.11, relative entropy "
                   "-0.23 (IDATs only)",
            direction_meaning=GAP, result_kind="clear", n="444 people, 628 pairs (873 deposited)", axis="processing",
            mitotic_context="renewing tissue", robustness="rebuild changes the result; deposited had cell counts regressed out",
            caveats="processing and pairs kept both differ between versions", run_id="R66",
            file_path="data/output/satsa_idats/gaps.csv"),
        rec("C_active_tss_loss", "Loss rate within active TSS",
            "Pooled methylation loss rate per decade at essential island promoters within active-TSS chromatin",
            "Within active TSS only, essential island promoters lose methylation faster than look-alikes in both blood "
            "and cortex (pooled fit).",
            system="human blood (Hannum), cortex (Jaffe)", data_source="450k deposited; Roadmap E062, E073 1_TssA",
            measure="pooled k_loss per decade, set - look-alikes", comparison="active TSS CpGs only, set against look-alikes",
            effect="blood core +0.0063 (+0.0031, +0.0097), housekeeping +0.0015 (+0.0001, +0.0034); cortex core +0.0070 "
                   "(+0.0041, +0.0097), housekeeping +0.0057 (+0.0034, +0.0083)",
            direction_meaning="above zero = faster methylation loss at set promoters",
            result_kind="clear", n="656 and 213 donors", axis="chromatin", mitotic_context="mixed",
            caveats="R83: per-CpG loss in cortex does not survive; pooled fit carries it",
            run_id="R74", file_path="data/output/equilibrium_drift/pooled_rates.csv"),
        rec("C_drift_hotspots_blood", "Blood drift hotspots by chromatin",
            "Enrichment of the top 5 % rising-spread CpGs per region class in blood",
            "In blood rising spread concentrates at Polycomb-repressed and bivalent chromatin and avoids active states "
            "and essential promoters.",
            system="human blood (Hannum)", data_source="450k deposited, 473,034 CpGs; Roadmap E062",
            measure="observed / expected within young-level deciles, dispersion slope top 5 %",
            comparison="region class against level-matched background",
            effect="13_ReprPC 2.11 (z 72.8), 10_TssBiv 1.99, 12_EnhBiv 1.50, 6_EnhG 0.20, 4_Tx 0.36, housekeeping 0.42, "
                   "core-essential 0.46, non-essential 1.62",
            direction_meaning="above 1 = class enriched among fast-drifting CpGs", result_kind="descriptive",
            n="656 donors", axis="chromatin", mitotic_context="renewing tissue",
            caveats="relative entropy gives the same picture, flatter (Polycomb 1.55x, housekeeping 0.66x)",
            run_id="R72", file_path="data/output/drift_hotspots/enrichment.csv"),
        rec("C_drift_hotspots_cortex", "Cortex drift hotspots by chromatin",
            "Enrichment of the top 5 % rising-spread CpGs per region class in cortex",
            "In cortex rising spread is near broad (0.71-1.32x); essential promoters still the largest deficit.",
            system="human prefrontal cortex (Jaffe)", data_source="450k deposited, 473,864 CpGs; Roadmap E073",
            measure="observed / expected within young-level deciles, dispersion slope top 5 %",
            comparison="region class against level-matched background",
            effect="range 0.71 (core-essential) to 1.32 (ZNF/repeats), open sea 1.18, solo-WCGW 1.25; housekeeping 0.78 (extension.md)",
            direction_meaning="above 1 = class enriched among fast-drifting CpGs", result_kind="descriptive",
            n="213 donors", axis="tissue", mitotic_context="post-mitotic",
            run_id="R72", file_path="data/output/drift_hotspots/enrichment.csv"),
        rec("C_global_fdr", "One global FDR",
            "Benjamini-Hochberg correction over every raw p in every output table",
            "3,662 of 3,932 nominal results survive; the largest surviving p is 0.024; several claim-bearing p values are lost.",
            system="all project outputs", data_source="data/output tables",
            measure="global BH q", comparison="nominal p < 0.05 against global q < 0.05",
            effect="7,626 tests in 53 folders; 3,932 at p < 0.05, 3,662 at q < 0.05; largest surviving p 0.024; rerun "
                   "(R81): 8,532 tests, 4,207 survive, largest surviving p 0.024",
            direction_meaning="not applicable", result_kind="descriptive", axis="processing", mitotic_context="not applicable",
            caveats="lost: CR housekeeping F/P second blood series, CR C57BL/6 core F, MMC knockout contrasts, any-cancer and "
                    "colorectal drift, GTEx smoking and death type, species all-CpG lifespan slopes",
            run_id="R71", file_path="data/output/global_fdr/by_folder.csv"),
        rec("C_placebo_random", "Random placebo gene sets",
            "Real gene-set gaps against random non-set gene sets through the same matching",
            "Random placebo sets sit at or slightly above zero; no placebo draw reaches any essential gap in blood or cortex.",
            system="human blood (Hannum), cortex (Jaffe)", data_source="450k deposited, all autosomal promoter CpGs",
            measure="matched gap, SD, relative entropy (four metrics)", comparison="real set against 200 placebo draws",
            effect="blood housekeeping -0.143 vs +0.019 [-0.001, +0.036], core -0.108 vs +0.014 [-0.026, +0.064]; cortex "
                   "housekeeping -0.053 vs +0.013 [-0.001, +0.028], core -0.074 vs +0.014 [-0.022, +0.050]",
            direction_meaning=GAP, result_kind="clear", n="656 and 213 donors", axis="essentiality",
            mitotic_context="mixed", robustness="placebo null", run_id="R69",
            file_path="data/output/placebo_sets/summary.csv"),
    ],
    "changelog": [],
    "extension": [
        rec("C_bxd_hfd_unresolved", "BXD high-fat diet after composition",
            "High-fat diet effect on the BXD liver shield share with and without composition components",
            "HFD strengthens the shield share, but with composition components it shrinks and its significance depends "
            "on processing (deposited p 0.26, first rebuild p 0.011, species-mask rebuild p 0.07).",
            system="mouse liver, BXD females", data_source="GSE199979 mammalian array; deposited, R SeSAMe (R100), SeSAMe species masks (R106)",
            measure="housekeeping shield share F", comparison="HFD against chow, strain held; raw and 5 composition components",
            effect="F -0.105 (p 3e-5) raw, -0.017 (p 0.26) with components (deposited); R106: -0.035 with components "
                   "(p 0.07; -0.086 without them); R100: -0.040 (p 0.011)",
            direction_meaning="F below zero = stronger shield on HFD",
            result_kind="mixed", n="230-321 females", axis="intervention", mitotic_context="post-mitotic",
            robustness="depends on processing; source: unresolved",
            caveats="a fatty, inflamed liver changes its cell mix", run_id="R100, R106",
            file_path="data/output/bxd_liver_rsesame/effects.csv"),
    ],
    "results_tables": [
        rec("C_dlpfc_gse252501", "GSE252501 DLPFC and accumbens",
            "Shield gap in an independent cortex series (DLPFC, nucleus accumbens), depression held",
            "In GSE252501 DLPFC the housekeeping gap is small and reaches zero without chip terms, below zero with chip; "
            "core-essential excludes zero; nucleus accumbens similar or smaller.",
            system="human DLPFC and nucleus accumbens, donors without alcohol use disorder",
            data_source="GSE252501 EPIC, rebuilt from IDATs (QCDPB), Jaffe donors excluded",
            measure="matched gap on relative-entropy slope, SD, gene-resampling interval",
            comparison="set against island x level matched CpGs; sex held / sex + chip held; no-depression subset",
            effect="DLPFC housekeeping -0.004569271437124517 (-0.01667451424389727, 0.005869894500900161) / chip "
                   "-0.013228143487564844 (-0.024045732228749367, -0.0032826299554713115); core-essential "
                   "-0.014716176696793842 (-0.025756491517059374, -0.0031246582755079765) / -0.01956156453388815; "
                   "no depression housekeeping -0.01757138392417889 (-0.0275419818035902, -0.007575397858926333); "
                   "accumbens housekeeping -0.009819037322608925 (-0.02333255101640027, 0.004065804466031212) / chip "
                   "-0.026379020928999932",
            direction_meaning=GAP, result_kind="mixed", n="52 DLPFC donors (23 no diagnosis), 51 accumbens",
            axis="tissue", mitotic_context="post-mitotic", robustness="holding depression changes nothing",
            caveats="a quarter of Jaffe's size or less; intervals resample genes, not donors; shares donors with GSE74193 (excluded)",
            run_id="R109, R109b", file_path="data/output/brain_replication_rsesame/gaps.csv"),
        rec("C_walker_unsorted", "Unsorted brain nuclei",
            "Housekeeping and core-essential gap in unsorted cortex nuclei of a new series",
            "The cortex shield replicates in unsorted nuclei of GSE279509 at the size first seen in Jaffe, with and without chip.",
            system="human brain, unsorted nuclei", data_source="GSE279509 (Walker 2025) EPIC, rebuilt from IDATs",
            measure="matched gap on relative-entropy slope, SD", comparison="sex held / sex + chip held",
            effect="housekeeping -0.05308286272575545 (-0.062334988792383764, -0.042622502749591486) / "
                   "-0.04977032456163032 (-0.06155064522852398, -0.03890896736707082); core-essential "
                   "-0.05370377368184842 (-0.07112304362900107, -0.03115904414611505) / -0.043508721083240144",
            direction_meaning=GAP, result_kind="clear", n="148 donors, 18-95 y", axis="cell type",
            mitotic_context="mixed", robustness="survives chip intercepts and the 10-90 % band",
            caveats="intervals resample genes, not donors", run_id="R109",
            file_path="data/output/brain_replication_rsesame/gaps.csv"),
        rec("C_walker_other_glia", "Other glia (NeuN-/SOX10-)",
            "Shield gap in sorted NeuN-/SOX10- glial nuclei",
            "The largest brain gap of the series sits in the other-glia fraction, surviving chip intercepts.",
            system="human brain, NeuN-/SOX10- nuclei", data_source="GSE279509 EPIC, rebuilt",
            measure="matched gap on relative-entropy slope, SD", comparison="sex held / sex + chip held",
            effect="housekeeping -0.0773615747793369 (-0.08579603988000715, -0.06830149763469184) / "
                   "-0.06739805623594267 (-0.0764409546177251, -0.056148740336321695); core-essential "
                   "-0.055400195616500864 (-0.07274016271377848, -0.037020688733867324) / -0.04985601522706418",
            direction_meaning=GAP, result_kind="clear", n="89 donors", axis="cell type",
            mitotic_context="mixed", robustness="survives chip and floor band",
            caveats="R110 (outside slice) tests glia minus neurons in the same donors", run_id="R109",
            file_path="data/output/brain_replication_rsesame/gaps.csv"),
        rec("C_walker_oligo", "Oligodendrocyte lineage (SOX10+)",
            "Shield gap in sorted SOX10+ oligodendrocyte-lineage nuclei",
            "Housekeeping gap below zero, about half of other glia; core-essential interval reaches zero.",
            system="human brain, SOX10+ nuclei", data_source="GSE279509 EPIC, rebuilt",
            measure="matched gap on relative-entropy slope, SD", comparison="sex held / sex + chip held",
            effect="housekeeping -0.03417581649166592 (-0.04516489479655879, -0.020314371042483) / "
                   "-0.036208979372333853 (-0.04863435748209596, -0.025133156738214306); core-essential "
                   "-0.0225145321642968 (-0.04154289445304103, 0.0006906973169273968) / -0.02605488492819875 "
                   "(-0.053350562962453676, 0.006444100865095523)",
            direction_meaning=GAP, result_kind="mixed", n="127 donors", axis="cell type", mitotic_context="mixed",
            run_id="R109", file_path="data/output/brain_replication_rsesame/gaps.csv"),
        rec("C_walker_neurons", "Neurons (NeuN+)",
            "Shield gap in sorted NeuN+ neuronal nuclei",
            "Neurons have the smallest gap; within chips it is not distinguishable from zero.",
            system="human brain, NeuN+ nuclei", data_source="GSE279509 EPIC, rebuilt",
            measure="matched gap on relative-entropy slope, SD", comparison="sex held / sex + chip held",
            effect="housekeeping -0.021444158830156733 (-0.03201050901980662, -0.008714670848616176) / "
                   "-0.007753974944290872 (-0.019250659406240305, 0.00311295906488718); core-essential "
                   "-0.032486062850581546 (-0.060697644822441776, 0.0010566769115633425) / -0.0034723844699544705 "
                   "(-0.03437450481348102, 0.030918066742040503)",
            direction_meaning=GAP, result_kind="mixed", n="130 donors", axis="cell type",
            mitotic_context="post-mitotic", robustness="fails chip intercepts; does not survive off the floor with chip",
            caveats="detection falls with age in NeuN+ (r -0.23); one series", run_id="R109",
            file_path="data/output/brain_replication_rsesame/gaps.csv"),
        rec("C_joint_cortex_hk", "Joint cortex test, housekeeping",
            "Cortex housekeeping relative-entropy gap with expression, chromatin state and sorted accessibility held together",
            "Each covariate alone removes about 45 % of the housekeeping gap, all three about 77 %; off the floor the "
            "remainder is indistinguishable from zero.",
            system="human prefrontal cortex (Jaffe)", data_source="GSE74193 450k, R SeSAMe rebuild; GTEx expression, Roadmap state, BA9 sorted ATAC",
            measure="matched gap on relative-entropy slope, SD; share removed",
            comparison="island x level -> + expression / + state / + ATAC / all three; all, 10-90 %, 20-80 %",
            effect="all CpGs -0.0822403080276747 (-0.09363438907915654, -0.07047506063789183) -> expression "
                   "-0.044753224774937456, state -0.04610145504718601, ATAC -0.04721242646172888, all three "
                   "-0.018782957278144788 (-0.030414716469764968, -0.005440094603959816), share removed "
                   "0.7716088651829449; 10-90 % -0.09128263158059735 -> -0.032171603330575754 (-0.06131711869035401, "
                   "0.005491151230311154); 20-80 % -0.03096332997487156 -> 0.014867022072375613 (-0.03248819123882741, "
                   "0.07496231028129814); core-essential all CpGs -0.07257695069453159 (-0.09493488519291007, "
                   "-0.05545882648566798) -> -0.03503124772135657 (-0.055863212683048606, -0.018438219128740524), share "
                   "removed 0.5173226845972181; core 10-90 % -0.106 -> -0.030 (-0.092 to +0.026), 20-80 % -0.066 -> "
                   "+0.007 (run log)",
            direction_meaning=GAP, result_kind="mixed", n="208 donors", axis="chromatin",
            mitotic_context="post-mitotic", robustness="remainder fails the floor band",
            caveats="reference tracks come from other people; 90-99 % of set CpGs keep a control", run_id="R108",
            file_path="data/output/joint_cortex_rsesame/gaps.csv"),
        rec("C_mouse_turnover_chip", "Mouse turnover ordering within chip",
            "Huang mouse renewing/slow minus post-mitotic housekeeping aging gap, unadjusted against within chip",
            "The renewing-minus-post-mitotic ordering is present unadjusted and goes to about zero within chip; same "
            "tissues without chip widen but keep the estimate.",
            system="mouse tissues (Huang, 11 tissues)", data_source="GSE279437 mammalian array, SeSAMe mouse recipe TQCDPB (R107; R97 and R92 agree)",
            measure="class contrast of matched relative-entropy gap, SD, animal bootstrap",
            comparison="renewing/slow - post-mitotic: unadjusted, same tissues, within chip",
            effect="renewing - post-mitotic housekeeping -0.19085467146490193 (-0.5065013070845539, -0.06605473705049729, "
                   "p 0.005) unadjusted; 0.022825166348928057 (-0.05419579680228369, 0.1822113087875478, p 0.558) within "
                   "chip; -0.11331371619455258 (-0.9883315651941971, 0.07054467365237668) same tissues; core-essential "
                   "-0.1571747674249011 -> 0.007127593872621163; slow - post-mitotic housekeeping -0.09942449758311463 "
                   "(-0.1945228934771472, -0.018809498036691494) -> 0.031006860043091812 (-0.03761756342340685, "
                   "0.17663126956934763)",
            direction_meaning="below zero = renewing (or slow) tissues more shielded than post-mitotic",
            result_kind="mixed", n="581 arrays", axis="processing", mitotic_context="mixed",
            robustness="fails chip adjustment; unchanged by rebuild",
            caveats="aged and young share no chip in spleen and adipose; deposited Huang betas are R SeSAMe output (R97). "
                    "Per tissue (R92, deposited) unadjusted -> within chip: white blood cells -0.075 -> +0.039, liver "
                    "-0.049 -> +0.008, post-mitotic -0.14 to +0.09; colon, spleen, kidney, adipose drop out; entropy-slope "
                    "slow - post-mitotic -0.190 (p 0.005) same tissues, -0.092 (p 0.08) within chip",
            run_id="R107, R97, R92", file_path="data/output/mouse_tissues_rsesame/contrasts.csv"),
        rec("C_bxd_aging", "BXD liver aging gap and F trend",
            "BXD liver aging gap and the per-10-month change of housekeeping shield share, species-mask rebuild",
            "BXD liver shows a strong aging gap and a shield share that grows with age, about halved by composition components.",
            system="mouse liver, BXD females, 6-33 months", data_source="GSE199979 mammalian array, SeSAMe SHCDPB species masks",
            measure="matched relative-entropy gap; housekeeping F slope per 10 months",
            comparison="aging slope against matched CpGs; F on age raw and with 5 components",
            effect="run log: housekeeping gap -0.279 (-0.452 to -0.143), core-essential -0.282; CSV F per 10 months "
                   "-0.24755382052457836 (se 0.022441993978255234, p 3.1345978973994257e-22), with 5 components "
                   "-0.10899271634999641 (se 0.01674902001535363, p 6.488616280940036e-10)",
            direction_meaning="F below zero per 10 months = shield share grows with age",
            result_kind="clear", n="230 females, 160 in the aging fit", axis="age", mitotic_context="post-mitotic",
            robustness="holds across deposited, R100 and R106 processing (R100 -0.244, -0.116)",
            caveats="288 of 338 arrays pass on the species masks", run_id="R106, R100",
            file_path="data/output/bxd_liver_rsesame/effects.csv"),
        rec("C_species_pace", "Directed against noise pace across mammals",
            "Within-species Spearman correlation of tissues' directed pace against noise pace",
            "Tissues changing fastest in a directed way are not clearly the noisiest; no tissue order shared across species.",
            system="139 species-tissue groups, 65 species", data_source="GSE223748 mammalian array",
            measure="Spearman rho of directed pace (median |age slope of mean|) against noise pace (median dispersion slope)",
            comparison="tissues within species with >= 3 tissues",
            effect="Mouse 0.17647058823529413 (17 tissues), Rat 0.4835164835164835 (13), Human 0.07142857142857142 (13), "
                   "Naked mole rat -0.7142857142857144 (8); run log: median +0.18, positive in 7 of 9, Wilcoxon p 0.20; "
                   "blood vs skin ordered alike 50 % (directed), 42 % (noise) of 12 species",
            direction_meaning="above zero = faster directed tissues also noisier", result_kind="null",
            n="9 species with >= 3 tissues", axis="species", mitotic_context="mixed",
            caveats="few species with several tissues; look-alike CpGs only", run_id="R87",
            file_path="data/output/species_pace/within_species.csv"),
        rec("C_cancer_matched_current", "Breast cancer matched design, current table",
            "Current tracked EPIC-Italy matched case-control odds ratios on rebuilt arrays",
            "The tracked rebuilt table shows no drift association: B housekeeping OR 1.16 all cases (interval across 1) "
            "and 1.20 for diagnoses over 2 years.",
            system="human blood, women (EPIC-Italy)", data_source="GSE51032 450k, R SeSAMe rebuild",
            measure="odds ratio per SD, conditional logistic", comparison="cases against matched controls",
            effect="B housekeeping all cases age only 1.1599152940117454 (boot 0.9345958069490237-1.5058506819597863, "
                   "p 0.14436758682509726), adjusted 1.1201693158478434 (p 0.3964288695578231); > 2 y age only "
                   "1.2038624527518766 (0.9541632728565136-1.5914542325645824, p 0.09816947852282443); F housekeeping "
                   "> 2 y adjusted 0.7793658764716976 (0.5215317563219636-1.1280895457575917, p 0.10841060976760453)",
            direction_meaning="odds ratio above 1 = higher value, more cancer",
            result_kind="null", n="170 sets all cases, 109 > 2 y", axis="disease", mitotic_context="renewing tissue",
            robustness="supersedes R96's 1.84",
            caveats="the table was rewritten after R96 by a run outside this slice (170 sets, not 163)",
            run_id="R96", file_path="data/output/cancer_matched_rsesame/odds_ratios.csv"),
        rec("C_braak", "Braak gradient within donors",
            "Within-donor regional gradient of drift along entorhinal > temporal > frontal > cerebellum against Braak stage",
            "Drift does not follow the regional order of Alzheimer's pathology; one signed-shift slope is nominal without components.",
            system="human brain regions, Alzheimer's and controls (Lunnon)", data_source="Lunnon 450k, deposited",
            measure="mean within-donor gradient; slope on Braak stage", comparison="gradient across regions; per Braak stage",
            effect="B housekeeping mean gradient -0.004539200796581464 (se 0.04170076647932135), Braak slope "
                   "-0.016867359952665913 (p 0.4270324588531226); core-essential slope -0.016383401606463604 (p "
                   "0.43862110772972673); S housekeeping Braak slope 0.05117290257086691 (p 0.006103988397809511) raw, "
                   "0.024904698377481316 (p 0.15126387281347173) with 5 components",
            direction_meaning="below zero = less drift along the Braak order", result_kind="null",
            n="109 donors", axis="disease", mitotic_context="post-mitotic",
            caveats="the S slope is in the table, not in the run log's reading", run_id="R86",
            file_path="data/output/braak_gradient/effects.csv"),
        rec("C_mouse_body_drift", "Organs of one mouse drift together",
            "Correlation across tissues of the same mouse of look-alike drift and shield share at a fixed age",
            "Each mouse has a body-wide drift level at a fixed age: B and F correlate across tissues above a shuffle null.",
            system="mouse tissues, Huang controls", data_source="GSE279437 mammalian array, deposited",
            measure="mean Pearson r across 51 tissue pairs", comparison="against within-group shuffle null",
            effect="B core-essential 0.15069877161053244, housekeeping 0.15380712227149979, non-essential "
                   "0.19153161009547945 (null q95 ~0.056-0.059, p 0.000999); F core-essential 0.18747581331097893 (p "
                   "0.000999), housekeeping 0.11873744952230163 (p 0.000999); S housekeeping 0.004106792956064935 (p 0.446)",
            direction_meaning="above zero = a mouse's tissues share a drift level",
            result_kind="clear", n="51 tissue pairs, >= 10 shared mice each", axis="tissue", mitotic_context="mixed",
            caveats="chip not held; tissues of one mouse often share a chip", run_id="R88",
            file_path="data/output/mouse_coupling/summary.csv"),
        rec("C_syndrome_noise_concordance", "Writer variants add noise at noisy-aging CpGs",
            "Extra variance at noisy-aging CpGs in writer-syndrome carriers, rebuilt arrays",
            "NSD1 variants and Weaver carriers gain variance at CpGs that become noisy with age; no arm shifts "
            "directed-aging CpGs; CHARGE drops below significance on rebuild.",
            system="human blood, children with writer syndromes", data_source="GSE74432, GSE97362 450k, R SeSAMe",
            measure="log variance ratio at noisy-aging CpGs beyond matched CpGs; permutation p",
            comparison="carriers against controls; deposited (R90) -> rebuilt (R95)",
            effect="NSD1 variant 0.4158893201540908 (p 0.003992015968063872), Weaver 0.8226825811710852 (p "
                   "0.011976047904191617), CHARGE 0.135066348988939 (p 0.06387225548902195), Sotos 0.037655280322644855 "
                   "(p 0.784); directed p 0.40-0.89; deposited NSD1 +0.38 (p 0.012), Weaver +0.58 (0.016), CHARGE +0.25 (0.002)",
            direction_meaning="above zero = carriers have more variance at noisy-aging CpGs",
            result_kind="mixed", n="8-52 carriers, 52-125 controls", axis="genotype", mitotic_context="renewing tissue",
            robustness="NSD1/Weaver hold on rebuild; CHARGE does not",
            caveats="seven arms; two NSD1 arms disagree (Sotos ~0)", run_id="R90, R95",
            file_path="data/output/syndrome_concordance_rsesame/concordance.csv"),
        rec("C_culture_endicott_rebuilt", "Endicott culture on rebuilt betas",
            "Shield coupling and its change per 10 doublings in Endicott fibroblast lines, rebuilt",
            "On rebuilt betas Endicott's shield coupling is about zero (housekeeping) or reversed (core) and falls with "
            "doublings, intervals including zero; processing, not sample choice, moves it.",
            system="human fibroblast lines, passaged (Endicott)", data_source="GSE197512 EPIC, deposited subset against R SeSAMe",
            measure="coupling = gap per unit noise-free matched drift; change per 10 doublings, t interval over lines",
            comparison="deposited -> rebuilt on the same 333 samples",
            effect="housekeeping coupling -0.002716891808171838, change -0.17580602167440754 (-0.39192170197697157, "
                   "0.0403096586281565, p 0.0936489745255546); core-essential coupling 0.13275174746702234, change "
                   "-0.1909682246386993 (-0.3950901118867497, 0.013153662609351052, p 0.062); deposited housekeeping "
                   "coupling -0.202, change -0.113 (-0.257, +0.032)",
            direction_meaning="change below zero = shield grows with doublings",
            result_kind="null", n="7 lines, 333 samples", axis="doublings", mitotic_context="dividing culture",
            robustness="processing-sensitive",
            caveats="Endicott doublings 0.77 chip-confounded (R103b)", run_id="R94",
            file_path="data/output/passaged_cells_sesame/coupling_across_lines.csv"),
        rec("C_culture_sturm_rebuilt", "Sturm culture on rebuilt betas",
            "Shield coupling and its change per 10 doublings in Sturm fibroblast lines, rebuilt",
            "Sturm keeps a shield coupling on both versions and no change with doublings.",
            system="human fibroblast lines (Cellular Lifespan Study)", data_source="GSE179847 EPIC, deposited subset against R SeSAMe",
            measure="coupling; change per 10 doublings", comparison="deposited -> rebuilt",
            effect="housekeeping coupling -0.3679476308544806, change -0.024509046243871478 (-0.08234864713610154, "
                   "0.03333055464835859); core-essential -0.3810103678110823, change -0.005395665171327794 "
                   "(-0.060231693563531516, 0.04944036322087593); deposited housekeeping -0.492, change -0.009 (-0.085, +0.066)",
            direction_meaning="coupling below zero = set drifts less; change below zero = shield grows",
            result_kind="null", n="4 lines, 462 samples", axis="doublings", mitotic_context="dividing culture",
            caveats="HC6 falls below 5 samples", run_id="R94",
            file_path="data/output/passaged_cells_sturm_sesame/coupling_across_lines.csv"),
        rec("C_jaffe_pipelines", "Jaffe paired pipeline pilot",
            "Cortex gaps on identical donors under deposited, methylprep and R SeSAMe processing",
            "The two raw routes agree; rebuilding strengthens the cortex spread gap by about two thirds and leaves "
            "relative entropy within its interval; entropy (not relative) gaps shrink.",
            system="human prefrontal cortex (Jaffe)", data_source="GSE74193 450k: deposited, methylprep, R SeSAMe QCDPB",
            measure="matched gap, SD; paired differences with donor resamples",
            comparison="deposited / methylprep / R SeSAMe on 208 donors and 89,446 CpGs",
            effect="housekeeping relative entropy -0.06416616571355967 (-0.09105551078003547, -0.03358363516843553) / "
                   "-0.085969309577905 / R SeSAMe; R SeSAMe minus deposited: relative entropy -0.017329202855372636 "
                   "(-0.06670983978601187, 0.012389959059918128), dispersion -0.047244113537996665 (-0.08098544937053748, "
                   "-0.002993688783273156), entropy slope +0.0704567876393255 (0.05214524813251985, 0.09878209814566118); "
                   "R SeSAMe minus methylprep entropy slope 0.00748182795022706 (0.005766354298982993, 0.010074729753030547)",
            direction_meaning=GAP, result_kind="clear", n="208 donors", axis="processing",
            mitotic_context="post-mitotic", robustness="rebuild does not weaken cortex gap",
            caveats="run log says R SeSAMe minus methylprep at most 0.004 SD; on entropy slope the table gives 0.0075",
            run_id="R93", file_path="data/output/reprocessed_jaffe/paired_differences.csv"),
        rec("C_per_cpg_loss", "Per-CpG loss rate with donor intervals",
            "Per-CpG methylation loss rate, set minus look-alikes, with and without own chromatin state, blood and cortex",
            "Faster per-CpG loss at essential promoters is seen in blood and goes with chromatin state; in cortex no faster loss per CpG.",
            system="human blood (Hannum), cortex (Jaffe)", data_source="450k deposited; bounded relaxation fits",
            measure="k_loss gap, SD, 95 % donor interval", comparison="island x level -> + own chromatin state",
            effect="blood housekeeping 0.11446258740614666 (0.050975359489902346, 0.14678460705593047) -> "
                   "0.020388949809421693 (-0.002662705708546412, 0.04139002975430423); core 0.07310018161167457 "
                   "(0.02017730294097101, 0.09910186314330979) -> 0.011877988535792092; non-essential -0.07864924610162309; "
                   "cortex housekeeping (run log) -0.020 (-0.034, +0.038) -> -0.025817050633932078 (-0.03631029830604717, "
                   "0.026482791321407916); k_gain within +/-0.02 everywhere",
            direction_meaning="above zero = faster loss at set CpGs",
            result_kind="mixed", n="656 and 213 donors", axis="chromatin", mitotic_context="mixed",
            robustness="blood excess fails chromatin matching",
            caveats="resampled fits identify a different CpG set each time; intervals approximate", run_id="R83",
            file_path="data/output/per_cpg_interval/per_cpg_gaps.csv"),
        rec("C_per_cpg_equilibrium", "Lower resting level at essential promoters",
            "Per-CpG fitted resting level (equilibrium), set minus look-alikes, blood and cortex",
            "Essential promoters rest lower in both tissues; adding own chromatin state shrinks it by about four fifths "
            "(blood) and half (cortex), still excluding zero.",
            system="human blood (Hannum), cortex (Jaffe)", data_source="450k deposited",
            measure="equilibrium gap, SD, donor interval", comparison="island x level -> + own chromatin state",
            effect="blood housekeeping -0.3346831320703162 (-0.36399870796537276, -0.17088893170087113) -> "
                   "-0.060430932125795964 (-0.07365213610264874, -0.02923780583936402); core -0.24271678191163745 -> "
                   "-0.062003001385897975; cortex housekeeping -0.14535515273134286 (-0.17275584197840632, "
                   "-0.10341148944827129) -> -0.07109645396539233 (-0.09369320173707013, -0.05029498866425997); core "
                   "-0.07704305585777187 -> -0.029953152552369817",
            direction_meaning="below zero = set rests at lower methylation",
            result_kind="clear", n="656 and 213 donors", axis="chromatin", mitotic_context="mixed",
            robustness="survives chromatin matching, smaller",
            caveats="blood point estimates near interval edges", run_id="R83, R74",
            file_path="data/output/per_cpg_interval/per_cpg_gaps.csv"),
        rec("C_culture_rates_divisions", "Drift per division and per day",
            "Look-alike drift at unmethylated promoter strata per 10 doublings and per 10 days, two culture series",
            "Drift at unmethylated promoter strata rises with divisions at the same rate in both series; time adds its "
            "own, smaller part in Sturm and a comparable one in Endicott.",
            system="human fibroblast cultures incl. arrest, serum withdrawal, low oxygen, TERT, drugs", data_source="GSE197512, GSE179847 EPIC, deposited scores",
            measure="look-alike drift B slope (SE)", comparison="joint regression on doublings and days, intercept per experiment",
            effect="Sturm housekeeping-matched 0.015411201583407077 (0.000729106533666363) per 10 doublings, "
                   "0.0012189846750373877 (0.00018791971747359905) per 10 days; Endicott 0.0148213945776483 "
                   "(0.0021703487459540094) / 0.005201814357857318 (0.00113078112985665); core-matched Sturm "
                   "0.01117880573477732 / 0.0008648671663461554, Endicott 0.010338111345298159 / 0.0035040141581063494",
            direction_meaning="above zero = drift rises", result_kind="clear", n="354 and 440 samples",
            axis="doublings", mitotic_context="dividing culture",
            caveats="doublings and days correlated (r 0.97 Endicott, 0.73 Sturm); arrest arms carry the split in Endicott",
            run_id="R89", file_path="data/output/culture_rates/rates.csv"),
        rec("C_placebo_expr_blood", "Expression-matched placebo, blood",
            "Blood gaps against placebo sets drawn within GTEx whole-blood expression deciles",
            "In blood expression-matched placebos give most of the housekeeping gap and all of the core-essential gap.",
            system="human blood (Hannum)", data_source="450k deposited; GTEx v8 Whole Blood",
            measure="matched gap on relative entropy, SD", comparison="real against 200 expression-matched placebos",
            effect="housekeeping -0.13762218494297446 vs -0.11103934878050796 [-0.12035864809951263, -0.1028160347081351]; "
                   "core-essential -0.10421181433570859 vs -0.09344062747886396 [-0.11796599483319589, "
                   "-0.06897387232078217] (share of placebos below real 0.18); non-essential 0.11785294819597315 vs "
                   "0.18654364941087578",
            direction_meaning=GAP, result_kind="mixed", n="656 donors", axis="expression",
            mitotic_context="renewing tissue", run_id="R82", file_path="data/output/placebo_expression/summary.csv"),
        rec("C_placebo_expr_cortex", "Expression-matched placebo, cortex",
            "Cortex gaps against placebo sets drawn within GTEx frontal-cortex expression deciles",
            "In cortex the real gaps are four to seven times what expression-matched placebos give.",
            system="human prefrontal cortex (Jaffe)", data_source="450k deposited; GTEx v8 Brain Frontal Cortex BA9",
            measure="matched gap on relative entropy, SD", comparison="real against 200 expression-matched placebos",
            effect="housekeeping -0.052901153244678464 vs -0.013949217375596415 [-0.02243363403930429, "
                   "-0.005630235824472695]; core-essential -0.07373190029932285 vs -0.01133441489555364 "
                   "[-0.03528688018648891, 0.010844458570999648]",
            direction_meaning=GAP, result_kind="clear", n="213 donors", axis="expression",
            mitotic_context="post-mitotic", run_id="R82", file_path="data/output/placebo_expression/summary.csv"),
        rec("C_floor_blood", "Blood shield off the 0 % floor",
            "Blood gaps restricted to CpGs with young level 10-90 % and 20-80 %",
            "In blood most of the shield is the 0 % floor: at 20-80 % housekeeping dispersion shrinks to a third, "
            "relative entropy and core-essential vanish; non-essential stays positive.",
            system="human blood (Hannum)", data_source="450k deposited",
            measure="matched gap, SD, donor bootstrap", comparison="all levels -> 10-90 % -> 20-80 %",
            effect="housekeeping dispersion -0.2855445590774657 (-0.3856619335550618, -0.17775077735753583) -> "
                   "-0.19347772854666834 -> -0.08255833660249508 (-0.12311967518488533, -0.024265384351557725); "
                   "relative entropy -0.14133422099804774 -> -0.07780739456256776 -> 0.00008362153147232845 "
                   "(-0.0535178904833977, 0.04421124796560666); core relative entropy -0.08189429726430328 -> "
                   "0.013525700382077429; non-essential dispersion 0.2735809457367722 -> 0.20826763050065872",
            direction_meaning=GAP, result_kind="mixed", n="656 donors", axis="level",
            mitotic_context="renewing tissue", robustness="fails the floor band in part",
            caveats="20-80 % keeps 10 % of housekeeping, 8 % of core CpGs", run_id="R80",
            file_path="data/output/floor_check/gaps_by_band.csv"),
        rec("C_floor_cortex", "Cortex shield off the 0 % floor",
            "Cortex gaps restricted to CpGs with young level 10-90 % and 20-80 %",
            "Cortex keeps the gap's size off the floor, but intervals reach zero at 20-80 %.",
            system="human prefrontal cortex (Jaffe)", data_source="450k deposited",
            measure="matched gap, SD, donor bootstrap", comparison="all levels -> 10-90 % -> 20-80 %",
            effect="housekeeping dispersion -0.06944484317037253 -> -0.08572842941687225 (-0.16990657878289395, "
                   "0.0065493852761182286) -> -0.0834133169200635 (-0.1861971358493071, 0.025409462351531333); core "
                   "dispersion -0.07801943215002664 -> -0.09571261953008513 (-0.19252299721534138, -0.010722735970097678) "
                   "-> -0.05673959047993082; relative entropy housekeeping -0.05557725811117215 -> -0.06575996780472251 -> "
                   "-0.047724478402954566 (-0.11100462178476952, 0.053792505866398214)",
            direction_meaning=GAP, result_kind="mixed", n="213 donors", axis="level",
            mitotic_context="post-mitotic", robustness="size survives floor band; interval reaches 0",
            caveats="20-80 % keeps 17 % and 13 % of CpGs", run_id="R80",
            file_path="data/output/floor_check/gaps_by_band.csv"),
        rec("C_species_hotspots", "Mammal drift hotspots barely shared",
            "Sharing of top-5 % age-drift CpGs across 139 species-tissue groups against a level-shuffled null",
            "Hotspots are barely shared across mammals; the small shared tail is Polycomb developmental islands.",
            system="139 species-tissue groups, 65 species", data_source="GSE223748 mammalian array, 27,889 CpGs",
            measure="observed / null CpGs hot in >= 10 groups; mean pairwise slope rank correlation",
            comparison="observed against labels shuffled within young-level deciles (rerun on audit fixes)",
            effect="relative entropy >= 10 groups 6965 vs 6715.755 (1.0371134742110157), dispersion 6388 vs 5190.005 "
                   "(1.230827330609508); hot in >= 69 groups 2 CpGs (relative entropy), 0 (dispersion); slope correlation "
                   "0.058 and 0.028; same tissue 0.12, same order 0.07",
            direction_meaning="ratio above 1 = more shared than chance", result_kind="descriptive",
            n="139 groups", axis="species", mitotic_context="mixed",
            caveats="most-shared CpGs: Tlx3, Hoxa11, Lhfpl4, Celf6, Runx1, Prdm13 islands, low-methylated when young",
            run_id="R79", file_path="data/output/species_hotspots/universality.csv"),
        rec("C_imprinted_blood_cortex", "Imprinted loci as a noise floor",
            "Imprinted half-methylated CpGs against random level-matched CpGs, blood and cortex",
            "Imprinted half-methylated loci drift much less than matched CpGs in Hannum blood, about zero in cortex.",
            system="human blood (Hannum, Lunnon), cortex (Jaffe, Lunnon)", data_source="450k deposited; geneimprint 131 genes",
            measure="matched gap on relative entropy, SD, donor bootstrap", comparison="imprinted against 60,000 random CpGs (island x 20 level bins)",
            effect="Hannum blood -0.5127468056343082 (-0.7064004684657559, -0.391170501751741); "
                   "Jaffe cortex -0.029796532886855867 (-0.16600951976782574, 0.08789862097215233); Lunnon blood women "
                   "-0.0843962176154215 (-0.2531558727080626, 0.17486407355905353), men -0.20151084008660303 "
                   "(-0.4405714384120464, -0.015324909879968419); X islands at one half in women: Lunnon blood "
                   "-0.2933745500128498, rerun -0.29 (-0.55, -0.13); Jaffe cortex -0.03 (-0.16, 0.07); Lunnon frontal "
                   "cortex +0.10 (-0.43, 0.32); housekeeping same runs Hannum -0.15, Jaffe -0.05",
            direction_meaning=GAP, result_kind="mixed", n="656 Hannum, 213 Jaffe, 52/28 Lunnon blood", axis="tissue",
            mitotic_context="mixed", robustness="holds on audit-fixed rerun",
            caveats="Lunnon blood intervals wider; first run Lunnon men -0.20 (-0.26, -0.01), women -0.08 (-0.19, 0.11)",
            run_id="R77", file_path="data/output/allelic_controls/gaps.csv"),
        rec("C_sex_human", "Drift and shield by sex, human tissues",
            "Women minus men in background drift rate and housekeeping gap across nine tissues",
            "No sex difference in background drift or the relative-entropy shield; on dispersion the shield is weaker "
            "in women in Jaffe cortex and GTEx colon.",
            system="human blood, cortex, Lunnon five tissues, GTEx colon and lung", data_source="450k/EPIC deposited",
            measure="women - men difference in housekeeping gap, SD, donor bootstrap",
            comparison="women against men (audit-fixed rerun)",
            effect="relative entropy -0.09 to +0.06, every interval across 0 (e.g. Hannum 0.03727291366707257 "
                   "(-0.06435417277253204, 0.13862967028239576)); dispersion Jaffe 0.07872104731127383 "
                   "(0.01028651820324327, 0.14596448511391746), GTEx colon 0.1350785810633026 (0.005586801099247363, "
                   "0.29812807244602635); background drift p_boot 0.14-1.0",
            direction_meaning="above zero = weaker shield in women", result_kind="mixed",
            n="nine tissues, >= 20 donors per sex", axis="sex", mitotic_context="mixed",
            run_id="R78", file_path="data/output/sex_drift/women_minus_men.csv"),
    ],
}
