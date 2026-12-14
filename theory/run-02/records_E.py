"""Records of run 02, slice E: published and own clocks - validity, accelerations against drift B and shield share F, preprocessing, outcomes, interventions."""
from schema import rec

GAP = "below zero = the gene set drifts less than its matched look-alike CpGs (same island status and young level)"
RF = "r below 0 = clock acceleration higher in people with a stronger per-person shield (F more negative)"
RB = "r above 0 = clock acceleration higher in people with more look-alike drift B"
OR = "odds ratio per SD above 1 = higher value, more events"
CSV3 = "CSV values given to 3 decimals"

RECORDS = {
    "run_log": [
        rec("E_own_clocks_accuracy", "Own clocks: shielded CpGs read age as well",
            "Out-of-fold elastic-net clocks from shielded, look-alike and random CpG pools of equal size",
            "Clocks trained only on shielded promoter CpGs predict age as well as clocks from matched look-alikes or "
            "random CpGs, in blood and in cortex.",
            system="human whole blood; human cortex", data_source="Hannum GSE40279 and Jaffe GSE74193 450k, deposited",
            measure="Pearson r of out-of-fold prediction with age (2 draws)",
            comparison="shielded vs look-alike vs random pools (38,548 blood, 38,356 cortex CpGs each)",
            effect="blood r 0.884 shielded, 0.882 look-alike, 0.885 random; cortex 0.929, 0.943, 0.938 (CSV draw 0/1: "
                   "blood shielded 0.886/0.882, cortex shielded 0.934/0.924)",
            direction_meaning="higher = more accurate age prediction", result_kind="null",
            n="656 blood, 213 cortex donors", axis="clock; chromatin (protection)", mitotic_context="mixed",
            caveats="no intervals; accuracy cannot tell the pools apart", run_id="R33",
            file_path="data/output/own_clocks/accuracy.csv"),
        rec("E_own_clocks_overlap", "Own clocks: shielded clock's acceleration overlaps less",
            "Correlation of age acceleration between clocks trained on different CpG pools",
            "The shielded-CpG clock's acceleration correlates less with the other two clocks' than they do with each "
            "other: partly different people run ahead at essential promoters.",
            system="human whole blood; human cortex", data_source="Hannum, Jaffe 450k",
            measure="Pearson r between out-of-fold age accelerations",
            comparison="shielded vs look-alike / random pool clocks; look-alike vs random",
            effect="blood shielded with look-alike 0.618/0.633, with random 0.631/0.627, look-alike with random "
                   "0.792/0.803 (draws 0/1); cortex shielded 0.527-0.574, look-alike with random 0.601/0.647",
            direction_meaning="lower = accelerations less shared", result_kind="descriptive",
            n="656 blood, 213 cortex", axis="clock", mitotic_context="mixed",
            caveats="whether the shielded acceleration carries other health information untested (extension.md)",
            run_id="R33", file_path="data/output/own_clocks/acceleration_overlap.csv"),
        rec("E_split_deposited_death", "Deposited SJLIFE: B carries death beside DunedinPACE, A against it",
            "Odds of death per SD of the shield numerator A and look-alike drift B in one model, deposited SJLIFE betas",
            "On deposited betas, adjusted, B in one model with A gives OR 2.00 and A 0.58; with DunedinPACE added B "
            "stays 1.66 and A 0.63; unadjusted with DunedinPACE both are null.",
            system="human PBMC (childhood cancer survivors)", data_source="SJLIFE GSE314261 EPIC, deposited betas",
            measure="odds ratio of death per SD", comparison="A + B; A + B + DunedinPACE; adjusted vs not",
            effect="housekeeping adjusted A + B: B 1.995 (1.404-2.835), A 0.581 (0.401-0.844); A + B + DunedinPACE: B "
                   "1.658 (1.150-2.390), A 0.633 (0.431-0.931), DunedinPACE 1.619 (1.376-1.904); unadjusted A + B + "
                   "DunedinPACE: B 1.058 (0.805-1.389), A 0.948 (0.701-1.283); core-essential adjusted A + B: B 2.076 "
                   "(1.403-3.072), A 0.546 (0.365-0.816)",
            direction_meaning=OR, result_kind="mixed", n="4,177 survivors (277 deaths, 3,900 alive)",
            axis="outcome (death); clock", mitotic_context="renewing tissue",
            robustness="rebuilt arrays (shield_split_rsesame, R199) give B 1.33 with A 0.91 (records_A)",
            caveats="epiTOC2 fails coverage on deposited betas (141 of 163 CpGs, 0.83 of weight), so no epiTOC2 rows; "
                    + CSV3,
            run_id="R199", file_path="data/output/shield_split/death.csv"),
        rec("E_split_exposures", "Treatment exposures move B, not A at given B",
            "Partial correlation of childhood-cancer treatment exposures with B, and with A at given B",
            "Chest radiation and classic alkylators go with higher B, brain radiation and anthracyclines with lower B; "
            "A at given B moves little (|r| <= 0.05).",
            system="human PBMC (childhood cancer survivors)", data_source="SJLIFE GSE314261, deposited betas",
            measure="partial r (95 % CI)", comparison="exposure vs B; exposure vs A given B",
            effect="housekeeping B: chest radiation +0.060 (0.027-0.092), brain radiation -0.054 (-0.086 to -0.021), "
                   "anthracyclines -0.073 (-0.105 to -0.041), classic alkylators +0.076 (0.043-0.108); A given B: chest "
                   "-0.041 (-0.073 to -0.008), others -0.017 to +0.001 (intervals across 0); core-essential alike",
            direction_meaning="r above 0 = exposed people have higher value", result_kind="mixed", n="4,177",
            axis="exposure (treatment)", mitotic_context="renewing tissue", caveats=CSV3, run_id="R199",
            file_path="data/output/shield_split/exposures.csv"),
        rec("E_chromatin_clocks_transfer", "Chromatin-pool clocks do not transfer across tissues",
            "Elastic-net clocks trained on 4,000 CpGs from active-in-both, Polycomb-in-both or any pools, applied out of tissue",
            "No pool gives a clock that reads other tissues: out-of-tissue r falls to 0.06-0.70 and errors run to tens "
            "of years; blood-trained clocks read cortex best from Polycomb CpGs, cortex-trained read blood best from active.",
            system="human blood, cortex; Lunnon same-donor blood and 4 brain regions",
            data_source="Hannum, Jaffe, Lunnon GSE59685 450k", measure="r with age; median absolute error (years)",
            comparison="pool vs pool, train vs test tissue (5 draws)",
            effect="blood -> Jaffe cortex r 0.67 / 0.70 / 0.65, error 33 / 10 / 31 y (active / Polycomb / any); blood -> "
                   "Lunnon blood 0.45 / 0.43 / 0.50, 15 / 8 / 8 y; cortex -> Hannum blood 0.47 / 0.39 / 0.47, 35 / 86 / "
                   "77 y; cortex -> Lunnon frontal 0.42 / 0.34 / 0.38, 13 / 36 / 28 y",
            direction_meaning="higher r, lower error = better transfer", result_kind="descriptive",
            n="5 draws per pool; 656 / 213 training donors", axis="chromatin; tissue", mitotic_context="mixed",
            caveats="tissue-offset reproducibility (Polycomb SD 4-6 y) already in records_D (R5, R6)", run_id="R6",
            file_path="data/output/chromatin_clocks/accuracy.csv"),
    ],
    "changelog": [
        # ---------------- clock_atlas ----------------
        rec("E_atlas_validity", "Which clocks read age across 60 tissue groups",
            "Correlation of each biolearn clock with age in every rebuilt human series group",
            "Horvath v1/v2 track age in all 60 groups (median r 0.86 / 0.84) except retina; most other clocks are "
            "valid in few tissues, and trait clocks barely follow age.",
            system="human tissues (lung, colon, breast, brain, kidney, liver, muscle, retina, airway ...)",
            data_source="58 rebuilt series groups (SeSAMe, unmasked clock track), 450k/EPIC",
            measure="Pearson r of clock prediction with age, median over groups", comparison="clock by clock",
            effect="Horvathv1 median r 0.863 (60/60 valid; retina -0.074 and 0.033), Horvathv2 0.841, Hannum 0.761 (valid "
                   "1/54), StocH 0.619, PhenoAge 0.650, StocP 0.464, EpiTOC1 0.439, YingDamAge 0.368, DunedinPACE 0.142, "
                   "DunedinPoAm38 -0.037, Bocklandt -0.196, DNAmTL -0.454",
            direction_meaning="higher = clock follows chronological age", result_kind="descriptive",
            n="60 groups, 44 clocks", axis="clock; tissue", mitotic_context="mixed",
            caveats="medians computed from the CSV over all groups (nested 'controls' and 'every donor' rows both counted); "
                    "'valid' = clock built for the tissue; " + CSV3,
            run_id="R165, R176, R189", file_path="data/output/clock_atlas/clocks.csv"),
        rec("E_atlas_agreement", "Valid clocks agree on acceleration, except some tissues",
            "Median pairwise correlation of age accelerations between the tissue-valid clocks of each group",
            "Valid clocks (mostly Horvath v1, v2, StocH) agree on who is accelerated at median r 0.54 over 60 groups, "
            "but barely in liver, colon next to a tumour, fibrotic lung and prostate next to a tumour.",
            system="human tissues", data_source="rebuilt series, clock track",
            measure="median pairwise r of accelerations", comparison="group by group",
            effect="median over groups 0.539 (IQR 0.388-0.625); mammal40 liver 0.042, colon next to tumour GSE199057 "
                   "0.149, lung pulmonary fibrosis 0.112, TCGA prostate adjacent 0.120; highest retina no AMD 0.908; "
                   "R165 first run: 0.36-0.84 per group, liver 0.04",
            direction_meaning="higher = clocks agree on acceleration", result_kind="descriptive", n="60 groups",
            axis="clock; tissue; disease", mitotic_context="mixed", caveats="only 3 clocks in most groups",
            run_id="R165, R189", file_path="data/output/clock_atlas/agreement.csv"),
        # ---------------- clock_drift ----------------
        rec("E_drift_epitoc_F", "Mitotic epiTOC clocks track a stronger shield outside the brain",
            "Correlation of epiTOC1/2/3 acceleration with per-person shield share F in every tissue group",
            "Outside neural tissue, people whose epiTOC clocks run fast have a stronger per-person shield, in nearly "
            "every group (median r about -0.5).",
            system="human non-neural tissues (lung, colon, breast, kidney, airway, myometrium, muscle, ...)",
            data_source="rebuilt series, clock track; mitotic-clock CpGs kept out of B and F",
            measure="Pearson r of clock acceleration with housekeeping F", comparison="per group, sign counts",
            effect="R189 outside neural tissue: epiTOC1 31/31 negative (median -0.50), epiTOC2 33/34, epiTOC3 34/35; CSV "
                   "(R192, nested groups counted): epiTOC1 -0.499 (32/32), epiTOC2 -0.510 (34/35), epiTOC3 -0.438 (35/36)",
            direction_meaning=RF, result_kind="clear", n="57-58 groups, 28-29 studies", axis="clock (mitotic); tissue",
            mitotic_context="renewing tissue", robustness="per-study medians the same (R180/R181)",
            caveats="cross-sectional; controls in E_drift_controls_adjusted and E_classes_*",
            run_id="R174, R176, R179, R181, R186, R189, R192", file_path="data/output/clock_drift/correlations.csv"),
        rec("E_drift_epicmit_replitali", "epiCMIT and RepliTali also track the shield",
            "Correlation of epiCMIT and RepliTali acceleration with F outside neural tissue",
            "epiCMIT and RepliTali (PMD solo-WCGW, EPIC only) go with a stronger shield like the epiTOC clocks.",
            system="human non-neural tissues", data_source="rebuilt series; RepliTali EPIC arrays only",
            measure="Pearson r of acceleration with F", comparison="per group",
            effect="R189: epiCMIT 31/32 negative, RepliTali 14/14 (7 studies); R179 medians epiCMIT -0.46, RepliTali "
                   "-0.48; CSV (R192): epiCMIT -0.448 (31/33), RepliTali -0.406 (14/15)",
            direction_meaning=RF, result_kind="clear", n="15-33 groups", axis="clock (mitotic)",
            mitotic_context="renewing tissue", caveats="R178 had let RepliTali pass on 450k lung measuring 46 % of its "
                                                      "weight; fixed by the 90 % rule (R179)",
            run_id="R178, R179, R189, R192", file_path="data/output/clock_drift/correlations.csv"),
        rec("E_drift_hypoclock", "HypoClock runs opposite: faster with a weaker shield",
            "Correlation of HypoClock (678 PMD solo-WCGW CpGs, loses methylation with division) acceleration with F",
            "HypoClock acceleration goes with a weaker shield (positive r) in most non-neural groups, strongest in "
            "lung and prostate; it shares no CpG with the epiTOC clocks.",
            system="human non-neural tissues", data_source="rebuilt series",
            measure="Pearson r of acceleration with F", comparison="per group",
            effect="R186: positive in 23/26 (+0.31); R189: 24/27; CSV (R192) median +0.299 (24/28 positive); lung "
                   "+0.47 to +0.63, TCGA prostate adjacent +0.756; muscle Hertfordshire -0.247, breast cancer-free -0.218",
            direction_meaning="r above 0 = HypoClock faster where shield weaker (F less negative); the clock scores "
                              "division by loss, so its direction is read in its own sense",
            result_kind="clear", n="26-28 groups", axis="clock (mitotic)", mitotic_context="renewing tissue",
            caveats="in blood mostly cell mix (records_A, R201)", run_id="R179, R186, R189, R192",
            file_path="data/output/clock_drift/correlations.csv"),
        rec("E_drift_brain_neurons", "Brain near zero; sorted neurons disagree",
            "Mitotic clocks against F in brain regions and in two sorted-neuron series",
            "Mitotic clocks barely track F in brain regions; in one sorted-neuron series epiTOC clocks reverse (+0.47), "
            "in the parietal NeuN+ series they do not (-0.33).",
            system="human brain regions; sorted NeuN+ neurons", data_source="rebuilt series incl. GSE267937 parietal NeuN+",
            measure="Pearson r of acceleration with F", comparison="brain regions; neuron series vs each other",
            effect="brain regions (non-neuron) median: epiTOC1 -0.113, epiTOC2 -0.156, epiCMIT +0.048, HypoClock -0.039; "
                   "neurons every donor: EpiTOC1 +0.473, epiTOC2 +0.456, HypoClock -0.311; parietal NeuN+ every donor: "
                   "EpiTOC1 -0.328, epiTOC2 -0.376, epiCMIT -0.440, RepliTali -0.402 (changelog: epiTOC1 -0.33, controls "
                   "-0.17)",
            direction_meaning=RF, result_kind="mixed", n="brain regions 10 groups; neurons 82, parietal 84 donors",
            axis="tissue (post-mitotic); clock (mitotic)", mitotic_context="post-mitotic",
            caveats="the neuron reversal did not replicate (R186); paper text 'the two sorted-neuron series disagree'",
            run_id="R179, R186, R192", file_path="data/output/clock_drift/correlations.csv"),
        rec("E_drift_trait_clocks", "Chronological and outcome clocks track F weakly",
            "Correlation of non-mitotic clocks' acceleration with F outside neural tissue",
            "Hannum, PhenoAge, StocH and YingAdaptAge go weakly with a stronger shield (about -0.2); Horvath, StocP, "
            "DunedinPACE and YingDamAge barely; trait clocks used as controls are near zero.",
            system="human non-neural tissues", data_source="rebuilt series",
            measure="median Pearson r of acceleration with F", comparison="clock by clock",
            effect="R176: Hannum -0.15, PhenoAge -0.18, Horvath -0.02, DunedinPACE -0.08; R174: Hannum -0.21, PhenoAge "
                   "-0.17, Horvath -0.03, DunedinPACE -0.02; CSV (R192): Hannum -0.190 (32/38 negative), PhenoAge -0.207 "
                   "(39/44), StocH -0.218, YingAdaptAge -0.283, Horvathv1 -0.104, StocP -0.037, DunedinPACE -0.073, "
                   "YingDamAge -0.001, Zhang_10 +0.003; trait clocks median -0.02, |r| 0.15 (R179)",
            direction_meaning=RF, result_kind="mixed", n="15-44 groups per clock", axis="clock",
            mitotic_context="renewing tissue", caveats="CSV medians over all non-neural groups, nested ones counted",
            run_id="R174, R176, R179, R192", file_path="data/output/clock_drift/correlations.csv"),
        rec("E_drift_clocks_B", "Clock acceleration against look-alike drift B",
            "Correlation of clock acceleration with per-person look-alike drift B outside neural tissue",
            "Mitotic epiTOC clocks rise with B (median +0.23 to +0.31), HypoClock falls with it; chronological and "
            "pace clocks are near zero.",
            system="human non-neural tissues", data_source="rebuilt series",
            measure="median Pearson r of acceleration with B", comparison="clock by clock",
            effect="EpiTOC1 +0.307 (26/32 positive), epiTOC2 +0.250, epiTOC3 +0.229, epiCMIT +0.227, RepliTali +0.206, "
                   "HypoClock -0.255 (7/28 positive), PhenoAge +0.131, Hannum +0.086, Horvathv1 +0.006, DunedinPACE "
                   "+0.047, YingDamAge -0.129",
            direction_meaning=RB, result_kind="mixed", n="15-44 groups", axis="clock",
            mitotic_context="renewing tissue", caveats="medians computed from the CSV; " + CSV3, run_id="R192",
            file_path="data/output/clock_drift/correlations.csv"),
        rec("E_drift_lung450k_rebuild", "Tumour-adjacent lung clock reversal was a rebuild artefact",
            "Mitotic clocks against F in GEO tumour-adjacent lung before and after the mixed-platform rebuild fix",
            "Before the fix every clock reversed in GEO tumour-adjacent lung (epiTOC2 +0.68); rebuilt by probe name, "
            "it reads like other lung (epiTOC1 -0.64, HypoClock +0.50).",
            system="human lung next to tumour (GEO lung_450k); TCGA LUAD/LUSC adjacent",
            data_source="GSE314841 rebuilt; TCGA", measure="Pearson r of acceleration with F",
            comparison="R179 (bad bind) vs current; vs TCGA adjacent lung",
            effect="R179: +0.68 epiTOC2, -0.68 HypoClock (reversed); now lung_450k EpiTOC1 -0.643, epiTOC2 -0.659, "
                   "HypoClock +0.495; TCGA-LUAD epiTOC2 -0.626, TCGA-LUSC -0.503",
            direction_meaning=RF, result_kind="clear", n="114 arrays; TCGA 32, 42", axis="processing; disease",
            mitotic_context="renewing tissue",
            robustness="rebuild bug: chunks mixing platforms bound by position; fixed, R180/R181",
            caveats="the R179 reversal is withdrawn", run_id="R179, R180, R181, R192",
            file_path="data/output/clock_drift/correlations.csv"),
        # ---------------- clock_drift_controls ----------------
        rec("E_controls_adjusted", "Mitotic clock-F link holds after quality adjustment",
            "Mitotic clocks against F with chip, intensity, detection, level and compression held on both sides",
            "With array quality and panel level and compression held, the epiTOC links hold or grow (-0.52 to -0.53) "
            "and HypoClock's grows (+0.30); RepliTali's shrinks to -0.06.",
            system="human non-neural tissues, primary groups", data_source="rebuilt series",
            measure="median partial r, raw -> adjusted", comparison="raw vs adjusted",
            effect="primary groups: EpiTOC1 -0.478 -> -0.520 (22), epiTOC2 -0.496 -> -0.531 (23), epiTOC3 -0.418 -> "
                   "-0.522 (24), epiCMIT -0.411 -> -0.371 (22), HypoClock +0.222 -> +0.304 (19), RepliTali -0.215 -> "
                   "-0.056 (8); changelog R182: epiTOC2 -0.50 -> -0.58, HypoClock +0.31 -> +0.32",
            direction_meaning=RF, result_kind="clear", n="8-24 primary groups", axis="clock (mitotic); processing",
            mitotic_context="renewing tissue", robustness="chip held where recorded (not TCGA); cells unmeasured",
            caveats=CSV3, run_id="R182, R188", file_path="data/output/clock_drift_controls/summary.csv"),
        rec("E_controls_a_given_b", "Mitotic clocks read the numerator A at given B",
            "Partial r of mitotic clock acceleration with the shield numerator A at fixed look-alike drift B",
            "At equal look-alike drift, people with lower set drift A have faster epiTOC clocks (about -0.5).",
            system="human non-neural tissues", data_source="rebuilt series",
            measure="median partial r of acceleration with A given B", comparison="per group",
            effect="EpiTOC1 -0.521, epiTOC2 -0.502, epiTOC3 -0.471, epiCMIT -0.325, RepliTali -0.281, HypoClock +0.153; "
                   "changelog: A given B -0.52 (R182), -0.54 (Codex review 5)",
            direction_meaning="r below 0 = faster clock where set drift lower at equal B", result_kind="clear",
            n="8-24 primary groups", axis="clock (mitotic)", mitotic_context="renewing tissue", caveats=CSV3,
            run_id="R182, R188", file_path="data/output/clock_drift_controls/summary.csv"),
        rec("E_controls_placebo", "Placebo promoter sets carry nearly the same clock link",
            "Housekeeping link against 20 matched non-housekeeping promoter placebo sets per group",
            "Matched placebo promoter sets track mitotic clocks almost as strongly as housekeeping promoters; the "
            "housekeeping margin is small (about 0.02, 0.08 gene-balanced) and beyond the placebo p95 in under half the groups.",
            system="human non-neural tissues", data_source="rebuilt series",
            measure="housekeeping |r| minus placebo median |r| (margin); groups beyond placebo p95",
            comparison="housekeeping vs placebo promoter sets",
            effect="adjusted, primary groups: epiTOC2 housekeeping -0.574 vs placebo median |r| 0.555 (p95 0.581), margin "
                   "+0.019, gene-balanced +0.086, beyond p95 8/23; EpiTOC1 -0.526 vs 0.539, margin +0.016 (gb +0.082, "
                   "10/22); HypoClock +0.318 vs 0.286, margin +0.015 (gb +0.041, 2/19); changelog (Codex review 4 rerun, job 6656987): epiTOC2 -0.61 vs "
                   "placebo -0.58, beyond p95 in 5/15",
            direction_meaning="margin above 0 = housekeeping link stronger than placebo", result_kind="mixed",
            n="19-24 primary groups; 20 placebos each", axis="clock; gene set (control)",
            mitotic_context="renewing tissue",
            caveats="placebo matching coarser than look-alikes; read as a first bound (Codex review 4); " + CSV3,
            run_id="R182, R188", file_path="data/output/clock_drift_controls/summary.csv"),
        # ---------------- clock_drift_classes ----------------
        rec("E_classes_three_way", "Mitotic clocks track deviation in every CpG class",
            "Within-draw partial r of clocks with per-person deviation at housekeeping, other promoter and non-promoter CpGs",
            "epiTOC clocks correlate with per-person deviation at housekeeping promoters, other promoters and matched "
            "non-promoter CpGs alike; the link is not specific to promoters.",
            system="human non-neural tissues", data_source="rebuilt series, one background per draw",
            measure="median partial r (hk / op / np)", comparison="CpG class vs class",
            effect="EpiTOC1 -0.503 / -0.343 / -0.398; epiTOC2 -0.486 / -0.344 / -0.418; epiTOC3 -0.459 / -0.348 / -0.369; "
                   "epiCMIT -0.292 / -0.233 / -0.256; RepliTali -0.287 / -0.125 / -0.343; HypoClock +0.179 / +0.116 / "
                   "+0.084; Hannum -0.107 / -0.036 / -0.155; PhenoAge -0.134 / -0.067 / -0.038; Horvathv1 -0.025 / -0.054 "
                   "/ -0.029; DunedinPACE +0.021 / -0.016 / -0.014",
            direction_meaning="r below 0 = faster clock with less deviation at that class", result_kind="descriptive",
            n="7-24 accessions per clock", axis="clock; CpG class", mitotic_context="renewing tissue",
            caveats="first run (job 6657146) gave epiTOC2 -0.49 / -0.42 / -0.49; R188 fixes changed op", run_id="R188",
            file_path="data/output/clock_drift_classes/summary.csv"),
        rec("E_classes_hk_margin", "Housekeeping margin over other promoters is small",
            "Random-effects difference housekeeping minus other promoters, and other promoters minus non-promoters",
            "Housekeeping promoters carry a slightly stronger epiTOC link than other promoters (-0.07), and other "
            "promoters a weaker one than non-promoters (+0.05); HypoClock has no housekeeping margin.",
            system="human non-neural tissues", data_source="rebuilt series",
            measure="random-effects pooled difference in partial r (95 % CI)", comparison="hk - op; op - np",
            effect="hk - op: EpiTOC1 -0.071 (-0.115 to -0.027), epiTOC2 -0.071 (-0.113 to -0.029), epiTOC3 -0.053 "
                   "(-0.091 to -0.014), epiCMIT -0.045 (-0.084 to -0.007), RepliTali -0.038 (-0.108 to +0.033), "
                   "HypoClock +0.022 (-0.010 to +0.055), Horvathv1 +0.025 (0.005-0.045); op - np: epiTOC2 +0.050 "
                   "(0.026-0.074), Hannum +0.053 (0.018-0.089); epiTOC2 full donor resampling hk - op -0.055 (-0.098 to "
                   "-0.011), op - np +0.047 (0.023-0.070)",
            direction_meaning="hk - op below 0 = housekeeping link stronger (more negative)", result_kind="mixed",
            n="7-24 accessions", axis="clock; CpG class", mitotic_context="renewing tissue",
            robustness="Hartung-Knapp intervals; donor resampling", caveats="earlier pass: hk - op -0.019 (-0.052 to "
                                                                           "+0.013), superseded by R188",
            run_id="R188", file_path="data/output/clock_drift_classes/summary.csv"),
        # ---------------- clock_disagreement ----------------
        rec("E_disagreement_B", "Clock disagreement rises with drift B",
            "Per-person SD of z-scored age-clock accelerations against look-alike drift B",
            "People whose age clocks disagree more have more look-alike drift: strong when tissue-invalid clocks are "
            "in the panel (median r 0.46), modest with valid clocks only (0.16), weakened by array quality.",
            system="human tissues; EPIC-Italy blood; SJLIFE PBMC", data_source="rebuilt series; EPIC-Italy rebuilt",
            measure="Pearson / partial r of disagreement with B", comparison="panel variants; quality held or not",
            effect="valid panel median r 0.157 (33 groups; 82 % positive), partial with quality 0.147; with "
                   "out-of-tissue clocks 0.459 (quality 0.316); Horvath 1 and 2 only 0.137; EPIC-Italy everyone 0.466 "
                   "-> 0.279 with quality; SJLIFE 0.345; changelog: age only 0.44, quality and cells 0.28, plus mean "
                   "methylation 0.07",
            direction_meaning="r above 0 = more disagreement with more drift", result_kind="mixed",
            n="33 groups; EPIC-Italy 712; SJLIFE 4,518", axis="clock; processing (quality)",
            mitotic_context="mixed", caveats="with mean methylation held 0.07 (ad hoc, changelog)",
            run_id="none", file_path="data/output/clock_disagreement/drift_summary.csv"),
        rec("E_disagreement_risk", "Clock disagreement carries no risk",
            "Odds of breast cancer and death per SD of clock disagreement, beside mean acceleration",
            "Disagreement predicts neither later breast cancer in EPIC-Italy nor death in SJLIFE; the panel's mean "
            "acceleration does (SJLIFE 1.23, EPIC-Italy with quality 1.39).",
            system="human blood (EPIC-Italy women); PBMC (SJLIFE)", data_source="EPIC-Italy rebuilt; SJLIFE deposited",
            measure="odds ratio per SD", comparison="disagreement and mean acceleration in one model",
            effect="EPIC-Italy breast > 2 y, covariates: disagreement 0.860 (0.654-1.132), mean acceleration 1.215 "
                   "(0.912-1.620); + quality: 0.788 (0.588-1.055), mean 1.390 (1.025-1.885); exact chip 0.962 "
                   "(0.690-1.341); SJLIFE death: disagreement 0.949 (0.819-1.099), mean 1.226 (1.058-1.420); > 2 y 1.008 "
                   "(0.861-1.180), mean 1.262 (1.076-1.480)",
            direction_meaning=OR, result_kind="null", n="EPIC-Italy 109 cases, 278 controls; SJLIFE 277 deaths, 3,847",
            axis="outcome; clock", mitotic_context="renewing tissue",
            robustness="chip-centred, chip effects, matched sets, coarsened age cutoff all null",
            caveats="first pass reported OR 0.93 (0.71-1.22) and 1.00 (0.86-1.15)", run_id="none",
            file_path="data/output/clock_disagreement/risk.csv"),
        # ---------------- clock_increment ----------------
        rec("E_increment_clocks_alone", "Clocks alone and later breast cancer, EPIC-Italy",
            "Conditional logistic odds of breast cancer per SD of each of 44 clocks, same-chip-first matched sets",
            "Most clocks are unresolved for later breast cancer; epiTOC1 (2.51), YingAdaptAge (1.85) and Hannum (1.53) "
            "exceed one; PhenoAge, DunedinPACE, GrimAge do not.",
            system="human blood (EPIC-Italy women)", data_source="EPIC-Italy GSE51032 clock track (unmasked rebuild)",
            measure="odds ratio per SD (95 % bootstrap)", comparison="cases vs matched controls",
            effect="EpiTOC1 2.514 (1.414-6.024), YingAdaptAge 1.854 (1.030-3.711), Hannum 1.528 (1.043-2.424), PhenoAge "
                   "1.121 (0.815-1.593), DunedinPACE 1.177 (0.878-1.658), GrimAgeV1 1.136 (0.852-1.569), Horvathv1 "
                   "1.062 (0.804-1.499), HDLCholesterolMcCartney 0.686 (0.438-0.930); same chip only: Hannum 1.467 "
                   "(0.958-2.950)",
            direction_meaning=OR, result_kind="mixed", n="109 sets (93 same chip only)", axis="outcome; clock",
            mitotic_context="renewing tissue", caveats="exploratory except PhenoAge; " + CSV3, run_id="R167",
            file_path="data/output/clock_increment/nested_models.csv"),
        rec("E_increment_F_given_clock", "F given any clock, and B given clock, unresolved",
            "Odds per SD of B added to each clock, and F given B and clock, for later breast cancer",
            "With failed arrays out, B adds nothing to any clock (1.03-1.13) and F given B and clock sits at 0.75-0.83 "
            "with every interval across one.",
            system="human blood (EPIC-Italy women)", data_source="EPIC-Italy clock track",
            measure="odds ratio per SD", comparison="nested: clock, + B, + F given B",
            effect="F given B and clock 0.751-0.832 across 44 clocks (e.g. PhenoAge 0.779, 0.514-1.143; EpiTOC1 1.142, "
                   "0.737-1.890); B given clock 1.030-1.133 (PhenoAge 1.058, 0.738-1.631); changelog R167: F 0.77-0.83, "
                   "none resolved; R162 (before low-intensity arrays out): F 0.67-0.80, B 3.9-5.9 same chip only",
            direction_meaning=OR, result_kind="null", n="109 sets", axis="outcome; clock",
            mitotic_context="renewing tissue",
            robustness="R162 exact-chip B link traced to 127 low-intensity arrays and lost",
            run_id="R162, R167", file_path="data/output/clock_increment/nested_models.csv"),
        rec("E_increment_disagreement_B", "Disagreement-B link small in the matched panel",
            "Correlation of clock disagreement with B in EPIC-Italy women (12-clock adult-blood panel)",
            "In the residualised adult-blood panel, disagreement barely tracks B (0.07); the quick run had 0.37.",
            system="human blood (EPIC-Italy women)", data_source="EPIC-Italy clock track",
            measure="Pearson r", comparison="disagreement vs B, F, P housekeeping",
            effect="B +0.074, F -0.027, P -0.016; quick run r 0.37",
            direction_meaning="r above 0 = more disagreement with more drift", result_kind="descriptive",
            n="EPIC-Italy women", axis="clock",
            mitotic_context="renewing tissue", caveats="accelerations residualised on age, fractions, mean beta, chip",
            run_id="R167", file_path="data/output/clock_increment/disagreement_correlations.csv"),
        # ---------------- clock_preprocessing ----------------
        rec("E_preprocessing_scores", "Clocks agree across preprocessing tracks, some shift",
            "Each clock on the masked rebuild and the unmasked clock track, same arrays",
            "Clock scores correlate near-perfectly between the two rebuild tracks (median r 0.999) but some shift "
            "in level: StocP 0.84 SD, Bohlin 0.67 SD, Horvath v1 0.33 SD (3.2 y).",
            system="human tissues", data_source="46 rebuilt series, masked vs unmasked SeSAMe tracks",
            measure="r between tracks; median |mean difference| in clock SD", comparison="masked vs unmasked",
            effect="median r over clocks 0.999; lowest BodyFatMcCartney 0.923 (min 0.561), DunedinPACE 0.969 (min 0.834); "
                   "shift StocP 0.838 SD (5.3 y), Bohlin 0.673, PEDBE 0.406, Horvathv1 0.330 (3.24 y), DunedinPACE "
                   "0.214, Hannum 0.127, PhenoAge 0.095, StocH 0.003; changelog: StocP 0.87 SD, Horvathv1 0.28 SD (3.1 y)",
            direction_meaning="higher shift = preprocessing moves the clock more", result_kind="descriptive",
            n="11-46 series per clock", axis="processing; clock", mitotic_context="mixed",
            caveats="CSV after Codex review 3 rerun; changelog figures from the first run", run_id="none",
            file_path="data/output/clock_preprocessing/clocks.csv"),
        rec("E_preprocessing_coverage", "The design-flag mask removes clocks",
            "Clocks passing the 90 % weight coverage rule on one track only",
            "Every one-track-only clock passes on the unmasked track: DunedinPACE fails masked in 29 series, Hannum "
            "in 18, EpiTOC1 in 18; GrimAge on EPIC-Italy measures 80 % of weight masked, forced scores agree.",
            system="human tissues; EPIC-Italy blood; SJLIFE PBMC", data_source="rebuilt series; SJLIFE deposited",
            measure="series where a clock is scored on one track only; masked weight share",
            comparison="masked vs unmasked track",
            effect="unmasked-only: DunedinPACE 29, Hannum 18, EpiTOC1 18, DNAmTL 40, DunedinPoAm38 40; masked-only 0 for "
                   "every clock; GrimAgeV1 EPIC-Italy masked weight share 0.801, forced vs unmasked r 0.997, mean +0.47 "
                   "y; epiTOC2 on SJLIFE deposited betas 0.83 of weight (fails, R199); changelog: DunedinPACE 28, Hannum "
                   "and EpiTOC1 17",
            direction_meaning="count of series lost to masking", result_kind="descriptive",
            n="46 series; 712 EPIC-Italy arrays", axis="processing", mitotic_context="mixed",
            caveats="the mask removes 20 % of GrimAge's weight on every array (changelog)", run_id="R163, R199",
            file_path="data/output/clock_preprocessing/clocks.csv"),
        # ---------------- clock_parts ----------------
        rec("E_parts_shielded", "Shielded part of clocks tracks age less, independently",
            "Five clocks split into shielded and other CpGs: r with age and correlation of the parts' accelerations",
            "The shielded part of each clock follows age less than the rest (median 0.16-0.56 against 0.43-0.84), "
            "carries 6-17 % of the age signal, and its acceleration is nearly independent of the rest's.",
            system="human tissues", data_source="rebuilt series, 60 groups",
            measure="median r with age (shielded / other); signal share; median r between part accelerations",
            comparison="shielded vs other CpGs within clock",
            effect="Horvath 2013 0.557 / 0.839, share 0.167, acc r +0.022; Lin 0.163 / 0.647, 0.055, +0.059; StocP 0.228 "
                   "/ 0.429, 0.135, +0.078; PhenoAge 0.266 / 0.627, 0.066, -0.110; StocH 0.309 / 0.609, 0.114, +0.222; "
                   "changelog (first run): shielded 0.12-0.38, rest 0.36-0.76, 8-16 % of signal, acc r -0.14 to 0.07",
            direction_meaning="higher r = part follows age more", result_kind="descriptive",
            n="60 groups, 5 clocks", axis="clock; chromatin (protection)", mitotic_context="mixed",
            caveats="medians computed from the CSV; Horvath shielded up to 0.78 healthy lung, 0.6-0.76 brain",
            run_id="R189", file_path="data/output/clock_parts/parts.csv"),
        rec("E_parts_adjacent", "Horvath's shielded part next to tumours",
            "r with age of Horvath's shielded CpGs in tumour-adjacent vs healthy tissue",
            "Horvath's shielded part keeps its age signal next to TCGA lung tumours but loses most of it next to "
            "breast tumours.",
            system="human lung, breast, kidney (healthy vs next to a tumour)", data_source="TCGA normal-adjacent; GEO series",
            measure="r of shielded part with age", comparison="tumour-adjacent vs healthy",
            effect="lung healthy 0.779, TCGA-LUAD 0.586, TCGA-LUSC 0.728, GEO lung_450k 0.515 (R170 had 0.20 before the "
                   "rebuild fix); breast cancer-free 0.277-0.377 vs next to tumour GSE225845 0.011, TCGA-BRCA 0.115; "
                   "kidney normal 0.656 vs TCGA-KIRC 0.376; rest of clock 0.69-0.94",
            direction_meaning="lower = shielded CpGs lose age tracking", result_kind="mixed",
            n="32-344 arrays per group", axis="disease (tumour field)", mitotic_context="renewing tissue",
            caveats="changelog R172: 0.38 against 0.65 kidney", run_id="R170, R172, R189",
            file_path="data/output/clock_parts/parts.csv"),
        # ---------------- clock_composition ----------------
        rec("E_comp_epitoc_B", "epiTOC clocks rise with B in four blood cohorts",
            "Partial correlation of epiTOC2/3 with look-alike drift B, with chip, then with cell fractions",
            "epiTOC2 rises with B in every cohort (+0.31 to +0.55); cell fractions weaken it (+0.19 to +0.45) but "
            "do not remove it.",
            system="human whole blood, PBMC", data_source="Hannum deposited; EPIC-Italy, SJLIFE, SATSA rebuilt",
            measure="partial r (95 % CI)", comparison="age, sex, chip vs + 11 EpiDISH fractions",
            effect="epiTOC2: Hannum 0.408 -> 0.227, EPIC-Italy 0.312 -> 0.191, SJLIFE 0.550 -> 0.452 (0.427-0.477), "
                   "SATSA 0.347 -> 0.229 (0.122-0.330); epiTOC3: Hannum 0.413 -> 0.237, EPIC-Italy 0.294 -> 0.173, "
                   "SJLIFE 0.551 -> 0.475, SATSA 0.365 -> 0.257; epiCMIT Hannum 0.278 -> -0.001, EPIC-Italy 0.467 -> "
                   "0.433; RepliTali SJLIFE 0.399 -> 0.271",
            direction_meaning=RB, result_kind="clear", n="656; 712; 4,510; 434",
            axis="clock (mitotic); composition", mitotic_context="renewing tissue",
            robustness="squared fractions; mean beta", caveats="epiCMIT in Hannum explained by cells; " + CSV3,
            run_id="R201", file_path="data/output/clock_composition/partial.csv"),
        rec("E_comp_other_mitotic_F", "epiTOC3, epiCMIT, RepliTali with F survive cells unevenly",
            "Partial correlation of other mitotic clocks with F, chip held, without/with cell fractions",
            "epiTOC3 tracks a stronger per-person shield in all four cohorts and keeps most of it with cells held; "
            "epiCMIT in Hannum and RepliTali in SJLIFE lose most of theirs.",
            system="human whole blood, PBMC", data_source="Hannum deposited; EPIC-Italy, SJLIFE, SATSA rebuilt",
            measure="partial r (95 % CI)", comparison="age, sex, chip vs + 11 fractions",
            effect="epiTOC3: Hannum -0.45 -> -0.36, EPIC-Italy -0.66 -> -0.60, SJLIFE -0.67 -> -0.56, SATSA -0.67 -> "
                   "-0.43 (-0.51 to -0.33); epiCMIT: Hannum -0.30 -> -0.07 (-0.15 to +0.01), EPIC-Italy -0.52 -> -0.43; "
                   "RepliTali SJLIFE -0.46 -> -0.25 (-0.28 to -0.22)",
            direction_meaning=RF, result_kind="mixed", n="434-4,511", axis="clock (mitotic); composition",
            mitotic_context="renewing tissue", caveats="epiTOC2 and HypoClock already in records_A", run_id="R201",
            file_path="data/output/clock_composition/partial.csv"),
        rec("E_comp_cells_r2", "Cell fractions explain most of the mitotic clocks, less of F and B",
            "Share of variance of mitotic clocks, F and B explained by 11 EpiDISH cell fractions",
            "Cell fractions explain 59-88 % of mitotic clock variance but only 15-36 % of F and B.",
            system="human whole blood, PBMC", data_source="Hannum, EPIC-Italy, SJLIFE, SATSA",
            measure="R2 on 11 cell fractions", comparison="clock vs drift measure",
            effect="epiTOC2 Hannum 0.720, EPIC-Italy 0.593, SJLIFE 0.592, SATSA 0.660; epiCMIT 0.807, 0.832; HypoClock "
                   "0.499, 0.490; RepliTali SJLIFE 0.878; F 0.183, 0.224, 0.208, 0.357; B 0.214, 0.150, 0.202, 0.328",
            direction_meaning="higher = more explained by cell mix", result_kind="descriptive",
            n="656; 712; 4,511; 434", axis="composition; clock", mitotic_context="renewing tissue", run_id="R201",
            file_path="data/output/clock_composition/fractions_r2.csv"),
        # ---------------- clock_cpgs ----------------
        rec("E_cpgs_housekeeping_share", "Pan-tissue clocks draw on housekeeping promoters",
            "Share of each clock's CpGs in housekeeping promoters and active TSS chromatin",
            "Horvath 2013 and PhenoAge draw 22 % and 17 % of their CpGs from housekeeping promoters, against 9 % of "
            "background; epiTOC1 none, DunedinPACE 2 %.",
            system="human blood, cortex chromatin (Roadmap E062, E073)", data_source="16 biolearn clocks; 450k annotation",
            measure="share of clock CpGs", comparison="clock vs 60,000 background CpGs",
            effect="housekeeping: Horvath 0.218, PhenoAge 0.166, Lin 0.141, Cortical 0.082, StocZ 0.066, Hannum 0.058, "
                   "DamAge 0.064, DunedinPACE 0.017, epiTOC1 0.000, background 0.091; active TSS cortex Horvath 0.666, "
                   "PhenoAge 0.596, background 0.328",
            direction_meaning="higher = more of the clock in that class", result_kind="descriptive",
            n="16 clocks", axis="clock; essentiality", mitotic_context="not applicable",
            caveats="switching and offsets in records_D (R5, R6)", run_id="R5",
            file_path="data/output/clock_cpgs/composition.csv"),
        rec("E_cpgs_drift", "Clock CpGs are not the fastest-diverging, except epiTOC1",
            "Age slope of dispersion and entropy of each clock's CpGs against matched CpGs",
            "Clock CpGs' spread slopes sit near their matched CpGs for most clocks; epiTOC1's diverge fast in blood "
            "(+1.63 SD) and less in cortex; Horvath's CpGs drift less in blood but more in cortex.",
            system="human blood, cortex", data_source="Hannum, Jaffe 450k", measure="gap SD vs matched CpGs (95 % CI)",
            comparison="clock CpGs vs island-by-level matched CpGs",
            effect="dispersion blood / cortex: Horvath -0.11 / +0.13, PhenoAge +0.08 / +0.09, DunedinPACE +0.19 / -0.09, "
                   "Cortical +0.22 / +0.35, epiTOC1 +1.63 (1.49-1.76) / +0.06 (+0.99 with own blood state); entropy "
                   "blood: Horvath -0.300 (-0.437 to -0.135), epiTOC1 +2.35 (2.21-2.49), Hannum +1.40 (0.14-2.58), "
                   "DamAge +0.04; entropy cortex Horvath +0.29 (0.09-0.47), epiTOC1 +0.88",
            direction_meaning=GAP, result_kind="mixed", n="656 blood, 213 cortex; 10-1,089 CpGs per clock",
            axis="clock; tissue", mitotic_context="mixed", caveats="epiTOC1 blood dispersion already in records_D",
            run_id="R5", file_path="data/output/clock_cpgs/drift.csv"),
        # ---------------- pseudobulk_clocks ----------------
        rec("E_pseudobulk_mouse_clocks", "Mouse RRBS clocks mostly fail coverage on pseudobulk",
            "Coverage and age tracking of four mouse RRBS clocks on bulk muscle and per-mouse muscle stem cell pseudobulk",
            "Only Thompson's clock meets the 90 % weight rule (in 4 of 6 mice; bulk r 0.98, circular); Meer and "
            "Petkovich fail even in bulk muscle, Stubbs barely tracks age (r 0.24).",
            system="mouse skeletal muscle; muscle stem cells (single-cell, pooled per mouse)",
            data_source="GSE121437 scRRBS; GSE120132 bulk RRBS; pyaging 0.6.3 coefficients",
            measure="median weight share; Pearson r with age", comparison="clock by clock",
            effect="bulk: Thompson weight 0.979, r 0.979 (trained there); Stubbs 0.875, r 0.241; Meer 0.784, Petkovich "
                   "0.460 (not scored); pseudobulk Thompson valid in 4/6 mice (O8 weight 0.283)",
            direction_meaning="weight share >= 0.9 required to score", result_kind="descriptive",
            n="57 bulk samples; 6 mice", axis="processing (coverage); clock", mitotic_context="mixed",
            caveats="kept out of the paper", run_id="none", file_path="data/output/pseudobulk_clocks/meth_bulk_control.csv"),
        rec("E_pseudobulk_scage", "scAge on single stem cells: no age difference",
            "scAge predictions on single muscle stem cells, old minus young mouse means",
            "Single-cell scAge barely separates old from young mice (+0.5 months with 500 CpGs); the bulk myonuclear "
            "reference does not transfer to stem cells.",
            system="mouse muscle stem cells", data_source="GSE121437; Thompson C57BL/6J bulk reference",
            measure="old minus young mouse means, months (cell resampling interval)", comparison="old vs young mice",
            effect="top 500 CpGs +0.48 (-0.19 to +1.14); top 1000 +0.59 (0.09-1.10); top 250 +2.65 (0.80-5.31, 6 mice "
                   "with shallow O8); changelog: +0.5 months (-0.2 to +1.1)",
            direction_meaning="above 0 = old mice predicted older", result_kind="null", n="5-6 mice, 217-236 cells",
            axis="age; clock", mitotic_context="mixed (stem cells)", run_id="none",
            file_path="data/output/pseudobulk_clocks/scage_summary.csv"),
        rec("E_pseudobulk_tage_noise", "tAge acceleration vs per-mouse noise gap: no link",
            "Transcriptomic tAge on Tabula Muris Senis pseudobulk, and its per-mouse acceleration against the noise gap",
            "Whole-tissue pseudobulks read old mice 9 months older, but tAge acceleration is not linked to the "
            "per-mouse housekeeping noise gap (Spearman +0.24, interval across zero); methylation clocks likewise.",
            system="mouse tissues (TMS FACS Smart-seq2); muscle stem cells", data_source="Tabula Muris Senis; GSE121437",
            measure="old minus 3-month months; Spearman of acceleration with noise gap", comparison="across mice",
            effect="tissue valid: +9.2 months (8.1-11.6); cell types: none meet the rule (weight 0.62); acceleration vs "
                   "housekeeping gap +0.243 (-0.284 to +0.708, p 0.34), core +0.221; methylation clocks vs stem-cell "
                   "variance gap: Thompson -0.989 (4 mice, p 0.5), scAge +0.01 to +0.34 (p 0.58-1)",
            direction_meaning="Spearman above 0 = older-looking mice have the larger gap", result_kind="null",
            n="15 mice (tissue), 4-5 mice (stem cells)", axis="clock; noise", mitotic_context="mixed",
            caveats="kept out of the paper; only a direction could have been read", run_id="none",
            file_path="data/output/pseudobulk_clocks/tage_links.csv"),
        # ---------------- shield_breach ----------------
        rec("E_breach_breakpoints", "F-vs-B breakpoints in both directions",
            "Segmented fit of per-person F on B in each tissue group",
            "Breakpoints appear in 9 of 31 groups but bend both ways (weakening in breast, colon 450k, prefrontal "
            "cortex; strengthening in airway, colon mucosa); F = P/B can bend by construction.",
            system="human tissues", data_source="rebuilt series",
            measure="change in F slope at the breakpoint tau (95 % CI)", comparison="segmented vs straight line",
            effect="breast Komen +11.36 (3.69-22.84), colon GSE132804 450k +7.96 (3.97-15.84), prefrontal cortex every "
                   "donor +4.62 (2.66-6.87); airway -7.96 (-15.63 to -4.75), colon mucosa -10.39 (-19.81 to +0.06; age "
                   "held -11.45), colon next to tumour -6.90, liver AATD -5.01",
            direction_meaning="above 0 = F slope rises (shield weakens) beyond the breakpoint", result_kind="mixed",
            n="31 groups, 86-300 donors", axis="drift level (B)", mitotic_context="mixed",
            caveats="exploratory, not in the paper", run_id="none", file_path="data/output/shield_breach/threshold.csv"),
        rec("E_breach_disease_F", "F at given age differs only in Parkinson's neurons",
            "Disease minus control in F and B at given age and sex, six disease series",
            "F differs between disease and control only in Parkinson's neurons (+0.58 SD, p 0.008), losing it with "
            "chip held; pulmonary fibrosis's F gap also fades with chip; B never differs.",
            system="human airway, brain, liver, lung, neurons, retina", data_source="rebuilt series",
            measure="disease minus control in SD", comparison="age, sex held; + chip",
            effect="Parkinson's F +0.577 (p 0.008), with chip +0.431 (p 0.061); pulmonary fibrosis F -0.477 (p 0.0009), "
                   "with chip -0.256 (p 0.21); AMD F +0.31 (p 0.19); asthma, schizophrenia, AATD fibrosis |F| <= 0.28 "
                   "(p >= 0.24); B all p >= 0.15",
            direction_meaning="above 0 = weaker shield in disease", result_kind="mixed",
            n="84-487 donors per series", axis="disease", mitotic_context="mixed",
            caveats="exploratory; changelog names only Parkinson's", run_id="none",
            file_path="data/output/shield_breach/disease_scores.csv"),
        rec("E_breach_identity", "Identity-gene gaps, disease minus control, all span zero",
            "Gap of tissue identity genes' drift against matched CpGs, by disease status",
            "Tissue identity genes show no disease-control difference in drift gap in any of six series.",
            system="human airway, brain, liver, lung, neurons, retina", data_source="rebuilt series",
            measure="identity-gene gap SD, disease minus control (95 % CI)", comparison="disease vs control",
            effect="asthma +0.47 (-0.16 to +0.84), schizophrenia +0.03, AATD fibrosis -1.14 (-4.11 to +0.43), pulmonary "
                   "fibrosis +0.29 (-0.29 to +0.88), Parkinson's +0.006, AMD +1.81 (-2.49 to +3.54)",
            direction_meaning="above 0 = identity genes drift relatively more in disease", result_kind="null",
            n="3-8 identity genes, 25-53 CpGs", axis="disease; gene set (identity)", mitotic_context="mixed",
            caveats="few CpGs; very wide intervals", run_id="none", file_path="data/output/shield_breach/identity_gap.csv"),
        # ---------------- incident_cancer_rsesame ----------------
        rec("E_cancer_rebuilt_clocks", "EPIC-Italy rebuilt: Hannum and StocP for breast cancer",
            "Odds of later cancer per SD of clocks on rebuilt EPIC-Italy arrays",
            "On rebuilt arrays only Hannum (adjusted, breast > 2 y 1.49) is apart from one among adjusted clocks; StocP "
            "is high unadjusted (1.33-1.39) but not adjusted; no clock predicts any cancer or colorectal.",
            system="human blood (EPIC-Italy)", data_source="EPIC-Italy GSE51032 SeSAMe rebuild",
            measure="odds ratio per SD (95 % CI)", comparison="cases vs controls, unadjusted / adjusted",
            effect="breast > 2 y adjusted: Hannum 1.493 (1.091-2.043), Horvath 1.153 (0.889-1.497), PhenoAge 1.135 "
                   "(0.862-1.494), DunedinPACE 1.048 (0.815-1.349); StocP unadjusted 1.330 (1.050-1.685), adjusted 0.839 "
                   "(0.615-1.145); any cancer adjusted all 0.90-1.14 across 1; colorectal > 2 y DunedinPACE 1.140 "
                   "(0.925-1.405)",
            direction_meaning=OR, result_kind="mixed", n="353 cases (170 breast, 165 colorectal), 359 controls",
            axis="outcome; clock", mitotic_context="renewing tissue", caveats=CSV3, run_id="R166",
            file_path="data/output/incident_cancer_rsesame/effects.csv"),
        rec("E_cancer_rebuilt_S", "Lower signed shift S before breast cancer, rebuilt",
            "Odds of breast cancer per SD of S, F on rebuilt EPIC-Italy arrays",
            "Adjusted, a lower signed shift S at essential promoters goes with breast cancer > 2 years later (0.56-0.57); "
            "unadjusted it does not.",
            system="human blood (EPIC-Italy women)", data_source="EPIC-Italy rebuilt",
            measure="odds ratio per SD", comparison="adjusted vs unadjusted",
            effect="breast > 2 y adjusted: S core 0.564 (0.367-0.868), S housekeeping 0.574 (0.374-0.880), F core 0.802 "
                   "(0.600-1.071); unadjusted S core 1.115 (0.839-1.483); breast any lag adjusted S core 0.699 (0.487-1.003)",
            direction_meaning=OR, result_kind="mixed", n="109 breast > 2 y, 359 controls", axis="outcome",
            mitotic_context="renewing tissue", caveats="B in records_D (1.01); one cohort; sign flips with adjustment",
            run_id="R166", file_path="data/output/incident_cancer_rsesame/effects.csv"),
        # ---------------- species_phylo ----------------
        rec("E_phylo_lifespan", "Shield vs lifespan with phylogeny held",
            "Lifespan coefficient of the gap under phylogenetic GLS (Pagel lambda), all tissues and within tissues",
            "With relatedness held the housekeeping gap does not track lifespan (+0.025, p 0.40); only blood leans "
            "toward a weaker shield in long-lived species (+0.085, p 0.054).",
            system="mammals, 65 species, 139 species-tissue groups", data_source="GSE223748 mammalian array",
            measure="coefficient per log max lifespan (entropy-slope gap)", comparison="independent vs phylogenetic",
            effect="all tissues housekeeping entropy independent +0.029 (p 0.14), phylogenetic +0.026 (lambda 0.625, p "
                   "0.40); blood +0.085 (p 0.054), core +0.090 (p 0.079); skin -0.005 (p 0.90); liver +0.008 (p 0.94); "
                   "non-essential dispersion all tissues +0.043 (p 0.035)",
            direction_meaning="above 0 = longer-lived species, weaker shield", result_kind="null",
            n="139 groups; skin 36, blood 27, liver 10", axis="lifespan; species", mitotic_context="mixed",
            caveats="taxonomy gives every branch length one", run_id="none",
            file_path="data/output/species_phylo/lifespan_fits.csv"),
        rec("E_phylo_jackknife", "Blood's lifespan lean rests on human",
            "Drop-one-species jackknife of blood's lifespan coefficient",
            "Without human, blood's housekeeping lifespan coefficient falls from +0.085 (p 0.054) to +0.047 (p 0.30).",
            system="mammal blood, 27 species", data_source="GSE223748", measure="coefficient without most influential species",
            comparison="with vs without human",
            effect="housekeeping entropy +0.0845 -> +0.0472 (range over drops 0.047-0.117); core-essential, most "
                   "influential Mouse: +0.090 -> +0.117",
            direction_meaning="above 0 = weaker shield in longer-lived species", result_kind="null", n="27 species",
            axis="lifespan; species", mitotic_context="renewing tissue",
            caveats="consortium human blood shows a weak shield (-0.08 SD) unlike Hannum (-0.29)", run_id="none",
            file_path="data/output/species_phylo/lifespan_fits.csv"),
        # ---------------- SJLIFE clocks alone ----------------
        rec("E_sjlife_clocks", "Clock panel and death in SJLIFE, rebuilt",
            "Odds of death per SD of five clocks, each alone, rebuilt SJLIFE arrays",
            "On rebuilt arrays every clock predicts death, adjusted: DunedinPACE 1.61, PhenoAge 1.55, Zhang 1.38, "
            "Hannum 1.38, Horvath 1.26.",
            system="human PBMC (childhood cancer survivors)", data_source="SJLIFE GSE314261 SeSAMe rebuild",
            measure="odds ratio of death per SD", comparison="adjusted; > 2 y lag",
            effect="adjusted all deaths: DunedinPACE 1.609 (1.390-1.863), PhenoAge 1.546 (1.276-1.874), Zhang 2019 1.375 "
                   "(1.165-1.624), Hannum 1.378 (1.140-1.665), Horvath 1.258 (1.071-1.477); deposited: Zhang 1.211 "
                   "(1.040-1.409), Horvath 1.103 (0.947-1.284)",
            direction_meaning=OR, result_kind="clear", n="4,171 (277 deaths, 3,894 alive)", axis="outcome (death); clock",
            mitotic_context="renewing tissue", caveats="deposited-to-rebuilt shift of Horvath, Hannum, DunedinPACE also in "
                                                     "records_A (R194)",
            run_id="R194, R195", file_path="data/output/sjlife_deaths_rsesame/effects.csv"),
        # ---------------- interventions (mouse blood RRBS) ----------------
        rec("E_interventions_dwarf_ghrko", "Dwarf and GHRKO mice: no shield change in blood; CR moves non-essential",
            "F, B, P under Snell dwarf, GHRKO and CR in mouse blood RRBS, raw and with 5 components",
            "Snell dwarf and GHRKO change no blood drift measure; CR raises F for essential sets and lowers it for "
            "non-essential promoters in both strains.",
            system="mouse blood", data_source="GSE80672 RRBS", measure="treated minus control (F, B, P)",
            comparison="arm vs same-series controls; 0 vs 5 components",
            effect="GHRKO housekeeping F -0.003 (p 0.42), Snell dwarf +0.000 (p 0.96); non-essential F CR C57BL/6 -0.042 "
                   "(p < 0.001), B6D2F1 -0.043 (p 0.007), with 5 components -0.009 (p 0.27) and -0.042 (p 0.004); CR "
                   "C57BL/6 B with components -0.035 (p < 0.001)",
            direction_meaning="F above 0 = weaker shield in treated", result_kind="mixed",
            n="GHRKO 15 vs 11, Snell 10 vs 12, CR 20 vs 74 and 12 vs 10", axis="intervention; genotype",
            mitotic_context="renewing tissue", caveats="housekeeping CR F already in records_D (R7, R8); " + CSV3,
            run_id="R7, R8, R73", file_path="data/output/interventions/intervention_effects.csv"),
    ],
    "extension": [
        rec("E_fig4_rate_limits", "Published clocks on simulated stochastic data",
            "Horvath and PhenoAge applied to data simulated from a ground state with Em/Ed rate limits",
            "Published Horvath and PhenoAge track simulated age at r 0.82-0.98 across rate limits; accuracy (R2) "
            "depends on the limits, best near Em 97 %, Ed 5 %; Lin, Vidal-Bralo, Weidner r 0.97.",
            system="simulation (stochastic drift from a human ground state)",
            data_source="Meyer & Schumacher 2024 reimplementation; published clock coefficients",
            measure="Pearson r and R2 of clock prediction with simulated age", comparison="rate-limit grid, 2 replicates",
            effect="Horvath 0.97/0.05: r 0.931 / 0.925, R2 0.789 / 0.782; 0.99/0.01 r 0.982, R2 -0.085; 0.95/0.23 r "
                   "0.821; PhenoAge 0.97/0.05 r 0.933, R2 0.741; 0.95/0.23 r 0.826; Lin 0.969, Vidal-Bralo 0.966, "
                   "Weidner 0.972",
            direction_meaning="higher = clock reads simulated noise as age", result_kind="descriptive",
            n="73 simulated samples", axis="clock; simulation parameter", mitotic_context="not applicable",
            caveats="no intervals; CSV only, figure fig4_published_clocks", run_id="none",
            file_path="data/output/fig4_published_clocks/limit_sweep.csv"),
        rec("E_fig4_ground_state", "Ground state age decides simulated clock tracking",
            "Horvath on data simulated from ground states taken from donors aged 16, 37, 81",
            "Simulating from a young ground state the clock tracks age (r 0.93), from an 81-year-old's much less (r 0.33).",
            system="simulation", data_source="GSE41037 blood samples as ground states (GSM ids in table)",
            measure="Pearson r, median abs error (years)", comparison="ground-state donor age",
            effect="16 y r 0.928, error 20.0; 37 y r 0.907, error 29.5; 81 y r 0.325, error 37.3",
            direction_meaning="higher = better tracking", result_kind="descriptive", n="73 simulated samples each",
            axis="age (ground state)", mitotic_context="not applicable", run_id="none",
            file_path="data/output/fig4_published_clocks/ground_state_age.csv"),
    ],
    "results_tables": [],
}
