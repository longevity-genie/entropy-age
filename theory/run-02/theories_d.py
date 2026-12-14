"""Run 02, query (d): the shield, as before.

Induced bottom-up from the records (records_A-G.py); shapes in theory_shapes.py."""

from theory_shapes import ev, existing, law, nlaw, theory  # noqa: F401

QUERY = (
    "Why do essential and housekeeping promoters drift less with age than CpGs of the same island status and starting "
    "level (the shield), where does this hold and where does it fail, and what changes it?"
)

ACCURACY = [
    # ------------------------------------------------------------------
    {
        "theory_name": "The shield is a fixed fraction of the local drift",
        "theory_name_plain_language": "Essential promoters always drift a set fraction less than their look-alikes: no drift, no shield",
        "theory_description": (
            "Across systems the size of the gap follows the amount of drift the look-alikes undergo, and the ratio of the two "
            "is roughly constant: where look-alikes do not drift (arrested, confluent or damage-senescent cultures, twelve weeks "
            "of adult mouse blood, trained muscle) there is no gap to measure; where they drift fast (replicative senescence, "
            "telomerase lines, renewing mouse tissues, blood) the gap is large; and the share does not change with doublings, "
            "with division rate or with species lifespan, while the look-alike rate itself changes many-fold. The gap is therefore "
            "best read as a ratio property of promoters, not as an amount that accrues on its own clock. Induced from the arrest, "
            "senescence, passage, division-rate and species records."),
        "query_id": "d", "objective": "accuracy",
        "theory_statements": [
            law("No drift, no shield",
                "Where look-alike promoter CpGs show no age- or time-related drift, essential and housekeeping promoters show no gap either; a gap is never seen without background drift.",
                "When nothing drifts, there is nothing to be shielded from.",
                "Cultured human fibroblasts and stromal cells under confluence, mitomycin C, X-ray or RAS arrest; short adult mouse series; human muscle under training.",
                [ev("Six months confluent: no promoter drift in two clean donors and every gap within +/-0.02 SD.", "B_arrest_timecourse_drift", "B_arrest_timecourse_shield", "A_confluent_donor1"),
                 ev("X-ray and RAS arrest and doxorubicin: no drift after noise subtraction, F2 undefined; replicative senescence drifts (0.0141) and carries F2 -0.58.", "B_senescence_arrested", "A_sen_sqdrift", "B_senescence_replicative"),
                 ev("Mitomycin-C arrest removes the essentiality effect on drift (-0.006 against +0.029 dividing).", "A_ess_arrest"),
                 ev("CR mouse controls show no drift over 12 weeks and no F change; exercise moves promoter methylation little beyond noise.", "D_r56_cr_second_series", "A_exercise_b2")],
                conflict=[ev("Contact-inhibited Sturm arms keep 29 % of their dividing sisters' drift per day and part of the essentiality effect, while Endicott's confluent arms show none: arrest is not uniformly drift-free.", "A_arms_contact", "A_ess_arrest")],
                unaccounted=[ev("The |coefficient| gap is negative in damage arms with no drift; read by the source as lower array noise at these promoters.", "A_sen_abscoef")],
                special=["Measures that include array noise (|coefficient|, uncorrected B) show a spurious gap without drift."]),
            law("Constant share under changing drift rate",
                "The gap per unit of look-alike drift is invariant to the rate at which drift accrues: it does not grow with doublings, with division rate, or with species lifespan, while the look-alike rate varies several-fold.",
                "The shield is a percentage, not an amount: faster drifting systems have a bigger shield in absolute terms but the same share.",
                "Passaged human cultures (Sturm, Endicott, BJ, astrocytes), 19 Sturm agents, 139 species-tissue groups of 65 mammals.",
                [ev("Housekeeping gap per 10 doublings changes by +0.0014 per doubling of the division rate on a gap of -0.0060, while look-alike drift per day scales with rate (elasticity 1.00).", "A_arms_gap_rate", "A_arms_elasticity"),
                 ev("Share does not grow with doublings: Sturm change -0.025 (-0.082 to +0.033), Endicott primary lines change -0.139 (-0.334 to +0.056).", "C_culture_sturm_rebuilt", "D_csv_passage_gse197512", "D_ext_sturm_passage"),
                 ev("Essentiality effect beyond expression does not grow with doublings (late minus early -0.002).", "A_ess_culture"),
                 ev("Look-alike drift falls steeply with lifespan (log rate -1.42) but the housekeeping gap is not tuned to lifespan, with chip held (86 % negative) and off the floor (lifespan lean disappears).", "D_r22_lookalike_lifespan", "B_species_chip", "D_r59_species_floor"),
                 ev("Replicative senescence F2 -0.58, negative on 12 of 12 chips; senescence share housekeeping -0.39 with leave-one-donor-out -0.36 to -0.46.", "B_senescence_replicative", "A_sen_share"),
                 ev("Noise rises from early life in 84 % of species-tissue groups with no switch at maturity; housekeeping CpGs gain it at about half the rate (median 0.14 against 0.28).", "D_r45_drift_onset")],
                conflict=[ev("Culture epialleles: the discordant-read gap grows from passage 5 to 8 in both lines (-0.056 to -0.116 neonatal, -0.115 to -0.178 old), more than a constant share predicts unless drift accelerates.", "A_epi_pdr"),
                          ev("BXD liver: F grows -0.25 per 10 months (halved by components); within-person SATSA F falls with age while B is flat.", "C_bxd_aging", "D_r52_satsa_within_person")],
                kind="mixed"),
            law("Gap scales with look-alike drift across systems",
                "Between systems, the absolute gap is larger where look-alikes drift faster: telomerase and replicative cultures over mortal or arrested ones, blood over cortex, renewing mouse tissues over brain and heart.",
                "Fast-drifting tissues and cultures show big shields, slow ones small shields.",
                "Comparisons within one cohort or processing; human and mouse tissues, human cultures.",
                [ev("hTERT BJ -0.136 per doubling against mortal BJ on the same chips -0.026; hTERT astrocytes -0.083; passaged astrocytes -0.102.", "B_bj_htert", "B_bj_mortal_same_chips", "A_astro_htert", "B_astrocyte_passage"),
                 ev("P falls with age about five times faster in blood than cortex; blood F below brain F in 86-91 % of donors; blood minus brain -0.08 to -0.105 under joint normalisation.", "D_ext_per_person", "B_lunnon_joint_blood_brain", "D_csv_blood_brain_kl"),
                 ev("Mouse colon -0.189 against hippocampus -0.078 in one cohort; within chips lung -0.49, spleen -0.45, liver -0.35 against brain and heart near zero; RRBS liver and lung larger than cortex and heart.", "B_mouse_colon_vs_hippocampus", "B_mouse_tissues_chip_consortium", "D_r63_meer_rrbs"),
                 ev("Within a tissue too: background drift rises with late replication timing in blood and colon (+0.049 to +0.109) and not in cortex (+0.001), housekeeping drift barely does, so the housekeeping-minus-background timing slope is below zero in renewing tissue (Hannum -0.044, colon -0.093) and null in cortex.", "A_timing_bg", "A_timing_hk", "A_timing_interaction"),
                 ev("GTEx: blood -0.27, colon -0.20, lung, kidney, prostate strongly shielded; breast, ovary, testis, muscle weak; healthy lung -0.253, colon mucosa -0.132.", "D_ext_gtex_tissues", "A_lung_healthy", "B_colon_mucosa_adjacent")],
                conflict=[ev("Huang mouse renewing-minus-post-mitotic -0.19 goes to +0.02 within chip; buccal minus PBMC loses its interval with chip held.", "C_mouse_turnover_chip", "B_cross_tissue_pairs"),
                          ev("At the molecule level the gap is equal in post-mitotic and renewing sorted cell types (-0.090 each), and NeuN+ and oligodendrocyte nuclei do not differ.", "A_rec_classes", "A_wgbs_neun_olig")],
                unaccounted=[ev("Tissues with blood-like turnover but no gap: mouse field liver, myometrium, one healthy breast series, kidney unresolved; human marrow and lymph node reversed within donor noise.", "A_mouse_liver_field", "B_myometrium_current", "A_breast_cancer_free", "A_kidney", "D_r54_marrow_anomaly"),
                             ev("CD4+ T cells drift but carry almost no relative-entropy gap (-0.015).", "B_mesa_tcells")],
                kind="mixed"),
        ],
        "new_predictions_likely": [
            "[Data in hand] Across the 56 array series and 139 species-tissue groups, the gap regressed on the look-alike drift rate passes near the origin, and the ratio gap/rate has no residual dependence on tissue turnover class.",
            "[Data in hand] In Sturm's contact-inhibited arms, the housekeeping gap per unit of their own (smaller) look-alike drift equals that of the dividing sisters.",
        ],
        "new_predictions_unknown": [
            "Whether the ratio is the same constant in human, mouse and culture, or each system has its own share (F2 -0.58 in senescence against about -0.2 to -0.4 elsewhere).",
        ],
        "negative_experiments": [
            "SHARPEST TEST (data on disk: species_shield per-group look-alike rates and gaps, the series_* tables, culture_arms): fit gap = k x look-alike rate + c across groups within each platform. The theory is refuted if c differs clearly from zero (a gap without drift, or drift without gap at scale), or if k varies with lifespan, turnover class or division rate once the rate is in the model.",
        ],
        "special_cases": ["CD4+ T cells, myometrium, field mouse liver and testis-like tissues are the standing exceptions: drift present, gap absent."],
        "existing_theory": existing("somewhat-related-to-existing",
                                    ["Run 01, replication-coupled restoration [run 01's replication-coupled restoration theory says drift and shield accrue per division; this theory says the shield is a fixed share of whatever drift there is, per division or per day]",
                                     "Run 01, per-person shield as proliferative history [shares the ratio reading, applied there to people only]"],
                                    "Run 01 used the absence of drift in arrest and the constant share over doublings as support for run 01's replication-coupled restoration theory.",
                                    "A single ratio law across culture, tissue and species, independent of what drives drift; the lifespan invariance and the division-rate invariance are read as the same fact."),
    },
    # ------------------------------------------------------------------
    {
        "theory_name": "The shield belongs to CpGs unmethylated in every lineage",
        "theory_name_plain_language": "What protects a promoter is being unmethylated in all cell types, not being highly used in this one",
        "theory_description": (
            "The records place the shield on CpGs that are kept at a low resting level in all lineages, and the drift on CpGs "
            "whose methylation differs between cell types, between developmental states (Polycomb, bivalent) or between "
            "tissues. Matching on between-cell-type variability removes 65-77 % of the gap equally in bulk and in sorted "
            "monocytes, so it is not mixing of cells; genes highly expressed in only one tissue are not shielded even there; "
            "and the shield is a lower resting level held by faster loss. Expression level within a cell type explains much "
            "of the gap there because broadly expressed genes are the ones unmethylated everywhere. Induced from the "
            "cell-type-variability, Wreath class, own-tissue, Polycomb-pool, hotspot, gain-loss and floor records."),
        "query_id": "d", "objective": "accuracy",
        "theory_statements": [
            law("Lineage variability, not mixture, carries the gap",
                "Matching look-alikes also on a CpG's methylation variability across sorted cell types removes most of the essential gap, by about the same share in bulk tissue and in a single sorted cell type.",
                "Look-alikes that vary between cell types drift; take that away and most of the shield goes, even in pure cells.",
                "Human blood, cortex and sorted CD14+ monocytes (450k/EPIC), with variability from 33 sorted cell types.",
                [ev("Cell-type variability removes 65 % (Hannum), 69 % (Jaffe), 77 % (monocytes); bulk minus monocytes share -0.12 (Hannum) and null (Jaffe).", "A_ctv_share", "A_ctv_bulk_vs_mono"),
                 ev("Inside consistently hypomethylated promoters (Wreath C41) the gap is small (-0.034 blood); inside variably hypomethylated ones (C17) large (-0.232); about a quarter of the gap goes with the class.", "A_wreath_inside", "A_wreath_class"),
                 ev("Holding 11 estimated cell fractions leaves the blood relative-entropy gap unchanged (-0.152 to -0.152).", "D_r70_cell_fractions_hannum"),
                 ev("Imprinted half-methylated loci, held alike across lineages, drift far less than matched CpGs in blood (-0.513).", "C_imprinted_blood_cortex")],
                conflict=[ev("The C41 class taken as a set drifts less than matched CpGs (blood -0.204), so consistent hypomethylation itself is shielded, not only the absence of variability among look-alikes.", "A_wreath_c41_set")],
                kind="mixed"),
            law("Breadth beats level",
                "A gene highly expressed in one tissue is not shielded in that tissue; within a cell type, the drift of promoters outside the gene sets falls with expression, but across tissues a CpG's drift does not follow its gene's expression in that tissue.",
                "Being expressed everywhere matters; being expressed a lot here does not.",
                "GTEx lung, colon, ovary and prostate with same-donor RNA; MESA monocytes; Sturm fibroblasts; epidermis.",
                [ev("Tissue-specific genes: own-tissue gap +0.111, elsewhere +0.102 (more drift), own minus elsewhere +0.009; less shielded than housekeeping in their own tissue (+0.212).", "A_own_tissue_specific", "A_own_vs_hk"),
                 ev("Within-CpG gradient across the four tissues +0.004 per log2 unit (null), while housekeeping stays negative in all four.", "A_own_tissue_gradient", "A_own_tissue_hk"),
                 ev("Across people, per-gene methylation-expression correlation is about zero (monocytes r -0.0068, epidermis -0.003), and spread coupling is tiny.", "B_mesa_monocytes_gradient", "B_epidermis_gradient", "D_r43_meth_expr_spread")],
                conflict=[ev("Within one cell type expression removes 71-82 % of the gap and grades drift from +0.07 to -0.20 (monocytes), +0.106 to -0.100 (fibroblasts), +0.17 to -0.14 (epidermis); breadth was not separated from level there.", "B_mesa_monocytes", "B_sturm_expression", "B_epidermis_expression", "B_sturm_gradient"),
                          ev("In cortex the real gap is 4-7x what expression-matched placebo sets give; in blood placebos give most of it.", "C_placebo_expr_cortex", "C_placebo_expr_blood")],
                unaccounted=[ev("CD4+ T cells: no gap and no expression gradient on relative entropy, yet an in-silico lineage split put the largest essential deficit in T cells (-0.103).", "B_mesa_tcells", "D_r49_lineage_shield")]),
            law("Lower resting level held by faster loss",
                "Essential island promoters gain methylation no faster than look-alikes and lose it faster, so they rest lower; in blood the gap sits mostly at the 0 % floor and vanishes at 20-80 %, while in cortex it keeps its size off the floor.",
                "Shielded promoters are pulled back toward zero faster, so they sit lower and move less.",
                "Human blood (Hannum) and cortex (Jaffe), per-CpG gain and loss fits, level strata.",
                [ev("Gain no faster (blood core -0.0012) and loss faster (blood core +0.0025, cortex +0.0054); per-CpG resting level lower (blood housekeeping -0.33), still below zero with chromatin held (-0.06).", "D_r67_gain_loss_rates", "C_per_cpg_equilibrium"),
                 ev("Faster loss holds inside active-TSS chromatin in both tissues.", "C_active_tss_loss", "B_blood_rates_hotspots_e030"),
                 ev("Blood: at 20-80 % the relative-entropy gap vanishes; cortex keeps its size off the floor, intervals reaching zero.", "C_floor_blood", "C_floor_cortex")],
                conflict=[ev("Per-CpG faster loss in blood is carried by chromatin state; in cortex no faster loss per CpG.", "C_per_cpg_loss")],
                kind="mixed"),
        ],
        "new_predictions_likely": [
            "[Data in hand] Within MESA monocytes, at a fixed monocyte expression decile, genes unmethylated in all 33 atlas cell types drift less than genes unmethylated in monocytes but methylated in other lineages.",
            "[Data in hand] Imprinted and X-linked half-methylated loci, which are constitutive across lineages, are shielded in blood (-0.51 seen) wherever the floor does not apply.",
        ],
        "new_predictions_unknown": [
            "Whether the cortex remainder after own-tissue chromatin reflects neural lineages' own variability not captured by a blood-heavy atlas.",
        ],
        "negative_experiments": [
            "SHARPEST TEST (MESA monocytes with same-sample RNA, mesa_expression strata; Loyfer GSE186458 window summaries, celltype_variability): within each monocyte expression decile, split promoter CpGs by between-cell-type variability. The theory is refuted if variability adds nothing at fixed monocyte expression, or if tissue-specific monocyte genes (expressed high in monocytes, methylated elsewhere) are as shielded as housekeeping genes of the same decile.",
        ],
        "special_cases": ["CD4+ T cells, where the housekeeping set sits nearly all at the floor, show neither gap nor gradient."],
        "existing_theory": existing("somewhat-related-to-existing",
                                    ["Run 01, activity-coupled maintenance [run 01's activity-coupled maintenance theory ties protection to expression level in the cell; this theory ties it to breadth across lineages and is supported by the R208 own-tissue null run 01's activity-coupled maintenance theory predicted otherwise]",
                                     "Run 01, Polycomb programme mirror [shares the hotspot evidence; this theory does not need look-alikes to carry a directed programme]",
                                     "Run 01, removal-dominated kinetics [shares the gain/loss law]",
                                     "Run 01, technical and compositional artefacts [this theory is not about mixtures: the variability share is the same in sorted monocytes]"],
                                    "Run 01 had activity, Polycomb and removal kinetics as separate theories and composition as a deflation.",
                                    "Unifies them under one per-CpG property (constitutive hypomethylation across lineages) that holds in pure cells and explains the R208 own-tissue null."),
    },
    # ------------------------------------------------------------------
    {
        "theory_name": "The essential promoters do not move; the look-alikes do",
        "theory_name_plain_language": "When people, genotypes or treatments differ in their shield, it is the background that changed",
        "theory_description": (
            "In every comparison where the per-person shield share F changes (genotypes, syndromes, treatments, disease, "
            "mitotic history, mortality), the change is carried by look-alike drift B, and the essential promoters' own "
            "deviation A changes little; so differences in F are differences in the denominator. The one perturbation that "
            "moves A itself is Tet3 loss, which raises methylation at essential promoters. Induced from the genotype, "
            "syndrome, chemotherapy, fibrosis, mitotic-clock and death records."),
        "query_id": "d", "objective": "accuracy",
        "theory_statements": [
            law("F moves with B",
                "A perturbation or condition that raises look-alike drift B makes F more negative, with A unchanged or nearly so; the larger the rise in B, the larger the change in F.",
                "More background noise makes the essential promoters look better shielded, without them changing.",
                "Mouse Dnmt3a gain of function, Tet1 loss; human writer syndromes, alkylating chemotherapy, IPF lung, people the mitotic clock calls further divided.",
                [ev("Dnmt3a W326R: B +0.065 to +0.093, F -0.54 to -0.68 in three tissues.", "C_dnmt3a_w326r"),
                 ev("Tet1 KO and catalytic-dead: B +0.03, F -0.12 to -0.17; on shared genes -0.19.", "C_tet1_ko", "B_tet_shared_genes"),
                 ev("Sotos, NSD1, Weaver: B +0.012 to +0.019, F -0.05 to -0.08; unchanged with conversion index held; Kabuki and CHARGE near zero.", "C_syndrome_drift_shield", "B_syndromes_gct_held"),
                 ev("Alkylating agents raise B (+0.15) and lower F (-0.16); IPF raises B (+0.017) and strengthens F (-0.18).", "D_r60_score_confounders", "A_ipf_person"),
                 ev("epiTOC2 rises with B (+0.55, +0.32); A alone barely moves (+0.16, -0.10); epiTOC2-F link -0.47 to -0.70 survives cell fractions.", "A_split_epitoc2", "A_epitoc2_F")],
                unaccounted=[ev("In IPF the cohort age-slope gap is weaker (-0.08 against -0.25 in controls, difference +0.17, -0.01 to +0.35) while the per-person F is stronger: the two scales disagree.", "A_ipf_gap", "A_ipf_person")],
                conflict=[ev("Transient OSKM raises B a lot (+0.045) with F unchanged (-0.016, p 0.25): A rose with B there.", "D_r65_gill_reprogramming"),
                          ev("Stem-cell transplant makes F more negative for non-essential genes as much as for essential ones.", "D_r57_hsct_bottleneck")],
                kind="mixed"),
            law("Outcomes ride on B, not on A",
                "Where the per-person measures relate to an outcome, the association is carried by B; A adds nothing at a given B.",
                "Only the background drift tells anything about death; the shielded promoters themselves do not.",
                "SJLIFE childhood-cancer survivors (death), EPIC-Italy (cancer), MESA (plaque).",
                [ev("A and B together, cells and mean beta held: B 1.33 (1.11-1.60), A 0.91 (0.75-1.10); B alone 1.16-1.19.", "A_split_death", "A_b_death_alone"),
                 ev("Beside DunedinPACE B is null unadjusted (1.08) and 1.16 with cell fractions held.", "A_b_death_cells", "A_joint_b_dunedin")],
                conflict=[ev("Deposited SJLIFE betas gave F and S their own protective associations (F 0.76, S 0.71).", "D_r48_sjlife_deaths")],
                kind="mixed"),
            law("The exception: losing local demethylation moves A",
                "Only loss of TET3 raises methylation at essential promoters themselves (S up) and weakens F; loss of TET1 does the opposite.",
                "Take away the eraser that works at these promoters and they start to drift too.",
                "Mouse cortex and striatum, Tet3 heterozygotes and Tet1 mutants on the mouse array.",
                [ev("Tet3+/-: housekeeping F +0.17 (cortex), +0.25 (striatum); S gain survives compression adjustment.", "D_r15_r16_r36_tet3", "B_tet_shared_genes"),
                 ev("Tet1 mutants: S -0.015 to -0.020 and F more negative.", "C_tet1_ko")]),
        ],
        "new_predictions_likely": [
            "[Data in hand] In SJLIFE, alkylating-agent exposure moves B and leaves A unchanged at a given B.",
            "[Data in hand] In the writer-syndrome series, A (set deviation) of carriers equals controls' while B differs.",
        ],
        "new_predictions_unknown": [
            "Whether A has any between-person variance beyond array noise at all.",
        ],
        "negative_experiments": [
            "SHARPEST TEST (SJLIFE rebuilt arrays with the 62 same-day replicate arrays used by within_person_split; per_person tables): estimate the between-person reliability of A at a given B from the replicate pairs. The theory is refuted if A carries reliable person-level variance beyond B that associates with treatment, epiTOC2 or death; it stands if A's residual is no more reliable than array noise.",
        ],
        "special_cases": ["Tet3 loss (and possibly OSKM) is where the essential promoters themselves move."],
        "existing_theory": existing("closely-related-to-existing",
                                    ["Run 01, per-person shield as proliferative history [same ratio reading, there limited to people and clocks]",
                                     "Run 01, removal-dominated kinetics [uses Tet3 as its key evidence]"],
                                    "Run 01, per-person shield as proliferative history , and test 1 (R199) showed death goes with B.",
                                    "Extends the ratio reading from people to genotypes, syndromes and disease, and names Tet3 as the one measured case that moves A."),
    },
    # ------------------------------------------------------------------
    {
        "theory_name": "Within-sample gaps are robust; between-group contrasts are not",
        "theory_name_plain_language": "Comparing gene sets inside one sample holds up; comparing tissues, arms or groups often falls apart once chips and processing are handled",
        "theory_description": (
            "A methodological regularity in the records: the essential-versus-look-alike gap within a sample survives every "
            "processing check (rebuild, probe masks, filled values, cell fractions, placebo sets, chip intercepts in culture), "
            "while contrasts between tissues, arms, interventions or diagnoses repeatedly lose significance, flip, or vanish once "
            "chip is held, the array is rebuilt or donors are resampled. Induced from the rebuild, chip, placebo and intervention "
            "records."),
        "query_id": "d", "objective": "accuracy",
        "theory_statements": [
            law("Gaps survive processing",
                "The set-versus-look-alike gap within a cohort keeps its sign and roughly its size under rebuild from raw files, metric fixes, filled-value removal, cell-fraction adjustment and chip intercepts.",
                "The basic shield does not depend on how the arrays were processed.",
                "Human blood and cortex cohorts, cultured lines, 450k/EPIC.",
                [ev("Relative-entropy fix moves headline gaps by <= 0.005 SD; dropping filled CpGs changes nothing.", "C_kl_fix", "B_complete_cpgs_main"),
                 ev("Cortex rebuilt: housekeeping -0.058 to -0.082; signs kept; two raw routes agree.", "C_cortex_rebuilt_main", "D_r61_jaffe_rebuild", "C_jaffe_pipelines", "A_jaffe_rebuild"),
                 ev("No placebo set reaches any essential gap (blood -0.143 vs +0.019).", "C_placebo_random"),
                 ev("Culture gaps unchanged with chip (astrocytes -0.102 / -0.101, hTERT BJ -0.136 / -0.138, hTERT astrocytes -0.083 / -0.084).", "B_astrocyte_passage", "B_bj_htert", "A_astro_htert")],
                conflict=[ev("In lung, ten reference-free components explain 72 % of IPF status and remove the healthy-lung gap as well.", "A_ipf_components"),
                          ev("Binary to relative entropy halves the blood gap and cuts cortex to a quarter; CD4+ T cells' gap nearly vanishes.", "D_r68_relative_entropy_audit", "D_r68_audit_cd4_mouse_species")]),
            law("Contrasts fail under chip and rebuild",
                "Differences between tissues, intervention arms, genotypes on separate chips or diagnoses often lose their interval, change size or flip when chip is held, arrays are rebuilt or composition components are added.",
                "Many tissue-vs-tissue and treatment effects were made by how arrays were laid out or processed.",
                "Mouse and human array series with tissues or arms on different chips; deposited against rebuilt betas.",
                [ev("Huang mouse turnover order -0.19 to +0.02 within chip; buccal minus PBMC loses its interval with chip.", "C_mouse_turnover_chip", "B_cross_tissue_pairs"),
                 ev("CR in mouse blood loses significance within chip and on rebuild; GHRKO liver vanishes against same-chip controls; BXD diet depends on processing.", "C_cr_blood_corrected", "B_cr_blood_mouse_recipe", "D_r13_r15_ghrko_cr_liver", "C_bxd_hfd_unresolved"),
                 ev("Endicott culture: chip explains 0.79 of leading components; its coupling ~0 on rebuild while Sturm keeps it.", "C_qc_chip_confounding", "C_culture_endicott_rebuilt"),
                 ev("Breast-cancer association lost on failed-array removal and rebuild; adjusted OR 1.76 to 1.11.", "D_r46_epic_italy_breast", "C_cancer_matched_rebuilt"),
                 ev("SJLIFE within-person shield appears only with chip removed; SATSA cross-sectional shield appears only on rebuild.", "A_wps_sjlife_raw", "A_wps_sjlife_chip", "C_satsa_idats"),
                 ev("Sorted neurons and orbitofrontal cortex: gaps or group orders change with chip.", "B_neurons_sorted_hk", "B_orbitofrontal")],
                conflict=[ev("Some contrasts survive: mouse colon vs hippocampus in a flowcell-free design, blood vs brain under joint normalisation, writer syndromes with the conversion index held.", "B_mouse_colon_vs_hippocampus", "B_lunnon_joint_blood_brain", "B_syndromes_gct_held")]),
        ],
        "new_predictions_likely": [
            "[Data in hand] Any remaining tissue contrast that rests on tissues run on different chips (e.g. GTEx turnover splits) shrinks toward zero with chip-aware resampling.",
        ],
        "new_predictions_unknown": [],
        "negative_experiments": [
            "SHARPEST TEST (Lunnon GSE59685 jointly normalised from raw intensities, tissue_contrast_lunnonjoint; per-chip layout): restrict the blood-minus-brain contrast to chips that carry both tissues of the same donor. The theory is refuted for the blood-brain difference if the contrast survives within shared chips at its full size; it is confirmed as a general caution if it shrinks to zero there.",
        ],
        "special_cases": ["Designs where groups share chips and donors (Tet mice on one array, syndromes with conversion index held) are the contrasts that held."],
        "existing_theory": existing("closely-related-to-existing",
                                    ["Run 01, technical and compositional artefacts "],
                                    "Run 01, technical and compositional artefacts ",
                                    "Separates the two kinds of claim: the within-sample gap is robust, the between-group contrasts are the fragile part, and lists which contrasts held."),
    },

]

NOVELTY = [
    theory("d", "novelty", "The shield is a resting level at zero, not a slower clock",
        "Shielded promoters do not age slower; they sit at zero and are pulled back there",
        "Commits to the level side of the level-versus-rate fork: the gap is produced by CpGs resting at or near 0 % "
        "and returned there by faster loss, so in renewing tissue it vanishes once CpGs start away from the floor. "
        "Cortex, which keeps its gap off the floor, is the boundary case the theory must explain by a different "
        "resting level (neural promoters sit higher), and the falsifier is a renewing tissue with an intermediate-level gap.",
        [nlaw("Renewing-tissue gap lives below 10 %",
              "Level dominates over rate: the gap is a property of CpGs resting at 0 %, not a slower drift at every level.",
              "In renewing human tissue on arrays, CpGs starting between 20 % and 80 % carry no gap.",
              "At 20-80 % starting methylation the relative-entropy gap of any renewing tissue is no more negative than -0.03 SD.",
              "Removing the floor will NOT leave a resolved gap in blood, colon or lung at 20-80 %.",
              "Re-run the level bands (floor_check, level_match) in Hannum, GTEx colon and lung, healthy lung GSE175458 and the colon series.",
              "A renewing tissue with a 20-80 % gap below -0.05 SD whose donor interval excludes zero.",
              "Human renewing tissues (blood, colon, lung) on 450k/EPIC; relative-entropy slope.",
              [ev("Blood: at 20-80 % relative entropy and core-essential gaps vanish (housekeeping +0.0001).", "C_floor_blood"),
               ev("Essential promoters gain no faster, lose faster and rest lower (blood housekeeping resting level -0.33).", "D_r67_gain_loss_rates", "C_per_cpg_equilibrium")],
              conflict=[ev("Mouse colon keeps -0.247 off the floor (10-90 %); human colon mucosa keeps -0.169 at 10-90 %.", "B_mouse_colon_hippo_offfloor", "B_colon_mucosa_adjacent"),
                        ev("Cortex keeps the gap's size off the floor.", "C_floor_cortex")]),
         nlaw("Faster loss, not slower gain",
              "Removal dominates over resistance to gain.",
              "Shielded promoters gain methylation no faster than look-alikes and lose it faster, which holds them at a lower resting level.",
              "Per-CpG loss rate at essential promoters at least 1.5x that of look-alikes; gain rate no higher.",
              "Essential promoters will NOT show a slower gain with an equal loss rate.",
              "Per-CpG gain and loss fits by level band and chromatin state in Hannum and Jaffe (per_cpg_interval, equilibrium_drift).",
              "Equal loss rates with a slower gain at essential promoters in either tissue.",
              "Human blood and cortex island promoters.",
              [ev("Blood loss core +0.0025 against gain -0.0012; cortex loss +0.0054, gain -0.0002.", "D_r67_gain_loss_rates"),
               ev("Faster loss holds within active-TSS chromatin in both tissues and under the neutrophil map.", "C_active_tss_loss", "B_blood_rates_hotspots_e030")],
              conflict=[ev("Per-CpG faster loss in blood goes with chromatin state; cortex shows none per CpG.", "C_per_cpg_loss")])],
        negative=["SHARPEST TEST: the 20-80 % level band in GTEx colon and lung and healthy lung GSE175458 (level_match tables, series runner). Refuted by a resolved renewing-tissue gap below -0.05 there."],
        exists=existing("closely-related-to-existing", ["Run 01, removal-dominated kinetics ", "Run 01, technical and compositional artefacts "],
                        "run 01's removal-dominated kinetics theory stated faster removal; run 01's technical and compositional artefacts theory read the floor as an artefact.",
                        "Commits that the floor IS the shield in renewing tissue (not an artefact to remove) and sets a numeric falsifier.")),
    theory("d", "novelty", "A is a constant; F is a thermometer of B",
        "The essential promoters' own deviation never varies between people; all variation in the shield share is background noise",
        "Commits to the denominator side of the numerator-versus-denominator fork for every person-level comparison "
        "measured so far, with Tet3 loss as the single licensed exception.",
        [nlaw("A carries no reliable person-level variance",
              "Denominator, not numerator.",
              "Between-person and between-arm differences in F are differences in look-alike drift B; the essential promoters' own deviation A is a constant plus array noise.",
              "A's between-person reliability at a given B is below 0.2 (array-replicate pairs).",
              "No exposure (chemotherapy, syndrome, disease, mitotic history) moves A by more than 0.1 SD at a given B, except loss of TET3.",
              "In SJLIFE, compute A and B on the 62 same-day replicate arrays and on all 4,511 first draws; regress A on B and exposures.",
              "A residual (at fixed B) with replicate reliability above 0.4 that goes with alkylating agents, epiTOC2 or death.",
              "Person-level scores in human blood cohorts and mouse genotype arms on arrays.",
              [ev("Death goes with B (1.33) and not A (0.91); epiTOC2 rises with B while A alone barely moves.", "A_split_death", "A_split_epitoc2"),
               ev("Dnmt3a, Tet1, NSD1-family and IPF change F through B.", "C_dnmt3a_w326r", "C_tet1_ko", "C_syndrome_drift_shield", "A_ipf_person")],
              conflict=[ev("Transient OSKM raises B with F unchanged; deposited SJLIFE betas gave A a protective sign at a given B.", "D_r65_gill_reprogramming", "D_r48_sjlife_deaths")])],
        negative=["SHARPEST TEST: SJLIFE replicate-array reliability of A at fixed B (within_person_split replicates, per_person). Refuted by a reliable A residual linked to exposure or death."],
        exists=existing("closely-related-to-existing", ["Run 01, per-person shield as proliferative history"], "run 01's per-person shield as proliferative history theory read F as a ratio in people.",
                        "Commits that A is constant everywhere measured, with a numeric reliability bound.")),
    theory("d", "novelty", "Breadth across lineages, not level in the cell, sets the shield",
        "A promoter unmethylated in every cell type is shielded; a highly expressed tissue-specific one is not",
        "Commits to breadth on the breadth-versus-level fork and predicts that the within-cell expression gradient "
        "disappears once breadth across 33 atlas cell types is held.",
        [nlaw("Breadth threshold",
              "Breadth dominates over level.",
              "At fixed expression in the measured cell type, only promoters unmethylated in nearly all lineages are shielded.",
              "Promoters unmethylated (<10 %) in at least 30 of 33 atlas cell types carry the gap; those unmethylated in fewer than 15 carry none (gap above -0.02).",
              "A gene expressed in the top decile of monocytes but methylated in most other lineages will NOT be shielded in monocytes.",
              "In MESA monocytes, cross the monocyte expression decile with the atlas breadth count (Loyfer windows) and refit the gap per cell.",
              "At fixed monocyte expression, breadth adds nothing, or narrow-breadth top-decile genes are shielded like housekeeping genes.",
              "Human sorted monocytes and bulk tissues with same-sample RNA; atlas of 33 sorted cell types.",
              [ev("Tissue-specific highly expressed genes are not shielded in their own tissue (+0.111) and are less shielded than housekeeping there (+0.212).", "A_own_tissue_specific", "A_own_vs_hk"),
               ev("Cell-type variability removes 65-77 % of the gap, equally in sorted monocytes.", "A_ctv_share"),
               ev("Within C41 (consistently hypomethylated) the gap is small; C17 (variable) large.", "A_wreath_inside")],
              conflict=[ev("Within one cell type expression removes 71-82 % and grades drift from +0.07 to -0.20.", "B_mesa_monocytes", "B_mesa_monocytes_gradient")])],
        negative=["SHARPEST TEST: MESA monocyte expression decile x atlas breadth (mesa_expression, celltype_variability). Refuted if breadth adds nothing at fixed expression."],
        exists=existing("somewhat-related-to-existing", ["Run 01, activity-coupled maintenance "], "run 01's activity-coupled maintenance theory tied protection to expression in the cell.",
                        "Replaces level by lineage breadth with a numeric breadth threshold.")),
]
