"""Run 02, query (c): interventions and disease (CR, reprogramming, knockouts, syndromes, Alzheimer's, cancer, death).

Induced bottom-up from the records (records_A-G.py); shapes in theory_shapes.py.
"""

from theory_shapes import ev, existing, law, nlaw, theory

QUERY = (
    "How do interventions (calorie restriction, growth-hormone and dwarf models, rapamycin, exenatide, exercise, diet, "
    "partial reprogramming, transplant), genetic changes of the methylation machinery and writer syndromes, and diseases "
    "(fibrosis, Alzheimer's and Parkinson's, cancer and its adjacent tissue) change drift, the shield and the clocks, and "
    "what do these measures say about later cancer and death?"
)

ACCURACY = [
    theory("c", "accuracy", "Lifespan interventions leave drift and the shield in place",
        "Calorie restriction, dwarfism, growth-hormone receptor loss, exenatide and training change neither drift nor the shield measurably",
        "Every intervention effect on blood or liver drift and shield that first looked significant was lost within chip, "
        "on rebuilt arrays or with composition components; the one intervention that moved the noise part is rapamycin.",
        [law("No robust effect of CR, GHRKO, Snell, exenatide, exercise or diet",
             "Within-chip randomisation, rebuilt arrays or composition components remove every CR, GHRKO, Snell dwarf, exenatide, exercise and high-fat-diet effect on F, B or P.",
             "Classic longevity interventions do not move promoter drift or the shield once arrays are handled properly.",
             "Mouse blood and liver arrays and RRBS; human muscle under training.",
             [ev("CR F effects lose significance within chip and on rebuild; null under the mouse recipe; C57BL/6 CR flips with components.", "C_cr_blood_corrected", "B_cr_blood_mouse_recipe", "G_cr_c57_openness", "D_r7_r8_cr_blood"),
              ev("GHRKO and Snell dwarf null in blood; GHRKO liver gone against same-chip controls.", "G_ghrko_snell_blood", "E_interventions_dwarf_ghrko", "D_r13_r15_ghrko_cr_liver"),
              ev("Exenatide reverses nothing; training moves promoter methylation little; BXD diet effect processing-dependent.", "D_r47_rapamycin_exenatide", "A_exercise_b2", "C_bxd_hfd_unresolved")],
             conflict=[ev("A second CR series made core-essential F more negative (-0.090, p_perm 0.006).", "D_r56_cr_second_series")]),
         law("Rapamycin pulls back the noise part",
             "Rapamycin reverses the noise part of ageing in 7 of 8 mouse tissues (significant in colon, adipose, hippocampus) and makes the housekeeping dispersion gap less negative.",
             "Rapamycin is the only intervention that moved noise.",
             "Mouse tissues, rapamycin and exenatide arms.",
             [ev("Noise reversal colon +0.64, adipose +1.30, hippocampus +0.51.", "D_r47_rapamycin_exenatide"),
              ev("Dispersion gap less negative in renewing (+0.100) and post-mitotic (+0.050) tissue.", "G_mouse_rapamycin_dispersion")])],
        negative=["SHARPEST TEST (interventions, intervention_split, chip-aware): refuted if rapamycin's noise reversal disappears within chip as CR's did."],
        exists=existing("new", [], "Run 01 did not treat interventions as a theory.", "Collects the intervention nulls and the rapamycin exception.")),
    theory("c", "accuracy", "Reprogramming and transplant add drift rather than remove it",
        "Resetting cells or passing them through a bottleneck raises background noise; the shield share holds",
        "Transient OSKM raises look-alike drift with F unchanged; one OSKM cycle changes nothing measurable; cyclic OSKM "
        "moves F in opposite directions in muscle and spleen; a stem-cell transplant makes F more negative for every set, "
        "non-essential included.",
        [law("OSKM raises B and leaves F",
             "Reprogrammed fibroblasts drift more at look-alikes (B +0.045) and essential promoters move less, while F does not change (-0.016, p 0.25).",
             "Reprogramming adds noise and keeps the shield's share.",
             "Human fibroblasts with transient OSKM; mouse OSKM by RRBS and arrays.",
             [ev("Gill: B +0.045, F -0.016 (0.25).", "D_r65_gill_reprogramming"),
              ev("One OSKM cycle: no B or F change; cyclic OSKM: muscle -0.107, spleen +0.17.", "D_r62_r32_oskm_mouse", "C_browder_oskm")]),
         law("Bottlenecks act on every set",
             "Donor-to-recipient transplant pairs show more negative F than recipient pairs for core-essential, housekeeping and non-essential sets alike; clonal haematopoiesis moves nothing.",
             "A transplant changes the whole methylome, not the essential promoters in particular.",
             "Human blood after HSCT; clonal haematopoiesis.",
             [ev("HSCT F -0.058, -0.039, -0.057 (non-essential included).", "D_r57_hsct_bottleneck"),
              ev("Clonal haematopoiesis (DNMT3A, TET2): |F| <= 0.031.", "C_ch_null")])],
        negative=["SHARPEST TEST (reprogramming_rsesame, Gill 2022 IDATs): refuted if look-alike B falls in reprogrammed cells against failed ones."],
        exists=existing("somewhat-related-to-existing", ["Run 01, activity-coupled maintenance (shield through reprogramming)"], "Run 01 used reprogramming as evidence for in-cell maintenance.", "Reads it as added noise with a constant share.")),
    theory("c", "accuracy", "Disease leaves the shield mostly intact; cancer and death ride on pace clocks",
        "Diseased and tumour-adjacent tissues keep a shield; risk is read by pace clocks, not by the shield",
        "Tumour-adjacent kidney and colon keep their gaps, adjacent lung a third; Alzheimer's and Braak stage give nothing, "
        "Parkinson's neurons a chip-sensitive F difference; identity genes do not differ by disease; breast-cancer "
        "associations of drift vanish on rebuild while pace clocks predict death.",
        [law("Adjacent and diseased tissues keep the gap",
             "Normal tissue next to tumours keeps a negative housekeeping gap (kidney -0.127, colon -0.076, lung -0.07 to -0.11); neurodegeneration does not change it.",
             "Disease barely touches the shield.",
             "TCGA and GEO adjacent tissues; Lunnon Braak, Parkinson's, AMD, schizophrenia series.",
             [ev("Kidney -0.127, colon -0.076 next to tumours; lung -0.088/-0.072 (TCGA) and -0.110 (GEO).", "G_tcga_kirc_adjacent", "G_tcga_coad_adjacent", "G_tcga_lung_adjacent", "B_lung_450k_current"),
              ev("Braak null; Alzheimer's nothing; identity-gene gaps all span zero; Parkinson's F +0.58 weakens with chip.", "C_braak", "D_r39_health_states", "E_breach_identity", "E_breach_disease_F")],
             conflict=[ev("Fibrotic and smoking-exposed lung shows a weaker gap (-0.075, -0.161) than never-smokers (-0.220).", "G_lung_fibrosis", "G_lung_smoking", "A_ipf_gap")]),
         law("Pace clocks, not the shield, carry risk",
             "On rebuilt arrays every clock predicts death (DunedinPACE 1.61 per SD), B adds 1.08-1.16 beside it; drift's breast-cancer association is lost on rebuild (1.01) and absent in a second series.",
             "Risk is read by pace clocks; drift adds little.",
             "SJLIFE, EPIC-Italy, a second breast series, Vitality 90+, MESA.",
             [ev("All five clocks predict death; DunedinPACE 1.61.", "E_sjlife_clocks", "A_b_death_cells"),
              ev("Breast cancer: B lead lost (1.01 rebuilt), second series 1.11; plaque tracks DunedinPACE, not F; 90+ nothing.", "D_r46_epic_italy_breast", "B_breast_replication", "D_r44_sorted_health", "D_r42_vitality90")],
             conflict=[ev("Adjusted, lower S goes with later breast cancer (0.56-0.57); epiTOC1 alone 2.51.", "E_cancer_rebuilt_S", "E_increment_clocks_alone")])],
        negative=["SHARPEST TEST (incident_cancer_rsesame): refuted if adjusted S keeps its 0.56 odds ratio with failed arrays out and chip conditioned on, i.e. if a shield measure predicts cancer independently."],
        exists=existing("new", [], "Run 01 said no theory predicts outcomes.", "Collects disease and outcome records into two laws.")),
]

NOVELTY = [
    theory("c", "novelty", "Lung exposures erode the lung's shield to a third",
        "Smoking, fibrosis and a nearby tumour all weaken the lung's shield, and only the lung's",
        "Commits to a lung-specific erosion on the erode-versus-keep fork for exposed tissue.",
        [nlaw("Exposure erosion in lung only",
              "Exposure erodes the shield in lung; tumour adjacency does not erode it in kidney or colon.",
              "Any lung exposure (smoking, fibrosis, adjacent tumour) shrinks the housekeeping gap to about a third of never-exposed lung.",
              "Exposed lung gap no more negative than -0.12, never-exposed at or below -0.20; kidney and colon adjacent within 0.05 of their healthy value.",
              "Tumour-adjacent kidney and colon will NOT show a weaker gap than healthy tissue.",
              "Compare the lung groups of GSE175458, GSE314841 and TCGA LUAD/LUSC with reference-free components held, beside TCGA KIRC and COAD against their healthy series.",
              "An exposed lung group with a gap below -0.18 with chip and components held, or kidney or colon adjacent weaker by more than 0.05.",
              "Human lung, kidney and colon series on 450k/EPIC.",
              [ev("Healthy lung -0.253; never-smokers -0.220, ever-smokers -0.161; fibrosis -0.075; adjacent -0.07 to -0.11.", "A_lung_healthy", "G_lung_smoking", "G_lung_fibrosis", "G_tcga_lung_adjacent"),
               ev("Adjacent kidney -0.127 (normal -0.10), adjacent colon -0.076.", "G_tcga_kirc_adjacent", "G_tcga_coad_adjacent", "A_kidney")],
              conflict=[ev("Ten components explain 72 % of IPF status and remove the healthy-lung gap too.", "A_ipf_components")])],
        negative=["SHARPEST TEST: lung exposure groups with components held; refuted by an exposed group below -0.18."],
        exists=existing("new", [], "Run 01 predicted a stronger shield in diseased lung under one theory.", "Commits to lung-specific erosion.")),
    theory("c", "novelty", "Rapamycin acts on noise, CR does not",
        "mTOR inhibition, not energy restriction, reaches the noise layer",
        "Commits to the mTOR side of the mTOR-versus-energy fork for the noise layer.",
        [nlaw("Only mTOR inhibition reaches noise",
              "mTOR inhibition, not energy restriction, reduces the noise part of ageing.",
              "Rapamycin reduces the noise layer in most tissues; CR and growth-hormone models do not move noise or the shield.",
              "Rapamycin noise reversal significant in at least 3 of 8 tissues within chip; CR, GHRKO and Snell effects on F and B all under |0.03|.",
              "CR will NOT reduce look-alike B in blood in any series once chip is held.",
              "Re-score the rapamycin and CR arms within chip on the same pipeline (interventions, intervention_split, cr_blood_replication).",
              "Rapamycin's noise reversal lost within chip, or CR reducing B with chip held.",
              "Mouse intervention series on arrays.",
              [ev("Rapamycin noise reversal in 7 of 8 tissues; dispersion gap less negative.", "D_r47_rapamycin_exenatide", "G_mouse_rapamycin_dispersion"),
               ev("CR, GHRKO, Snell nulls with chip held.", "C_cr_blood_corrected", "G_ghrko_snell_blood")])],
        negative=["SHARPEST TEST: rapamycin arms within chip; refuted if the noise reversal is lost."],
        exists=existing("new", [], "Nothing in run 01.", "A risky mTOR-specific claim.")),
]
