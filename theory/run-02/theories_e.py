"""Run 02, query (e): the results no other query covers, and the anomalies.

Induced bottom-up from the records (records_A-G.py); shapes in theory_shapes.py. Built from the records the
other four queries left uncited and from the contradictions their laws listed.
"""

from theory_shapes import ev, existing, law, nlaw, theory

QUERY = (
    "Which measured results do the other questions leave unexplained (shieldless tissues, reversed signs, metric "
    "disagreements, the RNA layer, stable cell identity, contradictions between analyses), and what regularities do "
    "they share?"
)

ACCURACY = [
    theory("e", "accuracy", "A set of tissues has no shield",
        "Testis, muscle, myometrium, breast, airway and retina show no gap, against blood, colon, lung and kidney",
        "A recurrent group of tissues has no housekeeping gap on relative entropy, across cohorts and platforms, while "
        "renewing epithelia and blood keep one. Several of these are remodelled by sex hormones; muscle and retina are not.",
        [law("Shieldless tissues recur",
             "Testis, muscle, myometrium, healthy breast, airway epithelium and retina have no resolved housekeeping gap in every series that measured them.",
             "The same tissues lack the shield wherever measured.",
             "Human tissue series on 450k/EPIC; GTEx v8 EPIC.",
             [ev("GTEx relative entropy: testis +0.001, muscle -0.003.", "G_gtex_kl_tissues", "D_ext_gtex_tissues"),
              ev("Myometrium none (EPIC and EPIC v2).", "B_myometrium_current", "G_myometrium_epicv2"),
              ev("Breast: +0.007, -0.054 (null), TCGA adjacent -0.010.", "A_breast_cancer_free", "G_breast_225845_free", "G_tcga_brca_adjacent"),
              ev("Airway -0.000; retina +0.008 with chip.", "G_airway_asthma", "G_retina")],
             conflict=[ev("One healthy breast series shows a small clear gap (-0.036); GTEx ovary -0.088 and prostate -0.117.", "A_breast_komen", "G_gtex_kl_tissues")]),
         law("Metrics disagree where the gap is small",
             "Where relative entropy shows no gap, the plain entropy slope often does (parietal neurons -0.121, TCGA liver -0.213), and switching metric halves blood's gap and cuts cortex's to a quarter.",
             "Which measure of disorder you use decides several tissue results.",
             "Human series scored on entropy, relative entropy and dispersion.",
             [ev("Entropy negative where relative entropy is null in four series.", "G_entropy_vs_kl", "G_tcga_lihc_adjacent"),
              ev("Binary to relative entropy: blood -0.348 to -0.152, cortex -0.207 to -0.058, CD4+ T -0.219 to -0.015.", "D_r68_relative_entropy_audit", "D_r68_audit_cd4_mouse_species"),
              ev("SATSA deposited: dispersion -0.121, relative entropy -0.075, entropy +0.001.", "G_satsa_cross_sectional")])],
        negative=["SHARPEST TEST (series runner tables of GTEx testis and muscle, myometrium, breast): refuted if these tissues' look-alike drift rate is as high as blood's, i.e. if they drift without a gap rather than barely drift."],
        exists=existing("new", [], "Run 01 listed testis, muscle and CD4+ T as unexplained.", "Collects the shieldless tissues as a recurring group.")),
    theory("e", "accuracy", "Cell identity holds while drift accrues",
        "Sorted cells keep their identity with age, even as their promoters drift",
        "Identity fidelity at own-type markers and classifier confidence stay flat with age, muscle does not drift toward "
        "fat, and identity genes do not differ by disease, while housekeeping-window entropy rises less than matched in "
        "the same samples.",
        [law("No identity loss with age",
             "Own-type marker fidelity (-0.0046 per decade) and classifier confidence stay flat with age; muscle does not move toward adipocytes.",
             "Cells do not become less themselves with age by this measure.",
             "Sorted human cell types (Loyfer atlas), human muscle cohorts.",
             [ev("Fidelity -0.0046 and +0.005 per decade; classifier log-odds flat.", "F_identity_fidelity_age", "F_identity_classifier"),
              ev("Muscle-to-fat axis flat (Hertfordshire -0.013); identity genes no disease difference.", "F_muscle_fat_axis", "E_breach_identity")],
             conflict=[ev("Muscle-identity gene CpGs drift more in Gene SMART (+0.26); a chip-confounded obese subset moves toward fat.", "F_muscle_identity_kl", "F_muscle_obese_subset")]),
         law("Drift and identity are decoupled",
             "In the same samples housekeeping windows gain entropy more slowly than matched (-0.11 SD per decade) while fidelity does not move, and higher entropy barely lowers fidelity once purity is held.",
             "Drift accrues without eroding identity.",
             "Sorted human cell types.",
             [ev("Housekeeping minus matched -0.112 per decade in the same samples.", "F_identity_hk_entropy_age"),
              ev("Fidelity-entropy link -0.016 fades with purity (-0.011).", "F_identity_entropy_link")])],
        negative=["SHARPEST TEST (identity_loss tables): refuted if fidelity falls with age once samples are split by purity tertile."],
        exists=existing("new", [], "Nothing in run 01.", "A drift-without-identity-loss law.")),
    theory("e", "accuracy", "Where the shield shows: in the trend within people, in the scatter within samples",
        "Over a decade within a person the shield is in the steady change; across molecules in one sample it is in the scatter",
        "Within a person over about ten years the shield shows in directed change and not in between-draw divergence, "
        "although divergence is nearly all the change; within a sample, between molecules and between cells, the shield "
        "shows in discordance and divergence.",
        [law("Directed within people",
             "Housekeeping promoters change less in direction than look-alikes within a person (SATSA -0.142, SJLIFE -0.132 with chip), while span divergence is not lower.",
             "Over time within a person the shield shows in the trend.",
             "SATSA and SJLIFE repeated blood arrays, rebuilt.",
             [ev("SATSA and SJLIFE |b| below zero; divergence null.", "A_wps_satsa", "A_wps_sjlife_chip"),
              ev("Divergence is all the mean-square change (share 1.07); rebuilt SATSA directed -0.140.", "A_wps_shares", "C_satsa_idats")],
             unaccounted=[ev("SJLIFE without chip removal shows nothing.", "A_wps_sjlife_raw")]),
         law("Divergent within samples",
             "Between molecules and between cells of one sample, housekeeping promoters diverge less: read discordance, single-cell variance, clone divergence and passage discordance.",
             "In one sample at one time, the shield shows in the scatter.",
             "Read-level WGBS, single muscle stem cells, fibroblast clones, EM-seq passages.",
             [ev("Read discordance -0.059 (WBC), -0.060 (sorted); epiallele entropy -0.16 to -0.20.", "D_r50_r51_read_level_wbc_cfdna", "D_r53_read_level_sorted", "F_read_entropy_gap"),
              ev("Muscle stem cells -0.056; clones -0.08; passage discordance grows -0.06 to -0.18.", "B_musc_divergence", "F_clones_gap", "A_epi_pdr")])],
        negative=["SHARPEST TEST (within_person_split on SJLIFE): refuted if span divergence at housekeeping promoters falls below look-alikes once array noise from the 62 replicates is removed."],
        exists=existing("new", [], "Run 01 noted the SATSA directed result only.", "Puts the time and molecule scales side by side.")),
]

NOVELTY = [
    theory("e", "novelty", "Hormone-cycled tissues carry no shield",
        "Tissues rebuilt by sex-hormone cycles lack the shield",
        "Commits to sex-hormone remodelling as the common factor of the shieldless tissues, against turnover.",
        [nlaw("Hormone remodelling removes the gap",
              "Hormone-cycled remodelling, not turnover, removes the gap.",
              "Breast, myometrium and testis, which are rebuilt under sex-hormone cycles, carry no housekeeping gap, whatever their turnover.",
              "Gap no more negative than -0.05 in every breast, myometrium and testis series with chip held.",
              "No breast or myometrium series will show a resolved gap below -0.08.",
              "Score every breast, myometrium, testis, ovary and prostate group in GTEx and GEO on one pipeline with chip held and donor resampling.",
              "A breast, myometrium or testis series with a donor-resolved gap below -0.08.",
              "Human hormone-responsive tissues on 450k/EPIC.",
              [ev("Breast series null; myometrium null; testis +0.001.", "A_breast_cancer_free", "G_breast_225845_free", "B_myometrium_current", "G_gtex_kl_tissues")],
              conflict=[ev("Komen breast -0.036 clear; GTEx ovary -0.088 and prostate -0.117 are negative.", "A_breast_komen", "G_gtex_kl_tissues")],
              unaccounted=[ev("Muscle, airway and retina lack the gap without hormone cycling.", "G_airway_asthma", "G_retina")])],
        negative=["SHARPEST TEST: one-pipeline scoring of hormone-responsive tissues; refuted by a breast, myometrium or testis gap below -0.08."],
        exists=existing("new", [], "Nothing in run 01.", "A risky common factor for the shieldless tissues.")),
    theory("e", "novelty", "Transcriptional noise runs opposite to methylation noise",
        "Genes shielded in methylation gain more cell-to-cell RNA noise, and unshielded genes less",
        "Commits to compensation on the inherit-versus-compensate fork for RNA noise.",
        [nlaw("RNA noise reverses the methylation pattern",
              "RNA noise compensates the methylation pattern rather than inheriting it.",
              "Housekeeping genes gain more single-cell RNA noise with age than matched genes, and non-essential genes less, opposite to their methylation drift.",
              "Housekeeping single-cell noise gap above +0.03 and non-essential below -0.10 in old animals.",
              "No mouse cell type will show a negative housekeeping RNA-noise gap below -0.05 at 24 months.",
              "Per cell type, the housekeeping and non-essential RNA-noise gaps in Tabula Muris Senis males and females at 24 months (tms_cell_noise).",
              "A housekeeping RNA-noise gap below -0.05 in most cell types, i.e. an RNA shield.",
              "Mouse single-cell RNA-seq, 93 cell types.",
              [ev("Old males: housekeeping +0.075; non-essential -0.159 single-cell.", "F_tms_noise_male24", "F_tms_noise_nonessential"),
               ev("No RNA shield across cell types or organs.", "F_tms_noise_hk", "C_rna_tms")],
              conflict=[ev("Rodent bulk RNA: housekeeping shielded outside brain in mouse; non-essential opposite.", "D_ext_rna_turnover", "F_rna_rodent_nonessential")])],
        negative=["SHARPEST TEST: tms_cell_noise per cell type at 24 months; refuted by a housekeeping RNA-noise gap below -0.05 in most types."],
        exists=existing("new", [], "Nothing in run 01.", "A compensation claim for the RNA layer.")),
]
