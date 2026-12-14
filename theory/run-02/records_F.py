"""Records of run 02, slice F: entropy and noise clocks (simulations, GSE41037, dolphins, atlas), identity loss, muscle identity, single-cell RNA noise, read-level entropy, solo-WCGW loss in culture, fibroblast clones, level-matching variants, probe design, ATAC spread, mouse RRBS tissues, RNA spread."""
from schema import rec

GAP = "below zero = the gene set drifts less than its matched look-alike CpGs (same island status and young level)"

HK = "housekeeping promoter CpGs against matched look-alike CpGs (island x young-level decile)"
SIM = "simulation, no real donors"
SOLO = "below zero = housekeeping promoter-flanking solo-WCGWs lose less methylation than matched solo-WCGWs"
LOSS = "higher = more loss of methylation (percentage points)"
CL = "docs/CHANGELOG.md"

_DRAFT = {
    "run_log": [
        # ---------------- R20 probe design ----------------
        rec("F_probe_design", "Probe design explains a sixth of blood's gap",
            "Headline relative-entropy gaps recomputed with Infinium probe type in the matching strata and with Zhou's probe mask",
            "With probe type in the strata blood's lifespan housekeeping entropy gap shrinks by about 15 % (-0.348 to "
            "-0.295 SD); cortex and same-donor gaps move under 0.01; the mask moves no gap by more than 0.01; no sign flips.",
            system="human whole blood (Hannum) and prefrontal cortex (Jaffe)", data_source="450k deposited betas; Zhou 2017 general mask",
            measure="gap in SD on entropy age slope", comparison=HK + "; as published vs probe type in strata vs masked probes out vs both",
            effect="blood housekeeping -0.348 -> -0.295; csv: as published -0.34812663896183055, probe type -0.2949680642305213, "
                   "mask -0.35162045054148916, both -0.29752300016413535; core-essential -0.22886364701918407 -> -0.19435357477490844; "
                   "cortex housekeeping -0.20685163554778507 -> -0.19955657993837037",
            direction_meaning=GAP, result_kind="clear", n="Hannum 656, Jaffe cortex donors; 108,992 blood / 109,137 cortex CpGs",
            axis="processing (probe design)", mitotic_context="mixed",
            robustness="design share: set CpGs type I 42-45 % (core 0.449, housekeeping 0.423) against 35 % of all promoter CpGs (0.351)",
            caveats="permutation p only, no donor interval in the table", run_id="R20",
            file_path="data/output/probe_robustness/gaps.csv"),
        # ---------------- R10, R11 six mouse tissues ----------------
        rec("F_mouse6_gap", "Six mouse tissues: shield everywhere, not ordered by turnover",
            "Housekeeping entropy-slope gap in six tissues of the same mouse strains (Thompson RRBS)",
            "Every tissue shows a housekeeping gap; blood, the fastest-renewing tissue, has one of the weakest (-0.16), equal "
            "to muscle (-0.16), while kidney (-0.33) and lung (-0.27) are strongest.",
            system="mouse blood, lung, kidney, liver, adipose, skeletal muscle (C57BL/6J and BALB/cByJ, both sexes)",
            data_source="GSE120132 RRBS (Thompson 2018), ~2, 10, 20 months",
            measure="gap in SD on entropy age slope; strain and sex covariates", comparison=HK + ", per tissue",
            effect="blood -0.1599207633995021 (-0.20737927382979154 to -0.12553543354968014); lung -0.26758261267804345 "
                   "(-0.3292041180407479 to -0.21364034306971297); kidney -0.32711795058443793 (-0.4684267672371016 to "
                   "-0.23697538488617856); liver -0.25728352374714814 (-0.3284384964535722 to -0.20525228588822905); adipose "
                   "-0.1946401988235348 (-0.254807466995056 to -0.166292993129169); muscle -0.16011015720448912 "
                   "(-0.2142819904246095 to -0.11577250919077382)",
            direction_meaning=GAP, result_kind="clear", n="54-72 mice per tissue (blood 72, lung 57, kidney 54, liver 60, adipose 56, muscle 60)",
            axis="tissue (turnover)", mitotic_context="mixed (renewing blood, slow organs, post-mitotic muscle)",
            robustness="dispersion and relative-entropy gaps also below zero in every tissue; intervals corrected in R11",
            caveats="extension.md reads the order as against selection's prediction", run_id="R10, R11",
            file_path="data/output/mouse_rrbs_tissues/aging_gaps.csv"),
        rec("F_mouse6_nonessential", "Six mouse tissues: non-essential genes drift more",
            "Non-essential promoter entropy-slope gap in six mouse tissues",
            "Non-essential promoters gain entropy faster than matched CpGs in every one of the six tissues (+0.25 to +0.48 SD).",
            system="mouse blood, lung, kidney, liver, adipose, muscle", data_source="GSE120132 RRBS",
            measure="gap in SD on entropy age slope", comparison="non-essential promoter CpGs vs matched look-alikes",
            effect="blood +0.34299959759685145 (0.29976750875577723 to 0.3819908549417401); lung +0.3580025313741327; kidney "
                   "+0.4771260696504551 (0.3931677479579768 to 0.61101694785903); liver +0.2455922308383658; adipose "
                   "+0.2955269157424653; muscle +0.24988401583198622 (0.16375728695603115 to 0.3308373548449618)",
            direction_meaning="above zero = non-essential set drifts more than matched", result_kind="clear",
            n="54-72 mice per tissue", axis="essentiality", mitotic_context="mixed", run_id="R10, R11",
            file_path="data/output/mouse_rrbs_tissues/aging_gaps.csv"),
    ],
    "changelog": [
        # ---------------- identity_loss ----------------
        rec("F_identity_fidelity_age", "Cell-type identity fidelity flat with age",
            "Age slope of identity fidelity (share of fully unmethylated fragments at a cell type's own markers) across sorted cell types",
            "Identity fidelity at own-type markers does not change with age, with published or held-out markers "
            "(-0.0046 and +0.005 per decade, intervals spanning zero).",
            system="human sorted cell types (39 types, 26 groups scored)", data_source="GSE186458 WGBS (Loyfer atlas), U250 markers",
            measure="fidelity per decade, sex and group fixed effects", comparison="age slope; published vs leave-donor-out markers vs young-picked markers",
            effect="published markers -0.0045556951377369774 per decade (donors -0.022699452130067584 to 0.01091720879553058); "
                   "leave-donor-out markers +0.004821122932551989 (-0.01907166616758903 to 0.0362570274499164); picked on younger, "
                   "scored on older +0.0046212851728200015 (-0.03186356476848334 to 0.05587117455898927)",
            direction_meaning="higher = more identity kept", result_kind="null", n="98 samples, 69 donors, 26 groups",
            axis="age", mitotic_context="mixed",
            robustness="leave-one-sample-out range -0.0073 to +0.0019 (loso_summary)",
            caveats="candidate blocks from a segmentation including these samples (ceiling); exploratory",
            run_id="none", file_path="data/output/identity_loss/heldout_slopes.csv"),
        rec("F_identity_classifier", "Cell-type classifier confidence flat with age",
            "Age slope of true-class log-odds from a methylation cell-type classifier",
            "A classifier 97 % accurate keeps the same true-class log-odds across age, trained leave-one-out or on younger samples.",
            system="human sorted cell types", data_source="GSE186458 WGBS",
            measure="logit of true-class probability per decade", comparison="leave-one-sample-out vs train on young, score old",
            effect="leave-one-out -0.02074304808114645 per decade (donors -0.2369457128783498 to 0.15226896218677266); young-to-old "
                   "+0.1275470237997906 (-0.19782200942510803 to 0.6980536719152983)",
            direction_meaning="higher = cell type more confidently recognised", result_kind="null",
            n="101 samples / 72 donors (loso); 59 / 43 (young-to-old)", axis="age", mitotic_context="mixed",
            run_id="none", file_path="data/output/identity_loss/slopes.csv"),
        rec("F_identity_entropy_link", "Fidelity-entropy link fades with purity and held-out markers",
            "Association of identity fidelity with housekeeping-window entropy, within cell-type groups",
            "Samples with higher housekeeping-window entropy have slightly lower fidelity (-0.016 per SD), but the link weakens "
            "with purity held (-0.011) and with held-out markers and purity (-0.005), and is not specific to housekeeping windows.",
            system="human sorted cell types", data_source="GSE186458 WGBS",
            measure="fidelity per within-group SD of entropy", comparison="unadjusted vs purity held vs held-out markers + purity; housekeeping minus matched windows",
            effect="unadjusted -0.0160060205134795 (donors -0.05467385872163169 to 0.008943237156506988); purity held -0.011 "
                   "(-0.031 to +0.001); held-out markers and purity -0.005 (-0.038 to +0.023); housekeeping minus matched -0.003 "
                   "(-0.017 to +0.004)",
            direction_meaning="below zero = higher entropy goes with less identity", result_kind="null",
            n="98 samples, 69 donors", axis="molecule level (entropy) vs identity", mitotic_context="mixed",
            robustness="most influential sample a 0.48-purity cortex neuron sample (shifts estimate by +0.0136)",
            caveats="intervals hold the scores fixed; exploratory", run_id="none",
            file_path="data/output/identity_loss/purity.csv"),
        rec("F_identity_hk_entropy_age", "Housekeeping-window entropy rises less with age in sorted cells",
            "Age slope of housekeeping-window entropy minus matched windows in the identity-loss sample set",
            "In the same sorted samples, housekeeping-window entropy rises less with age than matched windows (-0.11 SD per decade).",
            system="human sorted cell types", data_source="GSE186458 WGBS",
            measure="within-group SD of entropy per decade", comparison="housekeeping windows minus matched windows",
            effect="housekeeping minus matched -0.11242379436638053 (donors -0.2591853615681179 to -0.007469411010277891); "
                   "housekeeping +0.001211421924725781, matched +0.11363521629110632",
            direction_meaning="below zero = housekeeping windows gain less entropy with age", result_kind="clear",
            n="98 samples, 69 donors", axis="age", mitotic_context="mixed", run_id="none",
            file_path="data/output/identity_loss/entropy_sides.csv"),
        # ---------------- muscle_identity ----------------
        rec("F_muscle_fat_axis", "Muscle does not shift toward adipocytes with age",
            "Age slope of a muscle-to-adipocyte methylation position in skeletal muscle cohorts",
            "On an axis validated in same-body muscle and fat (muscle 0.09-0.11, fat 0.91-0.94), muscle does not move toward fat "
            "with age in Hertfordshire, Gene SMART or GTEx; post-mortem muscle moves slightly away; BMI is not associated.",
            system="human skeletal muscle (vastus lateralis and others), cultured myoblasts",
            data_source="Hertfordshire GSE154980/GSE154946 EPIC and 450k, GSE244995 post-mortem, Gene SMART, GTEx; SeSAMe rebuilds",
            measure="adipocyte-axis position per decade (0 = myofibre, 1 = adipocyte)", comparison="age slope per cohort, covariates held (and chip)",
            effect="Hertfordshire EPIC -0.013466 (-0.068672 to 0.046884); Hertfordshire 450k -0.101459 (-0.202237 to 0.053292); "
                   "myoblasts +0.03826 (-0.035314 to 0.140293); post-mortem -0.022907 (-0.037986 to -0.003125); Gene SMART "
                   "+0.001458 (-0.014912 to 0.018101); GTEx -0.024744 (-0.05354 to 0.002701); BMI per 5 units +0.03694390938041424 "
                   "(-0.024924313725822007 to 0.16095911176331612)",
            direction_meaning="above zero = moves toward adipocytes with age", result_kind="null",
            n="Hertfordshire EPIC 78, 450k 18, myoblasts 19, post-mortem 20, Gene SMART 52, GTEx 47; BMI 13 donors",
            axis="age (cell identity)", mitotic_context="post-mitotic",
            robustness="held-out bodies: muscle 0.11097871656529328 / 0.0872068710851895, fat 0.9425017774067023 / 0.9095067977350694",
            caveats="no sarcopenia phenotypes public", run_id="none",
            file_path="data/output/muscle_identity/age_slopes.csv"),
        rec("F_muscle_obese_subset", "Obese-muscle subset shifts toward fat, confounded with chip",
            "Adipocyte-axis age slope in the strict obese muscle subset and its relaxed sensitivity set",
            "The strict 13-donor obese subset moves toward fat with age (+0.17 per decade), but chip explains 77 % of its age "
            "variance and the relaxed 45-donor set is near zero.",
            system="human skeletal muscle of obese donors", data_source="450k, SeSAMe rebuild, 90 % vs 80 % detection",
            measure="adipocyte-axis position per decade", comparison="strict vs relaxed QC; with chip held",
            effect="strict +0.171755 (0.079226 to 0.269697), chip-held not identifiable; relaxed -0.001169 (-0.057856 to 0.068646), "
                   "chip held -0.059537 (-0.158791 to 0.051287)",
            direction_meaning="above zero = toward adipocytes", result_kind="mixed", n="13 strict, 45 relaxed donors",
            axis="processing (QC, chip)", mitotic_context="post-mitotic",
            caveats="chip_age_r2 0.767 in the strict set; different CpGs and intensity rule in the relaxed set", run_id="none",
            file_path="data/output/muscle_identity/age_slopes.csv"),
        rec("F_muscle_identity_kl", "Muscle-identity genes drift more in one cohort only",
            "Relative-entropy (KL from young) gap at muscle-identity gene CpGs against class-matched controls",
            "Muscle-identity gene CpGs drift more than matched CpGs in Gene SMART (+0.26, chip-held +0.32), but not in "
            "Hertfordshire (+0.11), post-mortem (-0.15) or GTEx (+0.12).",
            system="human skeletal muscle", data_source="Gene SMART, Hertfordshire EPIC, GSE244995, GTEx; cross-fitted young reference",
            measure="gap in SD on relative entropy from the young reference", comparison="37 identity genes vs island x level x regulatory class, per gene",
            effect="Gene SMART +0.2567325176649863 (0.012824831922090798 to 0.5059877931833265), chip held +0.32295201042305105 "
                   "(0.03949370249664169 to 0.6848085850867774); Hertfordshire +0.11184605810087447 (-0.35767461585772714 to "
                   "0.6640279347414872); post-mortem -0.15474871479931537 (-1.3473493823448868 to 0.520333197206991); GTEx "
                   "+0.12203395594355447 (-0.47061774404751694 to 0.828431398034781)",
            direction_meaning="above zero = identity-gene CpGs drift more than matched", result_kind="mixed",
            n="Gene SMART 52, Hertfordshire 78, post-mortem 20, GTEx 47 donors", axis="expression (cell identity)",
            mitotic_context="post-mitotic",
            caveats="first build reported Gene SMART +0.45 and Hertfordshire +0.24 (0.02 to 0.60) before cross-fitting and class matching",
            run_id="none", file_path="data/output/muscle_identity/identity_kl.csv"),
        # ---------------- tms_cell_noise ----------------
        rec("F_tms_noise_hk", "No per-cell transcriptional noise shield in mouse",
            "Age change in mean-corrected cell-to-cell RNA noise, housekeeping and core-essential vs matched genes, 93 cell types",
            "Housekeeping and core-essential genes gain cell-to-cell noise with age like genes matched on mean and dropout "
            "(+0.02 SD each); pseudobulk between-mouse version flat.",
            system="mouse cell types across tissues (93 tissue x cell-type groups)", data_source="Tabula Muris Senis FACS Smart-seq2, thinned to common depth",
            measure="gap in SD on age change of residual read-count variability", comparison="set vs genes matched on mean and dropout; 3 m vs 18-24 m",
            effect="single-cell housekeeping +0.02148929420356755 (-0.028150167261158043 to 0.050424345057775766); core-essential "
                   "+0.01620011751733757 (-0.04630757241409177 to 0.06004855156139414); pseudobulk housekeeping +0.0006909081468752833, "
                   "core-essential -0.023844655722130632",
            direction_meaning="higher = more added read-count variability at shield genes", result_kind="null",
            n="8 young, 11 old mice; 93 cell types", axis="cell type (transcription layer)", mitotic_context="mixed",
            robustness="one-to-one orthologs +0.025 (-0.011 to +0.058); all-read depth +0.021; young-reference matching +0.004 "
                       "(-0.030 to +0.036); leave-one-mouse-out +0.006 to +0.042; planted 0.05 SD recovered as +0.056, 0.1 SD as +0.09",
            caveats="amplification noise included; a descriptive null", run_id="none",
            file_path="data/output/tms_cell_noise/pooled.csv"),
        rec("F_tms_noise_male24", "Old male mice: shield genes gain more RNA noise",
            "Housekeeping noise gap in the male 3 vs 24 month contrast",
            "In males at 24 months housekeeping genes gain more cell-to-cell noise than matched genes (+0.075), the opposite "
            "of the methylation direction; 3 vs 18 months leans the other way.",
            system="mouse cell types", data_source="Tabula Muris Senis FACS",
            measure="gap in SD", comparison="male 3 m vs 24 m; male 3 m vs 18-24 m; both sexes 3 m vs 18 m",
            effect="male 3 vs 24 m +0.07499790422053723 (0.044432899663245325 to 0.0969458135647807); male 3 vs 18-24 m "
                   "+0.05788533616468678 (0.028761215788263617 to 0.08298155621283541); 3 vs 18 m -0.020126728289665132 "
                   "(-0.048051436319679175 to 0.005906126667529868)",
            direction_meaning="higher = more added noise at shield genes", result_kind="reversed",
            n="male 4 young, 4 old mice, 52 cell types", axis="age, sex", mitotic_context="mixed",
            caveats="female contrasts have 2-3 cell types; male and female 3 vs 18 m alone not estimable", run_id="none",
            file_path="data/output/tms_cell_noise/sensitivity_pooled.csv"),
        rec("F_tms_noise_nonessential", "Non-essential genes gain less RNA noise",
            "Noise gap of non-essential genes in Tabula Muris Senis",
            "Non-essential genes gain less cell-to-cell noise with age than matched genes (-0.16 SD), against the methylation "
            "pattern where they drift more; pseudobulk goes the other way (+0.17).",
            system="mouse cell types", data_source="Tabula Muris Senis FACS",
            measure="gap in SD", comparison="non-essential vs matched genes",
            effect="single-cell -0.15924142146080292 (-0.2233443068654374 to -0.02721223044431171); pseudobulk +0.17324490616557786",
            direction_meaning="below zero = less added noise than matched", result_kind="reversed",
            n="91 cell types", axis="essentiality", mitotic_context="mixed",
            caveats="was NaN before the review-8 fix", run_id="none",
            file_path="data/output/tms_cell_noise/pooled.csv"),
        # ---------------- read_entropy ----------------
        rec("F_read_entropy_gap", "Read-level epiallele entropy gap larger than the mean gap",
            "Age slope of 4-CpG epiallele Shannon entropy at housekeeping promoter windows vs matched windows",
            "Housekeeping windows gain less epiallele entropy with age than matched windows in WBC (-0.20), cfDNA (-0.16) and "
            "sorted cells (-0.17), larger than the mean-methylation gap (-0.12, -0.11, -0.09); MHL near zero and read-level "
            "relative entropy -0.03 to -0.07.",
            system="human white blood cells, plasma cfDNA, 101 sorted samples in 27 groups", data_source="GSE186458 WGBS (Loyfer)",
            measure="gap in SD on age slope of read-level measures", comparison="housekeeping windows vs matched windows",
            effect="entropy WBC -0.1983292574725506 (-0.2511581726042407 to -0.09964008373242368), cfDNA -0.15614246855230676 "
                   "(-0.20682976904047815 to -0.05828743866367467), sorted -0.16666760556249438 (-0.19788221520624483 to "
                   "-0.07802806734871143); mean -0.11519379640258973, -0.10658342017414822, -0.09486467790447944; core-essential "
                   "entropy -0.13439938708990679, -0.12218083358032569, -0.0969326327531798; MHL -0.016047332086357266, "
                   "-0.03056902895340701, -0.033368554688365845; relative entropy -0.06424347167255076, -0.06526458832601108, "
                   "-0.030716141765761318",
            direction_meaning=GAP, result_kind="clear", n="23 donors aged 21-75; 101 sorted samples",
            axis="molecule level", mitotic_context="mixed",
            robustness="rarefied to 10/20 fragments WBC -0.20/-0.19, cfDNA -0.16/-0.13, sorted -0.16/-0.17 (draw SD <= 0.009); "
                       "putative-donor resampling of sorted cells -0.23 to -0.07; leave-one-group-out -0.18 to -0.12",
            caveats="in WBC and cfDNA housekeeping entropy falls with age while matched rises; three sorted windows pass BH q < 0.05, "
                    "otherwise aggregate; sorted intervals sample-level", run_id="none",
            file_path="data/output/read_entropy/gaps.csv"),
        rec("F_read_entropy_nonessential", "Non-essential windows gain more read-level entropy",
            "Epiallele entropy gap of non-essential promoter windows",
            "Non-essential windows gain more epiallele entropy than matched in WBC (+0.25) and sorted cells (+0.26); in cfDNA the "
            "interval reaches zero (+0.05).",
            system="human WBC, cfDNA, sorted cells", data_source="GSE186458 WGBS",
            measure="gap in SD on entropy age slope", comparison="non-essential windows vs matched",
            effect="WBC +0.24812269938557813 (0.08942182705889375 to 0.3236455981552711); cfDNA +0.054709132576331206 "
                   "(-0.010178545898517495 to 0.14019793827408716); sorted +0.2550756289130962 (0.035074673561969145 to 0.3708110856087396)",
            direction_meaning="above zero = set drifts more than matched", result_kind="mixed",
            n="23 donors; 101 sorted samples", axis="essentiality", mitotic_context="mixed", run_id="none",
            file_path="data/output/read_entropy/gaps.csv"),
        rec("F_read_entropy_composition", "WBC composition explains little of the read-entropy gap",
            "Share of the WBC epiallele-entropy gap reproduced by mixtures of sorted-cell reads at each donor's fractions",
            "Mixtures at each donor's own fractions and depth reproduce about 13 % of the WBC gap (-34 % to +32 %); the earlier "
            "'about 60 %' came from scoring the mixture on its own windows.",
            system="human white blood cells", data_source="GSE186458 WGBS; sorted-cell reads mixed at measured fractions",
            measure="mixture gap as share of observed gap", comparison="own fractions and depth; composition only; depth only",
            effect="own fractions and depth share 0.126244532284895 (-0.3380895404831352 to 0.3243517959520101), gap -0.03 "
                   "(-0.09 to +0.04); composition only 0.1264127674031121; depth only 0.0207881760892252",
            direction_meaning="share of observed gap reproduced by composition", result_kind="null", n="23 donors",
            axis="composition", mitotic_context="renewing tissue",
            caveats="supersedes review-7 estimate (composition alone -0.12, about 60 %)", run_id="none",
            file_path="data/output/read_entropy/wbc_mixture_share.csv"),
        # ---------------- solo_wcgw_culture ----------------
        rec("F_solo_loss_doublings", "PMD solo-WCGW loss per doubling in six culture series",
            "Loss of methylation at the 678 HypoClock PMD solo-WCGWs per 10 population doublings",
            "PMD solo-WCGWs lose methylation with doublings in every series: Endicott +1.86, Sturm +1.56, BJ mortal +1.03 to "
            "+1.08, BJ hTERT +1.50 points per 10 doublings; hTERT astrocytes only +0.33 and primary astrocytes +6.5.",
            system="human fibroblasts (primary, mortal, hTERT) and astrocytes in culture",
            data_source="GSE197512 (Endicott), GSE179847 (Sturm), BJ series, astrocyte series; rebuilt EPIC betas",
            measure="percentage points lost per 10 doublings", comparison="slope on doublings, lines resampled",
            effect="Endicott 7 lines +1.860937450910458 (lines 1.6395786645906119 to 2.4804901200682825); Sturm 5 lines "
                   "+1.5584268842836488 (1.0467125486732354 to 2.0590014664163676), chip held +0.7996681816476221; BJ mortal "
                   "+1.0795652465582741 / +1.0318244280632638; BJ hTERT +1.5002678689653342; Endicott TERT +1.361529249670372; "
                   "hTERT astrocytes +0.3329230042881479 (units -0.12721302399770146 to 0.7824509093882059); primary astrocytes "
                   "+6.533355508207766 (10.94 doublings)",
            direction_meaning=LOSS, result_kind="clear", n="Endicott 170 arrays/7 lines, Sturm 44/5, BJ 12-20, astrocytes 40-43",
            axis="doublings", mitotic_context="dividing culture",
            robustness="Sturm loss survives chip (+0.80, 0.70 to 1.26), plate (+1.58) and extraction batch (+1.60)",
            run_id="none", file_path="data/output/solo_wcgw_culture/series_fits.csv"),
        rec("F_solo_loss_arrest", "Arrested cultures do not lose PMD methylation",
            "PMD solo-WCGW loss per 10 days in arrested arms against dividing sister arms",
            "Thirteen arrested arms (mitomycin, contact inhibition, six months confluent) lose nothing (-0.06 per 10 days) while "
            "nine dividing sister arms lose +1.52.",
            system="human fibroblasts in culture", data_source="GSE197512, E-MTAB-15859 and others, rebuilt",
            measure="percentage points lost per 10 days", comparison="arrested vs dividing sister arms, paired on oxygen",
            effect="arrested -0.06 per 10 days (-0.21 to +0.09); dividing +1.52 (1.18 to 1.86)",
            direction_meaning=LOSS, result_kind="clear", n="13 arrested, 9 dividing arms",
            axis="arrest", mitotic_context="arrested culture vs dividing culture", run_id="none",
            file_path="data/output/solo_wcgw_culture/arrest.csv"),
        rec("F_solo_loss_days_joint", "Doublings, not days, drive PMD loss (Sturm)",
            "Joint model of PMD solo-WCGW loss on doublings and days",
            "With days in the same model Sturm loses +2.09 points per 10 doublings and slightly gains per 10 days (-0.13); in "
            "Endicott the days term is not separated from zero.",
            system="human dermal fibroblasts (Sturm), fibroblasts and others (Endicott)", data_source="GSE179847, GSE197512 rebuilt",
            measure="loss per 10 doublings and per 10 days, joint fit", comparison="doublings vs days",
            effect="Sturm per 10 PD +2.0930258069183902 (1.6042627751623115 to 2.366544323858797), per 10 days -0.12725328154856122 "
                   "(-0.18361140178588647 to -0.04071277218317484); Endicott per 10 PD +1.2560350694810272 (0.7082317243802858 to "
                   "2.4922046766493056), per 10 days +0.24209952858765318 (-0.4985768577326772 to 0.5544379496029764)",
            direction_meaning=LOSS, result_kind="clear", n="Sturm 149 arrays/6 lines; Endicott 275/7",
            axis="doublings vs time", mitotic_context="dividing and arrested culture", run_id="none",
            file_path="data/output/solo_wcgw_culture/joint_fits.csv"),
        rec("F_solo_shield", "Housekeeping solo-WCGWs lose less in culture",
            "Housekeeping promoter-flanking solo-WCGW loss minus matched solo-WCGWs, per 10 doublings",
            "Housekeeping solo-WCGWs (1,069 CpGs, 841 genes) do not lose methylation while matched ones do: gap -0.51 Endicott, "
            "-0.40 Sturm, -0.29 BJ hTERT, -0.39 hTERT astrocytes, -0.46 BJ mortal.",
            system="human fibroblasts and astrocytes in culture", data_source="six rebuilt culture series",
            measure="gap in points per 10 doublings", comparison="housekeeping solo-WCGWs vs solo-WCGWs matched on island x start, genes resampled",
            effect="Endicott -0.5068390768225932 (-0.608723875897467 to -0.4081167579919559); Sturm -0.4004572832128399 "
                   "(-0.5047185560719701 to -0.29240711490680754); BJ hTERT -0.2912663605954653 (-0.3985604013973922 to "
                   "-0.1760423991815357); hTERT astrocytes -0.39185689463828643 (-0.5458769062996802 to -0.23968903164351213); "
                   "BJ mortal EPICv2 -0.45638023399961514 (-0.7796054365405866 to -0.13565602889976477); BJ mortal earlier EPIC "
                   "-0.22157891442137834 (-0.48689212984662933 to 0.033800191922114066); housekeeping loss itself -0.32 to +0.01",
            direction_meaning=SOLO, result_kind="clear", n="841 genes; 1000 gene resamples",
            axis="doublings", mitotic_context="dividing culture",
            robustness="line intervals (changelog): Endicott -0.66 to -0.43, Sturm -0.53 to -0.10",
            caveats="replication timing not matched in this table (see F_solo_timing)", run_id="none",
            file_path="data/output/solo_wcgw_culture/shield.csv"),
        rec("F_solo_shield_astro_primary", "Primary astrocytes: very large solo-WCGW gap",
            "Housekeeping solo-WCGW gap per 10 doublings in two primary astrocyte donors",
            "In primary fetal astrocytes over about 11 doublings matched solo-WCGWs lose +2.18 per 10 doublings and the "
            "housekeeping gap is -2.07, four to five times the fibroblast gaps.",
            system="human fetal astrocytes, primary", data_source="astrocyte passage series, rebuilt",
            measure="gap in points per 10 doublings", comparison="housekeeping vs matched solo-WCGWs",
            effect="gap -2.0694529057918545 (-2.7192104813137457 to -1.4644751563230893); matched loss +2.1802737073884524, "
                   "housekeeping +0.11082080159659807",
            direction_meaning=SOLO, result_kind="clear", n="2 donors, 43 arrays", axis="cell type", mitotic_context="dividing culture",
            caveats="short doubling span (10.94); astrocyte days kept", run_id="none",
            file_path="data/output/solo_wcgw_culture/shield.csv"),
        rec("F_solo_shield_chip", "Sturm solo-WCGW gap lost with chip intercepts",
            "Sturm housekeeping solo-WCGW gap with chip, plate or extraction batch held",
            "The Sturm gap survives plate and extraction batch (-0.40) but is lost with chip intercepts (+0.11), which leave "
            "4.6 % of the doublings' variance on 10 shared chips.",
            system="human dermal fibroblasts (Sturm)", data_source="GSE179847 EPIC, rebuilt",
            measure="gap in points per 10 doublings", comparison="plain vs chip intercepts vs plate vs extraction batch",
            effect="plain -0.40 (lines -0.53 to -0.10); chip +0.11 (lines -0.32 to +0.17; genes -0.07 to +0.28); timing-matched "
                   "-0.22 -> +0.24 with chip; plate and extraction batch -0.40, -0.23 unchanged",
            direction_meaning=SOLO, result_kind="mixed", n="44 arrays, 5 lines, 33 chips (10 shared)",
            axis="processing (chip)", mitotic_context="dividing culture",
            caveats="chip-held line intervals from 840 of 2000 resamples (-0.50 to +0.51 over all estimable draws); read as unresolved",
            run_id="none", file_path="data/output/solo_wcgw_culture/chip_adjusted.csv"),
        rec("F_solo_timing", "Replication timing halves the solo-WCGW gap",
            "Housekeeping solo-WCGW gap with replication-timing quintiles added to matching, and within timing domains",
            "With timing matched the gap falls to -0.35 (Endicott) and -0.22 (Sturm); within early domains, where matched "
            "solo-WCGWs do not lose, it is -0.16 and -0.03; in late domains -0.82 and -0.57.",
            system="human fibroblasts (Endicott 7 lines, Sturm 5 lines)", data_source="rebuilt EPIC; BJ and IMR-90 Repli-seq",
            measure="gap in points per 10 doublings", comparison="island x start vs + timing quintile; within early, HMD, late domains",
            effect="timing-matched Endicott -0.35 (-0.50 to -0.27; 7/7 lines), Sturm -0.22 (-0.33 to +0.01), from -0.51 and -0.40; "
                   "early -0.16 (-0.29 to -0.11) and -0.03 (-0.10 to +0.12); common HMDs -0.14 (-0.26 to -0.10) and -0.09 "
                   "(-0.14 to +0.09); late -0.82 (-0.97 to -0.69) and -0.57 (-0.87 to -0.26)",
            direction_meaning=SOLO, result_kind="mixed", n="12 lines", axis="chromatin (replication timing)",
            mitotic_context="dividing culture",
            caveats="common PMDs hold 11-16 housekeeping CpGs, too few to read; matched early-domain loss -0.12 and -0.23",
            run_id="none", file_path="data/output/solo_wcgw_culture/timing_shield.csv"),
        rec("F_solo_nonessential", "Non-essential solo-WCGWs lose more in culture",
            "Non-essential promoter solo-WCGW loss minus matched, per 10 doublings",
            "Non-essential promoter solo-WCGWs lose more than matched (+1.22, +1.49), still +0.91 and +1.16 with timing "
            "matched, but near zero within early domains (+0.03, -0.15).",
            system="human fibroblasts (Endicott, Sturm)", data_source="rebuilt EPIC; Repli-seq",
            measure="gap in points per 10 doublings", comparison="non-essential vs matched solo-WCGWs; + timing; within domains",
            effect="island x start +1.22, +1.49; with timing Endicott +0.91 (0.77 to 1.19), Sturm +1.16 (0.48 to 1.41); early-domain "
                   "matched +0.03 and -0.15; late +0.52 (0.20 to 0.72) and +1.10 (0.46 to 1.46)",
            direction_meaning="above zero = non-essential CpGs lose more", result_kind="mixed", n="437 CpGs; 12 lines",
            axis="essentiality", mitotic_context="dividing culture",
            caveats="the set keeps a higher common-PMD share after timing matching (0.49 vs 0.40)", run_id="none",
            file_path="data/output/solo_wcgw_culture/non_essential_timing_shield.csv"),
        rec("F_solo_context", "Other CpG contexts barely lose in culture",
            "Loss per 10 doublings at CpGs of other sequence contexts matched to the solo-WCGW strata",
            "CpGs of other contexts lose -0.02 to 0.10 points per 10 doublings against 0.48 to 0.70 for solo-WCGWs, and the "
            "housekeeping gap there is positive (+0.10 to +0.17).",
            system="human fibroblasts (Endicott, Sturm)", data_source="rebuilt EPIC",
            measure="points per 10 doublings", comparison="solo-WCGW vs WCGW with CpG neighbour vs SCGS",
            effect="difference Endicott -0.61 (-0.68 to -0.48) WCGW with neighbour, -0.67 SCGS; Sturm -0.47 and -0.50; housekeeping "
                   "gap in other contexts +0.10 to +0.17",
            direction_meaning="negative difference = other context loses less than solo-WCGW", result_kind="clear", n="12 lines",
            axis="sequence context", mitotic_context="dividing culture", run_id="none",
            file_path="data/output/solo_wcgw_culture/context_loss.csv"),
        # ---------------- fibroblast_clones ----------------
        rec("F_clones_gap", "Housekeeping gap inside single-cell fibroblast clones",
            "Relative entropy of each clone from its starting culture, set vs matched CpGs",
            "Clones grown from single fibroblasts diverge less from the parent at housekeeping (-0.08, -0.06) and core-essential "
            "promoters (-0.05, -0.03) than at matched CpGs; the parent array-vs-array floor is about zero.",
            system="human fibroblast clones (two strains), control and irradiated", data_source="Flunkert clones, rebuilt arrays",
            measure="gap in SD on per-clone relative entropy from the starting culture", comparison=HK + "; clones resampled",
            effect="strain 1 control housekeeping -0.0818944570619864 (-0.09628742822653688 to -0.06411749128818135), core "
                   "-0.05449763335605746; strain 2 control housekeeping -0.0607564314531128 (-0.06541121763450054 to "
                   "-0.05614907731209368), core -0.032194048563055064; irradiated -0.09321276158137734 and -0.06689016335642635; "
                   "floor +0.0073014083494223146, -0.003815951648111559",
            direction_meaning=GAP, result_kind="clear", n="strain 1: 12 control, 34 irradiated clones; strain 2: 20, 25",
            axis="doublings (clonal expansion)", mitotic_context="dividing culture",
            caveats="after Codex review the endpoint does not separate maintenance from selection; a clone inherits its founder cell's own difference",
            run_id="R161", file_path="data/output/fibroblast_clones/gaps.csv"),
        rec("F_clones_nonessential_irradiation", "Clones: non-essential gap positive, larger after irradiation",
            "Non-essential gap and mean distance from parent in control vs irradiated clones",
            "Non-essential promoters diverge more than matched in clones (+0.16 to +0.27), more in irradiated than control "
            "clones, and irradiated clones sit further from the parent (0.054 vs 0.039 in strain 1).",
            system="human fibroblast clones", data_source="Flunkert clones, rebuilt",
            measure="gap in SD; mean distance from parent", comparison="irradiated vs control clones",
            effect="non-essential strain 1 control +0.16184421661613438 (0.09264463658154402 to 0.2141027449187698), irradiated "
                   "+0.26512343919173814 (0.237846131879467 to 0.29333800895731577); strain 2 +0.18398664222497194, "
                   "+0.21685224544141357; mean distance strain 1 0.03885389862726063 vs 0.05443657805322345, strain 2 "
                   "0.042857939507323375 vs 0.04726007365107564 (floor 0.0016, 0.0013)",
            direction_meaning="above zero = set diverges more than matched", result_kind="clear", n="91 clones",
            axis="intervention (irradiation), essentiality", mitotic_context="dividing culture", run_id="R161",
            file_path="data/output/fibroblast_clones/gaps.csv"),
        # ---------------- level_match ----------------
        rec("F_level_match_floor", "The 0 % floor does not make the blood gap",
            "Blood housekeeping relative-entropy gap rematched on finer young level, above floors, and in the lowest decile",
            "Matching finely on young level moves the blood gap from -0.147 to -0.122 (probe design), excluding CpGs near 0 % "
            "enlarges it (-0.174, -0.162), and inside the lowest decile it is small (-0.023).",
            system="human whole blood (Hannum)", data_source="450k deposited betas",
            measure="gap in SD on relative-entropy age slope", comparison="island x decile vs nearest-5 level match vs floors 2 %/5 % vs lowest decile vs held-out reference",
            effect="paper matching -0.147 (-0.220 to -0.090); level-matched -0.122 (-0.178 to -0.073); above 2 % -0.174 "
                   "(-0.263 to -0.106); above 5 % -0.162 (-0.252 to -0.089); lowest decile -0.023 (-0.040 to -0.013); held-out "
                   "reference -0.115 (-0.186 to -0.066)",
            direction_meaning=GAP, result_kind="clear", n="Hannum 656 donors; 200 donor resamples",
            axis="level", mitotic_context="renewing tissue",
            caveats="after island x decile the housekeeping set starts 0.10 pp lower", run_id="none",
            file_path="data/output/level_match/gaps.csv"),
        rec("F_level_match_youngsd", "Matching on young SD halves the blood gap",
            "Blood and cortex housekeeping gap also matched on young between-person SD",
            "Matching on young SD as well as level halves blood's gap (-0.073) while cortex barely moves (-0.058 to -0.055; "
            "rebuilt -0.082 to -0.072).",
            system="human blood (Hannum), prefrontal cortex (Jaffe deposited and rebuilt)", data_source="450k deposited; SeSAMe rebuild for cortex",
            measure="gap in SD on relative-entropy age slope", comparison="level match vs level + young SD match",
            effect="blood -0.073 (-0.115 to -0.045) with young SD; cortex -0.058 -> -0.055 (-0.087 to -0.022); rebuilt cortex "
                   "-0.082 -> -0.072 (-0.106 to -0.032)",
            direction_meaning=GAP, result_kind="clear", n="Hannum 656; Jaffe cortex donors",
            axis="tissue; level (young spread)", mitotic_context="mixed",
            caveats="the young-SD halving in blood left open at the time (see F_level_ref_*)", run_id="none",
            file_path="data/output/level_match/gaps.csv, data/output/level_match_rsesame/gaps.csv"),
        rec("F_level_ref_adult", "Young-SD halving persists with an independent adult reference",
            "Blood housekeeping gap with young level and SD taken from another cohort",
            "With young level and SD from another adult cohort the halving persists in Hannum and EPIC-Italy; with children "
            "(GSE97362) as reference it does not (-0.187 / -0.181).",
            system="human whole blood (Hannum, EPIC-Italy)", data_source="450k deposited; GSE73103 young adults, E-Risk 18-year-olds, GSE97362 children as references",
            measure="gap in SD on relative-entropy age slope, nearest 5 on level / level and SD",
            comparison="same-donor vs other-cohort vs young-adult vs children reference",
            effect="Hannum with GSE73103 -0.167 (-0.253 to -0.110) / -0.075 (-0.116 to -0.046); with E-Risk -0.196 (-0.299 to "
                   "-0.127) / -0.136 (-0.203 to -0.086); same donors -0.136 / -0.072; children -0.187 / -0.181. EPIC-Italy with "
                   "GSE73103 -0.212 / -0.109; with E-Risk -0.243 (-0.332 to -0.143) / -0.170 (-0.233 to -0.100); children -0.234 / -0.223",
            direction_meaning=GAP, result_kind="mixed", n="Hannum 656; EPIC-Italy 718; GSE73103 216; E-Risk 924; GSE97362 124",
            axis="level (young spread); reference age", mitotic_context="renewing tissue",
            caveats="74,886 common CpGs after adding E-Risk; numbers from the E-Risk entry of 2026-11-28", run_id="none",
            file_path="data/output/level_match_reference/gaps.csv"),
        rec("F_level_ref_youngsd", "Housekeeping young SD lower in adults, not in children",
            "Housekeeping minus matched young between-person SD after island x decile matching, by reference cohort",
            "Housekeeping CpGs already vary less between young adults than matched CpGs (-0.06 to -0.18 pp), but barely in "
            "children (-0.028); the two young-adult cohorts differ beyond sampling.",
            system="human whole blood, young references", data_source="E-Risk, GSE73103, EPIC-Italy and Hannum youngest fifths, GSE97362",
            measure="young SD difference in percentage points", comparison="housekeeping vs island x decile matched; per reference cohort",
            effect="E-Risk -0.064 (-0.068 to -0.057); GSE73103 -0.182 (-0.197 to -0.158); EPIC-Italy youngest fifth -0.114; Hannum "
                   "-0.159; children -0.028 (-0.043 to -0.015); equal-size draws -0.061, -0.173, -0.028",
            direction_meaning="below zero = less spread among young people", result_kind="clear",
            n="924, 216, 124 young donors", axis="age (reference), processing", mitotic_context="renewing tissue",
            caveats="cohort and normalisation not separated in the deposited data", run_id="none",
            file_path="data/output/level_match_reference/subsample.csv"),
        rec("F_level_ref_rebuilt", "Rebuilt arrays: young-SD cohort difference belongs to the cohorts",
            "Young-SD difference and level-matched gaps with every cohort rebuilt from IDATs (SeSAMe)",
            "Rebuilding GSE73103 and E-Risk leaves them apart (difference -0.116 rebuilt vs -0.110 deposited); EPIC-Italy rebuilt "
            "keeps the halving (-0.170 -> -0.099 same donors).",
            system="human whole blood", data_source="GSE73103, E-Risk, EPIC-Italy rebuilt (SeSAMe QCDPB)",
            measure="young SD difference (pp); gap in SD, level / level and SD", comparison="deposited vs rebuilt, same donors",
            effect="GSE73103 deposited -0.160 (-0.172 to -0.143), rebuilt -0.193 (-0.207 to -0.173); E-Risk -0.050, rebuilt -0.077; "
                   "difference rebuilt -0.116 (-0.130 to -0.096), change -0.006 (-0.011 to +0.001); EPIC-Italy gap same donors "
                   "-0.170 (-0.256 to -0.103) / -0.099 (-0.163 to -0.062); GSE73103 ref -0.187 / -0.069; E-Risk ref -0.214 / -0.138; "
                   "children -0.207 / -0.191",
            direction_meaning="below zero = less spread / drifts less", result_kind="clear",
            n="185 GSE73103, 923 E-Risk, 712 EPIC-Italy arrays; 82,285 / 90,965 CpGs", axis="processing",
            mitotic_context="renewing tissue", run_id="none",
            file_path="data/output/level_match_reference_rsesame/gaps.csv"),
        # ---------------- ATAC variance ----------------
        rec("F_atac_pbmc", "PBMC accessibility spread: small shield after components",
            "Age slope of between-person accessibility spread at essential promoter peaks vs matched peaks",
            "In PBMC ATAC-seq housekeeping promoter peaks spread apart less with age than matched peaks once 5 components remove "
            "cell mix (-0.048 SD, p 0.02), about a fifth of methylation's size; raw not significant.",
            system="human peripheral blood mononuclear cells", data_source="GSE193140 bulk ATAC-seq (Morandini 2023)",
            measure="gap in SD on age slope of absolute residual accessibility", comparison="set peaks vs promoter peaks matched on island, accessibility decile, width",
            effect="housekeeping raw -0.03062868863822061 (p 0.1424287856071964), 5 components -0.04832459705780072 (p "
                   "0.01899050474762619); core-essential +0.017426559659979968 (p 0.66), -0.07844793813232158 (p 0.046476761619190406); "
                   "non-essential +0.20581134086142627 (p 0.26), +0.01851391243680401 (p 0.93)",
            direction_meaning="below zero = set spreads apart less with age", result_kind="mixed", n="157 donors aged 20-74; 12,811 peaks",
            axis="chromatin (accessibility)", mitotic_context="renewing tissue",
            caveats="one dataset; components may carry part of age; non-essential 32 peaks; permutation p only",
            run_id="none", file_path="data/output/atac_variance/gaps.csv"),
    ],
    "extension": [
        rec("F_mouse6_F_growth", "Shield share growth in six mouse tissues not ordered by turnover",
            "Per-mouse housekeeping shield share F per 10 months in six tissues",
            "F strengthens with age fastest in lung (-0.12) and kidney (-0.09), equally in blood and liver (-0.06), weakly in "
            "adipose, and not in muscle (-0.02, n.s.).",
            system="mouse blood, lung, kidney, liver, adipose, muscle", data_source="GSE120132 RRBS",
            measure="shield share F per 10 months", comparison="age slope per tissue, 0 or 5 components",
            effect="blood -0.06289247000287097 (p 0.0139); lung -0.12600604040895202; kidney -0.08913760110014707; liver "
                   "-0.07215238862452363; adipose -0.034910455118864966; muscle -0.022413548460971364 (p 0.18)",
            direction_meaning="more negative = shield share grows stronger with age", result_kind="mixed",
            n="28-40 mice per tissue", axis="tissue (turnover)", mitotic_context="mixed",
            robustness="5 components barely change it (blood -0.066, lung -0.121, muscle -0.023)", run_id="R10, R11",
            file_path="data/output/mouse_rrbs_tissues/age_effects.csv"),
        rec("F_sel_sim_change", "Simulated selection: constrained sites change far less",
            "Fitted change over life and drift slopes of 100 constrained vs 300 neutral simulated CpGs in four cell types",
            "In the virtual experiment constrained sites change as much as neutral ones without selection (post-mitotic, "
            "renewing neutral) but far less with selection (window change 0.08 vs 0.38; Cliff's delta -1.0).",
            system=SIM + ": post-mitotic, renewing neutral, renewing + selection, + replication errors",
            data_source="400 CpGs from a 16-year-old GSE41037 sample, Em 99 %", measure="window change, entropy slope, dispersion slope, Cliff's delta",
            comparison="constrained vs neutral sites, stratified permutation",
            effect="window change constrained/neutral: PM 0.35794319651554685/0.36504052402421494 (delta -0.154, p 0.089), RN "
                   "0.36292095835222654/0.3627220574912831, RS 0.08095279202926563/0.3774717411501368 (delta -1.0, p 0.000999), RS+E "
                   "0.12079788646924844/0.43593692993493893 (delta -1.0); dispersion slope matched diff RS -0.006440998062144035",
            direction_meaning="negative delta = constrained change less", result_kind="mixed", n="100 constrained, 300 neutral sites; 200 cells per sample",
            axis="intervention (selection), turnover", mitotic_context="simulated", caveats="parameters illustrative, not calibrated",
            run_id="none", file_path="data/output/extension_selection/constrained_vs_neutral.csv"),
        rec("F_sel_sim_rate", "Simulated selection: protection shows as a faster relaxation rate",
            "Fitted relaxation rate lambda of constrained vs neutral sites under selection",
            "Under selection constrained sites reach their plateau quickly, so their fitted rate is higher (0.072 vs 0.022 per "
            "step) while they move much less.",
            system=SIM, data_source="extension simulation", measure="relaxation rate lambda per step",
            comparison="constrained vs neutral", effect="RS median 0.07196856730011514 vs 0.022346337269165923 (delta +0.488, p 0.000999); "
                   "RS+E 0.07196856730011514 vs 0.02586416205275968; PM and RN equal (0.019306977288832496)",
            direction_meaning="higher = faster approach to equilibrium", result_kind="clear", n="100 vs 300 sites",
            axis="intervention (selection)", mitotic_context="simulated", run_id="none",
            file_path="data/output/extension_selection/constrained_vs_neutral.csv"),
        rec("F_sel_sim_clock", "Simulated selection lowers a post-mitotic clock's slope",
            "Slope and correlation of a post-mitotic-trained clock applied to simulated cell types",
            "A clock trained on post-mitotic cells keeps r 0.95-0.98 in every cell type but its slope drops with selection "
            "(0.70) and partly recovers with replication errors (0.79).",
            system=SIM, data_source="extension simulation", measure="Pearson r, slope of predicted on true age",
            comparison="post-mitotic vs renewing neutral vs selection vs selection + errors",
            effect="slope PM 0.87571404062667, RN 0.8744832811420892, RS 0.6977270550439726, RS+E 0.7948334818909506; r 0.9787, 0.9775, "
                   "0.9635, 0.9459",
            direction_meaning="slope below 1 = clock under-reads age", result_kind="descriptive", n="123 simulated samples each",
            axis="clock, turnover", mitotic_context="simulated",
            caveats="extension.md table gives RN 0.95; the CSV gives 0.874 (CSV followed)", run_id="none",
            file_path="data/output/extension_selection/clock_transfer.csv"),
        rec("F_atlas_clock_cpgs", "Clock CpGs are typical drifters, not the fastest",
            "Batch-adjusted drift of Horvath and PhenoAge clock CpGs vs level-matched CpGs in GSE41037 blood",
            "With batch held, Horvath CpGs gain entropy no faster than level-matched CpGs (p 0.60) and PhenoAge CpGs only weakly "
            "(entropy p 0.07, dispersion p 0.01); Horvath CpGs relax more slowly (p 0.024).",
            system="human whole blood", data_source="GSE41037 27k, 394 controls 16-88 y",
            measure="matched difference in entropy slope (bits/year), dispersion slope, relaxation rate",
            comparison="clock CpGs vs CpGs matched on young-baseline decile, 2000 stratified permutations",
            effect="Horvath entropy +0.00001623533737388618 (p 0.5962), dispersion +0.000013020120482936578 (p 0.577), rate "
                   "-0.02024871493693734 (p 0.024); PhenoAge entropy +0.00004969126903921968 (p 0.068), dispersion "
                   "+0.00004787678065886512 (p 0.0115), rate -0.004120877092599605 (p 0.60)",
            direction_meaning="above zero = clock CpGs drift faster", result_kind="mixed", n="394 donors; 353 Horvath, 513 PhenoAge CpGs",
            axis="clock", mitotic_context="renewing tissue",
            caveats="earlier unadjusted claim (Horvath p 0.004) withdrawn: batches confounded with age; p not corrected for six tests; "
                    "rate from fit_relaxation is unadjusted",
            run_id="none", file_path="data/output/atlas_real_data/clock_cpgs_vs_rest.csv"),
    ],
    "results_tables": [
        # ---------------- simulations of the paper (fig1, fig3) ----------------
        rec("F_sim_bulk_noise", "Bulk noise clock accuracy rises with noise level",
            "Accuracy of an elastic-net clock trained on simulated bulk samples aged only by Gaussian noise, by noise SD",
            "A clock trained on pure accumulating noise reads age poorly at sigma 0.01-0.025 (r near 0) and well from 0.1 "
            "upward (r 0.85-0.94), peaking near sigma 0.2.",
            system=SIM + " (bulk methylomes)", data_source="fig1_bulk noise sweep", measure="Pearson r, R2 of predicted vs true age",
            comparison="noise SD 0.01 to 0.5, two replicates",
            effect="sigma 0.01 r 0.08223585458979543 / -0.11762864712660367; 0.05 r 0.569151108628867; 0.1 r 0.869362086343122; 0.2 r "
                   "0.9277104465878876 / 0.935152366970736; 0.5 r 0.8896908585018393",
            direction_meaning="higher r = better age prediction", result_kind="descriptive", n="300 simulated samples per point",
            axis="noise level", mitotic_context="simulated", run_id="none", file_path="data/output/fig1_bulk/noise_sweep.csv"),
        rec("F_sim_bulk_features", "Bulk noise clock needs many features",
            "Accuracy of the bulk noise clock by number of simulated CpGs",
            "With 2 features the noise clock barely tracks age (r 0.12-0.29); accuracy grows with feature count to r 0.96 at 2,048.",
            system=SIM, data_source="fig1_bulk feature sweep", measure="Pearson r", comparison="2 to 2048 features",
            effect="2 features r 0.11845560614482387 / 0.2909640383968227; 32 r 0.547034929478269; 512 r 0.846078489612972; 2048 r "
                   "0.959944996651817 / 0.9571333842044553",
            direction_meaning="higher r = better age prediction", result_kind="descriptive", n="300 samples",
            axis="feature count", mitotic_context="simulated", run_id="none", file_path="data/output/fig1_bulk/feature_sweep.csv"),
        rec("F_sim_bulk_bounds", "Bounded noise needed for a noise clock",
            "Noise clock accuracy with unbounded, clipped or logit-bounded noise",
            "Without bounds the noise clock gives no estimate (NaN); clipped noise at sigma 0.05 gives r 0.98 and logit noise "
            "at 0.2 r 0.91.",
            system=SIM, data_source="fig1_bulk examples", measure="Pearson r", comparison="none vs clip vs logit bounds",
            effect="none NaN; clip r 0.9790662633774965; logit r 0.9144074158704507",
            direction_meaning="higher r = better age prediction", result_kind="descriptive", n="300 samples",
            axis="noise model", mitotic_context="simulated", run_id="none", file_path="data/output/fig1_bulk/examples.csv"),
        rec("F_sim_bulk_transfer", "Noise clock scales with the noise level it is applied to",
            "Predictions of a clock trained at sigma 0.2 applied to samples with other noise levels",
            "A clock trained at sigma 0.2 still ranks ages at other noise levels (r 0.83-0.91) but its slope scales with the "
            "noise: 0.26 at sigma 0.1, 1.26 at 0.4, 1.37 at 0.8.",
            system=SIM, data_source="fig1_bulk noise transfer", measure="Pearson r and slope of predicted on true age",
            comparison="sigma 0.1, 0.2 (trained), 0.4, 0.8",
            effect="r 0.874, 0.925, 0.913, 0.831; slope 0.264, 0.733, 1.263, 1.372; mean prediction at age 99: 23.4, 72.1, 141.7, 194.2",
            direction_meaning="slope above 1 = over-reads age", result_kind="descriptive", n="300 samples",
            axis="noise level", mitotic_context="simulated",
            caveats="r, slope and means computed at extraction from the per-sample predictions; no document reports them",
            run_id="none", file_path="data/output/fig1_bulk/noise_transfer.csv"),
        rec("F_sim_sc_em", "Single-cell binomial clock accuracy peaks at Em 99.9 %",
            "Accuracy of a clock on simulated single-cell binomial methylation by maintenance efficiency Em",
            "Clock accuracy is low at Em 90 % (r 0.49), near perfect at 99.9 % (r 0.999), and falls again at 99.995 % (r 0.85-0.88).",
            system=SIM + " (single-cell binomial methylation)", data_source="fig3_single_cell Em sweep", measure="Pearson r",
            comparison="Em 0.9 to 0.99995",
            effect="0.9 r 0.4880394033617232; 0.95 0.682613573823432; 0.99 0.9691213065840049; 0.999 0.9992768014069325; 0.9999 "
                   "0.965120605311777; 0.99995 0.8536281829594464 / 0.8762390207659038",
            direction_meaning="higher r = better age prediction", result_kind="descriptive", n="297 samples",
            axis="maintenance fidelity", mitotic_context="simulated", run_id="none",
            file_path="data/output/fig3_single_cell/em_sweep.csv"),
        rec("F_sim_sc_features_start", "Single-cell clock: few features suffice; equilibrium start fails",
            "Single-cell clock accuracy by feature count and by starting at the equilibrium level",
            "The single-cell clock reaches r 0.93 with 2 features and 0.999 with 512; started at the 0.5 equilibrium it reads "
            "nothing (r 0.03), started at 0.51 r 0.77.",
            system=SIM, data_source="fig3_single_cell feature sweep, equilibrium start", measure="Pearson r",
            comparison="2 to 2048 features; start 0.5 vs 0.51",
            effect="2 features r 0.9329428057673573; 512 r 0.9992031340581743; start 0.5 r 0.02589209379800801 (p 0.657); start 0.51 "
                   "r 0.7705104059109096",
            direction_meaning="higher r = better age prediction", result_kind="descriptive", n="297 samples",
            axis="feature count; starting level", mitotic_context="simulated", run_id="none",
            file_path="data/output/fig3_single_cell/equilibrium_start.csv"),
        rec("F_sim_sc_em_transfer", "Single-cell clock miscalibrates across Em",
            "Clock trained at Em 99.9 % applied to samples simulated at other Em",
            "Trained at 99.9 %, the clock ranks age at 99 % and 99.99 % (r 0.97, 0.98) but its slope is 4.4 and 0.11; at 95 % "
            "r 0.68.",
            system=SIM, data_source="fig3_single_cell Em transfer", measure="Pearson r and slope",
            comparison="Em 95, 99, 99.9 (trained), 99.99 %",
            effect="r 0.682, 0.969, 0.999, 0.980; slope 2.437, 4.441, 0.992, 0.108",
            direction_meaning="slope 1 = calibrated", result_kind="descriptive", n="297 samples", axis="maintenance fidelity",
            mitotic_context="simulated",
            caveats="r and slope computed at extraction from the per-sample predictions; no document reports them",
            run_id="none", file_path="data/output/fig3_single_cell/em_transfer.csv"),
        # ---------------- fig5 real data ----------------
        rec("F_gse41037_horvath", "Horvath CpG clock in GSE41037: r 0.88, poor calibration",
            "Elastic-net clock on Horvath's CpGs in GSE41037 blood, with and without cell correction",
            "A clock on Horvath CpGs reads age at r 0.88 (cell-corrected 0.84) but R2 only 0.07-0.10.",
            system="human whole blood", data_source="GSE41037 27k, 392 controls", measure="Pearson r, R2, median absolute error",
            comparison="Horvath CpGs vs cell-corrected",
            effect="r 0.8833346337053861 (R2 0.07162190504846422, MAE 7.80527131447041); cell-corrected r 0.8441688282823214 "
                   "(R2 0.0971276687665159)",
            direction_meaning="higher r = better", result_kind="descriptive", n="392 donors, 353 sites (95 nonzero)",
            axis="clock", mitotic_context="renewing tissue", run_id="none",
            file_path="data/output/fig5_real_data/summary.csv"),
        rec("F_gse41037_within_batch", "Clock accuracy differs across GSE41037 batches",
            "Horvath CpG clock accuracy within each processing batch",
            "Within batches r is 0.75, 0.86 and 0.51; batch 3 (mostly over 50) has R2 -8.8 and MAE 27 years.",
            system="human whole blood", data_source="GSE41037 27k, three processing datasets", measure="Pearson r, R2, MAE",
            comparison="batch 1, 2, 3",
            effect="r 0.7457978935449886, 0.858834198513817, 0.5098486209007372; R2 0.336, 0.009, -8.828770654807377; MAE 5.17, 6.13, "
                   "27.26018414867113; cell-corrected 0.666, 0.846, 0.464",
            direction_meaning="higher r = better", result_kind="descriptive", n="192, 105, 95 donors",
            axis="processing (batch)", mitotic_context="renewing tissue",
            caveats="batches confounded with age (CLAUDE.md section 8)", run_id="none",
            file_path="data/output/fig5_real_data/human_clock_within_batch.csv"),
        rec("F_gse41037_entropy_age", "Methylome entropy barely rises with age within batch",
            "Correlation of whole-methylome entropy with age within GSE41037 batches",
            "Within batches entropy correlates with age at r 0.17, 0.00 and 0.01; the pooled r is 0.05.",
            system="human whole blood", data_source="GSE41037 27k", measure="Pearson r of sample entropy with age",
            comparison="within each batch",
            effect="batch 1 r 0.17207388598841136; batch 2 0.0029158746228569164; batch 3 0.010285550863795569",
            direction_meaning="above zero = entropy rises with age", result_kind="null", n="193, 105, 96 donors",
            axis="age", mitotic_context="renewing tissue", caveats="pooled r 0.05 from CHANGELOG", run_id="none",
            file_path="data/output/fig5_real_data/human_entropy_within_batch.csv"),
        rec("F_gse41037_random", "Random-CpG clocks read age, permuted ones do not",
            "Clocks from random CpG subsets with true vs permuted ages in GSE41037",
            "Clocks on random CpGs reach r 0.28-0.70 with true ages, against 0.004-0.066 with permuted ages.",
            system="human whole blood", data_source="GSE41037 27k", measure="Pearson r",
            comparison="100, 500, 2000, 5000 random sites; true vs permuted ages, 3 replicates",
            effect="true: 100 sites 0.6053525467774089, 0.27685234863369107, 0.2815949664322872; 2000 sites 0.6980376822057086; 5000 "
                   "0.5073926245642121 to 0.6007446209496533; permuted 0.004191049475654441 to 0.06573241250120833",
            direction_meaning="higher r = better", result_kind="clear", n="392 donors", axis="clock (feature choice)",
            mitotic_context="renewing tissue", caveats="pooled across confounded batches", run_id="none",
            file_path="data/output/fig5_real_data/human_random_cpgs.csv"),
        rec("F_dolphin_clocks", "Dolphin stochastic clock: empirical Em/Ed works, universal Em fails",
            "Stochastic clocks for 48 dolphins on the mammalian array",
            "A clock with empirical per-site Em/Ed reads relative age at r 0.88; with a universal Em 99 % it fails (r 0.06, R2 -2.26).",
            system="bottlenose dolphin blood", data_source="mammalian array, 37,554 CpGs", measure="Pearson r, R2",
            comparison="clock 3 (empirical Em/Ed) vs clock 4 (universal Em 99 %)",
            effect="clock 3 r 0.8810418586965378 (R2 0.49355705451797316); clock 4 r 0.05780755736714906 (p 0.696, R2 -2.264271669368341)",
            direction_meaning="higher r = better", result_kind="mixed", n="48 dolphins",
            axis="species, clock", mitotic_context="renewing tissue", run_id="none",
            file_path="data/output/fig5_real_data/summary.csv"),
        # ---------------- RNA ----------------
        rec("F_rna_gtex_mean", "GTEx RNA: housekeeping level changes less outside brain",
            "Housekeeping minus matched |age slope| of mean expression, class minus brain, GTEx v10",
            "GTEx spread contrasts include zero, but the mean-level contrast excludes it: housekeeping genes change level less "
            "with age outside brain (renewing -0.09, slow -0.07).",
            system="47 human tissues", data_source="GTEx v10 RNA-seq", measure="gap in SD on absolute age slope of mean expression",
            comparison="tissue class minus brain; covariates or 5 age-free components",
            effect="renewing - brain -0.08731290939333247 (-0.17434950514225597 to -0.004616453963441599); slow - brain "
                   "-0.07394453563681894 (-0.14182952533506754 to -0.010033090696807325); with components -0.055137274468354674 "
                   "(-0.11068865064374304 to -0.002996930932502588), -0.07331901720330747 (-0.11605462882998964 to -0.029750334796200692); "
                   "dispersion renewing - brain -0.11639408740845511 (-0.25501893320637686 to 0.02711739578808277)",
            direction_meaning="below zero = class changes less than brain", result_kind="mixed", n="47 tissues, 70 donors per resample",
            axis="tissue", mitotic_context="mixed", run_id="none", file_path="data/output/rna_gtex/contrasts.csv"),
        rec("F_rna_rodent_nonessential", "Rodent RNA: non-essential genes gain spread outside brain",
            "Non-essential minus matched spread gain, renewing minus brain, mouse and rat atlases",
            "Non-essential genes go the other way from housekeeping genes in both rodents (mouse renewing - brain +0.54, rat "
            "+0.32), while core-essential follow housekeeping in mouse (-0.18).",
            system="mouse 24 tissues, rat 23 tissues", data_source="GSE314817, GSE314970 RNA atlases",
            measure="gap in SD on spread-gain slope, class minus brain", comparison="renewing minus brain",
            effect="non-essential mouse +0.54 (+0.18 to +0.89), rat +0.32 (+0.03 to +0.61); core-essential mouse -0.18 (-0.34 to -0.06), "
                   "with components -0.16 (-0.22 to -0.10)",
            direction_meaning="above zero = more spread gain than in brain", result_kind="clear", n="56 mice, 32 rats per resample",
            axis="essentiality, tissue", mitotic_context="mixed",
            caveats="numbers copied from docs/extension.md (section on RNA spread)", run_id="none",
            file_path="data/output/rna_rodents/contrasts.csv"),
    ],
}

# Each record goes under the document its numbers were copied from (the draft above groups them by topic).
_SOURCE = {
    "run_log": ["F_probe_design"],
    "changelog": ["F_identity_entropy_link", "F_read_entropy_composition", "F_solo_loss_arrest", "F_solo_shield_chip",
                  "F_solo_timing", "F_solo_nonessential", "F_solo_context", "F_level_match_floor", "F_level_match_youngsd",
                  "F_level_ref_adult", "F_level_ref_youngsd", "F_level_ref_rebuilt"],
    "extension": ["F_rna_rodent_nonessential"],
}
_BY_TAG = {tag: r for recs in _DRAFT.values() for tag, r in recs}
assert len(_BY_TAG) == sum(len(v) for v in _DRAFT.values()), "duplicate tag"
_placed = {t for tags in _SOURCE.values() for t in tags}
RECORDS = {key: [(t, _BY_TAG[t]) for t in _SOURCE.get(key, [])] for key in ("run_log", "changelog", "extension")}
RECORDS["results_tables"] = [(t, r) for t, r in _BY_TAG.items() if t not in _placed]
