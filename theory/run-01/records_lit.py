"""Records written by hand from the literature of run 01 (Workflow 5: no model calls).

Numbers are copied from each paper's markdown in literature/md/. Four papers are abstract-only (no
open full text reachable): West 2013, Teschendorff 2010, Landan 2012, Crofts 2026; their records
say so in `caveats`.
"""

from schema import rec

ABSTRACT_ONLY = "abstract only: no open-access full text was available"

LIT_RECORDS = {
    "teschendorff2013_thrift": [
        rec("L1_thrift", "Epigenetic thrift", "Drift spares core housekeeping functions (review)",
            "Review proposing that epigenetic drift affects most of the genome, that a tissue-independent component targets stem-cell differentiation (Polycomb) genes, and that drift may be a case of 'epigenetic thrift' or bet-hedging.",
            system="human tissues (review)", bears_on="prior work; Polycomb programme; activity coupling"),
        rec("L1_cancer", "Drift aggravated in cancer", "Age DNAm signatures are aggravated in cancers and precursors",
            "Cancers and precursor lesions exhibit aggravated age DNAm signatures; age-associated gains target developmental genes overlapping environmental risk-factor and disease signatures.",
            bears_on="outcomes; Polycomb programme"),
    ],
    "west2013_connectivity": [
        rec("L2_periphery", "Drift at network periphery", "Age-associated drift falls on low-connectivity genes",
            "Age-associated epigenetic drift occurs preferentially in genes at peripheral network positions of exceptionally low connectivity, unlike longevity, disease and expression-ageing genes.",
            system="human (protein interaction network)", caveats=ABSTRACT_ONLY, bears_on="prior work; selection/essentiality"),
    ],
    "day2013_tissue_drift": [
        rec("L3_expressed", "Expression protects", "Tissue-specific expression and age-associated CpGs",
            "Across 283 blood, brain, kidney and muscle samples, age-associated CpGs are associated with poorly expressed genes; tissue-specific gene expression may protect against common age-dependent methylation; common age CpGs gain methylation, tissue-specific ones outside islands lose it.",
            system="human blood, brain, kidney, skeletal muscle", data_source="methylation arrays", n="283 samples",
            activity_context="tissue expression; chromatin states (poised vs active)", bears_on="activity coupling"),
        rec("L3_chromatin", "Poised vs active", "Common and tissue-specific age effects follow chromatin",
            "Common age effects reflect poised chromatin and tissue-specific ones active chromatin; increasingly methylated CpGs lie further from CTCF sites and within lamina-associated domains; a simple drift model is insufficient.",
            bears_on="Polycomb programme; activity coupling"),
    ],
    "slieker2016_variability": [
        rec("L4_avmp", "Age-variable positions", "6366 age-related variably methylated positions in blood",
            "In 3295 blood profiles 6366 aVMPs were found, enriched at Polycomb-repressed regions and associated in trans with PRC2 component expression; trans-associated aVMPs gain methylation at PRC2-marked islands or lose it at enhancers.",
            system="human whole blood", n="3295 profiles (2044 with RNA-seq)", effect="6366 aVMPs", bears_on="Polycomb programme"),
    ],
    "endicott2022_replitali": [
        rec("L5_solo", "Replication drives PMD loss", "Solo-WCGW loss tracks population doublings",
            "Loss of methylation at PMD solo-WCGWs tracks cumulative population doublings in primary culture; cell-cycle deceleration proportionally slows it; mitomycin C arrest halts it; loss continues after TERT immortalisation; ambient oxygen increases the rate over low oxygen.",
            system="human primary cells in culture", mitotic_context="dividing vs arrested", bears_on="division; replication"),
        rec("L5_replitali", "RepliTali", "A model of cumulative replicative history",
            "RepliTali estimates relative cumulative replicative histories of human cells.", bears_on="clocks; division"),
    ],
    "vaidya2023_entropy_division": [
        rec("L6_stem", "Stem and non-stem identical", "Ageing DNAm changes in mouse intestinal stem cells",
            "Age-related DNA methylation changes are identical in intestinal stem and non-stem cells, affect most prominently CpG islands and correlate weakly with gene expression; entropy (Jensen-Shannon) affects up to 25 % of detectable CpGs.",
            system="mouse intestinal stem cells", bears_on="division; activity coupling (weak)"),
        rec("L6_turnover", "Entropy follows turnover", "Entropy change correlates with stem-cell division rate across tissues",
            "In seven further tissues (heart, kidney, muscle, lung, liver, spleen, blood) age-related entropy correlates strikingly with tissue-specific stem-cell division rates; drift and entropy are primarily caused by stem-cell replication.",
            system="mouse tissues", mitotic_context="tissues of different turnover", bears_on="division"),
    ],
    "tong2024_stochastic_clocks": [
        rec("L7_stoch", "Stochastic share of clocks", "How much clock accuracy a stochastic process explains",
            "In over 22,770 samples from 25 cohorts about 66-75 % of Horvath's clock accuracy could be driven by a stochastic process, 90 % for Zhang's clock and 63 % for PhenoAge.",
            n="22,770 samples, 25 cohorts", effect="66-75 %, 90 %, 63 %", bears_on="clocks"),
        rec("L7_covid", "Non-stochastic acceleration", "PhenoAge acceleration in COVID-19 and smokers is non-stochastic",
            "Horvath's acceleration in males and PhenoAge's in severe COVID-19 and smokers are driven by non-stochastic processes; the stochastic rate is unchanged.",
            bears_on="clocks; composition"),
    ],
    "meyer2024_stochastic_variation": [
        rec("L8_sim", "Stochastic clocks", "Accumulating stochastic variation suffices for clocks",
            "Purely simulated accumulating stochastic variation with a ground state is sufficient to build ageing clocks; constrained to [0,1] the prediction is almost perfect, unconstrained it fails; first- and second-generation clocks are compatible with it.",
            bears_on="clocks; null model of drift"),
    ],
    "hollmann2020_clonal_culture": [
        rec("L9_clonal", "Clonal decline in culture", "Barcoded MSC, iPSC and iMSC cultures",
            "The clonal composition of primary MSCs and iPSCs gradually declined during expansion; iMSCs became oligoclonal early; clonal dynamics were not clearly reflected by stochastically acquired DNA methylation patterns.",
            system="human MSCs, iPSCs, iMSCs in culture", mitotic_context="dividing culture", bears_on="selection (clonal sweeps in culture)"),
    ],
    "seeboth2020_outliers": [
        rec("L10_outliers", "Outlier burden", "Epigenetic outlier burden and age",
            "Log10 outlier burden rose with age in Generation Scotland (N = 7010, beta 0.0091, p < 2e-16); confounders included white-blood-cell proportions, BMI, smoking and batch; not related to age-related disease, not heritable (4.4 %); survival meta-analysis HR 1.12 (1.02-1.21), p 0.021, not significant after correction.",
            system="human blood", n="7010; 430; 898", effect="as stated", bears_on="technical artefact; composition; outcomes"),
    ],
    "yang2016_epitoc": [
        rec("L11_epitoc", "epiTOC", "A mitotic-like clock from Polycomb-target promoter CpGs",
            "epiTOC uses promoter CpGs at Polycomb target genes unmethylated in 11 fetal tissues; their gain defines a tick rate correlating with estimated stem-cell division rates; it is accelerated in cancer, precancerous lesions and carcinogen-exposed epithelium.",
            bears_on="clocks; Polycomb programme; division"),
    ],
    "zhou2018_solo_wcgw": [
        rec("L12_pmd", "PMD hypomethylation", "Solo-WCGW loss in PMDs tracks mitotic history",
            "Solo-WCGW CpGs in PMDs show hypomethylation in almost all healthy tissues, increasing with age from fetal development and tracking cell divisions; late replication leads to lifelong progressive loss.",
            data_source="WGBS, 39 tumours, 343 human and 206 mouse datasets", bears_on="division; replication timing"),
    ],
    "teschendorff2020_epitoc2": [
        rec("L13_epitoc2", "epiTOC2", "epiTOC2 estimates stem-cell divisions",
            "epiTOC2 estimates of intrinsic stem-cell division rate agree with experiment (Pearson 0.92, R2 0.85, P 3e-6); HypoClock's do not (0.30, R2 0.09, P 0.29); solo-WCGW loss is significant only under high replicative stress.",
            effect="r 0.92 vs 0.30", bears_on="clocks; division"),
    ],
    "teschendorff2010_polycomb": [
        rec("L14_pcgt", "Polycomb targets gain", "Stem-cell Polycomb targets become methylated with age",
            "Stem-cell Polycomb group target promoters are far more likely to gain methylation with age than non-targets (OR 5.3, 3.8-7.4, P < 1e-10) in blood of 261 women, validated in seven datasets.",
            system="human whole blood and other tissues", n="261 women; 900 validation samples", effect="OR 5.3", caveats=ABSTRACT_ONLY,
            bears_on="Polycomb programme"),
    ],
    "jenkinson2017_entropy": [
        rec("L15_entropy", "Methylation entropy and chromatin", "Energy landscapes and Shannon entropy from WGBS",
            "Methylation stochasticity measured as Shannon entropy associates with chromatin structure; entropy increased with ageing in skin and blood but not in cell culture, where passage inaccurately models ageing stochasticity.",
            data_source="WGBS", bears_on="single-molecule entropy; culture as a model"),
    ],
    "krepelova2025_tet_iron": [
        rec("L16_tet", "TET-driven intestinal drift", "Iron, TET and clonality drive intestinal drift",
            "An ageing and colon-cancer-associated drift originates in intestinal stem cells, is cell-intrinsic and non-mitotic, expands via crypt clonality and fission, and is driven by inflammation and reduced Wnt signalling that dysregulate iron metabolism and impair TET activity.",
            system="human colon; mouse intestinal epithelium", bears_on="TET/removal kinetics; clonal spread"),
    ],
    "nachun2021_chip_clocks": [
        rec("L17_chip", "CHIP accelerates clocks", "Clonal haematopoiesis and epigenetic age acceleration",
            "In 5522 persons CHIP was associated with age acceleration from 1.31 years (GrimAge) to 3.08 years (EEAA); TET2 carriers had greater acceleration than DNMT3A carriers for Hannum; CHIP with Hannum and GrimAge acceleration had HR 2.90 for mortality.",
            n="5522", effect="as stated", bears_on="clonal selection; clocks; outcomes"),
    ],
    "landan2012_epipolymorphism": [
        rec("L18_epipoly", "Epipolymorphism", "Stochastic local aberrations in evolving fibroblasts",
            "Over 300 generations of immortalised fibroblasts, changes in average methylation occur through a stochastic stream of local uncorrelated aberrations; deterministic remodelling emerges at loci that lose or gain resistance to methylation accumulation, correlated with histone modification and CTCF occupancy.",
            mitotic_context="dividing culture", caveats=ABSTRACT_ONLY, bears_on="activity coupling (resistance to methylation); single-molecule"),
    ],
    "crofts2026_scarlet": [
        rec("L19_scarlet", "SCARLET", "Stem-cell dynamics explain lifespan scaling",
            "SCARLET models methylation change through haematopoietic stem-cell divisions; accelerated individuals show reduced stem-cell pool size to division rate (N/s); across 11 mammals N/s scales with lifespan, suggesting stem-cell dynamics rather than maintenance efficiency drive the methylation-rate to lifespan relation.",
            caveats=ABSTRACT_ONLY, bears_on="species; division; clocks"),
    ],
}
