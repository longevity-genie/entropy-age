"""The extraction schema of run 01, and a helper that writes one record in its shape."""

QUERY = (
    "Build explanatory theories of why, with age, the promoters of essential and housekeeping genes drift less "
    "than CpGs of the same CpG-island status and starting methylation level (the 'shield'), and of where this "
    "shield holds and where it weakens: its link to promoter expression and chromatin, to cell division and "
    "replication, to TET activity, to array chip and processing, to tissue, cell type and species, to lung "
    "disease, to mitotic and other epigenetic clocks, to single-molecule entropy, and to cancer and mortality."
)

EXTRACTION_QUERY = (
    "Extract each distinct quantitative result that bears on age-related DNA methylation drift, its protection "
    "at active or essential promoters, and the mechanisms proposed for either. Copy every number from the "
    "document and state its direction (which sign means more drift or less protection)."
)

SCHEMA = [
    {"name": "system", "type": "str",
     "description": "Species, tissue, cell type or culture system in which the result was measured."},
    {"name": "data_source", "type": "str",
     "description": "Study, accession, platform (450k, EPIC, mammalian array, RRBS, WGBS, RNA-seq) and processing "
                    "(deposited values or rebuilt from raw files)."},
    {"name": "measure", "type": "str",
     "description": "What was measured: e.g. housekeeping gap on the relative-entropy age slope in SD, shield share F, "
                    "look-alike drift B, signed shift S, odds ratio, correlation, loss rate."},
    {"name": "comparison", "type": "str",
     "description": "The contrast: set against matched CpGs, tissue against tissue, mutant against wild type, with and "
                    "without a covariate in the matching, and so on."},
    {"name": "effect", "type": "str",
     "description": "The effect size with its sign and interval, copied from the document."},
    {"name": "direction_meaning", "type": "str",
     "description": "Which sign means more drift, less protection, higher risk, etc."},
    {"name": "n", "type": "str", "description": "Sample size: donors, animals, cultures, groups, species."},
    {"name": "mitotic_context", "type": "str",
     "description": "Mitotic history of the cells: renewing tissue, post-mitotic, dividing culture with doublings, "
                    "arrested culture, mixed, or not applicable."},
    {"name": "activity_context", "type": "str",
     "description": "Chromatin state, expression or accessibility information held or measured, if any."},
    {"name": "robustness", "type": "str",
     "description": "Checks the result survived or failed: chip intercepts, rebuild from raw files, off-floor CpGs, "
                    "composition, placebo sets, resampling."},
    {"name": "caveats", "type": "str", "description": "Limits stated by the document."},
    {"name": "bears_on", "type": "str",
     "description": "Which question the result bears on: shield presence, activity coupling, division/replication, "
                    "selection, TET/removal kinetics, Polycomb programme, clocks, outcomes, technical artefact, "
                    "composition, species, data availability."},
]

SLOTS = [s["name"] for s in SCHEMA]


def rec(tag, name_short, name_full, brief_description, **slots):
    """One record in the engine's shape; `tag` is this run's own handle for citing it in theories."""
    unknown = set(slots) - set(SLOTS)
    if unknown:
        raise ValueError(f"{tag}: unknown slots {sorted(unknown)}")
    record = {"name_short": name_short, "name_full": name_full, "brief_description": brief_description,
              "citation_title": "here"}
    for slot in SLOTS:
        record[slot] = slots.get(slot, "not stated")
    return tag, record
