"""The extraction schema of run 02 (bottom-up), and a helper that writes one record in its shape.

Run 02 takes only the project's own measured results as evidence: the tracked result tables
(data/output/*/*.csv), the run log (docs/RUN_LOG.md) and the result paragraphs of docs/CHANGELOG.md and
docs/extension.md. Each record is one measured effect. The schema names no theory and no mechanism: the
slots describe what was measured, where, against what, and along which axis it varies, so that patterns
can be read across records before any explanation is chosen.

The record shape follows the library's extraction prompt (src/SchemaExtractionQueue.py): name_short,
name_full, brief_description, citation_title, mention_or_use, then one key per schema slot.
"""

QUERY = (
    "From the project's own measured results only, induce explanatory theories of how age-related DNA "
    "methylation drift (entropy, spread, discordance, signed change) differs between groups of CpGs, genes, "
    "cells, tissues, species, people and culture conditions: which regularities recur across the results, "
    "along which gradients (tissue, cell type, species, division, expression, chromatin, age, level), where they "
    "fail, and which results are anomalous."
)

EXTRACTION_QUERY = (
    "Extract each distinct measured effect reported by the project: one record per effect, with the system, data "
    "source, measure, comparison, the effect size with its sign and interval copied from the document or table, "
    "what the sign means, the sample size, the run id (R-number) and the path of the result table. Include null "
    "and negative results and results that contradict others."
)

SCHEMA = [
    {"name": "system", "type": "str",
     "description": "Species, tissue, cell type or culture system in which the effect was measured."},
    {"name": "data_source", "type": "str",
     "description": "Study or accession, platform (450k, EPIC, mammalian array, RRBS, WGBS, RNA-seq) and processing "
                    "(deposited values or rebuilt from raw files)."},
    {"name": "measure", "type": "str",
     "description": "The quantity: e.g. gap on the relative-entropy age slope in SD, shield share F, look-alike drift B, "
                    "signed shift S, odds ratio, partial correlation, rate per doubling."},
    {"name": "comparison", "type": "str",
     "description": "The contrast: set against matched CpGs, tissue against tissue, arm against arm, with and without a "
                    "covariate held."},
    {"name": "effect", "type": "str",
     "description": "The effect size with its sign and interval, copied from the document or table."},
    {"name": "direction_meaning", "type": "str", "description": "What the sign means."},
    {"name": "result_kind", "type": "str",
     "description": "One of: clear (interval excludes the null), null (interval includes the null), reversed (opposite "
                    "to the project's usual direction), mixed (differs between variants), descriptive (no interval)."},
    {"name": "n", "type": "str", "description": "Donors, animals, cultures, arrays, species or groups."},
    {"name": "axis", "type": "str",
     "description": "The variable along which this effect is a point: tissue, cell type, species, lifespan, division or "
                    "doublings, arrest, expression, chromatin, essentiality, methylation level, age, sex, intervention, "
                    "genotype, disease, clock, outcome, processing, composition, molecule level."},
    {"name": "mitotic_context", "type": "str",
     "description": "Renewing tissue, post-mitotic, dividing culture, arrested culture, mixed, or not applicable."},
    {"name": "robustness", "type": "str",
     "description": "Checks the effect survived or failed: chip, rebuild from raw files, floor, composition, placebo."},
    {"name": "caveats", "type": "str", "description": "Limits stated in the source."},
    {"name": "run_id", "type": "str", "description": "The run log's R-number(s), or 'none' if the source names none."},
    {"name": "file_path", "type": "str",
     "description": "Repository path of the result table (data/output/<figure>/<file>.csv), or the document section."},
]

SLOTS = [s["name"] for s in SCHEMA]
RESULT_KINDS = {"clear", "null", "reversed", "mixed", "descriptive"}


def rec(tag, name_short, name_full, brief_description, **slots):
    """One record in the engine's shape; `tag` is this run's own handle for citing it in theories."""
    unknown = set(slots) - set(SLOTS)
    if unknown:
        raise ValueError(f"{tag}: unknown slots {sorted(unknown)}")
    kind = slots.get("result_kind")
    if kind not in RESULT_KINDS:
        raise ValueError(f"{tag}: result_kind {kind!r} not in {sorted(RESULT_KINDS)}")
    for required in ("effect", "run_id", "file_path", "system", "measure"):
        if not slots.get(required):
            raise ValueError(f"{tag}: slot {required} is required")
    record = {"name_short": name_short, "name_full": name_full, "brief_description": brief_description,
              "citation_title": "here", "mention_or_use": "use"}
    for slot in SLOTS:
        record[slot] = slots.get(slot, "not stated")
    return tag, record
