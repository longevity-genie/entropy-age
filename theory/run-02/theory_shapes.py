"""Shapes of the theories of run 02, written by hand in the form of the library's two theory prompts.

- Accuracy-focused (theorizer/Legacy.py build_theory_accuracy_focused, i.e.
  src/TheorizerProcessing.py build_theory_from_results_single_theory_reflection4): each law carries its
  statement, a plain-language version, domain and scope, special cases, supporting evidence, conflicting
  evidence, evidence it leaves unaccounted for, and qualitative or quantitative.
- Novelty-focused (Legacy.build_theory_novelty_focused, i.e. ..._reflection4_nonsafebasin, "basin-breaking"):
  each law must commit to one side of a FORK, give a NUMERIC THRESHOLD, make a NEGATIVE prediction, name one
  DISCRIMINATING EXPERIMENT and say what outcome FALSIFIES it, without hedging words; at least two supporting
  records per law.

Both prompts cap a theory at three laws (max_laws_per_theory=3). Evidence cites records by tag; build.py swaps
tags for store uuids and refuses a law with fewer than two supporting records.

Sign conventions: a gap below zero means the gene set drifts less than matched look-alike CpGs; F (per-person
shield share) more negative = stronger shield; B = drift at look-alikes; A = the set's own deviation
(F = (A - B) / B).
"""

MAX_LAWS = 3
# Titles a reader understands on their own; the one-letter query ids stay internal (module names, cross-references).
QUERY_TITLES = {
    "d": "Why some promoters drift less",
    "b": "Clocks, drift and each other",
    "a": "What sets the rate of drift",
    "c": "Interventions, disease and death",
    "e": "Results no other question covers",
}


def display_name(query, objective, name):
    """The stored and exported theory title: question, objective, then the theory's own name."""
    return f"{QUERY_TITLES[query]}, {objective}-focused: {name}"
HEDGES = ("generally", "often", "tends to", "in many cases", "is associated with")


def ev(text, *tags):
    return {"text": text, "uuids": list(tags)}


def law(name, statement, plain, scope, support, conflict=(), unaccounted=(), special=(), kind="qualitative",
        novel=None):
    """A law in the accuracy-focused shape."""
    out = {"statement_name": name, "theory_statement": statement, "theory_statement_plain_language": plain,
           "domain_scope": scope, "special_cases": list(special), "supporting_evidence": list(support),
           "conflicting_evidence": list(conflict), "unaccounted_for": list(unaccounted), "qual_or_quant": kind}
    if novel:
        out["novelty_evaluation"] = novel
    return {"law": out}


def nlaw(name, fork, statement, threshold, negative, experiment, falsifies_if, scope, support, conflict=(),
         unaccounted=(), special=(), kind="mixed"):
    """A law in the novelty-focused (basin-breaking) shape: the statement names its fork, threshold and negative
    prediction, and the law carries its discriminating experiment and falsifier."""
    text = f"FORK: {fork} THRESHOLD: {threshold} NEGATIVE PREDICTION: {negative} LAW: {statement}"
    lowered = text.lower()
    used = [h for h in HEDGES if h in lowered]
    if used:
        raise ValueError(f"{name}: hedging words the novelty prompt forbids: {used}")
    out = {"statement_name": name, "theory_statement": text, "domain_scope": scope, "special_cases": list(special),
           "supporting_evidence": list(support), "conflicting_evidence": list(conflict),
           "unaccounted_for": list(unaccounted), "qual_or_quant": kind,
           "discriminating_experiment": experiment, "falsifies_if": falsifies_if}
    return {"law": out}


def existing(classification, resembles, what_exists, what_new):
    return {"likely_classification": classification, "references": resembles,
            "what_already_exists": what_exists, "what_is_novel": what_new,
            "classification_explanation": "Compared with run 01 of this project (theory/README.md) after induction."}


def theory(query, objective, name, plain, description, laws, likely=(), unknown=(), negative=(), special=(),
           exists=None):
    """One theory, labelled with its query and objective in its name and in two extra keys."""
    if len(laws) > MAX_LAWS:
        raise ValueError(f"{name}: {len(laws)} laws; the library's prompts allow {MAX_LAWS}")
    out = {"theory_name": name, "theory_name_plain_language": plain,
           "theory_description": description, "theory_statements": list(laws),
           "new_predictions_likely": list(likely), "new_predictions_unknown": list(unknown),
           "negative_experiments": list(negative), "special_cases": list(special),
           "query_id": query, "objective": objective}
    if exists:
        out["existing_theory"] = exists
    return out
