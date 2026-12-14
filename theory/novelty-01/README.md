# Novelty of the draft's claims: asta-theorizer qualified novelty, run 01 (2026-12-14)

Asked by antonkulaga (2026-12-14): "apply novelty scoring according to asta-theorizer to our draft".

## Method

- The library's qualified novelty evaluation (`src/EvaluationQualifiedNovelty.py`, asta-theorizer at bb3a1b2).
  Each claim is judged against each prior paper on seven novelty types: phenomenon/effect, explanatory/mechanistic,
  unification, generalisation/scope, constraint/limitation, conceptual reframing, empirical synthesis. Each type
  gets a degree: `explicit_established`, `explicit_peripheral`, `implicit_assumed`, `derivable_unstated`,
  `genuinely_new`. The per-paper judgements are then aggregated into one per claim. The library's binarisation
  counts the last two degrees as novel and the rest as not.
- **No model API was called.** The cluster has no key. Four Claude agents followed the library's two prompts (one
  paper, aggregated) and its output fields by hand, two claims each. A type the claim makes no assertion of is null,
  and the library leaves nulls out of its counts.
- Claims: `claims.json`, eight statements from the draft's Abstract and Results.
- Prior papers: 21. The first 19 are the theory run's literature (`../run-01/literature/md/`). Four of them are
  abstract only: Crofts 2026, Landan 2012, Teschendorff 2010 and West 2013. The other two are Rud et al. 2021
  (PMC8439480) and Moqri et al. 2024 (PMC11250797), whose texts are in `papers/`, untracked. **The verdicts hold
  against these 21 papers only.** The Sotos, Weaver and Kabuki literature, and the 17-tissue atlas preprint named in
  `docs/NOVELTY_REVIEW.md`, were not read.

## Aggregated degree per claim

| Claim | Phenomenon | Mechanism | Unification | Scope | Limitation | Reframing | Synthesis |
|---|---|---|---|---|---|---|---|
| C1 shield vs matched CpGs, 65 mammals | established | – | – | derivable | – | established | derivable |
| C2 shield follows same-sample expression | derivable | established | derivable | derivable | derivable | derivable | derivable |
| C3 broad, constitutive use; own-tissue genes unshielded | derivable | derivable | derivable | established | **new** | derivable | derivable |
| C4 division sets drift's pace, shield needs no division | **new** | derivable | derivable | established | **new** | derivable | established |
| C5 per-person shield, epiTOC2, within-person rise | derivable | derivable | established | derivable | derivable | peripheral | derivable |
| C6 Tet3 loss removes the shield; writer syndromes keep it | **new** | derivable | – | derivable | derivable | derivable | – |
| C7 methylation-only: no RNA or accessibility shield | **new** | – | – | – | **new** | – | – |
| C8 not Polycomb drift; replication timing explains little | **new** | derivable | – | – | derivable | established | – |

"established" is explicit_established, "peripheral" explicit_peripheral, "derivable" derivable_unstated, "new"
genuinely_new, and "–" null.

## Reading

- **The headline phenomenon (C1) is not novel by this method.** Rud et al. 2021 showed that essential genes keep
  their methylation better, between cell lines and between crypts of one person. Teschendorff, West and Beck 2013
  stated that housekeeping genes are more protected from drift. What the draft adds is matching on island status
  and starting level, plus the scale (56 series, 65 mammals). The method scores both as derivable extensions. The
  paper's novelty therefore lies in what the shield is and is not, not in its existence.
- **The genuinely new parts:**
  - the shield needs no division, and contact-inhibited and post-mitotic cells keep it (C4). This contradicts Rud
    2021's account that it is selection in dividing cells;
  - own-tissue genes carry no shield (C3);
  - Tet3 loss removes it (C6);
  - it is absent from RNA and chromatin-accessibility spread (C7);
  - it is not Polycomb drift (C8).
- **The most limiting prior work, per claim:**
  - C2: Day 2013 (expression protects) and Endicott 2022 (expression protects late-replicating CpGs in culture);
  - C4: Endicott 2022 (loss slows with division and mostly stops when division is blocked) and Vaidya 2023 (drift
    scales with stem-cell turnover);
  - C5: Tong 2024 (drift tracks epiTOC2, not biological-age clocks, after immune fractions);
  - C6: Krepelova 2025 (TET2 and TET3 keep gut promoters unmethylated);
  - C8: Moqri 2024 (most age-related gain sits at PRC2 low-methylated regions) and Day 2013 and Slieker 2016
    (drift split into Polycomb and active classes).

## Files

`claims.json`; `C1.json` to `C8.json`, each with the claim, the per-paper results for all 21 papers, the aggregate and
the binary map.
