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
- Prior papers: 25. The first 19 are the theory run's literature (`../run-01/literature/md/`). Then come Rud et al. 2021
  (PMC8439480) and Moqri et al. 2024 (PMC11250797). Four were added on 2026-12-14, in full:
  - Martin-Herranz et al. 2019, Genome Biol, Sotos (NSD1) clock screen, which also covers Kabuki and Weaver
    (PMC6693144, https://doi.org/10.1186/s13059-019-1753-9);
  - Jeffries et al. 2019, Genome Res, clocks in TBRS (DNMT3A), Sotos and Kabuki (KMT2D)
    (PMC6633263, https://doi.org/10.1101/gr.243584.118);
  - Choufani et al. 2020, Am J Hum Genet, EZH2 (Weaver) methylation signature; it has no age analysis
    (PMC7212265, https://doi.org/10.1016/j.ajhg.2020.03.008);
  - Jacques et al. 2026, Nat Aging, "Meta-analysis of DNA methylation aging signatures in 17 human tissues"
    (PMC13375584, https://doi.org/10.1038/s43587-026-01164-5). This is the published version of the bioRxiv preprint
    "DNA Methylation Ageing Atlas Across 17 Human Tissues" (https://doi.org/10.1101/2025.07.21.665830), with the same
    authors. Europe PMC holds the preprint as abstract only, and bioRxiv refused plain curl (HTTP 403), so the
    published text was read in its place.

  West 2013 and Teschendorff 2010 were upgraded from abstract to full text. Europe PMC and NCBI efetch refused both
  ("does not allow downloading"), but PMC's public article pages served them to plain curl
  (https://pmc.ncbi.nlm.nih.gov/articles/PMC3761591/, https://pmc.ncbi.nlm.nih.gov/articles/PMC2847747/). All texts
  are in `papers/`, untracked.
- **Two papers stay abstract only; they need Anton's university access:**
  - Crofts et al. 2026, Nat Aging, "A unifying model of stem cell dynamics explains age-related methylation patterns
    across mammals", doi 10.1038/s43587-026-01125-y, https://www.nature.com/articles/s43587-026-01125-y. It has no
    PMC copy, and bioRxiv's API lists no preprint.
  - Landan et al. 2012, Nat Genet, "Epigenetic polymorphism and the stochastic formation of differentially methylated
    regions in normal and cancerous tissues", doi 10.1038/ng.2442, https://www.nature.com/articles/ng.2442. It has no
    PMC copy, and it predates bioRxiv.

  Ladder tried: the bioRxiv and PubMed MCP connectors need sign-in, so they were not used; then Europe PMC, NCBI
  efetch, the publisher page and bioRxiv by curl. Nature served both pages as paywall pages (abstract plus "Access
  through your institution"). A headless browser (Playwright's Chromium) is installed but was not used, since it
  would meet the same paywall.
- **The verdicts hold against these 25 papers only.**

## Aggregated degree per claim

| Claim | Phenomenon | Mechanism | Unification | Scope | Limitation | Reframing | Synthesis |
|---|---|---|---|---|---|---|---|
| C1 shield vs matched CpGs, 65 mammals | established | – | – | derivable | – | established | derivable |
| C2 shield follows same-sample expression | derivable | established | derivable | derivable | derivable | derivable | derivable |
| C3 broad, constitutive use; own-tissue genes unshielded | derivable | derivable | derivable | established | **new** | derivable | derivable |
| C4 division sets drift's pace, shield needs no division | **new** | derivable | derivable | established | derivable | derivable | established |
| C5 per-person shield, epiTOC2, within-person rise | derivable | derivable | established | derivable | derivable | peripheral | derivable |
| C6 Tet3 loss removes the shield; writer syndromes keep it | **new** | derivable | – | derivable | derivable | derivable | – |
| C7 methylation-only: no RNA or accessibility shield | **new** | – | – | – | **new** | – | – |
| C8 not Polycomb drift; replication timing explains little | derivable | derivable | – | – | derivable | established | – |

"established" is explicit_established, "peripheral" explicit_peripheral, "derivable" derivable_unstated, "new"
genuinely_new, and "–" null.

Two degrees moved when the four papers were added and two were upgraded (2026-12-14), both because of West 2013's full
text:
- C4 limitation went from new to derivable. West explains the sparing of housekeeping hubs by germline natural
  selection, "natural selection would weed out any age-associated epigenetic silencing of integral housekeeping genes".
  It finds that sparing in cerebellum, frontal cortex, pons and temporal cortex as in blood. A shield that needs no
  division follows from this in hindsight, though West does not state it.
- C8 phenomenon went from new to derivable. Under "GAMP Interactome Topology Is Independent of Transcription Factor
  Enrichment", West shows the sparing persists outside the TF (Polycomb-target) class. It calls the sparing "an
  intrinsic property of GAMPs and not necessarily driven by their role in gene regulation". West's gap shrinks outside
  TFs, where the draft's doubles.

The binary map does not change, because derivable still counts as novel.

## Reading

- **The headline phenomenon (C1) is not novel by this method.** Rud et al. 2021 showed that essential genes keep
  their methylation better, between cell lines and between crypts of one person. Teschendorff, West and Beck 2013
  stated that housekeeping genes are more protected from drift. West 2013's full text gives the selection argument
  itself. What the draft adds is matching on island status and starting level, plus the scale (56 series, 65
  mammals). The method scores both as derivable extensions. The paper's novelty therefore lies in what the shield is
  and is not, not in its existence. The 17-tissue atlas (Jacques 2026) adds no gene-class test. Its mitochondrial and
  metabolic genes are enriched among age-hypomethylated sites in nearly all tissues, which a reviewer may set against
  the shield.
- **The genuinely new parts:**
  - the measured equality of the shield in post-mitotic and renewing cells, and its partial retention under contact
    inhibition (C4 phenomenon). That the shield needs no division at all is now derivable from West 2013's germline
    account and brain data, so it is no longer new as a limitation;
  - own-tissue genes carry no shield (C3). The atlas shows own-tissue programmes changing with age (muscle development
    genes in muscle, synaptic modules in brain), which weakens Day 2013's contrary expectation but states no limit;
  - Tet3 loss removes it (C6). The writer half is now partly foreshadowed for Sotos: NSD1 loss speeds clocks by ~7
    years, and ageing and Sotos hypomethylation avoid active TSS (Martin-Herranz 2019);
  - it is absent from RNA and chromatin-accessibility spread (C7).
- **No longer new:** "not Polycomb drift" (C8). West 2013 already shows the sparing of central genes is not only the
  Polycomb-target (TF) class. The draft's stratification by Polycomb islands, with the gap nearly doubling, is new data
  for that idea.
- **A tension the new papers raise (C6):** both syndrome clock papers find Kabuki (KMT2D) carriers younger on
  Horvath's clock, and Weaver (EZH2, n = 7) unchanged. The draft says those carriers drift more overall. Its measure
  is distance from the young state, not clock age, and the paper should say that the two part here.
- **The most limiting prior work, per claim:**
  - C2: Day 2013 (expression protects) and Endicott 2022 (expression protects late-replicating CpGs in culture);
  - C4: Endicott 2022 (loss slows with division and mostly stops when division is blocked), Vaidya 2023 (drift
    scales with stem-cell turnover) and West 2013 (sparing of hubs in brain, explained by germline selection);
  - C5: Tong 2024 (drift tracks epiTOC2, not biological-age clocks, after immune fractions);
  - C6: Krepelova 2025 (TET2 and TET3 keep gut promoters unmethylated) and Martin-Herranz 2019 (Sotos speeds clocks;
    its hypomethylation avoids active TSS);
  - C8: West 2013 (sparing persists outside the TF class), Moqri 2024 (most age-related gain sits at PRC2
    low-methylated regions), and Day 2013 and Slieker 2016 (drift split into Polycomb and active classes).

## Files

`claims.json`; `C1.json` to `C8.json`, each with the claim, the per-paper results for all 25 papers, the aggregate and
the binary map. `papers/` (git-ignored) holds the fetched texts: the XML or HTML as served, and a plain-text copy.
