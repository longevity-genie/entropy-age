# Division-paced drift with a division-free floor: a short-paper outline

Decided by the maintainers on 2026-12-14 (`docs/DECISIONS.md`, D7): build this substory beside the main paper. The
plan item is RM46 in `docs/ROADMAP.md`. This file is an outline with every number traced to its run and table; it is
not manuscript text.

## The claim

In cultured human cells, stochastic DNA methylation drift at promoter CpGs is paced mostly by cell division: drift per
day follows the division rate, and drift per doubling is about constant across agents, oxygen and cell types. A
smaller part accrues with time at fixed doublings. That part is the division-free floor, between about a fifth and a half
of drift at the usual culture rates, depending on the model (section 1b). The housekeeping-promoter shield (housekeeping promoters drift less than CpGs matched
on island status and starting level) takes the same share of both parts. The shield therefore does not need division; in
the fit over arms its share of the floor has the same sign, with intervals that reach 0 (section 1b).
This is the part the novelty scoring rated new (`theory/novelty-01/README.md`, the claim "division sets drift's pace,
shield needs no division").

Two qualifiers belong in the claim from the start:

- **In fully arrested cells the floor is small.** Mitomycin-arrested arms keep 5 % of their dividing sisters' drift
  per day. Fibroblasts kept confluent for six months drift +0.0023 per 100 days (B; −0.0009 to +0.0066).
  Contact-inhibited Sturm arms keep 29 %. The per-day term in dividing cultures is larger than any of these, so part
  of it may belong to time spent cycling, not to time alone.
- **The split rests on the series whose arms pull doublings and days apart:** Sturm's agents and contact inhibition,
  Endicott's mitomycin, serum and oxygen arms, and the confluent series. In a single passaged arm (the astrocytes),
  only the curvature of growth separates the two terms.

## Supporting results

Scores: per array, against its experiment's earliest arrays, R SeSAMe rebuilds (`passaged_cells.score_samples`).

- **B**: look-alike drift, the mean absolute deviation of matched CpGs, scaled.
- **C**: B's squared version with the replicate noise floor removed. C is linear in accumulated drift and is the
  primary score.
- **P** and **Q**: the housekeeping-minus-matched gaps on B and C (below 0: the set drifts less).

Intervals resample cell lines within each series, 2,000 draws.

### 1. One model across the culture series

This is the new run: `figures passage_others culture_pace`, Slurm jobs 6859891 (scoring) and 6862773 (model, after review), 2026-12-14. The table is
`data/output/culture_pace/pace_effects.csv` and the figure `docs/figures/culture_pace.png`. Model: each score on
doublings (per 10) and days (per 100), one intercept per experiment, slopes shared by all series with days. The model
holds 683 arrays, 32 experiments and 18 lines for C; 738 arrays and 24 lines for B.

Housekeeping, look-alike drift C:

- Per 10 doublings: **+0.0094 (+0.0068 to +0.0126)**. Leaving out one series at a time gives −0.0027 to +0.0099. The
  low end comes from leaving out Sturm: the doubling term rests on Sturm's arms.
- Per 100 days at fixed doublings (the division-free term): **+0.0122 (+0.0071 to +0.0209)**. Leaving out one series
  gives +0.0091 to +0.083, above zero every time.
- Share of drift accruing per day at each series' median division rate (`floor_share`): Sturm **0.30 (0.17 to 0.48)**
  at 0.30 doublings a day; Endicott **0.23 (0.12 to 0.39)** at 0.44; fetal astrocytes 0.50 at 0.13, with no
  interval. This share is implied by the shared model at each series' rate, and is given only for series whose own
  scores entered the fit. hTERT astrocytes have no C, so they get none.
- On B, the doubling term is +0.0121 (+0.0106 to +0.0147) and the day term +0.0104 (+0.0056 to +0.0168). The floor
  shares are 0.22 for Sturm and 0.16 for Endicott.

**The shield takes the same share of both parts.** Gap over look-alike drift:

| Score | Per doubling | Per day |
|---|---|---|
| Q/C | −0.50 (−0.58 to −0.38) | −0.60 (−0.80 to −0.29) |
| P/B | −0.43 (−0.49 to −0.36) | −0.48 (−0.74 to −0.13) |

Housekeeping promoters lack about half of the drift that accrues without division, as they do for the drift that
division brings. This is the result that carries the claim "the shield needs no division".

Per series (series-specific slopes, same file, `model = series`):

- Sturm: C +0.0091 per 10 doublings (+0.0072 to +0.0130) and +0.0079 per 100 days (+0.0010 to +0.0094).
- Endicott: +0.0008 (−0.014 to +0.011) and +0.064 (+0.016 to +0.162). Endicott's arms that separate days from
  doublings are short (25 to 36 days), so its split is weak.
- Fetal astrocytes, one passaged arm per donor, two donors: −0.029 and +0.129. A split made only by growth curvature.
  Per-series rows of series with fewer than 5 lines carry no resampling interval (`note = too few lines`): the
  astrocytes, BJ and the confluent series.
- The doublings-only slope agrees across series: C per 10 doublings 0.011 to 0.013 in BJ, Endicott and Sturm, and
  0.059 in fetal astrocytes.

`sizes.csv` gives, per series, `pd_left_share`, the share of doublings' within-experiment variance that days leave
unexplained. It says which series can split the two terms:

| Series | pd_left_share |
|---|---|
| Sturm | 0.53 |
| fetal astrocytes | 0.18 |
| Endicott | 0.09 |
| hTERT astrocytes | 0.004 |

Endicott's split is weak for that reason, not only because its arms are short.

### 1b. The primary series alone, and the floor from arms (RM46 steps 1 and 2)

`figures culture_pace_primary`, Slurm job 7024589, commit aae03ac, 2026-12-25, the reviewed code; tables in
`data/output/culture_pace_primary/`. A series is primary when at least 3 of its experiments hold a dividing arm beside
one growing at 0.75 of its rate or slower. The rule was committed before the run (293fc98), with each series' split
diagnostic already known. Sturm (11 of 18 experiments) and Endicott (4 of 12) qualify.

- **Over arrays** (640 arrays, 16 lines): C +0.0099 per 10 doublings (+0.0077 to +0.0132) and +0.0091 per 100 days
  (+0.0056 to +0.0126). The floor share is 0.23 in Sturm (0.13 to 0.33) and 0.17 in Endicott (0.09 to 0.25). Leaving
  Sturm out drops the doubling term to +0.0008, so the split still rests on Sturm. The shield takes −0.51 of the
  doubling part and −0.61 (−0.89 to −0.12) of the day part.
- **Over arms** (73 arms, drift per day = c0 + c1 x rate):

| Weights | c0 per 100 days | Floor share | Gap's share of c0 (below 0: the set drifts less) |
|---|---|---|---|
| samples x span² (set before the run) | +0.0117 (+0.0041 to +0.0184) | 0.26 (0.08 to 0.45) | −0.52 (−0.88 to +0.05) |
| with the scatter between arms | +0.0137 (+0.0068 to +0.0184) | 0.46 (0.19 to 0.63) | −0.33 (−0.60 to +0.01) |
| equal | +0.0136 (+0.0063 to +0.0188) | 0.43 (0.17 to 0.61) | −0.34 (−0.67 to +0.04) |

- The weights set before the run are poor ones: they ignore the scatter between arms, and a few long arms carry them.
  The other two were added after a review of the code, which had already seen numbers from these data.
- Contact-inhibited arms drift +0.0066 per 100 days, about half of c0. The difference is not resolved, but a straight
  line may overstate the floor.
- What holds under every version is that c0 is above zero. Its size is not settled by these data.

### 2. Earlier results the claim rests on

- Theory test 12 (`figures culture_arms`, R207; `data/output/culture_arms/agent_effects.csv`, `joint_rates.csv`,
  `arrest_summary.csv`; `theory/README.md`, "Results of the tests"):
  - within an experiment, look-alike drift per day follows the division rate with elasticity 1.00 (0.62 to 1.15; 44
    dividing arms in 12 experiments);
  - drift per doubling does not move with the rate (+0.0008 per doubling of the rate, −0.0047 to +0.0024);
  - the shield's share moves by +0.07 per doubling of the rate (−0.06 to +0.09), inside the ±0.10 margin;
  - the joint fit puts C at +0.0079 per 100 days at fixed doublings, about a fifth of drift;
  - contact-inhibited arms keep 29 % of their drift per day (20 % to 93 %); mitomycin arms keep 5 % (−1 % to 11 %).
- R89 (`figures culture_rates`; `data/output/culture_rates/rates.csv`): B per 10 doublings is +0.015 in both series;
  per 10 days it is +0.005 (Endicott) and +0.001 (Sturm).
- Theory test 8 (`figures read_entropy_classes`, R205; `data/output/read_entropy_classes/`): in sorted cells in vivo,
  the read-level housekeeping gap is −0.090 SD (−0.116 to −0.049) in post-mitotic cell types and −0.090 SD (−0.113 to
  −0.045) in renewing ones. The matched windows still gain entropy in post-mitotic cells (+1.9 × 10⁻⁴ bits per CpG per
  year). This is the in-vivo division-free floor, and the shield on it.
- Solo-WCGW loss (`figures solo_wcgw_culture`; `data/output/solo_wcgw_culture/`; `manuscript/supplement_results.md`):
  - methylation loss at partially-methylated-domain solo-WCGWs follows doublings (1.86 and 1.56 points per 10
    doublings in the two main series);
  - arrested arms show none (−0.06 per 10 days, −0.21 to +0.09);
  - the shield appears here too. The division counter itself has no floor, unlike drift at promoters.
- Arrest series in `manuscript/supplement_results.md`, "Division against arrest in culture": confluent fibroblasts
  sampled monthly for six months show no drift above array noise and no gap over 0.02 SD.
- In vivo, mitotic clocks track the per-person shield outside neural tissue: epiTOC1 median r −0.50 in 32 groups,
  epiTOC2 −0.51 in 34 of 35 (`figures clock_drift` and `mitotic_clocks`; `manuscript/supplement_results.md`). Sorted
  neurons give opposite signs in two series.

## What contradicts the claim or is unexplained

- **Mortal against telomerase-immortalised BJ fibroblasts.** The relative-entropy gap per doubling is −0.029 SD in
  mortal cells against −0.134 in hTERT cells (`data/output/bj_telomerase/matched_gaps.csv`). The new per-sample scores
  (`data/output/culture_pace/mortal_immortal.csv`) show where it comes from:
  - The absolute gap per 10 doublings is about the same: Q −0.0040 to −0.0051 in mortal, −0.0032 in hTERT.
  - The mortal cells' look-alike drift per doubling is 2.4 to 3 times larger: C +0.0119 and +0.0153 against +0.0049.
  - So the shield's share falls from −0.65 (Q/C; −0.66 to −0.63) in hTERT to −0.33 in both mortal groups, and
    standardising by the slope SD shrinks the mortal gap further.
  - The same holds on the doublings both cover (≤ 36 gained): −0.28 and −0.31 against −0.65.
  - The extra drift is not division counting. Solo-WCGW loss per 10 doublings is lower in mortal cells (1.03 and 1.08)
    than in hTERT cells (1.50) (`data/output/culture_pace/mitotic_loss.csv`). For the Endicott TERT arm, that table
    holds 32 arrays against 33 scored samples in `mortal_immortal.csv`. The two modules pick references differently;
    this is not yet traced.
  - Reading: mortal BJ cells add drift that the shield does not cover, as they approach senescence. This fits the
    replicative-senescence series, where the shield took 58 % and 39 % of senescence drift: substantial, but less
    than the hTERT cells' 65 %.
  - Endicott's TERT course does not repeat it. On the doublings both arms cover, TERT Q/C is −0.55 (−1.18 to −0.45)
    against −0.50 (−0.63 to −0.44) in the mortal vector arm. With 5 and 7 arrays, this is undecided.
  - Still unexplained: why the BJ immortal cells drift less per doubling. One line, two trajectories, no days.
- **The floor is not the same in every arrest.** Mitomycin keeps 5 %, six months of confluence about none, and
  contact inhibition in Sturm's arms 29 %. The pooled per-day term in dividing cultures is larger still. A floor fixed
  per unit of time would be the same in all of them; the data say it depends on the state of the cells.
- **Heterogeneity across series.** Leaving Sturm out, the shared doubling term falls to −0.0027. Endicott alone does
  not separate the two terms (+0.0008 per 10 doublings, interval −0.014 to +0.011). The shared model is carried by
  Sturm's 56 arms.
- **Astrocytes.** In both astrocyte series, the split gives a negative doubling term and a large day term. Each series
  is a single passaged arm per line, with no arrest. These series say nothing about the split, and they should leave
  the primary model (see "What is still missing").
- **hTERT astrocytes and the confluent series have no replicate arrays**, so their C and Q are unknown
  (`noise_source = none`). They enter the B and P model only.

## Prior work it must face

Texts are in `theory/run-01/literature/md/`.

- **Endicott et al. 2022, Nat Commun (`endicott2022_replitali.md`).** In primary cells under attenuated and arrested
  growth, PMD solo-WCGW hypomethylation follows divisions, not time, and RepliTali tracks replicative history. We
  agree for solo-WCGW loss. The new point is that promoter drift, unlike the PMD counter, keeps a per-day part, and
  that the shield covers it. Their data are one of our series, so the comparison is direct.
- **Vaidya et al. 2023, Genome Biol (`vaidya2023_entropy_division.md`).** Methylation entropy with age scales with
  stem-cell turnover across mouse tissues (colon highest, heart and kidney lowest). This is division pacing in vivo.
  Our in-vivo floor (post-mitotic sorted cells gaining entropy) and an equal shield in post-mitotic cells qualify it,
  but do not contradict the ranking.
- **Yang et al. 2016, Genome Biol, epiTOC (`yang2016_epitoc.md`), and Teschendorff 2020, Genome Med, epiTOC2
  (`teschendorff2020_epitoc2.md`).** Polycomb-target promoter hypermethylation is a mitotic clock of cumulative
  stem-cell divisions. Our per-day term says promoter drift is not a pure division count. It is to be tested whether
  epiTOC2's own CpGs show the per-day term in the culture series (not yet run here).
- **Zhou, Dinh et al. 2018, Nat Genet (`zhou2018_solo_wcgw.md`).** PMD solo-WCGW loss is the mitotic signal. We
  reproduce it in six culture series, with no loss in arrest. It is the reference "division only" behaviour that
  promoter drift departs from.
- Also, from the novelty scoring: Rud et al. 2021 (the shield as selection in dividing cells; an equal share in the
  per-day part argues against selection), and Teschendorff, West and Beck 2013.

## Figures it would need

1. Drift per day against division rate across arms, with the shared model's line and the intercept at rate 0, all
   series in one panel. Extends `culture_arms.png` panel a.
2. The forest of the per-doubling and per-day terms by series and shared. This is `culture_pace.png` panels a and b.
3. The shield's share per doubling and per day, side by side (the central result).
4. The arrest panel: mitomycin, contact inhibition and six months of confluence, as fractions of their dividing
   sisters' drift per day.
5. Mortal against immortal: the BJ and Endicott TERT shares and look-alike drift per doubling. This is
   `culture_pace.png` panel c, plus the solo-WCGW loss.
6. In vivo: post-mitotic against renewing sorted cells (test 8). This is `read_entropy_classes.png`.

## What is still missing

- **A primary model on series that can split the two terms.** Leave out series whose `pd_left_share` is near zero
  (the astrocytes), with the rule written before the rerun.
- **A per-arm, rate-space version of the floor.** Drift per day = c0 + c1 × rate across arms of all series, with
  series intercepts; c0 with its interval.
- **epiTOC2 and RepliTali scored on the culture arrays.** Do they keep the per-day term? No culture series is in the
  computed clock tables (`data/output/clock_*` cover tissues).
- **An arrest with more drift.** Quiescence over a year, or senescent cells kept for months, so that a shield on the
  floor alone can be read above array noise (RM5).
- **A second mortal/immortal pair with days recorded**, to tell senescence-approach drift from division.
