# Own evidence matrix (evidence_matrix.csv): results scored against hypotheses

*entropy-age repository, file `docs/evidence_matrix.csv` at commit a09f850, copied 2026-12-11.*

```csv
id,evidence,run,H1 chromatin,H2 selection,H3 mitotic errors,H4 Tet3 guard,H5 clocks read noise,A1 floor effect,A2 array artefact,A3 cell composition,A4 batch or single study
E1,Shield in many tissues of two species,R6-R11,1,1,0,0,0,1,1,0,-1
E2,Shield in 96 % of 65 mammals,R12,1,1,0,0,0,1,0,0,-1
E3,Gap survives probe design and masks,R20,0,0,0,0,0,0,-2,0,0
E4,Own chromatin removes 67-91 %; another tissue's 30 %,RM7,2,0,0,0,0,-1,0,0,-1
E5,No detectable change of share over doublings (wide intervals),RM5,1,-1,0,0,0,0,0,0,-1
E6,GTEx tissues not ordered by turnover,R10 GTEx,1,-2,-1,0,0,0,0,0,0
E7,Blood equals brain after chromatin matching,RM7,2,-2,0,0,0,0,0,0,0
E8,Shield share grows with age in liver,RM3,0,-1,-1,0,0,0,0,0,0
E9,CR weakens the shield in one blood study,RM3,-1,1,0,0,0,0,0,0,1
E10,CR in liver leaves it,R13,0,0,0,0,0,0,0,0,1
E11,Tet3 het bulk brain loses it against same-chip wild types,R15 R16,1,-1,0,2,0,0,1,1,1
E12,Tet1 loss keeps it,R35,0,0,0,1,0,0,0,0,1
E13,Writer syndromes add noise and keep it,R18,1,0,0,1,0,0,0,0,1
E14,Clonal haematopoiesis leaves it,R25,0,-1,0,0,0,0,0,0,0
E15,Not stronger in long-lived species,R12 R21 R22,1,-1,0,0,0,1,0,0,0
E16,Solo-WCGW loss in blood not cortex,R14,0,0,2,0,0,0,0,1,0
E17,At equal drift fast clocks have a stronger shield,R29,0,0,0,0,2,0,0,0,0
E18,Brain accessibility reverses and does not replicate,R24 R27,-1,0,0,0,0,0,2,0,1
E19,Reprogramming does not restore it,R32,0,0,0,0,0,0,0,0,0
E20,PhenoAge COVID acceleration is composition,Tong 2024,0,0,0,0,1,0,0,2,0
E21,Clocks from shielded CpGs are as accurate as from look-alikes,R33,0,0,0,0,-1,0,0,0,0
E22,Tet3 gain at essential promoters survives compression held,R36,1,0,0,1,0,0,-2,0,0
E23,Dnmt3a W326R methylates Polycomb-type look-alikes not essential CpGs,R37,2,-1,0,0,0,0,0,0,1
E24,Stochastic clocks need each CpG's direction; undirected noise keeps no accuracy,R38,1,0,0,0,-1,0,0,0,0
E25,Cell mix explains 16 % of PhenoAge acceleration; gap to StocP unchanged,R38,0,0,0,0,0,0,0,-1,0
E26,Shield present in sorted monocytes and T cells (half of whole blood),R44,1,-1,0,0,0,0,0,-2,0
E27,Alzheimer's and Braak leave the shield; illness moves it in one tissue each,R39,0,0,0,0,0,0,0,0,1
E28,Rapamycin narrows age noise in dividing and non-dividing tissue alike,R47,1,-1,0,0,0,0,0,0,1
E29,Drift at look-alikes predicts breast cancer years ahead; shield share does not,R46,0,0,0,0,0,0,0,-1,1
E30,Molecule-level disorder grows slower at essential promoters (read-level WGBS; blood; cfDNA; 27 sorted cell types),R50 R51 R53,1,0,0,0,0,-1,-2,-1,-1
E31,Shield share grows within a person as they age; CpG divergence gap small (SATSA),R52,1,0,0,0,0,0,0,0,-1
E32,Mouse array turnover ordering vanishes within chip (R92: renewing minus post-mitotic +0.02; unadjusted -0.19; same on rebuilt arrays R97),R68 R92 R97,0,0,0,0,0,0,0,0,1
E33,Cortex gap mostly removed with expression chromatin state and accessibility held together; none off the floor,R108,1,0,0,0,0,1,0,0,1
E34,Shield larger in glia than in the same donors' neurons (two sorted series; one significant),R109 R110 R115,-1,1,1,0,0,0,-1,0,0
E35,Replicative senescence shows a large noise-corrected shield within chips; arrested cultures show no drift,R111,0,1,1,0,0,0,-1,0,1
E36,No promoter drift and no shield over six months without division,R112,-1,1,2,0,0,0,0,0,1
E37,Colon more than twice as shielded as hippocampus by RRBS on shared flowcells,R114,-1,2,2,0,0,0,-2,0,-1
E38,Breast-cancer lead finds no support in a second IDAT-backed series,R113,0,0,0,0,0,0,0,0,1
E39,Species shield unchanged by chip intercepts (86 % of 122 groups),R118,1,0,0,0,0,0,-1,0,-1
E40,Consortium mouse tissues order by turnover within chips,R118,-1,1,2,0,0,0,-1,-1,0
E43,Culture drift per doubling follows same-culture expression (72 % of housekeeping gap removed),R124,2,-1,0,0,0,0,-1,0,-1
E42,Same-sample expression removes 82 % of the monocyte housekeeping gap; gradient outside the sets,R122,2,-1,0,0,0,0,0,1,0
E41,Tet3 and Tet1 opposite signs hold on the genes both arrays cover; arrays share 150 CpGs,R120,0,0,0,1,0,0,-1,0,0
E44,Epidermis: same-woman expression removes 71 % of the housekeeping gap in two array groups; gradient outside the sets; chip held,R129,2,-1,0,0,0,0,-1,0,-1
E45,hTERT fibroblasts carry the shield per doubling without approaching senescence (one line; mortal arms unclear),R130,0,1,1,0,0,0,-1,0,-1
E46,Same adults on shared chips: the gap in buccal and blood cells; no tissue difference once chip is held (32-43 donors),R131,0,0,0,0,0,0,0,0,1
E47,Third cortex series: small housekeeping gap (-0.017; -0.010 with chip held),R132,0,1,0,0,0,0,0,-1,1
E48,Passaged astrocytes carry the fibroblast-sized gap per doubling (-0.102; chip held -0.101),R133,0,1,1,0,0,0,-1,0,-1
```
