# Functional-epitope validation of the vulnerability map

Fair universe: 610 HxB2 positions with exposure + conservation.

## Experimental escape positions (two labelled bnAbs)

### VRC01 - pooled_fisher (223 positions, 239 significant alignment columns)
- AUC frac_identical: 0.300
- AUC cluster_robustness: 0.136
- AUC rel_sasa: 0.521
- AUC score: 0.185
- top regions: gp41 91, gp120 72, CD4 binding site 18, Signal peptide 12, V3 loop;V3 glycan (N332) 10

### VRC01 - pooled_fisher_global (221 positions, 237 significant alignment columns)
- AUC frac_identical: 0.302
- AUC cluster_robustness: 0.137
- AUC rel_sasa: 0.521
- AUC score: 0.186
- top regions: gp41 91, gp120 71, CD4 binding site 18, Signal peptide 12, V3 loop;V3 glycan (N332) 10

### VRC01 - cmh_subtype (35 positions, 36 significant alignment columns)
- AUC frac_identical: 0.280
- AUC cluster_robustness: 0.311
- AUC rel_sasa: 0.604
- AUC score: 0.385
- top regions: gp120 12, CD4 binding site 8, V1/V2 loop 5, gp41 5, V3 loop;V3 glycan (N332) 2

### VRC01 - cmh_subtype_global (19 positions, 19 significant alignment columns)
- AUC frac_identical: 0.330
- AUC cluster_robustness: 0.321
- AUC rel_sasa: 0.501
- AUC score: 0.384
- top regions: gp120 7, CD4 binding site 5, gp41 4, V3 loop;V3 glycan (N332) 1, V1/V2 loop;V2 apex 1

### VRC34.01 - pooled_fisher (30 positions, 30 significant alignment columns)
- AUC frac_identical: 0.299
- AUC cluster_robustness: 0.311
- AUC rel_sasa: 0.410
- AUC score: 0.369
- top regions: gp41 10, gp120 6, Signal peptide 5, Fusion peptide 3, V3 loop;V3 glycan (N332) 3

### VRC34.01 - pooled_fisher_global (32 positions, 32 significant alignment columns)
- AUC frac_identical: 0.288
- AUC cluster_robustness: 0.302
- AUC rel_sasa: 0.420
- AUC score: 0.356
- top regions: gp41 10, gp120 7, Signal peptide 5, Fusion peptide 4, V3 loop;V3 glycan (N332) 3

### VRC34.01 - cmh_subtype (0 positions, 0 significant alignment columns)
- AUC frac_identical: nan
- AUC cluster_robustness: nan
- AUC rel_sasa: nan
- AUC score: nan
- top regions: 

### VRC34.01 - cmh_subtype_global (0 positions, 0 significant alignment columns)
- AUC frac_identical: nan
- AUC cluster_robustness: nan
- AUC rel_sasa: nan
- AUC score: nan
- top regions: 

## Feature-importance proxy (33 bnAbs, top-N functional sites)

- frac_identical: mean AUC 0.264 (median 0.260, sd 0.047)
- cluster_robustness: mean AUC 0.326 (median 0.326, sd 0.035)
- rel_sasa: mean AUC 0.552 (median 0.536, sd 0.062)
- score: mean AUC 0.396 (median 0.397, sd 0.049)

## 3NGB Fab-contact overlap (VRC01)

| method | hits/fair | expected | fold | hypergeometric p | exposure-matched p |
|---|---|---|---|---|---|
| pooled_fisher | 14/164 | 15.59 | 0.90 | 7.4e-01 | 7.3e-01 |
| pooled_fisher_global | 14/163 | 15.50 | 0.90 | 7.3e-01 | 7.0e-01 |
| cmh_subtype | 6/21 | 2.00 | 3.00 | 1.0e-02 | 1.4e-02 |
| cmh_subtype_global | 5/11 | 1.05 | 4.78 | 1.9e-03 | 1.3e-03 |

AUC 0.5 = no better than chance. The proxy is model-derived, not raw experimental data.
