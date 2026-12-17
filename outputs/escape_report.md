# Functional-epitope validation of the vulnerability map

Fair universe: 610 HxB2 positions with exposure + conservation.

## Experimental escape positions (two labelled bnAbs)

### VRC01 (235 positions, 253 significant alignment columns)
- AUC frac_identical: 0.314
- AUC cluster_robustness: 0.151
- AUC rel_sasa: 0.532
- AUC score: 0.213

### VRC34.01 (48 positions, 48 significant alignment columns)
- AUC frac_identical: 0.269
- AUC cluster_robustness: 0.328
- AUC rel_sasa: 0.481
- AUC score: 0.399

## Feature-importance proxy (33 bnAbs, top-N functional sites)

- frac_identical: mean AUC 0.264 (median 0.260, sd 0.047)
- cluster_robustness: mean AUC 0.326 (median 0.326, sd 0.035)
- rel_sasa: mean AUC 0.552 (median 0.536, sd 0.062)
- score: mean AUC 0.396 (median 0.397, sd 0.049)

AUC 0.5 = no better than chance. The proxy is model-derived, not raw experimental data.
