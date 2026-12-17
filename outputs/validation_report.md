# Validation of the Env vulnerability shortlist

Structures used (7): 5UY3, 5FEH, 9DMF, 7SX6, 6OZ3, 7SX7, 5UXQ

Fair universe: 610 HxB2 positions with exposure+conservation; 164 contacted by a partner chain in >=1 structure (base rate 0.269).

## ROC AUC by signal (all positions)

- combined_score: **0.562**
- cluster_robustness: **0.541**
- rel_sasa: **0.539**
- frac_identical: **0.521**

## AUC among exposed positions only
(removes the trivially predictive exposure term; base rate 0.286)

- cluster_robustness: **0.531**
- frac_identical: **0.509**

## Thresholded shortlist
(robustness >= 0.85, exposure >= 0.2)

- size: 112
- true positives: 31
- precision: **0.277**
- recall: **0.189**
