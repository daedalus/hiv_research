# Validation of the Env vulnerability shortlist

Structures used (3): 7SX6, 6OZ3, 7SX7

Fair universe: 610 HxB2 positions with exposure+conservation; 53 contacted by a partner chain in >=1 structure (base rate 0.087).

## ROC AUC by signal (all positions)

- rel_sasa: **0.681**
- combined_score: **0.615**
- cluster_robustness: **0.509**
- frac_identical: **0.473**

## AUC among exposed positions only
(removes the trivially predictive exposure term; base rate 0.123)

- cluster_robustness: **0.533**
- frac_identical: **0.496**

## Thresholded shortlist
(robustness >= 0.85, exposure >= 0.2)

- size: 112
- true positives: 12
- precision: **0.107**
- recall: **0.226**
