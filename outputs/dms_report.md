# DMS validation: is the shortlist escape-constrained?

Fair universe: 610 HxB2 positions with exposure + conservation.

## Aggregate tests (AUC, chance = 0.5)

### intolerant (supports escape-constraint) (149/610 positive)
- AUC frac_identical: 0.558
- AUC cluster_robustness: 0.543
- AUC rel_sasa: 0.415
- AUC score: 0.497

### escape-hot (supports targeting) (149/610 positive)
- AUC frac_identical: 0.490
- AUC cluster_robustness: 0.502
- AUC rel_sasa: 0.523
- AUC score: 0.499

## Per-antibody escape AUC

| antibody   |   n_pos |   auc_score |   auc_robustness |   auc_sasa |
|:-----------|--------:|------------:|-----------------:|-----------:|
| 1-18       |     149 |    0.51261  |         0.511752 |   0.539704 |
| 3BNC117    |     150 |    0.473752 |         0.463946 |   0.499193 |
| IDC508     |     149 |    0.496607 |         0.471075 |   0.515232 |
| IDC513     |     149 |    0.48181  |         0.468395 |   0.497095 |
| IDC561     |     149 |    0.511501 |         0.495443 |   0.535967 |
| IDF033     |     149 |    0.501802 |         0.469408 |   0.513303 |
| PGT151     |     149 |    0.506711 |         0.473943 |   0.59191  |

Interpretation: intolerance AUC > 0.5 favours escape-constraint (b); escape-hot AUC > 0.5 favours the shortlist as target-proximal.
