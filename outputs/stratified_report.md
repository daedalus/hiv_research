# Stratified-model comparison (DMS escape, leave-one-antibody-out)

Universe: 610 HxB2 positions; 7 antibodies; chance AUC 0.5.

| method            |   mean_auc |   median_auc |        sd |   n_antibodies |   n_above_chance |
|:------------------|-----------:|-------------:|----------:|---------------:|-----------------:|
| logit_additive    |   0.529857 |     0.524634 | 0.0221573 |              7 |                7 |
| exposure          |   0.527486 |     0.515232 | 0.0303483 |              7 |                5 |
| logit_interaction |   0.523295 |     0.521065 | 0.0129393 |              7 |                7 |
| product           |   0.497837 |     0.501824 | 0.0138278 |              7 |                4 |
| exposure_residual |   0.485446 |     0.477824 | 0.021612  |              7 |                2 |
| stratified_rank   |   0.483652 |     0.470812 | 0.0186197 |              7 |                1 |
| conservation      |   0.479137 |     0.471075 | 0.0163114 |              7 |                1 |

All methods are at or near chance if mean_auc ~ 0.5. A method is only
credible if it beats 0.5 out of sample and across most antibodies.
