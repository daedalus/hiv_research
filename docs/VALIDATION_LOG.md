# Validation log

Before/after evidence for changes whose correctness depends on measured
runtime behaviour, statistical formulas, or end-to-end integration that unit
tests alone cannot fully guarantee. One section per change, newest last.

Template:

```
## YYYY-MM-DD - <change>

### Change
<what moved and where it is wired>

### Formula under test
<the equation, with symbols defined>

### Before
<what the code did, and the numbers>

### After
<what it does now, tests, and the numbers>
```

## 2026-12-17 - Statistical validation toolkit

### Change
Ported from fuzzer-new into `src/lib/stats.py`, `src/lib/validation.py`,
`src/lib/design.py`, `src/lib/modeling.py`; wired into Track 1f
(`sign_p`, `q`, `power_0.7`, `rank_additive`), Track 1g (paired Wilcoxon
against exposure alone, `power_0.75`) and Track 2 (`screen_parameters`).
Tests: `tests/test_validation_toolkit.py`, `tests/test_reservoir_screening.py`.

### Formula under test
- Exact McNemar: under H0, min(b, c) ~ Binomial(b + c, 0.5); p = 2 * tail.
- Wilcoxon signed-rank: W+ = sum of average ranks of positive differences;
  the exact null is the subset-sum distribution of the doubled ranks.
- Permutation AUC: ranks are fixed, so a label permutation is a sum of
  n_pos ranks; p uses the +1 correction.
- Sign-test power: rejection region fixed by the binomial null first, then
  the same tail evaluated at the effect.
- Beta-Binomial BLUP: p_hat_i = (s_i + m mu) / (n_i + m), with m from
  method-of-moments on the observed dispersion (Kleinman).
- Dirichlet-Multinomial alpha: Minka's score equation solved by bisection
  on log alpha.

### Before
No exact paired tests, no power bounds, no attribution controls; Track 1f
reported mean AUC only and Track 1g reported a bootstrap CI with no test
against the exposure-only baseline.

### After
- McNemar matches brute-force binomial enumeration on 5 discordant pairs;
  symmetric discordance gives p = 1 (control on itself).
- Wilcoxon matches `scipy.stats.wilcoxon(method="exact")` to 1e-9 on 8 samples;
  zeros do not change the p; x - x gives p = 1.
- Permutation p is invariant under a monotone score transform, < 0.01 for
  perfectly separated labels, > 0.05 for seeded noise, and 1.0 for constant
  scores.
- BLUP recovers a synthetic prior strength of 20 as 23.9 (mu 0.3 as 0.278,
  400 units x 60 trials, seed 0); identical rates stay at their value.
- DM alpha recovers a synthetic concentration of 2.0 as 2.05 (400 rows x 50
  draws, 4 categories, seed 1); peaked rows give 1e-6, flat rows 1e4.
- Reservoir screening: constant response gives zero effects (control);
  the ranked parameter set is exactly `SWEEP_PARAMS`.
