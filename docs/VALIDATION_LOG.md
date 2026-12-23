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

- 2026-12-17 - docs/RESULTS.md Track 1d ledger (escape de-noising, 3NGB contacts) - caught: label convention unverified (1 may mean sensitive, not resistant); positive calls ignore association direction; pooled contact count 14/172 includes one position outside the fair universe (13/172, p 0.56); "CD4bs 9% -> 32%" mixes exact-label and substring counting. Independently reproduced: all AUCs, the contact hypergeometric given the sets, the exposure-matched null 2.59 +/- 1.50. Rows 36-40 had no committed code at HEAD ba678d5.

## 2026-12-17 - Track 1d escape direction, global family, and track-1c chain classification

### Change
- `src/escape_validation.py`: bNAb-ReP labels are 1 = neutralization
  sensitive (its README: higher classifier output = sensitivity), so escape
  variants are those enriched in resistant strains (label 0). The variant test
  is now `variant_tests()`; only resistance-directed variants (risk
  difference > 0, CMH sign > 0) can be called. BH is also applied over the
  whole residue-variant family (`*_global`), because the column minimum is a
  selection. 3NGB contact overlap and the exposure-matched permutation are now
  committed (`contact_enrichment`, `structural_check`, `escape_structure.csv`).
- `src/lib/structure.py`: PDB COMPND molecule names classify chains; antibody
  chains are vetoed as Env (a Fab heavy chain aligned to HxB2 passed the old
  identity threshold) and are the only contact partners.

### Formula under test
- Escape: for residue v in column c, the 2x2 table is
  (v & resistant, v & sensitive, not-v & resistant, not-v & sensitive);
  rd = a/k - cc/(n-k). CMH conditions each table on subtype; sign > 0 means
  the variant marks resistance.
- Global family: q = BH({p_i}) over every tested variant, then column c is a
  hit if any of its variants has q < 0.01 (and rd >= 0.25 for the pooled test).

### Before
`res = labels.astype(bool)` treated label 1 as resistant; the column minimum
p was BH-corrected only across columns; sign was discarded. VRC01: 253 pooled
columns / 235 HxB2 positions; CMH 42 columns / 41 positions; 3NGB CMH 10/27
(4.9-fold, p 7.2e-6).

### After
- 137 tests pass, including `test_regression_escape_direction` (a variant that
  marks sensitivity has rd -1 and CMH sign -1; one label everywhere returns no
  tests).
- VRC01 pooled 239 columns / 223 positions; CMH 36/35 columnwise, 19/19 global;
  VRC34.01 pooled 30, CMH 0. 3NGB: CMH 6/21 (3.0-fold, p 0.010, matched
  p 0.011), global 5/11 (4.8-fold, p 0.0019, matched p 0.0013), pooled
  14/164 (0.90-fold, p 0.74).
- Track 1c with antibody-only partners: 3 structures with Env + Fab, 53
  contact positions; combined AUC 0.615 (exposure 0.681), precision 0.107 vs
  base rate 0.087 - the negative conclusion is unchanged.
- Track 1g frozen BF520 -> TRO.11 transfer: 0.190 [0.069, 0.324], 0/5, versus
  within-strain TRO.11 0.814 - the cross-strain claim is withdrawn.

- 2026-12-17 - exposure-matched null in `escape_validation.contact_enrichment` -
  before: the control positions were collected into a set per replicate, so two
  positives drawing the same control counted once and the null was biased low;
  after: `matched_hits` counts every draw (VRC01 CMH matched p 0.011 -> 0.014,
  global 0.0013 unchanged, pooled 0.55 -> 0.73). Falsification test
  `test_matched_hits_counts_every_draw` forces both positives onto one shared
  control and asserts two hits per replicate.
- 2026-12-17 - bNAb-ReP label encoding - `resistant_mask` pins 1 = sensitive,
  0 = resistant, cross-checked against CATNAP VRC01 IC50s (589/591 agree when 1
  is sensitive, 2/591 when 1 is resistant); regression test
  `test_resistant_mask_pins_label_encoding`.

## 2026-12-18 - Sharp resistance bounds in Track 3

### Change
`resistance_bounds` in `src/bnab_coverage.py`; the resistance operators and
P5-P7 in `formal/Coverage.tla`; the transcription in
`tests/test_spec_consistency.py`; new tests in `tests/test_bnab_resistance.py`.

### Formula under test
Per strain, H = neutralisers of the strain in the combo, f_i = resistance
fraction of bnAb i, coverage = 1 - P(all hitters fail). For any joint
distribution of failures with these marginals the classical Frechet bounds
give `max(0, sum f - (|H|-1)) <= P(all fail) <= min f`. The upper end of
P(all fail) is attained by nested resistance (a_i = {U < f_i}), simultaneously
for every strain; the lower end is attained per strain by arranging failures
disjointly. The old code instead used P(all fail) = max f ("pessimistic") and
coverage = 1 - prod f ("optimistic").

### Before
- pessimistic = 1 - max f: for f = (0.9, 0.3) this is 0.1, but
  P(all fail) <= min f = 0.3 forces coverage >= 0.7. The reported worst case
  was 0.6 below anything attainable.
- optimistic = 1 - prod f = 0.73, below the attainable 0.8, so it was not an
  upper bound either; independence is a model point, not an endpoint.

### After
- pessimistic = 1 - min f (jointly sharp), optimistic =
  1 - max(0, sum f - |H| + 1) (per-strain sharp), independence kept as
  `coverage_independent`.
- Exhaustive enumeration of every integer joint over all failure subsets
  confirms both endpoints for f = (0.9, 0.3), (0.6, 0.6), (0.5, 0.5, 0.5) and
  (0.8, 0.4) (`test_sharp_bounds_match_exhaustive_couplings`); regression tests
  pin the old values as unattainable.
- TLC: all CoveragePanel* green with the updated P5-P7.
- Real panels (`tools/bnab_real_cocktails.py`, re-run 2026-12-18): k=2 winner
  10E8+VRC07 bounds [0.9517, 0.9763] (old [0.9154, 0.9745]); k=3 winner
  10E8+VRC01+PGDM1400 [0.9653, 0.9956] (old pessimistic 0.8086). The
  documented "pessimistic flips the pick to k=2" is reversed: 0.9653 >
  0.9517. 2020 release: k=2 [0.9625, 0.9876], k=3 probe [0.9653, 0.995].
- Exact covers (`tools/bnab_exact_covers.py`): no 2-bnAb cover of the working
  panel; 940 triples in 2024/25 and 1,076 in 2020, 376 shared by name. A
  first enumeration rule (dedupe by sorted picks) was incomplete and
  undercounted (230); the complete binary-branching rule is what ships, and
  both are cross-checked against brute force in the unit tests.

## 2026-12-21 - Sharp mean bound for resistance-aware coverage

### Change
`tools/bnab_resistance_lp.py` (new) and tests in `tests/test_bnab_resistance.py`;
the `resistance_bounds` docstring now marks its upper endpoint as per-strain.

### Formula under test
E[coverage] = sum_s w_s (1 - P(all hitters of s fail)) with global marginals
sum_s w_s q(i,s) = f_i. For fixed conditional marginals q the per-strain
Frechet bound on P(all fail) is attained, so the sharp upper bound is
1 - min of sum_s w_s z_s subject to z_s >= sum_{i in H(s)} q(i,s) - (|H(s)|-1),
z_s >= 0, and the marginal equalities.

### Before
`resistance_bounds` plugged q = f at every strain: it let each bnAb fail with
probability f at every strain it neutralises, ignoring that a bnAb hitting only
part of the strains must carry all its failures there.

### After
- Counterexample (2 bnAbs, 2 strains, f = (0.5, 0.5)): exhaustive integer
  joints give max mean coverage 0.5; the old value was 0.75. Regression test
  `test_regression_per_strain_upper_is_not_jointly_sharp`.
- The LP detects infeasible inputs (f_i above the neutralised strain
  fraction), which the old code accepted silently:
  `test_lp_infeasible_when_resistance_exceeds_neutralised_fraction`.
- Real panel (`tools/bnab_resistance_lp.py`, corrected 2026-12-22): the first
  LP version left strains that no combo member hits free (`z_s >= 0` only), so
  it counted them as covered and printed sharp 1.000000 for both cocktails.
  With `z_s = 1` fixed on those strains: 10E8+VRC07 per-strain [0.951695,
  0.976251] vs LP sharp [0.928409, 0.980237]; 10E8+VRC01+PGDM1400
  [0.965252, 0.995603] vs [0.928409, 0.996047] (both feasible). The per-strain
  value is not a bound on the mean in either direction; the LP is exact (each
  strain's joint is built independently once q is fixed).
  The pessimistic end 1 - min f is not sharp either (see 2026-12-22 below).

## 2026-12-22 - Sharp mean bracket folded into `resistance_bounds`

### Change
`bnab_coverage.sharp_mean_coverage` (public, scipy `linprog`) now computes both
LP ends; `resistance_bounds` reports them as `coverage_sharp_optimistic`,
`coverage_sharp_pessimistic` and `sharp_feasible`. `tools/bnab_resistance_lp.py`
delegates to the library. `formal/Coverage.tla` P5's commentary now scopes the
per-strain values as pointwise; `formal/CoverageJoint.tla` + `CoveragePanel4`
enumerate the physical joints.

### Findings
- The pessimistic per-strain value is not a joint floor: 2 bnAbs, 2 strains,
  f = (0.9, 0.3), A hits both strains and B only s0. Per-strain values are
  [0.4, 0.45] but exhaustive joints give [0.2, 0.3] - the "worst case" 0.4 is
  above the sharp best case 0.3. Regression test
  `test_regression_per_strain_pessimistic_is_not_a_floor`.
- A strain no combo member neutralises is never covered; the first LP left its
  all-fail variable free. Regression test
  `test_regression_no_hitter_strain_is_never_covered`.
- Real CATNAP panel (2025 release): k=2 [0.928409, 0.980237], k=3 [0.928409,
  0.996047]; 2020 release k=2 [0.938908, 0.991870], k=3 [0.938908, 0.995935].
- `Coverage.tla`'s set-valued `Sum` collapsed equal resistance values; it is
  now `SumF` over a function, pinned by P8 (`SumF(T, [a |-> 1]) = |T|`). The
  committed `formal/run_tlc.sh` also still had merge-conflict markers; removed.

## 2026-12-22 - m-fold epitope redundancy (m = 1, 2, 3)

### Claim under test
The minimum cocktail size for a strain to be held by m distinct classes is
2m+1 on the CATNAP panel.

### Before
Only m = 2 was solved exactly (durability): 5. The pairwise row formulation
for m = 3 hit the 900 s MILP limit with an unverified incumbent of 229.

### After
- Binary class-selection formulation (e[s,c] with e >= x_i, e <= sum x,
  m y <= sum e, y binary): m=3 certifies 247 (k=5), 251 (k=6) and 253 (k=7),
  so the m=3 saturation point is exactly 7 (all status 0).
- m=2 on the same formulation reproduces 221/248/252/253 exactly, but ~10x
  slower than the pairwise rows, so the fast path stays the default.
- Two invalid prototypes were caught by direct re-counting before anything
  was reported: the y variable block overlapped the e block, and an
  uncapped y <= sum e - (m-1) row made the model infeasible. Every reported
  value now equals an independent direct count.
- Together with the exact minimum cover (m=1: 3) the sequence is 3, 5, 7 =
  2m+1 at three points; m >= 4 is conjectural (m=4, k=6 gives 230 without a
  certificate).
- Follow-up (same day): the exact packing LP value is 27/13, certified by
  rational primal and dual witnesses (both verified exactly in Fraction
  arithmetic), so every m-fold cover has size >= ceil(27m/13) = 3, 5, 7, 9,
  ... for m <= 13. The m=4 MILP certifies k=9 at max 252/253 and k=10
  reaches 253 - so the minimum for m=4 is 10, not 9, and the 2m+1 pattern is
  refuted at m=4. m >= 5 is impossible on this panel (strain KNH1144 is hit
  by only 4 distinct classes among all 350 bnAbs).
- Cross-release and label variants for m=3: the 2020 panel gives 241 (k=5),
  245 (k=6), 246 (k=7) and coarse classes 247/251/253 - saturation at 7 in
  every variant, eight exact determinations of the pattern in total.
- The strains missed just below saturation are not intrinsically hard
  (89_F1_2_25 and CE2010_F5 are hit by 18-20 classes and 64-95 bnAbs in the
  panel), so the pattern is a combinatorial outcome, not one bottleneck
  strain.

## 2026-12-22 - Challenge pass on the certified durability curve

### Claim under test
The exact durability optima (221, 248, 252, 253, 253 of 253 for k=2..6) and
saturation at k=5 are not artifacts of the class labels, the panel subset or
the cutoff.

### Reads (each a full MILP re-solve, `tools/bnab_exact_durability.py`)
- Fine CATNAP labels: 248/252/253 (k=3/4/5). Merging unknown+empty into one
  class: 252/253. Dropping the 31 unclassified bnAbs: 252/253. Coarse epitope
  regions (9 groups): 248/252/253.
- Resistance-consistent subset (177/350 bnAbs whose resistance fraction does
  not exceed the strain mass they hit; the rest make the sharp resistance
  marginals infeasible): 252/253 - unchanged.
- Cutoffs: IC50 1 gives 243/251 at k=4/5 (not saturated by 5); IC50 100 gives
  253 already at k=4. The saturation point is cutoff-specific; the documented
  cutoff is 10.
- Disjoint strain halves: k=4 reaches the half-panel maximum (126/126,
  127/127), consistent with one hard strain driving the full-panel n-1.

### Verdict
No read moves the optima at the documented cutoff; the saturation claim holds
for k=5 at IC50 10 and is explicitly cutoff-dependent. The 5-set reaching 253
can be chosen from resistance-consistent bnAbs only.
