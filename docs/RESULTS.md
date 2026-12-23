# Results and claims

Living ledger of what this project claims, the evidence behind each claim,
and what it does not show. Numbers are exactly as computed; every entry points
to the `HYPOTHESES.csv` row, output file or code that produced it. No result
here is a clinical claim.

Status vocabulary: **proved** (controlled test, claim holds), **negative**
(tested, claim does not hold), **undecided** (evidence cannot separate the
readings), **illustrative** (model-dependent, not a measurement).

Multiplicity caveat: the hypotheses were tested sequentially, each conditioned
on the previous outcome, with no family-wise or FDR control across the ledger.
"Proved" means a controlled test held, not a corrected discovery; the chance
that some claim reached p < 0.05 across the 153 experimental hypotheses
(181 ledger rows) is not controlled. Literature rows in `HYPOTHESES.csv`
(`kind=literature`) are lookups, not tests run here.

Evidence stage (`stage` column): **exploratory** = the test was chosen after
earlier results; **confirmatory** = the test and analysis were fixed before
the data were seen; **replicated** = the finding was reproduced on independent
data. Every experimental row is currently exploratory; none is confirmatory
(no pre-registration) or replicated (no independent replication). "Proved" in
the table below is therefore a strong exploratory result at most: the status
vocabulary does not override the stage.

## Track 1d - clade-aware escape calling (2026-12-17)

Question: the bNAb-ReP experimental "escape positives" for VRC01 and VRC34.01
come from a per-column Fisher exact test over 640 / 205 strains. Strains are
related (HIV-1 subtypes are in the FASTA headers), so the test treats
non-independent samples as independent. Are the positives real antibody
escape, or clade discrimination?

Method: the same Fisher + BH call (`pooled_fisher`) plus a
Cochran-Mantel-Haenszel test stratified by header subtype
(`cmh_subtype`, `stats.cmh_test`). Code: `src/escape_validation.py`;
outputs: `outputs/escape_validation.csv`, `outputs/escape_report.md`.

| # | Claim | Evidence | Status |
|---|-------|----------|--------|
| 1 | Most pooled experimental positives are clade-discriminating | CMH within subtype: VRC01 keeps 36 columns with the columnwise min-p procedure (22 also pooled-significant; 203 of the 239 pooled columns are not kept), 19 under the selection-aware global family (13 shared); VRC34.01 keeps 0 of 30. Direction-filtered: only variants marking resistance count (bNAb-ReP label 1 = sensitivity). Controls: within-subtype label permutation (25 permutations, `--permutations`) leaves the CMH methods at <= 2 columns (null 0.2-0.3 +/- 0.5-0.7) against 19-36 observed, while the pooled count sits ~3.6 sd above its subtype null; random strata of equal sizes keep 266 columns. Rows 36-37, 41 | proved |
| 2 | Subtype structure explains most of the pooled count, but the residual is real at subtype granularity | Within-subtype null 233.6 +/- 4.4 (200 permutations) vs observed 253 under the earlier procedure: z 4.4, p 0.005. The excess decays with clade depth and is gone at 90%-identity clades (z -0.4), where 514 tiny clusters make the permutation powerless by construction. Row 36 | proved at subtype granularity; undecided finer - the 90%-identity null is powerless by construction; counts from the pre-direction-fix procedure |
| 2 | Lognormal reservoir extinction: exact E[q^L] (Gauss-Hermite) equals the Monte Carlo within 4 SE and lies in every SSA interval (ART 0.0766 vs SSA 0.055 [0.025,0.09]; block-and-lock 0.0007 vs 0; shock-and-kill 0.9974 vs 1.0), while the suggested normal-MGF closed form is 0.4283 / 0.0493 / 1.0130 - outside the intervals and above 1. The ODE rebound concerns the mean; the cure probability is the lognormal Laplace transform. Blind sigma check: q is sigma-independent, and the rounded-draw prediction at sigma 0 and 2 lands inside the SSA Wilson interval in all 11 measured scenario-sigma cells (e.g., ART 0.5078 vs 0.525 [0.456, 0.593] at sigma 2; block-and-lock 0.2488 vs 0.23 [0.177, 0.293]). Pre-registered confirmation at sigma 0.5/1.0/1.5 (1000 reps, criterion fixed in code): accepted - 17/18 inside the Wilson interval, mean signed error -0.003, max absolute error 0.027. The pre-registered 50% cure threshold at 1000 reps was NOT met (predicted 0.500, SSA 0.534 [0.506, 0.568]); a post-hoc 5000-rep rerun gives 0.503 [0.489, 0.517], so the miss is a fluctuation, but it stays a failed pre-registration. The fixed-N formula's rate is higher (0.00681 vs 0.00656) and its SSA fraction at that rate is 0.564. Pre-registered master-equation oracle (small state, exact Markov chain, no product form): oracle 0.0638, SSA 0.0626 [0.0562, 0.0697], |error| 0.0012 - accepted. The properly powered threshold rerun (N=30, 5000 reps, |error| <= 0.03 pre-registered) is accepted too: predicted 0.5000, SSA 0.4960 [0.4821, 0.5099]; at the fixed-N formula's rate the SSA gives 0.5520 [0.5382, 0.5657], so that formula's 50% threshold is really 55%. The conditional extinction-time quartiles at that rate are predicted (454.0/560.5/646.9 d) and match the SSA (452.3/558.1/644.5 d, max relative error 0.4%), so the time distribution holds too. The master-equation oracle also holds in a harder regime (art 0.5, 60 days, sigma 1.0): oracle 0.1274 vs SSA 0.1238 [0.1150, 0.1332], |error| 0.0036; and for a Gamma reservoir of the same mean (shape 2): oracle 0.1005 vs SSA 0.0972 [0.0893, 0.1057]. The shape matters (lognormal 0.0638 vs Gamma 0.1005 at mean 2); Poisson and Gamma have exact closed forms, the lognormal does not. | model-internal, illustrative |
| 3 | The de-noised VRC01 set recovers VRC01's actual epitope | rel_sasa AUC 0.532 (pooled) -> 0.604 (columnwise) -> 0.501 (global family). 3NGB Fab contacts (59 in the fair universe): columnwise 6/21 vs 2.03 expected (2.95-fold, hypergeometric p 0.011; exposure-matched p 0.031; OR 4.05 [1.51, 10.86]), global family 3/11 vs 1.06 (2.82-fold, p 0.081; matched p 0.099; OR 3.64 [0.94, 14.10]), pooled 15/164 (0.95-fold, p 0.66; OR 0.92 [0.50, 1.70]). Rows 39-40 | need more info - marginal at best; an earlier 5/11, p 0.0019 came from an off-by-one (0-based contacts vs 1-based HxB2) now fixed with a regression test |
| 4 | The vulnerability score still points away from experimental escape after de-noising - this is not clade structure | AUC(frac_identical): pooled 0.300, de-noised 0.280 (columnwise) / 0.330 (global family), all below 0.5. Mechanism re-derived on the corrected sets (row 42): the de-noised columns are hypervariable (median modal frequency 0.618/0.692 vs 0.907) and, matched on variability, show no residual conservation deficit (+0.006 [-0.061, +0.079] / +0.038 [-0.053, +0.143]). The pre-fix rare-variant reading does not transfer. Rows 37, 12, 42 | negative in direction; variability mechanism |
| 5 | The 33-bnAb feature-importance proxy is not clade-contaminated | Top-20 FI columns' subtype-explained entropy percentile: above median in 14/33 bnAbs, sign test p 0.49; random top-20 control 0.50 +/- 0.11. Row 38 | negative |

What this does **not** show:

- It does not rescue the conserved+exposed heuristic. Conservation remains
  anti-predictive after de-noising (claim 4); escape needs variation.
- Exposure AUC is suggestive, not decisive: 0.604 for the columnwise VRC01
  set (35 positions) but 0.501 for the selection-aware global family
  (19 positions).
- Only two bnAbs have experimental labels; VRC34.01's de-noised set is
  empty (0 columns survive within subtype), so it has no AUC.
- 3NGB resolves a gp120-core fragment; VRC01 contacts outside it are
  untestable here.
- Escape positions are not protection: no immunogenicity or efficacy claim.

## Track 3 - exact search and identifiability (2026-12-18)

Question: exact minimum covers already exist (`tools/bnab_exact_covers.py`).
Which Track 3 statements survive that exactness - are the durability winners
optimal over the whole bnAb set, and is "cocktail X is best" identifiable
under strain resampling?

Method: `tools/bnab_identifiability.py` on the documented working panel
(2025 and 2020 releases) and on the exactly shared common block. Minimum
covers are the shared Berge enumeration; for k = 2, 3 every bnAb set is
scored in closed form with pairwise and triple intersection counts (no
breadth prefix, no combination budget), and near-optima are counted exactly.
Uncertainty is a 300-rep strain bootstrap; the class-pair claim adds a
class-label permutation null that keeps the class sizes and the
co-neutralisation matrix.

| # | Claim | Evidence | Status |
|---|-------|----------|--------|
| 1 | The heuristic's k=2 and k=3 durability winners are exact optima over the whole bnAb set | Pair and triple full enumeration: 10E8+VRC07 0.8735 (2025) / 0.8780 (2020); 10E8+PGDM1400+VRC01 0.9802 (2025), 10E8+PGDM1400+VRC07 0.9797 (2020) - the same winners `tools/bnab_real_cocktails.py` reported | proved |
| 2 | The minimum full-coverage cocktail size is identifiable | k*=3 on both working panels (940 / 1,076 covers, 761 / 685 up to interchangeable profiles, 207 / 133 bnAbs in some cover), but the strain bootstrap gives k*=2 in 63.7% / 77.0% and 2 / 3 strains are pivotal; the common block is k*=2 with k*=1 in 22.0% | negative |
| 3 | The durability optimum is sharply isolated | 1 triple within 0.005 of the maximum (2025), 4 (2020); bootstrap winner frequency 0.797 / 0.497 with 35 / 45 distinct tied triples - the value is sharper than the membership | proved exact values; exploratory |
| 4 | CD4bs+MPER is exceptionally complementary | It is the top class pair (0.8735 / 0.8780; strain-bootstrap winner 98.7% / 99.0%), but the class-label null selects it in 6.7% of shuffles and the observed value is below the null mean (z -1.66 / -1.55) | negative |
| 5 | A perfect-durability cocktail exists on the common block | 10E8+CAP256.J3LS+N6 has coverage 1 and resilience 1, but at least 100 triples lie within 0.001 of the maximum, so the identity is not identifiable | proved existence; negative identity |

What this does **not** show:

- Not a clinical claim: CATNAP is a curated panel, not a registry of
  circulating strains, and its IC50s come from heterogeneous assays.
- The 2020 and 2025 releases are cumulative, so cross-release agreement is not
  independent replication.
- The strain bootstrap treats strains as exchangeable; they carry subtype and
  phylogenetic structure, so the intervals are optimistic about new strains.
- Epitope classes are CATNAP binding-type strings (a quarter are ambiguous);
  coarse-graining them does not change the exact k=2/k=3 winners, but the
  resilience of other combinations can be inflated by class splitting.

## Track 2 - exact extinction probability for the reservoir model (2026-12-18)

Question: the stochastic extinction layer reports P(extinct) from a Gillespie
SSA, and at body scale the SSA returns 0 or an upper bound. Can the extinction
probability be computed exactly instead?

Method: for the linearised process (target cells fixed), the probability
generating function of (L, I, V) stays a product, so
P(extinct by t | L, I, V) = q_L(t)^L q_I(t)^I q_V(t)^V with q the solution of a
3-D backward ODE from q(0) = 0 (`src.reservoir_model.extinction_q`,
`exact_extinction`). Validated against the Gillespie SSA on small states and
against an independent master-equation solution (agreement 1e-11), and
applied to every scenario at 1 mL and body scale (`tools/reservoir_exact.py`).

| # | Claim | Evidence | Status |
|---|-------|----------|--------|
| 1 | The exact extinction probability is a product of per-cell probabilities | The generator maps product-form functions to product form; the ODE is solved to 1e-12; the pure-death case matches its closed form and the initial slopes are the loss rates; the SSA CI contains the exact value in all 3 validation cases (e.g. edit 0.02, 5L: SSA 0.0200 [0.0147, 0.0271] vs exact 0.0241), and an independent master-equation oracle agrees to 1e-11 (regression test `test_regression_extinction_keeps_surviving_parents` fixed a real parent-dropping error in the first ODE) | proved |
| 2 | At horizons long compared with I/V clearance, only L-directed mechanisms matter | q_I = q_V = 1 to machine precision by 730 days, so P = (1 - exp(-lambda_L t))^N with lambda_L = deltaL + edit + (1-lock)(r+lra): killing infected cells (ADCC, kill_boost) cannot change the cure probability | proved (linearised model) |
| 3 | Body-scale cure is governed by an exact threshold | 50% cure needs lambda_L t = ln(N/ln 2), i.e. 0.0163/day for N=1e5 and t=730: CRISPR (0.0215) and Combination (0.0165) cross it, while reactivation or killing strategies (<=0.0065) do not | proved (model); parameters illustrative |
| 4 | The exact values change the SSA's body-scale statements | SSA: shock-and-kill upper bound 2.73e-6, CRISPR 1.0, ART bound underflows. Exact: 2.5e-6, ~1.0, 1e-10001; expected cure days CRISPR 2.1, Combination 60, shock-and-kill 1211, ART 7679, block-and-lock 23527 | no conclusion reverses; the bounds become finite exponents |

What this does **not** show:

- Not a clinical claim: the parameters are literature-scale, not a patient fit,
  so the absolute years are illustrative.
- The exact probability is for the linearised process (T fixed) and uses the
  ODE reservoir mean as the initial count. Under the SSA's lognormal initial
  reservoir the body-scale exponents are not the mean-based ones (ART
  -10001 dex vs -29.25): they are prior-dependent bounds, method-dependent at
  the 1-3 dex level for the extreme cases, not measurements (HYPOTHESES row).
- It does not say which intervention will work in people.

Prediction check against ATI studies: the exact quantity is P(reservoir
extinct), a threshold-free lower bound on a study's "not rebounded" fraction
(viral control also prevents rebound). At the only two comparable endpoints
with both a timepoint and a fraction, RIO placebo (n=34, 1000 copies/mL,
140 d) and A5345 (n=45, 1000, 168 d), the exact body-scale extinction is
10^-40,801 and 10^-36,825 versus observed non-rebound 0.11 and 0.044. The
bound holds and is not predictive; inverting it gives only N >= 1.3 cells,
uninformative against the ODE mean. With n=2 the smallest two-sided rank p
for a perfect match is 1.00, so the criterion cannot be tested here -
recorded as a bound, not a predictor (`outputs/ati_exact_bound.csv`).

Cure frontier: the 730-day 50% threshold is lambda_L* = ln(N/ln 2)/t =
0.01549/day at the post-ART body reservoir (N=56,460), i.e. edit +
(1-lock)(r+lra) = 0.01399 beyond the baseline death/reactivation. A 72-point
grid (edit x lra x lock x kill_boost) confirms the frontier is one-dimensional
near the threshold (max spread 0.003 dex within fixed lambda) but not globally
(4.174 dex against a pre-specified 0.01 tolerance): the I/V transient leaks
into the exponent once N amplifies it. The practical reading: LRA alone needs
0.014/day (14x the modeled shock-and-kill dose) and editing needs 0.014/day,
while killing infected cells cannot reach the frontier
(`tools/cure_frontier.py`, `outputs/cure_frontier.csv`).

## Track 2 - timescale spectrum and slow manifold (2026-12-22)

Question: is the four-compartment reservoir model singularly perturbed in
every phase, and does the reduced latent equation predict the cure-phase
reduction?

Method: closed-form Jacobian of `reservoir_model.rhs` and of the (I, V)
block, evaluated at the start of the cure phase and after it (ATI) for every
scenario (`tools/timescale_spectrum.py`, `outputs/reservoir_timescales.csv`).
The slow-manifold outer solution for L is lambda_L = deltaL + edit +
(1-lock)(r + lra), so the predicted log10 reduction is lambda_L t / ln 10; the
I-chain reproduction is R = (1-alpha)(1-art) k T p / (c killI) with slow
growth g = Re lambda_max(I/V block).

| # | Claim | Evidence | Status |
|---|-------|----------|--------|
| 1 | The cure-phase reservoir reduction is the slow-manifold outer solution | Predicted vs measured log10 reduction within 0.03 dex in all 6 scenarios (ART 0.48/0.48, shock-and-kill 2.06/2.06, block-and-lock 0.16/0.16, CRISPR 6.82/6.78, ADCC 0.48/0.48, combination 5.23/5.23); eps = min/max |Re lambda| = 2e-5..4e-4 | proved (asymptotic; the residual is the O(R) de novo infection, R = 5e-3 under ART) |
| 2 | ATI rebound is a critical-layer problem, not an identified time | At T = lam/dT = 1e6 the I-chain has R = 1.042 and g = 0.041/day; t ~ (1/g) ln(V_thr/V0), so dt/d ln g = t/g (465 d at t = 20 d). | proved for the linearised I/V block; explains the [1.2, 35] d ensemble spread |

What this does **not** show:

- Rebound times: R is a difference of O(1) terms and g is 4% of deltaI, so a
  few-percent parameter change moves rebound by weeks. The ATI comparison's
  disagreement is expected at this order, not evidence about any intervention.
- The reduction is leading order only: the O(R) correction is negligible under
  ART but diverges as R -> 1, which is exactly the ATI phase.

## HIVdb phenotype screen (2026-12-18)

Question: do the HIVdb phenotype tables hide a resistance mutation with an
independent effect comparable to a major listed one, at a position the
standard lists do not name?

Method: `tools/hivdb_mutation_effects.py` on the filtered genotype-phenotype
tables (NRTI 1,867 isolates, NNRTI 2,269, PI 2,167, INI 752). Alleles come from
the P columns ("-" is wild type, mixtures contribute each letter, only the 20
standard amino acids, prevalence >= 20 isolates). Ridge regression of log10
fold-change per drug, standardised with the penalty chosen by 5-fold CV by
isolate, gives each allele's effect conditional on the others. A candidate is
unlisted only if its position is absent from the HIVdb major-mutation handout,
its additional-mutation list and the IAS-USA 2025 article text (the major table
alone omits established majors such as D30N and L33F). Validation refits
without the candidate and scores held-out carriers; the background control
regresses out every listed position and tests the residual with a permutation
p.

| # | Claim | Evidence | Status |
|---|-------|----------|--------|
| 1 | No unlisted mutation reaches major-mutation effect size | Top unlisted max abs coef 0.264 (NRTI), 0.648 (NNRTI), 0.257 (PI), 0.277 (INI) vs listed maxima 1.626, 1.578, 1.056, 1.245 (16-41%) | negative |
| 2 | A few small unlisted effects are independent and validate | RT 43E: held-out MAE gain +0.034, residual rho 0.101, permutation p < 0.001; RT 238T: +0.143, rho 0.132, p < 0.001 (32 carriers) | proved for these two; need more info for the rest |

What this does **not** show:

- Conditional association, not causality: isolates are observational and
  mutations are linked, so ridge coefficients share credit between correlated
  alleles.
- Many candidates have fewer than 5 carriers per fold, so their held-out
  validation is not computable (reported as nan, never as zero).

## CATNAP transfer structure (2026-12-18)

Question: is a bnAb's breadth, or a strain's difficulty, a portable summary
of the other half of the panel?

Method: `tools/catnap_transfer.py` on the common panel of both releases.
Split strains (or bnAbs) in half, score each held-out cell with the half-panel
mean, and take the rank AUC; 100 splits with percentile CIs and a
score-shuffle null. Compression is the Spearman of m-strain breadth with the
full-panel breadth across bnAbs.

| # | Claim | Evidence | Status |
|---|-------|----------|--------|
| 1 | Breadth is portable across strains | AUC 0.899 [0.890, 0.908] (2025), 0.906 [0.899, 0.913] (2020), null 0.500; 10 strains give Spearman 0.946 / 0.950 with full breadth | proved |
| 2 | Strain difficulty is not portable across bnAbs | AUC 0.590 [0.576, 0.602] / 0.586 [0.561, 0.606], null 0.500 - far below the strain axis | negative |
| 3 | The asymmetry replicates across releases | Same ordering and nearly identical AUCs in 2020 and 2025 | proved (cumulative releases, not independent) |
| 4 | A 10-strain panel preserves the pair-durability ranking on held-out bnAbs | Spearman 0.948 [0.922, 0.971] (2025), 0.938 [0.852, 0.977] (2020), minima 0.920 / 0.833; pre-specified floor 0.8 | proved |
| 5 | A 10-strain panel preserves the exact durability-optimal pair | Winner matches 0/20 splits (2025), 18/20 (2020) | negative |

What this does **not** show:

- Not a clinical claim: the common panel is a curated block, not a registry.
- The 2020 and 2025 releases are cumulative, so agreement is not independent
  measurement replication.
- The held-out halves share bnAbs (or strains); the units are not independent
  measurements.

## Independent DMS escape check (2026-12-18)

Question: outside CATNAP, are DMS escape profiles conserved across divergent
Env strains, and do bnAbs of different epitope classes escape via the same
positions?

Method: the 2025 J Virol panel (3BNC117 CD4bs, 10-1074 V3 glycan, on BF520 and
TRO.11) fetched by `tools/fetch_dms_3bnc117_101074.py`; per position the
maximum escape over mutations, HXB2 numbering. Overlap is the Jaccard index of
the top-20 positions against the exact hypergeometric null for two random
20-subsets, with a tolerance-matched subset (both strains above the median
entry effect) and BH over the 8 tests (`tools/dms_escape_conservation.py`).

| # | Claim | Evidence | Status |
|---|-------|----------|--------|
| 1 | 10-1074 escape is conserved across strains | J 0.176 (q 4e-5), tolerance-matched 0.143 (q 0.033) | proved |
| 2 | 3BNC117 escape is conserved across strains | J 0.026 (q 0.56), tolerance-matched 0.111 (q 0.087) | negative |
| 3 | Different-class bnAbs do not share escape positions | TRO.11 0 shared (p 1.0); BF520 1 shared raw (p 0.41) but 4 shared and q 0.04 after tolerance matching | proved with one marginal exception |

What this does **not** show:

- Two antibodies on two strains: the counts are small (2-6 shared positions of
  20), so the marginal BF520 exception is fragile to k.
- Tolerance matching uses entry effects, not antibody-specific binding.
- It replicates a published 10-1074 result; it is not a new discovery.

## Earlier tracks (one line each; details in README.md)

| Track | Finding | Status |
|-------|---------|--------|
| 1 | Reference-anchored conservation map on real NCBI Env sequences; MPER and fusion peptide most conserved, V1/V2 hypervariable | descriptive |
| 1b | Cross-clade conserved + 4NCO-exposed shortlist (the most defensible immunogen anchors) | candidate set, not validated |
| 1c | Structural contacts do not validate the shortlist: combined AUC 0.615 (exposure 0.681), precision 0.107 vs base rate 0.087, conservation adds nothing among exposed positions | negative |
| 1d | Pooled Fisher escape positions anti-enriched for conservation (proxy mean AUC 0.26 ident / 0.33 robust / 0.40 score) | negative; positive-set de-noising above |
| 1e | DMS: shortlist AUC 0.50; conservation -> intolerance 0.54, exposure -> tolerance 0.42 cancel | decomposition |
| 1e | Conditional discriminator between the two readings of the 1d anti-correlation: escape-hot x conservation interaction on DMS tolerance +0.0462 vs joint-shuffle null +0.0051 +/- 0.0377 (one-sided p 0.125); 80% power needs 0.094 | inconclusive (need more info); the independent-shuffle p 0.018 is anti-conservative; TRO.11 replicates the sign only (+0.017, p 0.34, 4/5 positive, min detectable 0.102) |
| 1f | Best combination is exposure alone (0.527); no formulation rescues the heuristic | negative |
| 1g | exposure+tolerance score: BF520 0.606 [0.562, 0.655] 7/7; TRO.11 within-strain 0.814 [0.682, 0.936] 5/5; frozen BF520->TRO.11 0.190 [0.069, 0.324] 0/5; contacts 0.531 | strain-specific: does not transfer |
| 1g | Rank-normalised frozen transfer: within-strain percentile ranks leave the BF520 -> TRO.11 AUC at 0.190 [0.068, 0.325] (raw 0.190), so the failure is not a scale mismatch. Tolerance predicts escape-hot in opposite directions across strains (mean rank AUC 0.619 BF520 vs 0.188 TRO.11) while exposure is near chance (0.527/0.473) - no frozen weighting can transfer. | negative |
| 2 | Reservoir ODE: strategy ranking stable to reservoir parameters (min Spearman 0.94, a tie swap) but less so to intervention strength (0.83); cell-level SSA extinction is near-binary per mL but collapses at body scale (shock-and-kill 0.995 -> 0.00); ADCC killing does not reduce the latent reservoir under ART | illustrative model (literature-scale parameters) |
| 2 | ATI immune-control calibration (`tools/ati_immune_control.py`): constant cytolysis leaves the rebound median at 3.7 d (98% rebounded by 140 d) for e <= 0.1; neutralisation f=0.5 matches the rebound fraction (88% vs RIO 89%) but not the median (7.3 vs 32.2 d), f=0.9 reaches median 14.6 d with only 18% rebounded | remains structural; no single constant knob fits both endpoints |
| 2 | Pre-registered inducible response (`tools/ati_immune_inducible.py`, extra I death s*V/(V+K), K=1e4): no s <= 32/day reaches the A5345 median; RIO stays at 3.7 d / 100% rebounded; the fully suppressed stratum (V<50) already rebounds in 3.7 d at s=0, and s=16 turns 53% into non-rebounds without delaying the rest | remains structural; the model's growth rate near the invasion boundary is too fast, not missing immune control |
| 2 | ATI method-gap decomposition (`tools/ati_method_gap.py`): baseline draw deterministic 110.9 vs stochastic 121.7 d; ensemble deterministic 3.7 vs stochastic 7.4 (paired ratio 2.02); lognormal removed 7.4 | the ~30x is draw selection (v_at_ati median 24.4 vs 0.49), not the stochastic ingredients |
| 3 | bnAb combination coverage + resistance bounds + TLA+ invariants P1-P4. Real CATNAP matrix (927 bnAbs x 2354 strains, 99,058 measured cells): same-class pairs are more redundant than breadth-matched different-class pairs (contrast -0.0272, 95% CI [-0.0332, -0.0213], permutation p = 1e-4), class-specific (V2 apex -0.087, V3 glycan -0.079, CD4bs -0.026, MPER -0.018); ranking still on the synthetic panel | real-data redundancy proved; replicated in the 2020 CATNAP release (-0.0334, p = 1e-4) and in both disjoint strain halves, but the database is cumulative so this is not independent measurement replication. Out-of-sample on held-out strains, the class-pair matrix predicts pair redundancy (Spearman 0.43) and triple-coverage error drops 0.0224 -> 0.0169 MAE vs breadth alone (2020: 0.0263 -> 0.0200), while inclusion-exclusion (0.0514) and shuffled labels (0.0185) do not help. Held-out bnAbs: pair RMSE still improves (0.0261 -> 0.0208; 2020 0.0357 -> 0.0276, rho 0.44/0.25) but the triple correction is not robust (2024 shuffled 0.0162 vs class 0.0165). On unseen 2025-04 pairs the class means give RMSE 0.0280 -> 0.0247 and rho 0.35 but MAE 0.0152 -> 0.0156. The triple failure is a class-aggregation limit: the pair-specific overlap sum predicts triple excess better than the class sum (test r 0.64 vs 0.51; MAE 0.0153 vs 0.0169 in 2024, 0.0148 vs 0.0164 in 2025). The hybrid (pair-specific, class fallback) equals the pair sum where pairs were measured and falls back on 3.0/3 pairs of held-out bnAbs, where it is the class model and stays non-robust (0.0165 vs shuffled 0.0162-0.0168). Per-strain Env features: PNGS count rho +0.038 with resistance (p 0.16, powered for 0.076), Env length +0.155 but +0.090 at >=50 bnAbs, subtype H 151.7 (p 0.0001) but 9.17 at >=50 bnAbs - not robust. Antibody sequences: VH length rho +0.224 (p = 1e-4, n 663; +0.218 deduped; within-class +0.305) but CDR3 lengths do not predict breadth (VH +0.059, VL -0.110) - exploratory association, no mechanism. Real common panel (163 bnAbs x 208 strains, largest exactly shared strain block): best pair durability 0.976 [0.957, 0.995], several triples 1.000 - a real-data ranking, descriptive. With VALANCE's curated class labels the redundancy contrast is -0.0302 [-0.0389, -0.0215], p = 1e-4, class ordering unchanged and held-out validations improved. Measured cocktails (43 regimens) match the union of components on 97.2% of strains but the class matrix does not predict their excess (rho +0.11, p 0.47, power 0.42). Replicate IC50s straddle the cutoff in 6.3% of multiply measured pairs (1,382 of 21,896; log SD p90 0.94), a ~6% flip rate on every hit call. At IC80 the redundancy contrast is -0.0230 [-0.0298, -0.0162], p = 1e-4, with held-out-bnAb triples 0.0190 -> 0.0154 vs shuffled 0.0175 - endpoint robustness; panel still representative, not a registry |
| 3b | Censoring sensitivity (`tools/catnap_censoring_sensitivity.py`): 784 of 166,089 IC50s have bounds that cannot decide the 10 ug/mL hit call; imputing them all as resistant moves the class-redundancy contrast -0.0272 -> -0.0278 (SE 0.0032), control reproduced | robust at class level; individual bnAb breadths are not (PGDM1406 75/88 ambiguous, shift up to 0.85); the k=2/k=3 cocktail picks are identified only optimistically - pessimistic bounds flip them to VRC07+4E10 and 10E8+VRC01+PGT128 (durability 0.980 -> 0.945) |
| 3 | Resistance bounds located by class (`tools/resistance_bound_calibration.py`): measured union sits at position 0.171 for same-class pairs vs 0.903 for different-class (difference -0.732, class-label permutation p 0.0005); survives the 2020 release, cutoffs 1/50, strain-family representatives and disjoint halves | proved, exploratory; full sharing of resistance is realistic for same-class cocktails, independence for class-diverse ones (this interval is not the Frechet bracket - see the sharp LP above) |
| 4 | 2026 trial pipeline dashboard | descriptive |

## Prior work

A literature check of every track's headline claims is in `docs/PRIOR_WORK.md`
(web search, 2026-12-18, not a systematic review). Summary: no wholly novel
biological result - most conclusions are previously reported or consistent with
prior work. Novelty is methodological only: the subtype-stratified de-noising of
bNAb-ReP calls, the TLA+ coverage specification, and the HIV-aware JAFFA
reference. Track 4 is descriptive.

## Reproduce

```bash
make test        # pytest -q, network-free
python -m src.main escape_validation --top-n 20   # Track 1d (needs the data/ cache)
make tlc         # Track 3 invariants (needs java)
```

## Session analyses added 2026-12-18

| area | result | status |
|------|--------|--------|
| visna-maedi | Facts doc `docs/visna_maedi_facts.md` (Wikipedia oldid 1383267995 cross-referenced with Larruskain & Jugo 2013 and Crespo 2011); 487 NCBI nuccore records fetched into `data/vmv/` (14 complete genomes, RefSeq NC_001452.1); 8 literature hypotheses | documented |
| visna-maedi | VMV vs HIV-1 (HXB2): protein homology only - pol 38.6% identity over 917 aa (z 176), gag 29.8%, env 27.5%; accessory proteins indistinguishable from the shuffled null (Tat z +1.5 vs HIV Tat, -1.7 vs Vpr); 0 of 9,081 20-mers shared | descriptive; sequence cannot settle the Tat-vs-Vpr naming |
| visna-maedi | Tat-vs-Vpr by genome position (`tools/vmv_orf_colinearity.py`): the single 95-aa accessory ORF between vif and env sits at normalised -0.003, HIV-1 vpr at -0.099 and tat at +0.350; length 95 vs Vpr 96 / Tat 86 | favours Vpr (Villet 2003); not settled, Tat activity unexplained |
| visna-maedi | Env glycan sequon co-preservation: the VMV pooled excess (+0.09) is a divergence-mixture artifact (within identity bins -0.007 and +0.003); HIV-1 shows a small excess (+0.03 to +0.04) stable across bins | negative for VMV |
| Track 3b | Strain difficulty explains a third of same-class bnAb redundancy: raw matched contrast -0.0272, after strain-difficulty decile stratification -0.0182 [95% CI -0.0236, -0.0128], permutation p = 1e-4. Robust to 5/20 bins, IC50 1/50, subtype strata, clonal removal and split halves; 2020 release -0.0269 [-0.0403, -0.0136]. Strain relatedness does not explain the residual: family-weighted (90% Env identity, 1314 families) -0.0177 (p = 1e-4), strains-per-family balanced (+0.071 on mean 12.7, p 0.54), and all six subtype blocks negative (B -0.0096, C -0.0158, A1 -0.0131, 01_AE -0.0059, 07_BC -0.0102, D -0.0848); 2020 family-weighted -0.0265. The redundancy also maps to Env positions: resistance-association profile correlation +0.2182 and z contrast +3.669 (p = 1e-4, jackknife SE 0.646; > 9000 pairs), and +0.2066 / +3.393 on one representative per strain family. The positional link replicates on the 2020 release (+0.1324, z +2.465, p = 1e-4; family reps z +3.136) and is epitope-specific: of the 8 class-release cells, 6 place their top-20 class-specific positions in the class's HxB2 region above the base rate (V3 2025 p 5e-5, V2 both releases, CD4bs 2020 p 0.005, MPER 2025 p 0.006; misses: CD4bs 2025 p 0.53, MPER 2020 p 0.33). A tree-based null (UPGMA on Env p-distances, each clade weighted as one unit at cuts 0.05-0.20) leaves it at -0.017 to -0.018 (2020 -0.024 to -0.027), so it is not a strain-phylogeny artifact at any tested depth. So the replicated redundancy is class-specific shared escape, not hard or related strains | proved, exploratory (cross-release stability, not independent replication) |
| Track 3b | Independent DMS check of the positional profiles: same-antibody CATNAP-vs-DMS Spearman -0.025 vs -0.003 cross (contrast -0.022, permutation p 0.82); top-20 overlap 0.8 vs 0.93 shared positions (p 0.39); 5 antibodies with 547-623 shared positions | negative - the CATNAP positional profiles are not confirmed by DMS, so the positional interpretation loses its independent support |
| Track 3b | Fair DMS check (pre-specified modes): all rho contrast -0.022 (p 0.82), shared -0.13 (p 0.39); tolerance-matched -0.003 (p 0.86), shared -0.08 (p 0.34); epitope-restricted leaves one same pair (+0.008, p 0.75); TRO.11 tolerance+epitope has no same pair | negative/uninformative - the positional claim is downgraded to a CATNAP-internal observation; independent replication is blocked on external data |
| Track 3d | Epitope-class-specific subtype coverage on the real CATNAP panel (1015 bnAbs x 2652 strains, 2461 with a subtype family): paired within bnAb vs subtype B, V3-glycan bnAbs lose 0.478 [-0.557, -0.399] on 01_AE (D -0.220, A -0.195, C -0.133), V2-apex bnAbs gain 0.368 [+0.297, +0.438] on 01_AE (07_BC +0.456, 02_AG +0.396, A +0.355, C +0.157). Difficulty-stratified MH keeps it (V3 -0.384, V2 +0.363); the 2020 release reproduces V3 (-0.487; V2 +0.174, weaker); one virus per patient keeps V3 at -0.461; BH q 0.0018 over the 40 class x family cells (5,000 permutations, p floor 0.0002). CD4bs bnAbs are weaker on C (-0.099) and 02_AG (-0.116). LANL reference reweighting is a small correction (V2 -0.042, V3 +0.023, CD4bs +0.019) because CATNAP's mix matches the reference (B 42% vs 41%) | proved, exploratory (cross-release stability, not independent replication; CATNAP tier uncontrolled) |
| Track 3e | The V3-glycan subtype gap is N332 sequon loss: N332 present in 11% of 01_AE vs 64% B, 70% C, 76% 07_BC strains (positions 99.7-100% known); V3 bnAbs hit N332+ strains +0.295 (p 0.0005, n 180; +0.240 difficulty-stratified), class-specific (CD4bs +0.02, fusion +0.03, MPER -0.05, V2 apex -0.16); 01_AE-B gap -0.478 -> -0.086 (N332) -> -0.117 (N332 x difficulty); per-bnAb N332 dependence vs 01_AE deficit rho -0.826 (p 0.0005). The V2-apex gain is not explained by N160 (residual +0.243, link rho +0.08, p 0.72) | proved for V3/N332; disproved for V2-apex/N160 |
| Track 3e | The N332 mechanism is predictive across subtypes: each V3 bnAb's hit rates on N332+ and N332- B strains, combined with per-subtype N332 prevalence, predict the other families' measured coverage at Pearson 0.855 / Spearman 0.469 over 59 bnAb x family cells, halving the MAE of the constant-B baseline (0.101 vs 0.184; reduction +0.083 [+0.049, +0.122] bootstrap over cells). 01_AE is over-predicted (0.169 vs 0.083): among N332- strains the residual 01_AE-B gap is null (-0.019 [-0.083, +0.045]), while the N332+ stratum is too thin to test (n_abs 0) | proved (transfers better than baseline); 01_AE residual open |
| visna-maedi | Codon-level dN/dS and site-level selection at sequons: no sequon-specific selection in VMV (omega 0.51 vs 0.47, permutation p 0.26) or HIV-1 (0.56 vs 0.54, p 0.62); site level 0/833 significant VMV positions, HIV-1 53/636 with sequon hits 7/55 vs 4.0 expected (hypergeometric P 0.16) | negative; H10 not decidable with sequence data |
| 1d | Label-free structural score (4NCO exposure + glycan occlusion, no training): BF520-007 0.529, BF520-CD4bs 0.526, TRO.11 0.470; max-statistic p 0.080/0.063/0.843; occlusion adds nothing beyond exposure (stratified AUC 0.49-0.53) | negative; blocker 10 stays open |
| 3 | Real-panel cocktail ranking (documented search rule; 350 bnAbs x 253 well-measured strains): k=2 10E8+VRC07 coverage 0.980, sharp joint resistance bracket [0.928, 0.980] (per-strain pointwise values [0.952, 0.976]), held-out 0.964 vs best single bnAb 0.487; k=3 10E8+VRC01+PGDM1400 coverage 0.996, sharp bracket [0.928, 0.996] (pointwise [0.965, 0.996]), held-out 0.972 - the sharp worst case does not flip the pick to k=2 | recommendation, not externally validated |
| 3 | Cross-release check on the 2020 CATNAP release: k=2 replicates (coverage 0.992, sharp bracket [0.939, 0.992] vs pointwise [0.962, 0.988], held-out 0.985); the k=3 ranking does not (different durability winner), and the sharp worst case (0.939) matches 2025 (0.928) more closely than the pointwise values did (0.965 both); the releases overlap (445/467 bnAbs, 1189/1191 strains) | cross-release stability, not independent replication |
| 3 | m-fold epitope redundancy (`tools/bnab_exact_durability.py --min-classes m`): exact minimum cocktail size for every strain to be hit by m distinct classes is 3, 5, 7, 10 for m=1, 2, 3, 4; m>=5 impossible on this panel (strain KNH1144 hit by only 4 distinct classes) | exact computation; the exact packing LP (27/13, rational primal/dual witnesses) proves the lower bound ceil(27m/13) = 3, 5, 7, 9, which is tight for m<=3 and off by one at m=4 (k=9 max 252/253, k=10 reaches 253), so the 2m+1 pattern fails at m=4; one bnAb per class (`--max-per-class 1`) keeps 252/253, with fine or coarse classes; panel-level, not a clinical claim |
| 3 | Exact minimum covers (hitting sets, capped at 3): no 2-bnAb cocktail covers the working panel; exactly 940 triples do (350 x 253), 1,076 on the 2020 release (197 x 246, 376 shared by name); the durability winners are not coverage-optimal | exact computation; the panel is a measurement-filtered subset |
| 3 | Exact durability curve (`tools/bnab_exact_durability.py`): certified MILP optima over all 350 bnAbs for k=2..6 - 221, 248, 252, 253, 253 of 253 - validated against the closed-form k=2/k=3 optima and brute force on small panels | exact computation; saturates at k=5 (documented 10 ug/mL cutoff) with k=4 exactly one strain short; the 2020 release has the same shape (216, 241, 245, 246, 246 of 246), random strain halves saturate at k=4, and merging or dropping the 31 unclassified class labels leaves 252/253 unchanged, coarse epitope regions give the same 248/252/253, and the resistance-consistent bnAb subset (177/350) keeps 252/253; cutoff-specific (IC50 1: k=5 is 251/253; IC50 100: k=4 already 253); panel-level, not a clinical claim |
| 3 | Cocktail line closed: no external labelled neutralisation panel in the repo (bNAb-ReP labels only VRC01/VRC34.01; 10E8 absent; CATNAP curates the published panels) | blocked (blocker 20) |
| 4 | Trial portfolio gaps: 35 trials, 10 targets x 3 types, 17 empty cells vs 16.7 +/- 0.8 expected under fixed marginals (p 0.839); the skew (30 preventive, CD4BS 16/35) explains the gaps | descriptive, no target x type bias detected |
| 1b | Track 1b shortlist under equal-group conservation: 112 -> 203 positions (mostly a calibration effect), subtype-specific churn 109 vs null 104 +/- 2.5 (p 0.03-0.06) | marginal correction, not a discovery |
| 1 | Subtype-stratified Env conservation (blocker 13 unblock path): GenBank subtype metadata for 1,000 Env records (521 labelled; B 266, C 173, CRF07_BC 50, CRF02 15); equal-group vs pooled map Spearman 0.950 vs a permuted-label null 0.982 +/- 0.006 (p < 0.005); largest shifts at gp41 798, V3 310, gp120 500, gp41 583, CD4bs 408 | proved - the unstratified map is composition-biased |
| 3 | CATNAP cross-release concordance: 52,906 shared measured pairs, 89.4% identical, Spearman 0.999, 0.23% flip the 10 ug/mL threshold; cocktail call differences 38 (k=2) / 25 (k=3) of 1,189 shared strains are almost all from newly added measurements, not contradictory values | release noise bounded; releases value-consistent |
| 1b | Untargeted-patch atlas (conserved, exposed, glycan-accessible, outside all bnAb footprints): 15 candidates in 10 mostly-singleton patches; footprint permutation p 0.86 (best score) / 0.90 (count) - no enrichment beyond a random footprint. Positive control AUC 0.563 | negative |
