# TODO

Living task list for the hiv_research project. Update on every work session.

## In progress
- (none)

## Done this session
- [x] Track 3d: subtype-resolved bnAb coverage on the real CATNAP panel
      (`tools/bnab_subtype_coverage.py`). V3-glycan bnAbs lose 0.478 hit rate on
      01_AE vs B (q 0.0018), V2-apex bnAbs gain 0.368 (q 0.0018); survives
      difficulty stratification, patient collapsing and the 2020 release. LANL
      reference reweighting is a small correction (CATNAP's mix matches it).
      See HYPOTHESES.csv and docs/RESULTS.md.
- [x] Track 3e: the V3-glycan gap is N332 sequon loss (`tools/glycan_dependency.py`).
      N332 in 11% of 01_AE vs 64% B; V3 hit advantage on N332+ +0.295
      (p 0.0005), class-specific; 01_AE-B gap -0.478 -> -0.117 with N332 x
      difficulty; per-bnAb link rho -0.826. The V2-apex gain is not N160
      (residual +0.243, link p 0.72). The B-fitted N332 model predicts other
      subtypes at Pearson 0.855 (MAE 0.101 vs 0.184), over-predicting 01_AE
      (0.169 vs 0.083): the N332+ residual is untestable (n_abs 0), the
      N332- residual is null (-0.019 [-0.083, +0.045]).

## Queued
- [ ] Curated subtype annotation for Track 1: the NCBI protein notes cover
      49/104 cached sequences with messy labels, and equal-group weighting
      gives a 3-sequence group the same weight as subtype B's 23. A LANL-style
      curated set would make the balanced estimate trustworthy (blocker 13).
      Partially addressed 2026-12-22: the LANL-HIV-DB Nextstrain tree gives a
      curated reference distribution (4686 Env strains) and
      `tools/lanl_reference_weights.py` reweights to it - our mix is not
      representative (TV 0.429) and 71 threshold positions move, but only
      33/104 cached sequences resolve to a family, so per-sequence labels are
      still missing.
- [ ] Sort sequence ids in `tools/subtype_balanced_conservation.py`'s
      permutation test: labels come from set iteration, so the seeded p-value
      is not reproducible across processes (found 2026-12-22 while adding the
      LANL reference tool: the same seeded p read 0.035/0.065/0.090 at 200
      permutations under different hash orders). Fix and update the quoted
      p 0.005 and its ledger row together.
- [ ] Group annotation for the HIV-2 Env set cached in `data/hiv_env_nt/`
      (690 records): the dN/dS analysis pools all groups, and HIV-2 groups
      A-H differ in pathogenesis. Fetch group labels (LANL or GenBank
      isolate fields) before any group-stratified claim.
- [ ] Re-run Track 3b on the post-2025 CATNAP release when LANL is back (latest
      archived: 2025-04-15, `tools/fetch_catnap.py --snapshot 2025`): repeat the
      pair and triple validations on measurements and bnAbs not used to fit, and
      promote only if both hold. Blocker 18.
- [ ] Calibrate the Track 2 ATI phase: add immune control, then re-compare
      against the ATI datasets. The whole-body stochastic ATI fixes the
      fractional-cell artifact, but at realistic R0 the ensemble still
      rebounds in 2.4-3.7 d (median) where trials see 16-32 d.
- [ ] Patient-derived reservoir size distribution for Track 2 (IUPM/IPDA
      measurements) to replace the lognormal placeholder around the ODE mean.
- [ ] Visna-maedi follow-up H10 (`docs/visna_maedi_facts.md`): test
      whether Env mannosylation sites are conserved by MR-entry constraint
      rather than immune evasion.
- [ ] Deeper real data: the full SRP184507 study (71 samples) or a productively
      infected sample; SRR8545439 alone is too shallow for HIV-host junctions.
- [ ] Obtain real HIV-infected cell or patient RNA-seq (public GEO/ArrayExpress or
      collaboration data) and run it through Track 5; calibrate the `aligns`
      confidence criterion against real reads.
- [ ] Investigate order-dependent flake in
      `test_permute_within_preserves_group_counts` (failed once with
      AttributeError in a full run, passes in isolation and on reruns). Most
      plausible cause: `src/escape_validation.py` was mid-edit by the parallel
      agent during that run; not reproducible since. Reopen if it recurs.
- [ ] Lean backend for the TLA+ fragment (`tla_lean.py` port): needs a Lean 4
      toolchain, and a check that `Coverage.tla` fits the emitted fragment.
- [ ] Consumers for the Beta-Binomial BLUP and Dirichlet-Multinomial alpha
      (library primitives today; no track needs them yet).
- [ ] Certify m-fold redundancy for m >= 5 (impossible on the 350-bnAb CATNAP
      panel: strain KNH1144 has only 4 distinct classes available) - needs a
      larger/more diverse bnAb panel.
## Done
- [x] **m-fold redundancy minimum sizes and exact packing lower bound (2026-12-22).**
      `durability_milp(..., min_classes=m)` certifies the minimum size for every
      strain to be hit by m distinct classes: 3, 5, 7, 10 for m = 1, 2, 3, 4.
      m=4: k=9 is certified at max 252/253 and k=10 reaches 253, so the 2m+1
      pattern fails at m=4. m>=5 is impossible (strain KNH1144 has only 4
      distinct classes available). `packing_lower_bound` computes the exact
      fractional packing LP value 27/13 (verified rational primal and dual
      witnesses), which proves |C| >= ceil(27m/13) = 3, 5, 7, 9, ... for every
      m-fold cover - tight for m <= 3, off by one at m = 4.
- [x] **m-fold epitope redundancy: the saturation sequence is 3, 5, 7 (2026-12-22).**
      `durability_milp(..., min_classes=m)` with a binary class-selection
      formulation for m >= 3 (the pairwise rows time out). Certified exact:
      m=3 reaches 247 at k=5, 251 at k=6 and 253 at k=7, so its saturation is
      exactly 7; with m=1 (minimum cover 3) and m=2 (5) this gives 2m+1 at
      three points (conjectural beyond). Cross-release and label variants:
      the 2020 panel gives 241/245/246 and coarse classes 247/251/253, all
      saturating at 7 - eight exact determinations. The first multiclass
      prototypes
      were invalid (the y variable block overlapped the class variables);
      every value is now cross-checked by a direct count, and m=2 reproduces
      the documented 221/248/252/253. HYPOTHESES row appended (147/175).
- [x] **Timescale spectrum and slow-manifold check for Track 2 (2026-12-22).**
      `tools/timescale_spectrum.py` + `tests/test_reservoir_timescales.py`
      (13): closed-form Jacobian of `reservoir_model.rhs` (checked against
      central differences, the oracle itself checked for step convergence),
      I/V block eigenvalues against numpy, and the slow-manifold prediction
      `lambda_L * days / ln10` against the ODE's measured reduction in every
      scenario (max 0.03 dex; eps = min|Re|/max|Re| = 2e-5..4e-4). At ATI the
      I-chain is near-critical (R = 1.042, g = 0.041/day), so `dt/d ln g =
      t/g`: rebound time is ill-conditioned by construction, which is the
      missing explanation for the ATI calibration failure and the [1.2, 35] d
      ensemble spread. HYPOTHESES row appended (146 experimental / 174
      ledger).
- [x] **Exact dual certificate for the sharp pessimistic coverage (2026-12-22).**
      `exact_worst_case` in `tools/bnab_resistance_lp.py`: the worst-case LP's
      dual has only k variables, g(lam) = sum f lam + sum_s w_s max(0, 1 -
      sum_{hitters} lam), so a complete vertex enumeration over the breakpoint
      hyperplanes yields the exact minimum as a Fraction. On the documented
      cocktails it certifies 5317/5727 for both, matching the LP float to 15
      digits; the PSLQ audit row is now verified instead of a candidate.
      Validated against exhaustive integer joints (30/30 tiny random cases)
      and pinned by two regression tests: a zero-f coordinate must keep
      lam_i <= 1 (never drop it), and the minimiser may lie outside
      d.lam <= 1.
- [x] **PSLQ run on the project's LP values (2026-12-22).**
      `tools/pslq_project_audit.py` + `tests/test_pslq_audit.py` (5): the
      sharp resistance values recover as small rationals (248/253, 252/253
      optimistic; 5317/5727 pessimistic for both cocktails, candidates), while
      the per-strain Frechet values have exact denominators ~1e7 (computed
      independently in Fractions, matching the code to 1e-15) and are NOT
      identifiable from float64 - one hit is a different rational within
      tolerance (230263045693/231279991861 vs 62720/62997), so no hit at that
      scale is ever trusted. The exact certificate for 5317/5727 stays queued.
- [x] **Exact durability curve and its saturation point (2026-12-22).**
      `tools/bnab_exact_durability.py` + `tests/test_bnab_exact_durability.py`
      (16): a certified MILP over all bnAbs (class-hit rows as inequalities
      plus a base row per strain; the first formulation had neither and
      overcounted strains nobody hits). 2025 panel: k=2..6 = 221, 248, 252,
      253, 253 of 253; 2020 release: 216, 241, 245, 246, 246 of 246. k=4 is
      exactly one strain short on both releases and k=5 reaches n, which
      cannot be exceeded, so the durability curve saturates at k=5. Random
      strain halves saturate at k=4; merging or dropping the 31 unclassified
      bnAbs leaves 252/253 unchanged; coarse epitope regions give the same
      248/252/253; and the resistance-consistent bnAb subset (177/350, the
      resistance marginals otherwise infeasible) keeps 252/253. k=2/k=3
      reproduce the independent closed-form optima. HYPOTHESES row appended
      (144 experimental / 172 ledger).
- [x] **Sharp mean resistance bracket folded into the library (2026-12-22).**
      `bnab_coverage.sharp_mean_coverage` solves both LP ends over conditional
      failure marginals; `resistance_bounds` adds `coverage_sharp_optimistic`,
      `coverage_sharp_pessimistic` and `sharp_feasible`;
      `tools/bnab_resistance_lp.py` delegates to it. Found and fixed: the first
      LP left strains no combo member hits free and counted them as covered
      (sharp 1.0 -> 0.980/0.996); the pessimistic per-strain value is not a
      joint floor (2 bnAbs x 2 strains, f=(0.9, 0.3): per-strain [0.4, 0.45]
      vs sharp [0.2, 0.3], the "worst case" above the sharp best case).
      Real panel 2025: k=2 [0.9284, 0.9802], k=3 [0.9284, 0.9960]; 2020:
      [0.9389, 0.9919] / [0.9389, 0.9959]. `Coverage.tla` Sum -> SumF
      (multiplicity; P8), new `CoverageJoint.tla` + `CoveragePanel4` enumerate
      the physical joints, and the committed `run_tlc.sh` merge-conflict
      markers are removed. HYPOTHESES row appended (143 experimental /
      171 ledger).
- [x] **Data integrity checker + provenance manifest (2026-12-22).**
      `tools/data_integrity_check.py` + `tests/test_data_integrity_tools.py`
      (30, network-free): affine-duplicate series (widest-pair fit, at least
      3 common points, constants reported separately), values repeated across
      columns, constant products (mean x SE), cross-file reuse, and a sha256
      manifest (`data/MANIFEST.json`) with `record`/`verify`. Starter entries:
      the three CATNAP releases, Env/HxB2 references, trials and ATI
      literature. On real tables: no affine duplicates or constant columns in
      the bNAb-ReP feature-importance or DMS effect files; the CATNAP panel has
      54 constant strain columns and tie-driven weak 3-point matches, so a
      sparse IC50 matrix gives no actionable duplication signal.
      Extended (47 tests) with the detectors the Pachter-style audit still
      lacked: shifted/overlapping subsequence matching (exhaustive over shifts,
      runs break at gaps), maximum-coverage piecewise affine segmentation
      (DP, not greedy - the greedy version loses a segment after a failed one),
      and a seeded permutation null for the affine pair count with an
      empirical p. New CLI: `shift`, `segments`, `check --null N`.
- [x] **Sharp mean bound for resistance coverage (2026-12-21).**
      `tools/bnab_resistance_lp.py` solves the exact LP over conditional
      failure marginals: the per-strain upper bound (q = f everywhere) is not
      jointly attainable. Counterexample 2 bnAbs x 2 strains, f=(0.5,0.5):
      exhaustive joints 0.5 vs old 0.75 (regression test); the LP also flags
      infeasible f_i (above the neutralised fraction). Real panel: per-strain
      0.976/0.996 vs LP sharp 1.0 for the documented k=2/k=3 winners (that 1.0
      was a no-hitter bug, corrected 2026-12-22: 0.9802/0.9960). The
      pessimistic end stayed documented as sharp until the 2026-12-22 joint
      counterexample. Docstring corrected; folding the LP into
      `resistance_bounds` done 2026-12-22.
- [x] **Screening design formalized.** `formal/DesignOrth.tla`: balance,
      pairwise orthogonality, exact main-effect recovery, folded triple-product
      cancellation; `DesignOrthPanel` TLC green; differential test vs
      `design.hadamard` (orders 2-16) and `design.screen`. No new bug.
- [x] **Track 1c fair universe formalized.** `formal/FairUniverse.tla`: the
      +1 label image of the 0-based contacts, the dropna universe as an
      intersection; I1-I5. `FairUniversePanel` TLC green; differential test
      vs `is_contact` (now a pure function) and `env.load_fair_universe`. No
      new bug.
- [x] **Track 5 CIGAR walk formalized.** `formal/CigarWalk.tla`: query/reference
      counters as a state machine over the ops; I1 bound, I2/I3 prefix-sum
      exactness, I4 aligned + soft clips = len(SEQ). `CigarWalkPanel` TLC
      green; differential test vs `aligned_query_length` and the SAM
      accounting on the real NFS SAMs. No new bug.
- [x] **Cross-track: shortlist vs bNAb-ReP IC50 labels (2026-12-18).**
      `tools/shortlist_bnab_escape.py` + `tests/test_shortlist_bnab_escape.py`:
      variant-count-matched mean delta -0.307 for VRC01 (p < 0.0005) and
      -0.028 for VRC34.01 (p 0.019): the shortlist is depleted of
      neutralisation-associated positions, consistent with the DMS negatives.
- [x] **CATNAP censoring sensitivity (2026-12-18).**
      `tools/catnap_censoring_sensitivity.py` + `tests/test_catnap_censoring.py` (3):
      784/166,089 IC50s have bounds that cannot decide the hit call; the
      pessimistic imputation moves the class-redundancy contrast only
      -0.0272 -> -0.0278 (control reproduced). Class-level result robust;
      PGDM1406/1403 breadths are effectively unmeasured (up to 0.85 shift).
- [x] **TLA+ model for Track 1c (2026-12-18).**
      `formal/EpitopeContacts.tla` + `EpitopeContactsPanel`: the Env/antibody
      chain partition and contact extraction of `src/lib/structure.py`.
      Invariants I1-I6, including I2 (an antibody chain is never Env) - the
      Fab heavy-chain bug. TLC green; panel added to `formal/run_tlc.sh`;
      differential tests in `tests/test_spec_consistency.py`
      (`test_epitope_partners_match_spec`, `test_epitope_env_veto_matches_spec`,
      `test_epitope_antibody_predicate`). Coverage 8/11 tracks.
- [x] **ATI method-gap decomposition (2026-12-18).**
      `tools/ati_method_gap.py` + `tests/test_ati_method_gap.py` (4): the ~30x
      is draw selection, not the stochastic machinery. Baseline draw 110.9 d
      deterministic vs 121.7 d stochastic; ensemble 3.7 vs 7.4 (paired 2.02);
      removing the lognormal changes nothing. The remaining mismatch to the
      observed 16-32 d is the post-ART viremia/reservoir distribution
      (blocker 11). Recorded as disproved, not a breakthrough.
- [x] **Inducible immune control in the ATI phase (2026-12-18).**
      `tools/ati_immune_inducible.py` + `tests/test_ati_immune_inducible.py` (6):
      the pre-registered form s*V/(V+K), K=1e4, calibrated on A5345, fails - no
      s reaches a 22 d median and the fully suppressed stratum already rebounds
      in 3.7 d at s=0. It converts rebounds into non-rebounds instead of
      delaying them. Recorded as disproved; the mismatch stays structural.
- [x] **Independent DMS escape check (2026-12-18).**
      `tools/fetch_dms_3bnc117_101074.py` caches the 2025 3BNC117/10-1074 DMS
      tables; `tools/dms_escape_conservation.py` tests cross-strain and
      cross-class escape overlap with an exact hypergeometric null, tolerance
      matching and BH. 10-1074 is strain-conserved (q 4e-5/0.033), 3BNC117 is
      not (q 0.56/0.087); cross-class overlap is null in TRO.11 and marginal in
      BF520 after tolerance matching (q 0.04). Tests
      `tests/test_dms_escape_conservation.py` (7).
- [x] **Independent subtype annotation attempt (2026-12-18).**
      Nearest-reference assignment from the labelled Env nucleotide panel:
      68/104 labelled, B-reliable only (23/23 B notes agree; A/C ->
      recombinants). Balanced shortlist 194 vs uniform 211, only 10 positions
      off the notes-only balanced one: the shortlist's subtype dependence is
      label-source-robust. A curated LANL set is still needed for blocker 13.
- [x] **Cross-track: subtype-balanced shortlist vs DMS.**
      `tools/shortlist_dms_balance.py` + `tests/test_shortlist_dms_balance.py`:
      balanced 192 vs uniform 215 positions; against the BF520 labels AUC
      0.454/0.454 (intolerant, p 1.0) and 0.481/0.490 (escape, p 0.51).
      Balancing does not improve the shortlist as a DMS predictor.
- [x] **ATI immune-control calibration attempt (2026-12-18).**
      `tools/ati_immune_control.py` + `tests/test_ati_immune_control.py` (5):
      no constant knob reproduces RIO's median and rebound fraction. Killing
      leaves the median at 3.7 d for e <= 0.1; neutralisation f=0.5 matches
      the fraction (88% vs 89%) at median 7.3 d, f=0.9 reaches median 14.6 d
      with only 18% rebounded. The mismatch stays structural; recorded as a
      disproved hypothesis, not a breakthrough.
- [x] **Track 1d discriminator attempt (2026-12-18).**
      `tools/track1d_discriminator.py` + `tests/test_track1d_discriminator.py` (5):
      the interaction of escape-hot labels with conservation on DMS mutation
      tolerance is +0.0462 vs a joint-shuffle null +0.0051 +/- 0.0377 (p 0.125
      one-sided). The independent-shuffle p 0.018 is anti-conservative. 80%
      power needs 0.094, so 7 antibodies cannot separate the two readings -
      recorded as need more info, not a breakthrough. TRO.11 (`--dataset tro11`,
      5 antibodies): mean +0.0168 vs null +0.0005 +/- 0.0412 (p 0.344), same
      sign, no replication (min detectable 0.102).
- [x] **CATNAP transfer structure (2026-12-18).**
      `tools/catnap_transfer.py` + `tests/test_catnap_transfer.py` (11): on the
      common panel, bnAb breadth measured on half the strains predicts the
      other half at AUC 0.899 (2025) / 0.906 (2020), while strain difficulty
      predicts held-out bnAbs at only 0.590 / 0.586 (null 0.500). Ten strains
      reproduce the full-panel bnAb ranking at Spearman 0.946 / 0.950. The
      asymmetry replicates: breadth is portable across strains, strain
      resistance is bnAb-specific. A 10-strain panel also preserves the pair
      durability ranking on held-out bnAbs (0.948 / 0.938) but not the exact
      optimal pair (0/20 in 2025, 18/20 in 2020). Individual-level ATI
      validation is blocked (ROAD_BLOCKERS 22: ACTG agreement, reCAPTCHA,
      Dryad 403).
- [x] **Visna-maedi H9: Tat vs Vpr by genome position (2026-12-18).**
      `tools/vmv_orf_colinearity.py`: the single 95-aa accessory ORF
      between vif and env sits at normalised -0.003 of that window, where
      HIV-1 has vpr (-0.099; tat +0.350), and its length (95) is closer to
      Vpr (96) than Tat (86). Position favours the Villet 2003 Vpr reading;
      homology is null both ways and the reported Tat activity is
      unexplained. Tests `tests/test_visna_orf_colinearity.py` (5).
- [x] **Reference-anchored mapping formalized.** `formal/EnvMap.tla`: the
      alignment-column walk as a state machine; I1 bounds, I2 order-preserving,
      I3 exact prefix-count set, I4 counters, I5 distinct reference positions.
      `EnvMapPanel` TLC green; differential test against `align.aligned_pairs`
      plus a cached-Env invariant run. No new bug.
- [x] **Cure-probability frontier (2026-12-18).**
      `tools/cure_frontier.py` + `tests/test_cure_frontier.py` (5): 72-point
      intervention grid with the exact body-scale extinction. The 730-day 50%
      threshold is lambda_L*=0.01549/day; the frontier is one-dimensional near
      it (1e-4 dex) but not globally (0.048 dex), and infected-cell killing
      cannot reach it. LRA alone needs 0.014/day (14x the modeled
      shock-and-kill dose), editing 0.014/day. No external validation set of
      ATI endpoints exists (n=2, and the exact quantity is a bound).
- [x] **Track 1e quartile labelling formalized.** `formal/DmsQuartile.tla`: exact
      quarter-integer quantiles, inclusive thresholds, missing positions
      unlabelled; I1-I4 (upper/lower sets, at least a quarter, constant data).
      `DmsQuartilePanel`/`Panel2` TLC green; differential test in
      `tests/test_spec_consistency.py`. The formalisation found a real bug:
      missing DMS values were labelled 0 and counted as AUC negatives
      (n_total 610 -> 595/596, AUC shifts <= 0.005); `labels_quartile` is now
      module-level with a regression test.
- [x] **HIVdb phenotype mutation screen (2026-12-18).**
      `tools/hivdb_mutation_effects.py` + `tests/test_hivdb_mutation_effects.py`
      (10): per-drug ridge with CV, a conservative listed set (HIVdb handout
      plus the IAS-USA 2025 text), held-out carrier MAE gain and a residual
      permutation control. No unlisted mutation reaches major effect size
      (16-41% of the listed maximum); RT 43E and RT 238T are small validated
      associations. The IAS-USA figure itself is image-only, so the reference
      is the handout plus the article text.
- [x] **Exact extinction probability for the reservoir model (2026-12-18).**
      `src.reservoir_model.extinction_q` / `exact_extinction`: the linearised
      process has a product-form generating function, so P(extinct by t) is
      exactly q_L^L q_I^I q_V^V from a 3-D backward ODE. Validated against the
      Gillespie SSA (3/3 Wilson CIs contain the exact value). At 730 days
      q_I=q_V=1 to machine precision, so only L-directed mechanisms matter and
      the 50% cure threshold is lambda_L*t = ln(N/ln 2) (0.0163/day at body
      scale); `tools/reservoir_exact.py` turns the SSA's underflowing bounds
      into finite exponents and ranks expected cure days. Against ATI studies
      the exact value is only a bound: 10^-40801.5 and 10^-36825.3 at the two
      comparable endpoints vs observed non-rebound 0.11 and 0.044, with n=2
      making the smallest two-sided rank p 1.00 (`outputs/ati_exact_bound.csv`).
      Tests `tests/test_reservoir_exact.py` (11).
- [x] **Track 3 identifiability of the exact cocktail search (2026-12-18).**
      `tools/bnab_identifiability.py`: exact pair/triple durability over the
      whole bnAb set with intersection counts, near-optimum counts, strain
      bootstrap of the cover number and of the winners, and a class-label
      permutation null. The heuristic's durability winners are exact; k*=3 but
      k*=2 in 64-77% of bootstraps (2-3 pivotal strains); 1 (2025) / 4 (2020)
      triples within 0.005 of the optimum; CD4bs+MPER is stable to resampling
      but not above its label null (z -1.66 / -1.55). Tests
      `tests/test_bnab_identifiability.py` (13).
- [x] **Sharp resistance bounds (2026-12-18).** `resistance_bounds` reported a
      bracket whose ends were not the sharp Frechet bounds: the "worst case"
      1 - max f is unattainable (P(all fail) <= min f) and independence
      1 - prod f is not the best case. Proved and implemented the sharp
      interval [1 - min f, 1 - max(0, sum f - |H| + 1)] (nested resistance
      attains the lower end for every strain at once), independence kept as
      `coverage_independent`. Exhaustively checked over every integer coupling
      for small cases; `formal/Coverage.tla` P5-P7 updated and TLC green; the
      `tests/test_spec_consistency.py` transcription updated. Real-panel
      re-run: the k=3 winner's worst case (0.9653) now exceeds the k=2 pick's
      (0.9517), reversing the documented flip to k=2 (2020 release: 0.9653 vs
      0.9625); HYPOTHESES rows 90/92/93 and docs/RESULTS.md corrected.
- [x] **Exact minimum cocktails on the real CATNAP panel (2026-12-18).**
      `tools/bnab_exact_covers.py` on the documented working panel: no
      2-bnAb cocktail covers it; exactly 940 3-bnAb covers exist (e.g.
      10-1074+10E8+PG16), 1,076 on the 2020 release (376 shared by name). The
      durability winners (k=2 10E8+VRC07 coverage 0.9802, k=3
      10E8+VRC01+PGDM1400 0.9960) are not coverage-optimal. Complete
      binary-branching enumeration in `combinatorics` (a capped Berge pass
      blows up to millions of partials; an earlier dedupe-by-sorted-pick rule
      undercounted 940 -> 230 and was caught before documenting).
- [x] **Fusion matching formalized.** `formal/FusionMatch.tla`: matching semantics,
      tp/fp/fn accounting and Berge's equivalence via alternating reachability;
      `FusionMatchPanel` checks a maximum and a non-maximum matching on the same
      greedy-trap graph (TLC green). Differential test of `match_pairs` against
      scipy's Hopcroft-Karp on random graphs. Coverage: 6/11 (with parallel work).
- [x] **Track 1b selection formalized.** `formal/EnvRobust.tla`: exact-fraction
      min over well clusters with data, the shortlist, and the stretch
      partition; invariants I1-I9 (plain cluster monotonicity is false - a new
      cluster can bring data - so I3 is the guarded form), `EnvRobustPanel`
      TLC green. `group_stretches` extracted from `run()`; differential test in
      `tests/test_spec_consistency.py` against `cluster_robustness` and a
      graph-traversal transcription of `Chain`.
- [x] **Combinatorics/number-theory batch (2026-12-18).** `src/lib/combinatorics.py`:
      minimal transversals (Berge) and minimum hitting set (branch and bound),
      Burnside orbit counts, weighted Aho-Corasick motif counts (the
      Goulden-Jackson quantity) and longest-run distributions, NTT convolution
      mod 998244353. `design.covering_array` (greedy, certified) and
      `design.halton`/`radical_inverse` (prime bases); `stats.hypergeom_sf` and
      `stats.fisher_exact_2x2` in integer/Fraction arithmetic; `io.stable_hash`
      over 2^61-1. Track 3 gains `profile_classes`, `cocktail_orbits`,
      `minimal_covers`, `minimum_cover` and `exact_coverage` (multinomial
      inclusion-exclusion; equals `evaluate_combo` coverage on random panels and
      weighted direct counts). Tests: `tests/test_combinatorics.py` plus
      additions to `test_units.py`/`test_bnab_resistance.py` - brute force on
      small cases and OEIS oracles A000045/A000073/A007318. TLA+ untouched: the
      Track 3 helpers are pure (Hit/Resilient unchanged), and the panels are
      2^4 subset enumerations, so antibody-permutation symmetry has nothing to
      shrink. `ntt_convolution` and `stable_hash` have no consumer yet
      (primitives, like the BLUP).
- [x] **Public HIV/AIDS data catalogue + fetchers (2026-12-18).**
      `docs/public_hiv_data_sources.md` catalogues the sequence, immunology,
      resistance, cohort, surveillance, omics and reagent resources with their
      access models; `tools/fetch_hivdb.py` caches the Stanford HIVdb
      genotype-phenotype tables and `tools/fetch_unaids.py` the newest UNAIDS
      AIDSinfo zips, both verified live; tests
      `tests/test_fetch_public_hiv_data.py` (13 network-free checks).
- [x] **Decorator vocabulary verified (no code gap).** `tools/tla.py` is identical
      to the sibling repos' decorator module and the extractor reads the same
      attributes; pinned by `test_extract_reads_full_decorator_vocabulary`
      (`replies=`, `requires=`, `raises=`, positional phase).
- [x] **Stratified ranking formalized.** `formal/StratifiedRank.tla`: range,
      within-stratum monotonicity, stratum isolation and partition of the qcut
      bins; `StratifiedRankPanel` TLC green; differential test against
      `stratified_rank` on a clean quantile case plus property tests on ties.
      Coverage: 4/11 tracks.
- [x] **Nested-CV leakage formalized.** `formal/NestedCV.tla`: outer/inner fold
      exclusion, outer-fold partition, and I4 (a held-out antibody's scores cannot
      change its L2 choice) on a falsification panel; `NestedCVPanel` TLC green; unit
      test rewrites the held-out labels and asserts the chosen L2 is unchanged.
      Coverage: 3/11 tracks.
- [x] **Escape selection formalized.** `formal/EscapeSelection.tla`: exact integer BH
      step-up, q-values as fractions, resistance direction and column projection;
      invariants I1 (monotone q == step-up), I2 (q monotone), I3 (level monotone),
      I4 (direction). `EscapeSelectionPanel` TLC green; differential test against
      `stats.bh_qvalues` (float-boundary decisions excluded). Coverage: 2/11 tracks.
- [x] **HIVoligoDB integration (2026-12-18).** `tools/fetch_hivoligodb.py`
      caches the commit-pinned SQLite catalogue; `tools/hivoligodb_analysis.py`
      audits it and cross-checks Track 1: Score = mean(PIS, 3'PIS, PPI) to
      0.0067 (n=445), primer PIS vs its own window PIS rho 0.909/0.910
      (HIV-1/HIV-2, permutation p 0.0001), Env oligos vs Track 1 rho 0.452
      (n=60, p 0.0005). Window positions are alignment columns, not HXB2
      positions (the reference-coordinate join gives rho 0.013). Tests
      `tests/test_hivoligodb.py`. Blocker 21 (alignments not in the DB).
- [x] **Cocktail line closed: no external panel (2026-12-18).** The
      10E8+VRC07 recommendation cannot be tested outside CATNAP: bNAb-ReP has
      33 bnAb alignments but IC50_50 labels only for VRC01/VRC34.01, and 10E8
      is absent entirely; the CATNAP releases overlap heavily. Recorded as
      blocker 20; the line stays closed until a labelled external panel exists.
- [x] **Track 3 cross-release check (2026-12-18).** The documented panel
      rule and ranking rerun on the 2020 CATNAP release
      (`--matrix data/catnap/2020/panel_matrix.csv --tag 2020`): the k=2
      winner 10E8+VRC07 replicates (2020 coverage 0.9919, resistance
      [0.9251, 0.9858], held-out 0.9854 vs 2025 0.9802/[0.9154,
      0.9745]/0.9638), the k=3 ranking does not (2020 durability winner
      10E8+VRC07+PGDM1400), but the k=3 pessimistic resistance bound does
      (0.8058 vs 0.8086). Releases overlap heavily (445/467 bnAbs,
      1189/1191 strains), so this is cross-release stability, not
      independent replication.
- [x] **`tla_extract.py --coverage`.** Ported from quadfix's `tla_coverage.py`:
      `--coverage [FILTER]` reports which src/ tracks have a TLA+ model (from the
      formal header comments), marks stateful unmodeled tracks with `*`, tested in
      `tests/test_tla_extract.py`. Run `python tools/tla_extract.py
      --coverage` for the current report; it grows as specs land.
- [x] **Resistance bounds formalized.** `Coverage.tla` gains P5-P7 (bracket,
      zero-resistance identity, resistance monotonicity) over integer numerators;
      `CoveragePanel3` exercises them, TLC green; hand transcription in
      `tests/test_spec_consistency.py` matches `resistance_bounds`.
- [x] **Glossary.** P5-P7, coverage report and resistance bounds entries.
- [x] **Track 3: real-panel cocktail ranking (2026-12-18).**
      `tools/bnab_real_cocktails.py` on the CATNAP matrix (927 x 2354;
      documented rule keeps 350 bnAbs x 253 well-measured strains after a
      two-pass filter). Best durability: k=2 10E8+VRC07 (coverage 0.980,
      resistance bounds 0.915-0.975, held-out 0.964 vs best single bnAb
      0.487); k=3 10E8+VRC01+PGDM1400 (coverage 0.996, held-out 0.972 vs
      oracle-lb 0.975, but pessimistic resistance 0.809 flips the pick back
      to k=2). Regional coverage 1.0 in every subtype with >= 5 strains
      except G (0.857, n=7).
- [x] **Track 1e: contacts vs DMS escape (2026-12-18).**
      `tools/dms_contact_validation.py`: Env-Fab contacts for 6 DMS antibodies
      (3BNC117, PGT151, 10-1074, PGT121, PGT128, BG18) mapped to HxB2 and scored
      against top-quartile DMS escape. Mean AUC 0.503 (contact), 0.510
      (coarse epitope region), 0.493 (exposure): the escape labels are not
      epitope-localised, so antibody-specific contacts cannot be validated
      against them. Tests: `tests/test_dms_contact_validation.py`.
- [x] **Track 1d generalization: label-free structural score (2026-12-18).**
      `tools/labelfree_structural_score.py`: exposure (4NCO SASA) + glycan
      occlusion (CA distance to sequon Asn anchors) scored against
      BF520-007 (5 antibodies), BF520-CD4bs (7) and TRO.11 (5) DMS escape
      labels with no training. Negative: max-statistic p 0.080/0.063/0.843,
      occlusion adds nothing beyond exposure (stratified AUC 0.49-0.53),
      and the nominal hits flip direction across datasets. TRO.11
      exposure-only AUC 0.470 reproduces the documented 0.473. Blocker 10
      stays open.
- [x] **Challenge pass on Track 1d: found a real bug.** `contact_enrichment`
      compared 0-based structure contacts with 1-based HxB2 positions
      (off-by-one, regression test `test_regression_contact_positions_are_zero_based`).
      Corrected 3NGB numbers: columnwise 6/21 (p 0.011, matched 0.031), global
      3/11 (p 0.081, matched 0.099) - the contact validation is no longer
      established. HYPOTHESES rows 39-40 corrected, earlier figures withdrawn.
- [x] **Epitope-specificity control.** The de-noised set hits 0/11 4NCO
      (PGT122/35O22) interface positions but 5/11 3NGB contacts on the same
      universe. HYPOTHESES row 44.
- [x] **Track 3b: real-data epitope redundancy (2026-12-18).**
      `tools/bnab_real_panel.py` on the fetched CATNAP matrix: 148 bnAbs,
      10,188 pairs (2,580 same-class). Same-class pairs are more redundant
      than breadth-matched different-class pairs (matched contrast -0.0272,
      jackknife SE 0.0030, 95% CI [-0.0332, -0.0213]; permutation null
      -0.0002 +/- 0.0009, p = 0.0001 with 10,000 permutations; IC50 1/10/50
      sensitivity -0.029/-0.027/-0.024; largest shared strain set -0.022;
      split-half class-pair Spearman 0.976).
      Redundancy is class-specific: V2 apex -0.087, V3 glycan -0.079, CD4bs
      -0.026, MPER -0.018. Replicated in the 2020 CATNAP release (-0.0334,
      p = 0.0001) and in both disjoint strain halves; stage promoted to
      replicated with the cumulative-database caveat (97.3% of 2020
      measurements are also in 2024). Out of sample on held-out strains, the
      class-pair matrix predicts pair redundancy (Spearman 0.43) and cuts
      triple-coverage MAE 0.0224 -> 0.0169 vs breadth alone (2020: 0.0263 ->
      0.0200; inclusion-exclusion 0.0514 and shuffled labels 0.0185 do not
      help). Held-out bnAbs: pair RMSE improves in both releases (0.0261 ->
      0.0208; 0.0357 -> 0.0276, rho 0.44/0.25) but the triple correction is not
      robust (2024 shuffled 0.0162 vs class 0.0165). On the 2025-04 snapshot
      (89 new bnAbs, 13,401 new pairs), the 2024 class means score 3,036 unseen
      pairs with RMSE 0.0280 -> 0.0247 and rho 0.35 but MAE 0.0152 -> 0.0156.
      Diagnosis of the triple failure: the pair-specific overlap sum predicts
      triple excess better than the class sum (test r 0.64 vs 0.51; MAE 0.0153
      vs 0.0169 in 2024, 0.0148 vs 0.0164 in 2025), so class aggregation is the
      bottleneck. The hybrid predictor (pair-specific, class fallback) matches
      the pair sum on held-out strains (0.0153/0.0148) but falls back on 3.0/3
      pairs of held-out bnAbs, where it equals the non-robust class model.
      Tests: `tests/test_bnab_real_panel.py`; HYPOTHESES.csv (CATNAP entries);
      counts updated.
- [x] **Track 2: whole-body stochastic ATI (2026-12-18).** The deterministic
      ATI is per mL and rebounds from fractional cells (CRISPR: ~0.03 cells
      per body). A whole-body stochastic ATI (explicit virions early,
      cell-level tail, deterministic finish at I = 50) reproduces the
      deterministic times for macroscopic reservoirs (118 vs 111 d ART, 200
      vs 197 S&K, 104 vs 94 B&L) but not for deep cure: CRISPR 0/100 rebounds
      (P(extinct) 1.00) vs 451 d deterministic; combination 1/100. The split
      survives r x0.1-10 and 1000-10000 mL. HYPOTHESES row appended
      (50 experimental / 78 ledger rows).
- [x] **Track 2: explicit-virion SSA, parameter ensemble, ATI comparison
      (2026-12-18).**
      ATI now keeps each scenario's parameters (`ati_params`; regression test
      `test_regression_ati_keeps_base_parameters`). The stochastic layer is an
      exact SSA of (L, I, V) with integer virions (no quasi-steady state),
      deterministic ART-blocked target cells, V = 0 required for cure and a
      lognormal initial reservoir; a rigorous bound skips negligible runs and
      reports them as bounds. 200 paired draws from literature-derived priors
      preserve the ranking (CRISPR P(best) 1.00) but do not identify rebound
      time. ATI comparison: model medians 2.4-3.7 d vs 16-32 d observed
      (calibration failure). HYPOTHESES rows appended (45 experimental / 73
      ledger rows); counts updated.
- [x] **Visna-maedi facts doc and sequences (2026-12-18).**
      `docs/visna_maedi_facts.md`: the Wikipedia article (oldid 1383267995)
      cross-referenced with Larruskain & Jugo 2013 and Crespo 2011, plus
      8 literature hypotheses in `HYPOTHESES.csv`. `tools/fetch_vmv_sequences.py`
      fetched all 487 NCBI nuccore records for taxid 11741 (432,483 nt;
      14 complete genomes; RefSeq NC_001452.1) into gitignored `data/vmv/`.
- [x] **Real CATNAP neutralisation data (2026-12-18).** `tools/fetch_catnap.py`
      downloads the CATNAP assay/antibody/virus tables (live LANL first; the
      site is under maintenance, so pinned Wayback snapshots from 2024-05/09
      were used and recorded in `PROVENANCE.txt`). It writes
      `data/catnap/ic50_long.csv` (one row per measurement with censoring and
      metadata) and `data/catnap/panel_matrix.csv` for `load_matrix`:
      927 bnAbs x 2354 strains, 99,058 measured cells, unmeasured = NA,
      replicates = geometric mean, censored bounds kept and flagged.
      `save_matrix` now quotes names with commas and writes 6 significant
      digits. Tests: `tests/test_fetch_catnap.py`. Blocker 2 resolved;
      selecting a ranking subset remains queued.
- [x] **External review fixes (2026-12-18).** Track 2: `dT` now uses the
      ART-blocked infection term (`inf_eff`); regression test
      `test_regression_art_blocks_target_cell_depletion`. Documented reservoir
      numbers are unchanged after a full re-run (L is decoupled under ART).
      Track 3: `load_matrix` keeps unmeasured IC50s as NaN (`NA` round-trips),
      a missing cell never vetoes another bnAb's neutralisation, and
      `breadth()` averages over measured strains; a real matrix is still
      blocker 2. Track 5: `match_pairs` is a maximum bipartite matching
      (regression test), and `truth_pairs` raises on transcripts missing from
      the annotation instead of silently dropping them. CI: a separate
      `formal` job runs `formal/run_tlc.sh` (TLC 1.8.0, Temurin 17). Ledger:
      new `stage` column (exploratory/confirmatory/replicated/na); every
      experiment row is exploratory, none confirmatory or replicated. Counts
      reconciled to 42 experimental / 62 ledger rows in README, RESULTS and
      UNCERTAINTY, guarded by `test_documented_counts_match_ledger`.
- [x] **Prior-work / novelty check (2026-12-18).** Headline claims of every
      track searched against the literature; assessment in
      `docs/PRIOR_WORK.md`. No wholly novel biological result; methodological
      novelty only (Track 1d de-noising, Track 3 TLA+, Track 5 HIV-aware
      reference). Track 4 descriptive.
- [x] **Track 5 real-data check (negative).** SRR8545439 (GSE126230 SortSeq,
      patient CD4 T cells): HIV reads align to the HIV-aware reference, but 0
      HIV-host chimeric reads by minimap2 SA tags, interval analysis or JAFFA.
      Data on NFS, symlinked from `data/jaffa/real/`.
- [x] **Multi-structure replication of the VRC01 contact validation.**
      `tools/vrc01_structure_replication.py`: on 15 RCSB VRC01-class Env complexes
      the de-noised set is contact-enriched at p<0.05 in 12/15 (fold 2.3-6.7; the pooled
      set in 0/15), corrected after an off-by-one found in the challenge pass.
- [x] **Claims audit vs outputs and registry (2026-12-18).** Every README numeric
      claim re-checked against `outputs/` (Tracks 1c/1d/1e/1f/1g/2/5 all match);
      the mogamulizumab calibration (-59.39% HTLV-1 proviral load, 24 weeks)
      verified against the phase 3 paper (Sato et al., J Neurol 2024: -59.39 +/-
      29.91 vs +2.32 +/- 36.31 placebo); the trial-registry corrections
      re-verified against the ClinicalTrials.gov API (HVTN 300, ACTG 5422,
      HVTN 807, HVTN 319, HVTN 312, HVTN 206/HPTN 114); `trial_pipeline`
      regenerates the committed dashboard bit-for-bit from the corrected CSV.
- [x] **HYPOTHESES.csv ledger integrity.** Rows 53-54 (rare-variant mechanism
      re-derivation, CMH calibration) were malformed: 4 columns, `kind` missing
      - appended `experiment`. New regression test
      `tests/test_hypotheses_ledger.py` validates header, 5 non-empty columns,
      `kind` and `conclusion` vocabularies. README/RESULTS hypothesis counts
      corrected from the stale "~40" to 36 experimental rows (58 total).
- [x] **Road blocker 8 resolved: outputs/ untracked.** `git rm -r --cached
      outputs/` + `outputs/` in `.gitignore` (subsumes `outputs/*.png`);
      AGENTS.md layout updated. Runs no longer leave the tree dirty.
- [x] **Trial registry verified against ClinicalTrials.gov (challenge pass, 2026-12-18).** Every
      `data/trials_2026.csv` row checked against the registry: HVTN 300 and ACTG 5422
      products corrected to CH505TF chTrimer ("DV900P-chTrimer" is not a registered
      product), HVTN 307 to V3G CH848 Pr-NP1/mRNA-Tr2, HVTN 312 to CH505M5 N197D /
      CH505 TF mRNA-gp160, HVTN 321/322 boosts to DV701B1.1-RNA / DV202B1-RNA, IAVI
      G004 to its three registered mRNAs; statuses corrected (HVTN 301/313/319/320/807
      and EBT-101 Complete, HVTN 316 Upcoming, ACTG 5422 Suspended); the duplicate
      "HVTN 807-Cure" row (same NCT06006546 as HVTN 807) removed; HVTN 141/HPTN 105
      pinned to NCT07390955 with its registered products; HVTN 206/HPTN 114
      (NCT06812494) added. `outputs/TRIAL_DASHBOARD.md` regenerated (35 trials: 16
      Complete / 12 Ongoing / 5 Upcoming / 1 Suspended / 1 Terminated).
- [x] **Corrected Track 1d permutation control.** `significant_columns()`
      extracted from `experimental_escape` (outputs verified identical);
      `--permutations N` runs the within-subtype label null and writes
      `outputs/escape_permutation.csv`. VRC01: CMH methods <= 2 null columns in
      25 permutations vs 19-36 observed; pooled sits ~3.6 sd above the subtype
      null. HYPOTHESES row 41; blocker 14 resolved.
- [x] **Rare-variant mechanism re-derived (negative).** The corrected de-noised
      columns are hypervariable (median modal frequency 0.62-0.69 vs 0.91) and
      show no residual conservation deficit once variability is matched.
      HYPOTHESES row 42; the row-12 mechanism does not transfer.
- [x] **FI entropy code committed.** `tools/fi_clade_entropy.py` reproduces
      HYPOTHESES row 38 (14/33 above the median, sign test p 0.49).
- [x] **Track 5 simulated-read validation.** Full JAFFA fastq pipeline on 100k
      simulated pairs (1% errors, 80 junction fragments): both HIV-host loci
      recovered (locus sensitivity/precision 1.0, symbol-level 0.5), all
      LowConfidence. Background-only negative control: 0 calls, 0 false
      positives. Outputs: `outputs/hiv_fusion_validation.csv`,
      `outputs/hiv_fusion_negative.csv`.
- [x] **Track 5: HIV-host fusion detection.** JAFFA 2.5 installed with a bundled
      JDK 17 (bpipe 0.9.13 cannot run on Java 21), hg38+GENCODE49 reference
      rebuilt from UCSC/EBI (figshare is WAF-blocked), HIV-1 HXB2 splicome added
      on a chrHIV contig, and two JAFFA fasta-path bugs fixed (missing `.counts`
      producer, annotation needing exon columns). `src/hiv_fusion_detect.py`
      validates calls against simulated truth; synthetic CCR5::HIV1 and
      HIV1::TPMT chimeras are recovered (LowConfidence).
- [x] **Uncertainty budget for the Track 1d contact claim.** `docs/UNCERTAINTY.md`:
      OR intervals, exposure-matched p with SE, bootstrap AUC CIs, cutoff and
      family-correction sensitivity. Measured on a pinned HEAD copy after
      reproducing the committed outputs bit-for-bit.
- [x] **Track 1d null and label pin (follow-up).** `matched_hits` counts every
      exposure-matched draw (duplicates no longer collapse; CMH matched p
      0.011 -> 0.014), `resistant_mask` pins bNAb-ReP's 1 = sensitivity with a
      regression test, and the claims ledger/README point at the right
      HYPOTHESES rows without implying the CMH set is a subset.
- [x] **External review fixes (ChatGPT + Claude, 2026-12-17).** Track 1d: global
      residue family, direction filter (label 1 = sensitivity), committed 3NGB
      overlap and exposure-matched permutation. Track 1c: COMPND chain
      classification (antibody chains are not Env and are the only partners).
      Track 1g: frozen BF520 -> TRO.11 transfer (0.190, claim withdrawn).
      Track 2: intervention-knob sweep (min Spearman 0.83), extinction scale
      check, ADCC mechanism check. Track 1: 99%-identity dedup sensitivity
      (Spearman 1.000). HYPOTHESES.csv `kind` column; doc drift corrected
      (min Spearman 0.94, P(extinct) 0.015, MPER coverage, stale blockers).
      TLA+ P1-P4 restated as sanity properties in the README.
- [x] **`docs/RESULTS.md`.** Claims ledger: status vocabulary, the Track 1d
      de-noising claims with controls and limits, one line per earlier track,
      reproduction commands.
- [x] **Statistical validation toolkit.** `src/lib/stats.py` gains exact
      McNemar, exact Wilcoxon signed-rank (normal approximation above 20),
      permutation AUC p and sign-test power; `src/lib/validation.py` adds
      feature attribution (rank AUC, permutation p, BH q) with rank and null
      controls run first, plus product-vs-additive rank ensembles with
      leave-one-group-out signs; `src/lib/design.py` adds Hadamard
      constructions and Plackett-Burman screening; `src/lib/modeling.py` adds
      the Beta-Binomial BLUP and `stats.dm_alpha` the Dirichlet-Multinomial
      concentration. Wired into Track 1f (sign p, q, power, rank_additive),
      Track 1g (paired Wilcoxon vs exposure, power bound) and Track 2
      (`reservoir_screening.csv`). Tests: `tests/test_validation_toolkit.py`,
      `tests/test_reservoir_screening.py`; evidence in `docs/VALIDATION_LOG.md`.
- [x] **Formal tooling.** `formal/run_tlc.sh` pins TLC 1.8.0;
      `formal/tla_recover.py` checks AG EF recoverability on a TLC dot dump and
      reports wedges with the shortest trace. Tests: `tests/test_tla_recover.py`.
- [x] **Validation process docs.** `docs/AB_LEDGER.md`
      (`tests/test_ab_ledger.py`), `docs/VALIDATION_LOG.md`,
      `docs/bug_classes.md`.
- [x] **TLA+ model extractor.** `tools/tla_extract.py` (adapted from fuzzer-new)
      turns a class marked with `@tla.machine`/`@tla.entry` (`tools/tla.py`) into a
      TLA+ module and model-checks every invariant with TLC, using
      `formal/Syscalls.tla` for system-call semantics. Fuzzer-specific machine
      registry, crash-publish front end and Lean backend dropped; fuzz-style
      `module:Class` CLI kept. Tests: `tests/test_tla_extract.py`.
- [x] **Reproducibility.** `requirements.txt` (pinned tested set),
      `Makefile` (`make test|lint|tlc`), GitHub Actions CI running `pytest`
      on push/PR.
- [x] **3NGB cross-check of the de-noised set.** VRC01's own Fab contacts
      (corrected classification: 58 in the fair universe): CMH columnwise
      6/21 (3.0-fold, p 0.010; exposure-matched p 0.011), global family 5/11
      (4.8-fold, p 0.0019) vs pooled 14/164 (0.90-fold, p 0.74).
      HYPOTHESES.csv rows 38-39.
- [x] **Formal verification consolidated under `formal/`.** TLA+ spec, panels
      and `run_tlc.sh` moved from `specs/`; `tla2tools.jar` and TLC `states/`
      now live there too (gitignored). TLC model-checks clean; all
      references (README, AGENTS.md, test docstring, .gitignore) updated.
- [x] **Track 1d clade-aware escape calling.** `src/escape_validation.py` now
      reports pooled Fisher, CMH within subtype (`stats.cmh_test`) and the
      selection-aware global families; subtype parsed from the bNAb-ReP
      headers; direction-filtered (label 1 = sensitivity, so only variants
      marking resistance count). VRC01 239 -> 36 columns columnwise / 19
      global; VRC34.01 30 -> 0. Controls (direction-agnostic procedure): random
      strata keep 266 columns, within-subtype permuted labels give 0.
      Conservation stays anti-predictive (0.30 pooled -> 0.28/0.33). See
      HYPOTHESES.csv row 36 and ROAD_BLOCKERS resolved item.
- [x] **Proxy clade check (negative).** Top feature-importance columns are
      not subtype-diagnostic (14/33 above the median, sign test p 0.49;
      random control 0.50 +/- 0.11): the proxy's anti-correlation with
      conservation has a different mechanism than the experimental positives.
      HYPOTHESES.csv row 38.
- [x] **Track 3: resistance-weighted coverage.** `src/bnab_coverage.py` gains
      `resistance_bounds()`: per-bnAb resistance fractions bracket expected
      coverage between independent (optimistic) and fully shared (pessimistic)
      assumptions; strain weights supported; zero resistance reproduces
      `evaluate_combo`. Tests in `tests/test_bnab_resistance.py` (15). TLA+
      spec unchanged (pure helper; Hit/Resilient logic untouched).
- [x] **Track 2: ADCC scenario.** Antibody killing of productively infected
      cells calibrated to the mogamulizumab HAM/TSP trial (-59.39% proviral
      load over 24 weeks). Result: no reservoir effect vs ART alone (log10
      0.48, P(extinct) 0.01; even 1000x the rate leaves L unchanged) - killing
      I does not substitute for an L-directed cure. HYPOTHESES.csv row
      disproved; tests green.
- [x] **Hypotheses filled from online findings.** `HYPOTHESES.csv` lines 15-28:
      14 literature-derived hypotheses (HIV field, SARS-CoV-2 mRNA) with test
      and proved/disproved conclusions cross-referenced to
      `docs/field_facts_2026.md` and `docs/sars_cov2_mrna_vaccines.md`.
- [x] **HTLV-1 facts doc.** `docs/htlv1_facts.md`: cross-referenced facts on
      virology, epidemiology, transmission, associated diseases (ATL, HAM/TSP),
      diagnosis, treatment, prevention, and where sources disagree; every claim
      tagged to its source.
- [x] **SARS-CoV-2 mRNA vaccines doc.** `docs/sars_cov2_mrna_vaccines.md`:
      cross-referenced facts on BNT162b2 and mRNA-1273 (platform, pivotal
      trials, regulatory dates, formula lineage 2020-2026, US policy 2025-2026,
      effectiveness, safety: reactogenicity, anaphylaxis, myocarditis,
      pregnancy), each claim sourced.
- [x] **Track 2: sensitivity sweep + stochastic extinction.** Ranking of cure
      strategies is robust to reservoir parameters (min Spearman 0.94 at 4x
      alpha, a tie swap; corrected from an earlier 1.00 note) and less so to
      intervention strength (min 0.83; knobs scaled on each scenario's own
      value). Cell-level SSA (V in quasi-steady state) shows extinction is
      near-binary in the mean reservoir: P(extinct) 0.015 for ART-only vs
      0.995-1.00 for shock-and-kill/excision/combination, 0.00 for
      block-and-lock; SSA mean matches the reduced ODE within 1%. The numbers
      are per-mL: at body scale shock-and-kill drops to 0.00 while CRISPR stays
      1.00. See HYPOTHESES.csv rows 12-13.
- [x] **Field facts doc.** `docs/field_facts_2026.md`: sourced 2025-2026 facts on
      the global epidemic, lenacapavir PrEP, vaccine/germline-targeting and
      bNAb pipelines, RIO and cure cases, treatment pipeline, funding.
- [x] **Project restructure: `src/lib/` + one entry point.** Shared helpers moved
      into `src/lib/` (paths, io, align, env, structure, stats, modeling, dms,
      plotting); tracks expose `run(...)` and the CLI lives only in
      `src/main.py` (`python -m src.main <track> [options]`). No track imports
      another track. Tests updated; `pytest -q` green.
- [x] **Track 1d anti-correlation debug loop.** No code/alignment/label-order bug:
      mapping is 1-based and monotonic, labels are paired with sequences
      (identity gap z +21/+11), positive sets are antibody-specific (Jaccard
      z 0.3). Anti-correlation is expected: positives are variation-selected.
      VRC34 explained by entropy matching (AUC 0.55); VRC01 is rare-variant-driven
      (modal freq 0.93, matched diff -0.08), clade control inconclusive.
      See HYPOTHESES.csv rows 7-12 and ROAD_BLOCKERS.md.
- [x] **Track 1g: validated score.** exposure+tolerance, nested LOAOCV: BF520
      0.606 [0.562,0.655] (7/7), TRO.11 within-strain 0.814 [0.682,0.936] (5/5),
      contacts 0.531. Corrected 2026-12-17: the TRO.11 row retrains on TRO.11's
      own labels; the frozen BF520->TRO.11 transfer is 0.190 [0.069,0.324]
      (0/5), so cross-strain transfer is NOT supported. The score is
      DMS-specific.
- [x] **Ground-truth reconciliation (hypothesis loop).** Contacts, functional
      escape and DMS escape are mutually independent (hypergeometric p 0.43-1.00,
      folds 0.90-1.04; control A-vs-A p<1e-146). "Vulnerable" is construct-specific,
      so AUC 0.56/0.40/0.50 are not contradictory; the 0.61 exposure+tolerance
      model is specific to the DMS labels it was selected on. See HYPOTHESES.csv.
- [x] **Track 1f: combination models.** Best is additive logistic (mean AUC 0.530,
      7/7 antibodies) but it is exposure alone (0.527); product 0.498, stratified
      rank 0.484, conservation 0.479. Heuristic not rescued.
- [x] **Track 1e: DMS validation.** Neither hypothesis rescued: intolerant-position
      AUC 0.50, escape-hot AUC 0.50. Decomposition: conservation->intolerance
      (0.54), exposure->tolerance (0.42), product cancels.
- [x] Track 1: Env conservation on real NCBI sequences.
- [x] **LANL reference panel for Track 1 (2026-12-22).**
      `tools/fetch_nextstrain_lanl.py` fetches the LANL-HIV-DB Nextstrain
      trees (env/gag/pol/genome) and streams the tip metadata into
      `data/nextstrain_lanl/env_panel.tsv` (4686 Env strains: subtype,
      country, region, year); `tools/lanl_reference_weights.py` compares our
      subtype mix with it (TV 0.429, Monte Carlo p < 0.001) and reweights
      conservation (Spearman 0.937, 71 threshold crossings, label-shuffled
      p 0.068). See HYPOTHESES.csv (need more info).
- [x] Track 1b: cross-cluster robustness + 4NCO surface exposure.
- [x] Track 1c: contact validation - **negative** (AUC 0.615 combined, exposure 0.681; precision 0.107 vs base rate 0.087), antibody-only partners after the chain-classification fix.
- [x] Track 1d: functional escape validation - **negative/anti-correlated**
      (mean AUC 0.26-0.40).
- [x] Track 2: latent-reservoir cure-strategy ODE model.
- [x] Track 3: bnAb combination coverage + escape resilience.
- [x] Track 4: 2026 trial pipeline dashboard.
