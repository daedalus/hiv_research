# TODO

Living task list for the hiv_research project. Update on every work session.

## In progress
- (none)

## Queued
- [ ] Feed the real bnAb panel into Track 3 coverage optimisation.
- [ ] Lean backend for the TLA+ fragment (`tla_lean.py` port): needs a Lean 4
      toolchain, and a check that `Coverage.tla` fits the emitted fragment.
- [ ] Consumers for the Beta-Binomial BLUP and Dirichlet-Multinomial alpha
      (library primitives today; no track needs them yet).

## Done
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
      (52 Env positions, 46 in the fair universe): CMH set 10/27 contacts
      (4.9-fold, p 7e-6; exposure-matched p 1e-4) vs pooled 14/172
      (1.08-fold, p 0.42). HYPOTHESES.csv rows 39-40.
- [x] **Formal verification consolidated under `formal/`.** TLA+ spec, panels
      and `run_tlc.sh` moved from `specs/`; `tla2tools.jar` and TLC `states/`
      now live there too (gitignored). TLC model-checks clean; all
      references (README, AGENTS.md, test docstring, .gitignore) updated.
- [x] **Track 1d clade-aware escape calling.** `src/escape_validation.py` now
      reports both pooled Fisher and Cochran-Mantel-Haenszel within subtype
      (`stats.cmh_test`); subtype parsed from the bNAb-ReP headers. 229/253
      (VRC01) and 47/48 (VRC34.01) pooled positives are clade-discriminating.
      Controls: random strata keep 266 columns, within-subtype permuted labels
      give 0. De-noised VRC01 set: exposure AUC 0.53 -> 0.61, conservation
      stays anti-predictive (0.31 -> 0.29, CI excluding 0.5). See
      HYPOTHESES.csv rows 36-37 and ROAD_BLOCKERS resolved item.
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
      strategies is fully robust (min Spearman 1.00 under 4-fold changes of
      deltaL, r, alpha). Cell-level SSA (V in quasi-steady state) shows
      extinction is near-binary in the mean reservoir: P(extinct) 0.01 for
      ART-only vs 0.99-1.00 for shock-and-kill/excision/combination, 0.00 for
      block-and-lock; SSA mean matches the reduced ODE within 1%. See
      HYPOTHESES.csv rows 13-14.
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
      0.606 [0.562,0.655] (7/7), TRO.11 0.814 [0.682,0.936] (5/5), contacts 0.425.
      Cross-strain transfer supported, so the score is not only DMS-label-specific.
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
- [x] Track 1b: cross-cluster robustness + 4NCO surface exposure.
- [x] Track 1c: contact validation - **negative** (AUC 0.56, precision = base rate).
- [x] Track 1d: functional escape validation - **negative/anti-correlated**
      (mean AUC 0.26-0.40).
- [x] Track 2: latent-reservoir cure-strategy ODE model.
- [x] Track 3: bnAb combination coverage + escape resilience.
- [x] Track 4: 2026 trial pipeline dashboard.
