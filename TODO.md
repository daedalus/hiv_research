# TODO

Living task list for the hiv_research project. Update on every work session.

## In progress
- (none)

## Queued
- [ ] Phylogenetic-aware escape calling for Track 1d (permutation within clades
      or a phylogenetic mixed model) to de-noise the experimental positives.
- [ ] Feed the real bnAb panel into Track 3 coverage optimisation.
- [ ] Track 2: parameter sensitivity sweep + stochastic reservoir extinction.
- [ ] Reproducibility: `requirements.txt`, `Makefile`, CI running `pytest`.
- [ ] `docs/RESULTS.md` synthesising all findings to date.

## Done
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
