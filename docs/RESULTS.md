# Results and claims

Living ledger of what this project claims, the evidence behind each claim,
and what it does not show. Numbers are exactly as computed; every entry points
to the `HYPOTHESES.csv` row, output file or code that produced it. No result
here is a clinical claim.

Status vocabulary: **proved** (controlled test, claim holds), **negative**
(tested, claim does not hold), **undecided** (evidence cannot separate the
readings), **illustrative** (model-dependent, not a measurement).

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
| 1 | Most pooled experimental positives are clade-discriminating | CMH within subtype: VRC01 253 -> 42 columns (229 removed, 90.5%), VRC34.01 48 -> 1 (98%). Controls: random strata of equal sizes keep 266 columns; within-subtype permuted labels give 0. Row 37 | proved |
| 2 | Subtype structure explains most of the pooled count, but the residual is real at subtype granularity | Within-subtype null 233.6 +/- 4.4 (200 permutations) vs observed 253: z 4.4, p 0.005. The excess decays with clade depth and is gone at 90%-identity clades (z -0.4), where 514 tiny clusters make the permutation powerless by construction. Row 36 | proved, with the granularity caveat |
| 3 | The de-noised VRC01 set recovers VRC01's actual epitope | CD4-binding-site positions 9% -> 32%, gp41 (not bound by VRC01) 42% -> 12%. rel_sasa AUC 0.532 [0.480, 0.582] -> 0.614 [0.501, 0.724]. 3NGB Fab contacts: 10/27 vs 2.04 expected (4.9-fold, hypergeometric p 7.2e-6; exposure-matched permutation p 1e-4; disjoint-set Fisher vs pooled p 9.8e-6) vs pooled 14/172 (1.08-fold, p 0.42); random controls 1.99 +/- 1.32 vs 13.06 +/- 2.93. Rows 39-40 | proved for the contact enrichment (one gp120-core structure) |
| 4 | The vulnerability score still points away from experimental escape after de-noising - this is not clade structure | AUC(frac_identical) 0.314 [0.275, 0.354] -> 0.288 [0.222, 0.351] (bootstrap CI still below 0.5). Mechanism: positives are rare-variant columns (modal frequency 0.930 vs 0.945; matched conservation difference -0.080). Rows 37, 12 | negative (robust) |
| 5 | The 33-bnAb feature-importance proxy is not clade-contaminated | Top-20 FI columns' subtype-explained entropy percentile: above median in 14/33 bnAbs, sign test p 0.49; random top-20 control 0.50 +/- 0.11. Row 38 | negative |

What this does **not** show:

- It does not rescue the conserved+exposed heuristic. Conservation remains
  anti-predictive after de-noising (claim 4); escape needs variation.
- Exposure AUC 0.614 is suggestive, not decisive: 41 positions, CI lower
  bound about 0.50.
- Only two bnAbs have experimental labels; VRC34.01 de-noises to a single
  position.
- 3NGB resolves a gp120-core fragment; VRC01 contacts outside it are
  untestable here.
- Escape positions are not protection: no immunogenicity or efficacy claim.

## Earlier tracks (one line each; details in README.md)

| Track | Finding | Status |
|-------|---------|--------|
| 1 | Reference-anchored conservation map on real NCBI Env sequences; MPER and fusion peptide most conserved, V1/V2 hypervariable | descriptive |
| 1b | Cross-clade conserved + 4NCO-exposed shortlist (the most defensible immunogen anchors) | candidate set, not validated |
| 1c | Structural contacts do not validate the shortlist: combined AUC ~0.56, precision ~0.28 = base rate ~0.27 | negative |
| 1d | Pooled Fisher escape positions anti-enriched for conservation (proxy mean AUC 0.26 ident / 0.33 robust / 0.40 score) | negative; positive-set de-noising above |
| 1e | DMS: shortlist AUC 0.50; conservation -> intolerance 0.54, exposure -> tolerance 0.42 cancel | decomposition |
| 1f | Best combination is exposure alone (0.527); no formulation rescues the heuristic | negative |
| 1g | exposure+tolerance score: BF520 0.606 [0.562, 0.655] 7/7; TRO.11 0.814 [0.682, 0.936] 5/5; contacts 0.425 | validated on DMS labels, not a general vulnerability model |
| 2 | Reservoir ODE: strategy ranking stable under 4x parameter changes (min Spearman 0.94, a tie swap); cell-level SSA extinction is near-binary in the mean reservoir; ADCC killing does not reduce the latent reservoir | illustrative model (literature-scale parameters) |
| 3 | bnAb combination coverage + resistance bounds + TLA+ invariants P1-P4 | representative panel, not a registry |
| 4 | 2026 trial pipeline dashboard | descriptive |

## Reproduce

```bash
make test        # pytest -q, network-free
python -m src.main escape_validation --top-n 20   # Track 1d (needs the data/ cache)
make tlc         # Track 3 invariants (needs java)
```
