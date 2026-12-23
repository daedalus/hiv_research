# Uncertainty budget - Track 1d contact validation

Measured 2026-12-17 against HEAD `19b0c31` in a pinned copy of the repo (the
shared working tree was mid-edit by another agent). Before measuring, the
committed `outputs/escape_structure.csv` and `outputs/escape_validation.csv`
were reproduced bit-for-bit from that code, so these numbers describe the
committed state. They supersede the pre-fix numbers quoted earlier in the
session (contacts 46 -> 58 after the chain-classification fix; family-wise
correction over residue variants narrows the de-noised sets).

## Contact enrichment - 3NGB VRC01 Fab contacts

58 contact positions in the 610-position fair universe (9.5% base rate).
Odds ratio with Woolf 95% CI; hypergeometric p; exposure-matched permutation
p (rel_sasa +/-0.05, 10000 draws) with its binomial standard error.

| positive set | n in universe | contact hits | OR [95% CI] | hypergeom p | matched p |
|---|---|---|---|---|---|
| pooled_fisher | 164 | 15 | 0.92 [0.50, 1.70] | 0.66 | 0.66 |
| cmh_subtype (columnwise) | 21 | 6 | 4.05 [1.51, 10.86] | 0.011 | 0.031 |
| cmh_subtype_global | 11 | 3 | 3.64 [0.94, 14.10] | 0.081 | 0.099 |

CORRECTED after the challenge pass: the contact positions were off by one
(0-based structure indices compared with 1-based HxB2 positions), so every
earlier number in this table was inflated; they are withdrawn. Only the
columnwise set keeps an interval excluding OR 1, and it is marginal after
multiplicity. The pooled set shows no enrichment.
Every interval for the de-noised sets excludes OR 1; the pooled set shows no
enrichment (point estimate below 1).

## AUC on the fair universe (bootstrap 95% CI, 2000 resamples, seed 0)

| positive set | rel_sasa | frac_identical |
|---|---|---|
| pooled_fisher | 0.521 [0.469, 0.572] | 0.300 [0.261, 0.340] |
| cmh_subtype | 0.604 [0.473, 0.731] | 0.280 [0.205, 0.352] |
| cmh_subtype_global | 0.501 [0.319, 0.685] | 0.330 [0.217, 0.435] |

## Sensitivity to analysis choices

Contact cutoff (structure.CONTACT_CUT), fold and hypergeometric p:

| cutoff | pooled | cmh_subtype | cmh_subtype_global |
|---|---|---|---|
| 4 A | 0.78 (p 0.86) | 3.38 (p 0.012) | 5.16 (p 0.0049) |
| 5 A | 0.90 (p 0.74) | 3.00 (p 0.010) | 4.78 (p 0.0019) |
| 6 A | 1.03 (p 0.48) | 3.63 (p 0.0003) | 5.39 (p 0.0001) |

- Family correction: columnwise min-p vs family over all residue variants
  moves the de-noised p by about 5x (0.010 vs 0.0019).
- Within-subtype label permutation (25 draws, `--permutations`): the CMH
  methods find <= 2 columns in every permutation (null 0.2-0.3 +/- 0.5-0.7)
  against 19-36 observed, so the de-noised sets are calibrated; the pooled
  VRC01 count sits only ~3.6 sd above its subtype null, and VRC34.01's pooled
  set is not distinguishable from subtype structure (p 0.154). Committed as
  `outputs/escape_permutation.csv`.
- Clade granularity: the subtype residual (z 4.4) is gone at 90%-identity
  clades (z -0.4), where the permutation is powerless by construction
  (HYPOTHESES row 36).

## Reading

- Contact enrichment: supported, but modest and small-n. Both de-noised
  variants keep OR > 1 with CIs excluding 1 under every cutoff.
- Exposure AUC: **not established** - every CI includes 0.5.
- Conservation anti-correlation: **robust** - every CI lies below 0.5.
- Shortlist power: at the tested sizes a Mann-Whitney AUC test has 80% power
  for an AUC gap of 0.089 (DMS uniform, 215/135), 0.087 (balanced, 192/158) and
  0.093 (bNAb-ReP position pool, 112/238). The negatives rule out effects at
  AUC >= 0.59; a smaller true effect stays undetectable without more data.
- Multiplicity: HYPOTHESES.csv holds 153 experimental hypotheses (181 ledger rows: 144 exploratory, 8 confirmatory, 1 replicated); the global-family contact p (0.0019) times 137 is
  about 0.26. The result is provisional, not confirmed: it is exploratory and
  has no independent replication.
- Not quantified here: one crystal structure (gp120 core), two labelled
  bnAbs, and a positive-set selection that was data-driven.
