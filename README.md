# hiv_research — computational research on HIV vaccines and cure

I, Darío Clavijo can only take credit for prompting several LLMs to make this piece of work.

## Caveats ##

- Without clinical real data and verification nothing here changes what is known about HIV.
- There is no cure for HIV and no protective vaccine yet, and neither will be
solved by a chat. This repository is a small, honest computational toolkit that
contributes to the parts of the problem that *can* be studied in code:
identifying conserved vulnerable sites on Env, comparing cure strategies in a
reservoir model, prioritising bnAb combinations, and mapping the 2026 trial
landscape.
- Everything here runs on real public data where data can be fetched (NCBI HIV-1
Env sequences) or on explicitly-labelled illustrative models where it cannot.
No result here is a clinical claim.
- This is a software perspective led research co-authored with AI to exercise engineering and research skills; it may contain errors or inaccurate claims or data.

## Structure

```
src/
  main.py               # single entry point: python -m src.main <track>
  lib/                  # shared helpers, grouped by domain
    paths.py            # data/ and outputs/ locations
    io.py               # FASTA I/O, NCBI fetches, git clones, downloads, stable hashing
    align.py            # pairwise-alignment mappings onto a reference
    env.py              # Env reference data, cached sequences, conservation
    structure.py        # PDB download, parsing, contacts, SASA
    stats.py            # rank AUC, exact paired tests, power bounds, BH q-values, exact hypergeometric/Fisher
    validation.py       # feature attribution and ensemble comparison, controls first
    design.py           # Hadamard/Plackett-Burman screening, covering arrays, Halton points
    combinatorics.py    # exact hitting sets, orbit counts, weighted automaton counts, NTT
    modeling.py         # standardisation, logistic regression, BLUP, label helpers
    dms.py              # deep-mutational-scanning dataset helpers
    pslq.py             # integer-relation detection (PSLQ) over high-precision decimals
    plotting.py         # headless matplotlib setup
  env_conservation.py   # Track 1: conserved-site analysis of HIV-1 Env
  env_vulnerability.py  # Track 1b: cross-cluster robustness + surface exposure
  validate_epitopes.py  # Track 1c: validate shortlist against PDB Env-antibody contacts
  escape_validation.py  # Track 1d: validate against functional escape positions (bNAb-ReP)
  dms_validation.py     # Track 1e: DMS mutation tolerance + antibody escape
  stratified_model.py   # Track 1f: can any conservation/exposure combination predict escape?
  vulnerability_model.py # Track 1g: exposure+tolerance score, nested CV, cross-strain
  reservoir_model.py    # Track 2: latent-reservoir ODE model of cure strategies
  bnab_coverage.py      # Track 3: bnAb combination coverage & escape resilience
  trial_pipeline.py     # Track 4: 2026 trial-pipeline dashboard
  hiv_fusion_detect.py  # Track 5: HIV-host fusion calls vs simulated truth
data/
  env_sequences.fasta   # cached NCBI Env sequences (fetched on first run)
  hxb2_env.fasta        # HxB2 gp160 reference
  trials_2026.csv       # curated 2026 HVTN/IAVI/ACTG pipeline trials
  MANIFEST.json         # sha256 provenance of fetched datasets (kept in git)
docs/
  glossary.md           # shared vocabulary: HIV, statistics, TLA+, project labels
  research_brief.md     # literature synthesis: state of the field + open problems
  VALIDATION_LOG.md     # before/after evidence for statistical changes
  bug_classes.md        # recurring pipeline/statistics bug patterns
  AB_LEDGER.md          # run-level A/B verdicts, append-only
  COMPOUNDING.md        # cross-track synthesis: what compounds, what cancels
  public_hiv_data_sources.md  # catalogue of public HIV/AIDS databases and access models
formal/
  Coverage.tla          # TLA+ specification of the bnAb coverage/durability logic
  CoveragePanel*.tla    # concrete panels model-checked by TLC
  Syscalls.tla          # system-call semantics for extracted process models
  tla_recover.py        # AG EF recoverability over a TLC state graph (wedge finder)
  run_tlc.sh            # pinned TLC version; downloads tla2tools.jar if needed
tools/
  tla.py                # @tla.machine / @tla.entry markers
  tla_extract.py        # extracts a TLA+ model from a marked class and checks it with TLC
  fetch_hivoligodb.py   # caches the HIVoligoDB SQLite catalogue under data/hivoligodb/
  hivoligodb_analysis.py # cross-checks it against Track 1 Env conservation
  fetch_hivdb.py        # caches Stanford HIVdb genotype-phenotype tables under data/hivdb/
  fetch_unaids.py       # caches the newest UNAIDS AIDSinfo downloads under data/unaids/
  bnab_identifiability.py # exact CATNAP cocktail optima and identifiability checks
  bnab_exact_durability.py # certified MILP optima of the durability curve (k = 2..6)
  reservoir_exact.py    # exact extinction probabilities for the reservoir model
  cure_frontier.py      # exact 50% cure frontier over intervention parameters
  timescale_spectrum.py # Jacobian spectrum and slow-manifold check of Track 2
  catnap_transfer.py    # held-out transfer structure of the CATNAP panel
  fetch_dms_3bnc117_101074.py # caches the 3BNC117/10-1074 DMS tables under data/dms/
  dms_escape_conservation.py # tolerance-matched, BH-corrected escape overlap
  hivdb_mutation_effects.py # conditional mutation effects in the HIVdb phenotype data
  data_integrity_check.py # affine-duplicate scan + sha256 provenance manifest for fetched data
  pslq_project_audit.py # what PSLQ can identify among the LP values, verified against exact fractions
outputs/                # generated CSVs, figures, dashboard
tests/
  test_units.py         # fast, network-free unit tests
  test_validation_toolkit.py  # exact tests, attribution, screening, Bayes estimators
  test_combinatorics.py  # exact counting vs brute force and OEIS sequences
  test_tla_recover.py   # state-graph wedge finder
  test_reservoir_screening.py  # Plackett-Burman over the reservoir parameters
  test_ab_ledger.py     # the A/B ledger stays well formed
  test_spec_consistency.py  # differential test: Python vs. TLA+ spec semantics
```

## Usage

```bash
pip install -r requirements.txt

python -m src.main --help                  # list every track
python -m src.main env_conservation --n 120   # needs internet for NCBI (once)
python -m src.main env_vulnerability --n 150  # needs internet for NCBI + PDB (once)
python -m src.main validate_epitopes --n-structures 16  # needs internet for RCSB (once)
python -m src.main escape_validation --top-n 20  # clones bNAb-ReP from GitHub (once)
python -m src.main dms_validation   # clones BF520 DMS repos from GitHub (once)
python -m src.main stratified_model
python -m src.main vulnerability_model
python -m src.main reservoir_model
python -m src.main bnab_coverage
python -m src.main trial_pipeline
python -m src.main hiv_fusion_detect --summary <summary> --truth <truth.csv> --tab <annotation.tab>
python tools/fetch_hivdb.py               # Stanford HIVdb phenotype tables (once)
python tools/fetch_unaids.py --list       # available UNAIDS AIDSinfo downloads
python tools/fetch_unaids.py              # latest UNAIDS estimates (once)
python tools/bnab_identifiability.py      # exact CATNAP cocktail search (needs data/catnap)
python tools/bnab_exact_durability.py     # exact durability curve and its saturation point
python tools/reservoir_exact.py           # exact Track 2 extinction (no SSA noise)
python tools/cure_frontier.py             # exact 50% cure frontier over interventions
python tools/timescale_spectrum.py        # Track 2 Jacobian spectrum and slow-manifold check
python tools/catnap_transfer.py           # held-out strain/bnAb transfer on CATNAP
python tools/fetch_dms_3bnc117_101074.py  # independent DMS panel (once)
python tools/dms_escape_conservation.py   # cross-strain/class escape overlap
python tools/data_integrity_check.py verify  # fetched data vs data/MANIFEST.json
python tools/data_integrity_check.py check FILE --null 100  # affine-duplicate scan + null
pytest -q                                 # or: make test (CI runs the same)
formal/run_tlc.sh                         # TLA+ model check (CI runs it too; needs java)
```

## What each track actually does

**Track 1 - Env conservation.** Fetches HIV-1 Env proteins from NCBI, maps each
onto the HxB2 reference by pairwise alignment (a reference-anchored alternative
to a full MSA that tolerates hypervariable indels), and computes per-position
identity and Shannon entropy. Known bnAb epitope regions are overlaid, so we can
ask which vulnerable sites are *also* conserved. With n=120 the fusion peptide
and MPER come out most conserved while V1/V2 and the V2 apex are hypervariable,
consistent with the field. Subtype metadata from the GenBank protein notes
plus curated bNAb-ReP headers (56 of 104 sequences, 52 in 7 groups of >=3; the
curated matches add 7 labels and agree 3/3 where both sources exist) shows the
map is not subtype-neutral: equal-group weighting shifts positions by up to
0.39 and moves 51 positions across the 0.85 robust-conservation threshold
(label-shuffled p 0.005, `tools/subtype_balanced_conservation.py`); of the 215
exposed shortlist positions 26 drop out and 3 enter (Jaccard 0.867), so the
vulnerability shortlist is not subtype-neutral either. Balancing does not
make the shortlist a better predictor of the BF520 DMS labels (AUC 0.454 vs
0.454 for intolerance, 0.481 vs 0.490 for escape; permutation p 1.00/0.51,
`tools/shortlist_dms_balance.py`). The group weights stay noisy: only 56 of
104 sequences carry a subtype and B dominates. Reweighted to the LANL HIV-DB
reference tree (4686 Env strains with curated subtype;
`tools/fetch_nextstrain_lanl.py`, `tools/lanl_reference_weights.py`), the
cached mix is far from the reference (total variation 0.429, Monte Carlo
p < 0.001) and the map moves descriptively: 71 positions cross the 0.85
threshold and 55 exposed shortlist positions change, though mean |shift|
0.045 is only marginal against a label-shuffled null (p 0.068, 1000
permutations). The LANL and equal-group weights are not interchangeable:
they move the same positions (|shift| Spearman 0.81) but their signed shifts
barely agree (0.07), since LANL is B-heavy while equal-group weighting removes
B's dominance. Only 33 of 104 sequences resolve to a subtype family, so every
weighting rests on a third of the data.

**Track 1 cross-check - HIVoligoDB.** The published HIVoligoDB catalogue
(Carneiro et al., Database 2017; 380 HIV-1 and 65 HIV-2 primers/probes with MSA
conservation scores) is fetched by `tools/fetch_hivoligodb.py` and audited by
`tools/hivoligodb_analysis.py`. Its documented Score = mean(PIS, 3'PIS, PPI)
holds to 0.0067 (2-decimal truncation, n=445), primer PIS agrees with its own
30 nt window profile (Spearman 0.909/0.910 HIV-1/HIV-2, permutation p 0.0001).
And the 60 Env oligos that match the HXB2 env CDS reproduce this track's
per-position conservation: with PPI, the metric that matches Track 1's
definition, Spearman 0.712 (17 loci, locus-clustered bootstrap 95% CI
0.490-0.823) against a circular-shift null that preserves the conservation
landscape (p < 0.0012, 0/855 shifts); it holds in gp120 (0.618) and gp41
(0.802) and at locus level (0.784). PIS, the all-identical criterion, agrees
only in gp41 (0.742 vs 0.013 in gp120) - a metric mismatch, not a gp120
floor, since PIS has the same median in both regions (25.9). Caveats: the
window table is in alignment coordinates, and the alignments themselves are
not in the database (blocker 21).

**Track 1b - Vulnerability map.** Extends Track 1: sequences are clustered by
identity (a clade proxy, since NCBI headers lack subtype labels) and a position
must be conserved within *every* well-populated cluster to count as "robustly
conserved". In parallel, relative solvent accessibility is computed on the real
4NCO BG505 SOSIP Env trimer (Fab chains removed) and mapped onto HxB2. The
shortlist is positions that are both cross-cluster conserved and antibody-
accessible - the most defensible immunogen anchors this code can produce.

**Track 1c - Validation (and an honest negative).** Pulls real Env-antibody
complexes from the PDB, identifies Env chains by alignment (vetoed by the PDB
COMPND annotation, so a Fab heavy chain is never mistaken for Env), extracts
residues within 5 A of an antibody chain (co-crystallised receptors and other
proteins are excluded), maps them to HxB2, and scores the shortlist against
them. Of the 16 queried entries only 3 contain both Env and a Fab in the same
file (53 contact positions). The *validation fails*: the combined score
recovers known interface positions at AUC 0.615 (exposure alone 0.681), and
the shortlist's precision (0.107) is barely above the base rate (0.087);
conservation adds nothing among exposed positions (AUC 0.533). Antibody
footprints are not concentrated at conserved sites - they also engage variable
loops. The lesson: conserved+exposed is a plausible immunogen heuristic but is
not evidence of antibody vulnerability, and should be validated against
neutralization-escape data rather than all contacts before being trusted.

**Track 1d - Functional-epitope validation (an honest negative, de-noised).**
Uses the bNAb-ReP repository: for the two bnAbs with experimental IC50 labels
(VRC01, VRC34.01) it calls escape positions by Fisher exact test + BH
correction, and repeats the call with a Cochran-Mantel-Haenszel test
stratified by the subtype in each strain header (strains are not independent
samples). Escape means the variant marks *resistance* - bNAb-ReP's label 1 is
sensitivity - so the direction is filtered, and because the min p over a
column's residue variants is itself a selection, both tests are also
corrected over the whole residue-level family (`*_global`). The de-noising
matters: within subtype only 36 of VRC01's 239 pooled columns survive (19
under the selection-aware family; 22 and 13 of those are also pooled-
significant, so the de-noised set is not a subset) and none of VRC34.01's 30
survive (controls from the earlier direction-agnostic procedure: random
strata keep 266 columns, within-subtype permuted labels give 0). For all 33 bnAbs it uses the repository's feature-importance table
as a model-derived proxy for functional sites. Result: functional escape
positions are *anti-enriched* for conservation - mean AUC 0.26 for fraction
identical, 0.33 for cluster robustness, 0.40 for the combined score (chance
is 0.5); solvent accessibility alone is ~0.55. The de-noised VRC01 set stays
anti-conserved (AUC 0.28 columnwise, 0.33 global family, vs 0.30 pooled) and
its exposure AUC is 0.60 columnwise but 0.50 global. Against VRC01's own
3NGB Fab contacts the de-noised set is only marginally enriched - 6/21 vs 2.03
expected (2.95-fold, hypergeometric p 0.011, exposure-matched p 0.031) - and
the selection-aware set is not significant (3/11 vs 1.06, 2.82-fold, p 0.081;
OR 3.64 [0.94, 14.10]) while the pooled set stays null (15/164, 0.95-fold,
p 0.66). An earlier version of this sentence reported 5/11 at p 0.0019; it was
inflated by an off-by-one between 0-based structure contacts and 1-based HxB2
positions, now fixed with a regression test. In other words, the conserved+exposed
heuristic points *away* from where neutralization is actually lost, and that
anti-correlation is not explained by clade structure. Two readings are
possible and not yet distinguished: (a) conserved sites are not functional
epitopes, or (b) conserved sites are escape-constrained, which would make
them attractive targets rather than bad ones. Higher-quality escape maps are
needed to tell them apart.

**Track 1e - DMS validation (a decomposition, not a rescue).** Uses BF520 Env
deep mutational scanning: per-position functional effects on entry and averaged
escape for 7 antibodies. Against the 595 positions with a mutation-tolerance measurement (596 for
escape), the shortlist is uninformative: score AUC 0.49 for mutation-intolerant
positions and 0.49 for escape-hot positions. The decomposition explains why: conservation alone mildly
predicts mutation intolerance (AUC 0.54) while exposure predicts the opposite
(0.41 - buried residues are the intolerant ones), so the product cancels both
signals. The fix is a stratified model, not a tuned product. Antibody-specific
contacts from Env-Fab structures do not rescue it either: across 6 antibodies
the contact footprint scores AUC 0.503 against escape-hot positions
(permutation p 0.07-0.94), the antibody's coarse epitope region 0.510, and
exposure 0.493 - the escape labels are not epitope-localised
(`tools/dms_contact_validation.py`).

**Track 1f - Does any combination do better?** Compares label-free combinations
and leave-one-antibody-out logistic models on the same DMS escape labels. The
best is the additive model (mean AUC 0.530, 7/7 antibodies above chance), but it
is essentially exposure alone (0.527); the product is 0.498, stratified ranking
0.484, and conservation alone is mildly anti-predictive (0.479). So exposure is
the only real signal, conservation contributes nothing, and no formulation is
strong. The heuristic is not rescued.
The table also carries a sign-test p across antibodies, its BH q, the power at
70% consistency, and a rank-additive ensemble whose factor signs are learned on
the other antibodies (never on the one it scores). At 7 antibodies the exact
sign test needs 7/7 to reach 0.05, so the power column is the honest ceiling.

**Track 1g - A defensible score, cross-checked.** Rebuilds the score as
exposure + mutation tolerance with nested leave-one-antibody-out CV (L2 chosen
on inner folds) and bootstrap CIs. BF520: mean AUC 0.606 [0.562, 0.655], 7/7
antibodies. TRO.11 within-strain CV: 0.814 [0.682, 0.936], 5/5 - but that
retrains on TRO.11's own labels, so it is reproducibility, not transfer. The
genuine transfer test (fit on BF520, freeze weights and standardisation,
score TRO.11) gives 0.190 [0.069, 0.324], 0/5 above chance: the score does
*not* transfer across strains, and the earlier "the signal transfers" claim
is withdrawn. The score gets AUC 0.531 against crystal contacts. Caveats:
TRO.11 escape is a cruder single-mutant average, its antibodies are mostly
V3-directed, and both strains' labels come from the same DMS platform, so
even a positive transfer would be DMS-specific. Each strain also reports a
paired Wilcoxon of the nested score against exposure alone and the sign-test
power at a 75% win rate: a null there is a bounded null, not a bare one.

**Track 2 - Reservoir model.** A four-compartment deterministic model
(target CD4 T cells, latent, productively infected, free virus) run through
infection -> ART -> cure intervention -> treatment interruption. It compares
shock-and-kill, block-and-lock, CRISPR excision, antibody (ADCC) killing and
combinations on reservoir reduction and rebound time. It is qualitative:
parameters are literature-typical orders of magnitude, not a patient fit. Its
value is controlled comparison. Rebound after ATI uses each scenario's own
parameter values (the phase used to reset to defaults, so the sweep could not
affect it); a regression test pins that.

The **antibody (ADCC) scenario** is calibrated to the mogamulizumab phase 3
trial in HAM/TSP (-59.39% HTLV-1 proviral load over 24 weeks). That is an
illustrative analogy, not a measured HIV ADCC rate: mogamulizumab is
anti-CCR4 acting on HTLV-1-infected cells. In the HIV model it does not
reduce the latent reservoir vs ART alone (log10 reduction 0.48 for both;
P(extinct) 0.055 for ART-only vs 0.09 for ADCC, overlapping 95% CIs):
the implied kill rate (~5.4e-3/day) is far below
the natural death of productively infected cells (~1/day), and under ART the
reservoir is set by its own slow decay and reactivation, not de novo
infection. The mechanism check shows this is structural, not a wiring gap:
with ART off, the same knob lowers the post-cure reservoir (253.8 -> 229.8);
under ART both runs give 11.29. Killing productively infected cells does not
substitute for a cure directed at the latent reservoir.

The **extinction layer is now exact**: for the linearised process the
generating function stays a product, so P(extinct by t) =
q_L(t)^L q_I(t)^I q_V(t)^V with q from a 3-D backward ODE (`extinction_q`,
`exact_extinction`), validated against the SSA (3/3 CIs contain the exact
value) and against an independent master-equation solution (agreement 1e-11,
which caught and fixed a parent-dropping error in the first ODE). At a 730-day
horizon q_I = q_V = 1 to machine precision, so only
L-directed mechanisms change the cure probability, and the 50% cure threshold
is exactly lambda_L t = ln(N/ln 2) (0.0163/day at body scale): only per-cell L
editing crosses it. The SSA's body-scale bounds become finite exponents
(shock-and-kill 2.5e-6, ART 1e-10001, block-and-lock 1e-57790), and expected
cure days rank CRISPR 2.1 < Combination 60 < shock-and-kill 1211 < ART 7679 <
block-and-lock 23527 (`tools/reservoir_exact.py`). The body-scale exponents are
computed at the ODE mean reservoir; under the SSA's lognormal initial reservoir
they are prior-dependent bounds (ART -29.25 dex instead of -10001), so read
them as bounds, not as P. Against ATI studies the exact
value is only a bound: at the two comparable endpoints it is 10^-40,801 and
10^-36,825 versus observed non-rebound 0.11 and 0.044, and n=2 cannot rank-test
(smallest two-sided p 1.00). The cure frontier is exact: the 730-day 50%
threshold is lambda_L = 0.01549/day (edit + (1-lock)(r+lra) = 0.01399 beyond
baseline), one-dimensional to 0.003 dex near it but 4.2 dex globally,
and unreachable by infected-cell killing (`tools/cure_frontier.py`).

Robustness layers on the same model:

- A **sensitivity sweep** over the reservoir parameters (`deltaL`, `r`,
  `alpha` at 0.25x/4x) and over every intervention knob (`lra`, `kill_boost`,
  `edit`, `ab_kill`, `lock`, each scaled on the scenario's own value). The
  ranking is stable to the reservoir parameters (minimum Spearman 0.94 at 4x
  alpha, a tie swap between ART-only and the ADCC scenario) and less stable to
  the assumed intervention strength (minimum 0.83 at 0.25x edit and 4x LRA),
  so the comparison is not a parameter accident but is not strength-invariant
  either.
- A **folded Plackett-Burman screen** of the reservoir parameters: 8 runs
  instead of the full grid rank their main effects on mean log10 reduction,
  reported in `outputs/reservoir_screening.csv`. Screening only - it ranks
  knobs, it does not locate an optimum.
- A **parameter-distribution ensemble**: 200 paired draws from
  literature-derived lognormal priors for `deltaI`, `c`, `p`, `k`, `deltaL`,
  `r`, `alpha` (sources in the module) plus a Beta ART efficacy, with every
  scenario run on the same draw. The ranking is preserved: CRISPR is best in
  100% of draws; CRISPR, shock-and-kill and combination beat ART in 100%;
  block-and-lock and ADCC in 0% (the ADCC difference is below the 0.01 log10
  margin). Reduction medians are 6.88 CRISPR, 5.29 combination, 2.12
  shock-and-kill, 0.54 ART, 0.18 block-and-lock. Rebound time is *not*
  identified: ART-only median 3.7 days, 90% interval [1.2, 35], while the
  point model gives 111 days - the point estimate is one draw in the slow tail.
- A **stochastic cell-virion layer**: Gillespie SSA with integer virions
  (no quasi-steady state), deterministic target cells that follow
  their exact ART-blocked solution, V = 0 required for a sterilising cure,
  and a mean-preserving lognormal initial reservoir. P(reservoir extinct
  after 2 years of cure): 0.055 [0.025, 0.09] for ART-only, 0.09 [0.05, 0.13]
  for ADCC, 1.00 for shock-and-kill, 0.00 for block-and-lock, 1.00 for CRISPR
  and combination. The SSA mean of L tracks the full ODE within 25%. At 100x
  reservoir shock-and-kill is 0.65, at 1000x 0/20 replicates, and at body size
  its probability is bounded below 3e-6; CRISPR stays 1.00 at body scale
  (excision acts per cell). Runs whose rigorous extinction bound is below 0.01
  are reported as bounds, not measured zeros. These are per-mL numbers, not
  cure predictions.
- An **ATI comparison** against published treatment-interruption summaries at
  the same viral-load thresholds (`data/ati_literature.csv`). It is a
  calibration failure: the ensemble's ART-only median rebound is 2.4-3.7 days
  vs 16-32 days observed (RIO placebo, A5345, pooled ATI, A5340), and the
  fraction not rebounded by the trial time point is 0.02 vs 0.11 (RIO) and
  0.015 vs 0.044 (A5345). The ensemble ATI has no immune control, so it
  rebounds too fast at realistic R0; the point estimate (111 days) is not
  evidence of agreement.
- A **whole-body stochastic ATI**: the deterministic ATI is per mL and
  rebounds from a fractional reservoir (CRISPR leaves 5.6e-6 cells/mL, about
  0.03 cells per body). Simulating ATI from the whole-body reservoir (explicit
  virions while I is small, cell-level tail, deterministic finish at I = 50),
  100 replicates, reproduces the deterministic times for macroscopic
  reservoirs (ART 118 vs 111 days, shock-and-kill 200 vs 197, block-and-lock
  104 vs 94) - a scale-up validation - but not for the deep-cure strategies:
  CRISPR rebounds 0/100 times (P(extinct) 1.00, Wilson upper 0.037) against a
  deterministic 451 days, and combination 1/100 (P(extinct) 0.65) against 370
  days. The split survives r x0.1-10 and 1000-10000 mL (CRISPR 0.00
  throughout, combination <=0.10, shock-and-kill >=0.56), and a challenge pass
  over initial-reservoir spread (sigma 0-2), switch/commit thresholds and
  seeds: CRISPR stays 0/100 and combination <=0.02, although combination's
  P(extinct) spans 0.58-0.83. The deterministic ATI ranking is valid only
  while the reservoir is macroscopic.
- A **timescale spectrum** (`tools/timescale_spectrum.py`): the closed-form
  Jacobian per phase gives eps = min|Re| / max|Re| = 2e-5..4e-4, and the
  cure-phase reduction is the slow-manifold outer solution
  lambda_L * 730 / ln10 (predicted vs measured within 0.03 dex on every
  scenario: CRISPR 6.82 vs 6.78, ART 0.48 vs 0.48). At ATI the I-chain has
  R = (1-alpha) k T p / (c deltaI) = 1.042 and g = 0.041/day, so rebound time
  t ~ (1/g) ln(V_thr/V0) has dt/d ln g = t/g: the wide rebound interval is a
  critical-layer property of the model, not a parameter-identification gap.

**Track 3 - bnAb coverage.** Models a strain panel where strains carry epitope
classes and antibodies neutralise only if their target is present. Ranks bnAb
combinations by coverage and by escape resilience (whether a covered strain is
held by more than one epitope class). It accepts a real neutralisation matrix
from CSV; unmeasured IC50 cells are kept missing (NaN) and are never read as
resistance. `tools/fetch_catnap.py` downloads the real CATNAP tables into
`data/catnap/` (gitignored) and writes a panel matrix that `load_matrix`
accepts: 927 bnAbs x 2354 strains, 99,058 measured IC50 cells. On that real
matrix (`tools/bnab_real_panel.py`, 148 bnAbs with >=200 measured strains)
same-class pairs are 2.7 points more redundant than breadth-matched
different-class pairs (permutation p = 1e-4), and the redundancy is
class-specific: V2 apex (-0.087) and V3 glycan (-0.079) pairs overlap far
more than CD4bs (-0.026) or MPER (-0.018) pairs. Diversity across epitope
classes still wins, but "class" is a weaker guarantee for some classes than
the synthetic panel assumed. The contrast replicates in the 2020 CATNAP
release (-0.0334, p = 1e-4) and in both disjoint strain halves; CATNAP is
cumulative, so this is not independent measurement replication. Out of sample
(fit on half the strains, score the other half) the class-pair matrix predicts
pair redundancy (Spearman 0.43) and cuts triple-coverage error from 0.0224 to
0.0169 MAE versus breadth alone (2020 release: 0.0263 -> 0.0200); the
sign-reversed inclusion-exclusion correction fails (0.0514) and shuffled class
labels give no gain. Holding out bnAbs instead of strains keeps the pair-level
RMSE advantage in both releases (0.0261 -> 0.0208; 0.0357 -> 0.0276) with rank
rho 0.44 / 0.25, but the triple correction is not robust there (shuffled labels
nearly match it): the model generalises across strains better than across
bnAbs. On the 2025-04 CATNAP snapshot (archived, LANL is down), the class
means fitted on 2024 score 3,036 pairs absent from 2024 with RMSE 0.0280 ->
0.0247 and rank rho 0.35, but MAE 0.0152 -> 0.0156. The triple-correction
failure is explained by class aggregation: the pair-specific overlap sum
predicts triple excess better than the class sum (test r 0.64 vs 0.51; MAE
0.0153 vs 0.0169 in 2024, 0.0148 vs 0.0164 in 2025). A hybrid predictor
(pair-specific overlap, class mean fallback) equals the pair sum where pairs
were measured (0.0153 / 0.0148) but falls back on 3.0/3 pairs of held-out
bnAbs, where it is exactly the class model and remains non-robust (0.0165 vs
shuffled 0.0162-0.0168). Per-strain Env features do not explain which viruses
resist: across 1,350 CATNAP strains PNGS count has rho +0.04 with resistance
(powered for 0.08), Env length +0.16 but only +0.09 at >=50 bnAbs, and the
subtype difference vanishes at that depth (`tools/strain_features.py`).
Antibody sequence features: VH length associates with breadth (rho +0.22,
p = 1e-4, n = 663; +0.22 after clonal de-duplication, within-class mean
+0.31), while CDR3 lengths do not (VH +0.06, VL -0.11) - exploratory and
correlational, not a mechanism (`tools/antibody_features.py`). The ranking
now also runs on a real common panel: the largest exactly shared CATNAP strain
block (163 bnAbs x 208 strains), where the best pair reaches durability 0.976
[0.957, 0.995] and several triples reach 1.000 (full coverage, every covered
strain held by >=2 classes) - see `tools/bnab_real_ranking.py` and
`outputs/bnab_real_ranking.csv`. The class-redundancy results do not depend on
our regex class mapping: with VALANCE's curated epitope labels the contrast is
-0.0302 (95% CI [-0.0389, -0.0215], permutation p = 1e-4), the class ordering
is unchanged and the held-out validations improve (`--class-table`).
Measured cocktails (43 regimens with all components in the panel) match the
union of their components on 97.2% of strains, validating the model's core
assumption; the class matrix does not predict their deviation from
independence (rho +0.11, p 0.47; power 0.42) - `tools/bnab_regimen_validation.py`.
Replicate IC50s straddle the 10 ug/mL cutoff in 6.3% of the 21,896 multiply
measured pairs (within-pair log SD 90th pct 0.94), so a single-assay hit call
carries a ~6% flip rate (`tools/catnap_replicate_noise.py`). The result also
holds at the stricter IC80 endpoint: contrast -0.0230 (95% CI
[-0.0298, -0.0162], p = 1e-4), held-out-bnAb triples 0.0190 -> 0.0154 vs
shuffled 0.0175 - endpoint robustness, not new measurements. The exact minimum cover is also known: no
2-bnAb cocktail covers all 253 well-measured strains and exactly 940 3-bnAb
cocktails do (e.g. 10-1074+10E8+PG16; 1,076 on the 2020 release, 376 shared by
name) - `tools/bnab_exact_covers.py` - so the durability winners are not
coverage-optimal.
`resistance_bounds()` adds resistance-aware coverage: given the fraction of
circulating strains resistant to each bnAb (e.g. CAPRISA 012C), it reports
the per-strain Frechet values at `q = f` - worst case `1 - min f`, best case
`1 - max(0, sum f - |H| + 1)` - the independence value `1 - prod f` as a
model estimate, and the sharp strain-weighted mean bracket over physical
joint resistance distributions as a linear program (`sharp_mean_coverage`).
The per-strain values are pointwise, not jointly attainable when combo
members hit different strain subsets: on the real panel the sharp bracket is
[0.928, 0.980] for the k=2 winner and [0.928, 0.996] for k=3, versus
[0.952, 0.976] and [0.965, 0.996] pointwise. Exhaustive coupling checks, TLA+
P5-P8 and the joint panel `CoveragePanel4` verify the arithmetic and the gap.
The durability curve is exact end to end (`tools/bnab_exact_durability.py`):
a MILP over all bnAbs, with the class-hit rows as inequalities, certifies
the maximum for k = 2..6 and reproduces the independent closed-form optima
at k = 2 (221/253) and k = 3 (248/253). It reads 252/253 at k = 4 and 253/253
at k = 5, so single-epitope-loss durability saturates at 5 bnAbs on this
panel - k = 4 misses exactly one strain (`89_F1_2_25`, hit only by 10E8).
The 2020 release has the same shape (216, 241, 245, 246, 246 over 246
strains), random strain halves already saturate at k = 4, and merging or
dropping the 31 unclassified bnAbs leaves 252 and 253 unchanged. The
saturation point is cutoff-specific: at IC50 1 a 5-set reaches only
251/253, at IC50 100 a 4-set already reaches 253. Under m-fold redundancy
(a strain needs m distinct classes, `--min-classes m`) the certified minima are
3, 5, 7 and 10 bnAbs for m = 1, 2, 3, 4 (`--min-classes 4`: k = 9 reaches
only 252/253, k = 10 reaches 253); m >= 5 is impossible on this panel because
strain KNH1144 is hit by only 4 distinct classes in all of CATNAP. The exact
fractional packing LP (value 27/13, certified by rational primal and dual
witnesses) proves the lower bound ceil(27m/13) = 3, 5, 7, 9, ..., which is
tight for m <= 3 and off by one at m = 4 - so 2m+1 fails at m = 4. Capping
the cocktail at one bnAb per class (`--max-per-class 1`) leaves the
documented optima unchanged (252 and 253 at k = 4 and 5), with fine or coarse
classes.
Exact search over the full bnAb set (`tools/bnab_identifiability.py`)
certifies those durability winners, but the cover number is not identifiable:
a 300-rep strain bootstrap gives k*=2 in 64% (2025) and 77% (2020) of
resamples with only 2-3 pivotal strains, while the durability optimum itself
is sharply isolated (1 triple within 0.005 in 2025) - so optimise durability
rather than chase full coverage. Transfer is asymmetric: breadth measured on
half the strains predicts the other half at AUC 0.90 (10 strains recover the
ranking at rho 0.95), while strain difficulty predicts held-out bnAbs at only
0.59 - breadth is portable, strain resistance is bnAb-specific
(`tools/catnap_transfer.py`). A 10-strain panel preserves that ranking on
held-out bnAbs (Spearman 0.95/0.94) but not the exact best pair (0/20 in 2025,
18/20 in 2020).

**Track 3d - Subtype-resolved coverage.** CATNAP's per-strain subtype metadata
(2,461 of 2,652 strains resolve to a family) splits each bnAb's breadth by
subtype, paired within bnAb against subtype B (`tools/bnab_subtype_coverage.py`).
The epitope classes are sharply subtype-specific: V3-glycan bnAbs lose 0.478
[-0.557, -0.399] hit rate on 01_AE (D -0.220, A -0.195, C -0.133), while V2-apex
bnAbs gain 0.368 [+0.297, +0.438] on 01_AE (07_BC +0.456, 02_AG +0.396, A +0.355,
C +0.157). A difficulty-stratified Mantel-Haenszel contrast keeps the effect
(V3 01_AE -0.384, V2 01_AE +0.363), as do the 2020 release (V3 01_AE -0.487;
V2 01_AE +0.174, weaker), one virus per patient (V3 01_AE -0.461) and BH q values
over the 40 class x family cells (both q 0.0018; 5,000 permutations, p floor
0.0002). CD4bs bnAbs are modestly weaker on C (-0.099) and 02_AG (-0.116).
Reweighting breadth to the LANL HIV-DB reference subtype mix is a small
correction - the mix is close to CATNAP's own (B 41% vs 42%): V2 apex -0.042
[-0.053, -0.031], V3 +0.023, CD4bs +0.019 - so panel composition is not the
story, the class-specific subtype effect is. Caveats: CATNAP tiers are mostly
unlabelled, so tier is uncontrolled; bnAbs are not a random sample of any
registry; and the 2020 release is a subset, so this is cross-release stability,
not independent replication.

**Track 3e - the V3 gap is a glycan-anchor gap.** Mapping the CATNAP Env
alignment onto HXB2 (`tools/glycan_dependency.py`) shows N332 - the anchor of
most V3-glycan bnAbs - is present in 11% of 01_AE strains vs 64% of B, 70% of C
and 76% of 07_BC (N301 82% vs 91%, N160 87% vs 85%). V3-glycan bnAbs hit N332+
strains 0.295 more often than N332- ones (permutation p 0.0005, 180 bnAbs;
0.240 after difficulty stratification), and the effect is class-specific:
+0.02 CD4bs, +0.03 fusion/interface, -0.05 MPER, -0.16 V2 apex. The 01_AE-vs-B
V3 gap collapses from -0.478 to -0.086 stratified by N332 (-0.117 with
difficulty too), and across V3 bnAbs N332 dependence predicts the 01_AE
deficit at Spearman -0.826 (p 0.0005): most of the V3-glycan subtype gap is
N332 sequon loss, not a different epitope quality. The V2-apex gain is *not*
explained the same way: N160 is common in 01_AE (87%), stratifying leaves
+0.243, and N160 dependence does not predict the bnAb-level gain (rho +0.08,
p 0.72). Caveats: a sequon is necessary but not sufficient for an occupied
glycan; N332+ strains are somewhat easier overall (difficulty 0.32 vs 0.49),
which the stratified numbers control; and only the 2025 panel carries the
Env alignment. The mechanism is also predictive: with rates fitted on B only,
the N332 mixture predicts the other subtypes' V3 coverage across 59
bnAb x family cells at Pearson 0.855 (MAE 0.101 vs 0.184 for constant-B
coverage; reduction +0.083 [+0.049, +0.122] bootstrap over cells). It
over-predicts 01_AE (0.169 vs 0.083): among N332- strains the
residual 01_AE-B gap is null (-0.019 [-0.083, +0.045]), but the N332+ stratum
is too thin to test (n_abs 0), so an 01_AE-specific factor beyond N332 cannot
be excluded.

**Track 4 - Trial dashboard.** Curates the 2026 HVTN/IAVI/ACTG pipeline into a
queryable table and produces a markdown briefing plus charts. Counts are
representative of the bnAb-induction pipeline, not a complete registry.

**Track 5 - HIV-host fusion detection.** Validates JAFFA 2.5 fusion calls from
an HIV-aware reference (hg38 + GENCODE49 plus HIV-1 HXB2 spliced transcripts on
a chrHIV contig) against a truth table of simulated HIV-host chimeras. The
install and reference files are too heavy for git and live outside the repo;
this module only parses the summary, normalises gene pairs order-independently
and reports sensitivity/precision, so the comparison logic is testable without
the pipeline. On 100k simulated read pairs (1% sequencing errors) carrying four
HIV-host junction events, JAFFA recovers both host loci: locus-level sensitivity
and precision are 1.0 (symbol-level 0.5, because the CCR5-locus partner is
reported as the antisense CCR5AS). Every call is LowConfidence: the final-stage
`aligns` flag needs the two corrected breakpoints to differ by exactly 1 bp and
these junctions give 0. An independent aligner (minimap2 split alignments on the
same reads) confirms both junctions: 24 chimeric reads for CCR5-HIV1 and 18 for
HIV1-TPMT (`outputs/hiv_fusion_independent.csv`). A background-only control
yields zero calls and zero false positives.

On real patient-derived CD4 T cells (GSE126230 SortSeq, run SRR8545439),
HIV-1 reads align to the HIV-aware reference (605 per 1M mapped reads), but no
HIV-host chimeric reads were found: 0 in 2M split-aligned reads, and 0 among
3,015 HIV-associated reads by minimap2 SA tags or by disjoint host/HIV interval
analysis. (JAFFA on that subset crashed on a transcriptome/annotation mismatch;
after the fix it reruns to 0 candidates, 226 reads processed.)
The negative is consistent with these
junctions being rare enough to require the study's full 71-sample depth; it is
not evidence of absence.

On productively infected GFP+ cells (SRP470556, run SRR26701241; FASTQs
md5-verified against ENA), HIV reads are abundant - 3.7M read IDs carry an HIV
local alignment - but there is still no junction evidence. Naive gene-pair
counting reports 16,251 HIV1-containing reads, which a strict segment filter
(>=40 bp aligned, MAPQ>=20) reduces to 9 reads at four unrelated loci
(TNFRSF25 4, ZMYND19 2, WASH5P 2, RRM2 1): every one is a mate pair with one
HIV mate and one host mate, with no split read spanning a junction. That is the
template-switching signature of HIV-abundant libraries, not HIV-host fusion
transcripts. The raw 16k count comes from 27 bp MAPQ-0 host segments inside a
KLF15 repeat, so pair counting without segment filters overstates HIV-host
chimeras by ~1800x. A second GFP+ run (SRR26701238) behaves the same: 12,268
naive HIV1-containing reads, 20 under the strict filter (SELENOF 8, MAP2K2 6,
MT-CYB 3, MT-ND5 3). No gene pair is shared between the two runs
(`recurrent_pairs` is empty), which is the random-locus distribution expected
from template switching - a real HIV-host junction would recur at the same host
locus in independent libraries. Three deeply sequenced reactivated samples
(SRR8545454/60/61, md5-verified) give 0 strict HIV1-containing reads (naive 7,
22, 0), and the recurrence check across all six real-data libraries is empty.
The complete JAFFA pipeline on all 34.1M read pairs of SRR8545454 also yields
33 host-host calls and 0 HIV1 calls.
JAFFA_direct_hiv on the SRR26701241 subset also
yields 0 candidates (4,311 reads filtered, 102,257 deduped reads) once its
filter stage is patched for a transcriptome/annotation version mismatch.
Long-read Nanopore direct-RNA data from HIV-infected T cells (GSE316546, 7
PromethION runs) does produce HIV-host chimeras (181 distinct pairs, segments
hundreds of bp), but they are not reproducible: HIV breakpoints concentrate at
8400-8800 of the viral genome, runs share the same molecules, and every exact
junction is a single molecule after deduplication - the RT template-switching
signature, not fusion transcripts. With zero junction reads across all
libraries, the exact one-sided 95% upper bound on the per-read junction rate
is about 1 in 670,000 for the patient run, 1 in 2.4-3.2 million for the
productive runs, and 1 in 234,000 for the nanopore runs
(`upper_bound_zero_events`).

## Formal verification (TLA+)

The discrete logic of `src/bnab_coverage.py` is specified in `formal/Coverage.tla`
and model-checked with TLC against concrete panels. Four properties are checked
over *all* antibody combinations:

- **P1** coverage is monotone when antibodies are added
- **P2** resilient coverage is monotone when antibodies are added
- **P3** resilient strains are always covered
- **P4** a strain is resilient iff it is hit by at least two distinct epitope classes

P4 is the identity that justifies the durability metric
(`durability = |Resilient| / |S|`). P1-P4 are structural sanity properties -
monotonicity, a subset relation and the definitional identity behind the
metric - not deep theorems: TLC's value is an executable specification, and
the real assurance is the differential test below.
`tests/test_spec_consistency.py` then bridges
spec and code: across 200 random panels and every combination it checks that the
Python implementation computes exactly the spec's quantities, and re-checks
P1-P4. This differential test already caught one real edge-case bug (the empty
combination crashed), which is now fixed.

TLA+ verifies the combinatorial logic only. The ODE numerics (Track 2) and the
statistical/biological claims are outside what TLC can check and remain
illustrative.

Other tracks have their own specs and panels: `EnvRobust` (1b), `EscapeSelection`
(1d), `DmsQuartile` (1e), `StratifiedRank` (1f), `NestedCV` (1g),
`EpitopeContacts` (1c - the Env/antibody chain partition, whose I2 is the Fab
heavy-chain misclassification bug), `FusionMatch` (5) and `EnvMap` (alignment
pairs). `python tools/tla_extract.py --coverage` reports the current coverage
(8/11 tracks).

`formal/run_tlc.sh` pins the TLC release (`TLA_VERSION`, default 1.8.0) so a
model-check is reproducible. `formal/tla_recover.py` reads a TLC dot dump and
checks AG EF: from every reachable state some path still reaches a goal state.
A state with no such path (a wedge) is exactly the failure a bounded run hides,
and the tool reports it with the shortest trace instead of a bare pass.

The same jar also drives `tools/tla_extract.py`: mark a Python state machine with
`@tla.machine`/`@tla.entry` from `tools/tla.py`, then
`python tools/tla_extract.py pkg.module:Class --check` emits a TLA+ module and
model-checks its invariants with TLC.

## Honest limitations

- The reservoir model and bnAb panel are illustrative; they are not calibrated
  to clinical data and should not be read as predictions. The stochastic layer
  runs on a millilitre's reservoir: at body scale its extinction probabilities
  collapse (only per-cell mechanisms survive), so they are not cure estimates.
  ATI rebound is the least validated part: the per-mL deterministic time is an
  artifact for deep cures, and the ensemble's rebound times are faster than
  every comparable published study.
- Track 1 regions are coarse residue ranges, not precise contact maps.
- Exposure comes from one closed trimer (4NCO): 17 of the 24 MPER positions
  survive in the fair universe (11 exposed); 660-661 and 679-683 have no SASA,
  so MPER conclusions are partial, not absent.
- Sampling: identical- and 99%-identity dedup leave conservation unchanged
  (Spearman 1.000); subtype balance can now be compared against the LANL
  reference tree (`tools/lanl_reference_weights.py`), but the NCBI headers
  carry no subject or transmission-cluster metadata, so repeated sampling
  cannot be controlled here.
- `HYPOTHESES.csv` mixes experimental rows with literature lookups (the `kind`
  column) and records the evidence stage of each test (the `stage` column:
  exploratory, confirmatory, replicated). Literature conclusions are as
  reported by their sources, not tested in this repo, and the ledger is
  exploratory: 153 experimental hypotheses (181 ledger rows; the rest are
  literature lookups) with no family-wise control, so "proved" means a
  controlled test holds, not a corrected discovery.
- Track 5 fusion calls come from synthetic chimeras, not patient RNA-seq: they
  show the HIV-aware reference works, not that viral-host fusions are common in
  infected cells. The JAFFA install lives outside the repo; its `aligns` flag
  (1 bp breakpoint concordance) is not reachable by clean synthetic junctions,
  so confidence labels on real data remain unvalidated.
- Wet-lab validation, animal models and clinical trials are the real bottleneck;
  nothing here substitutes for them.
- Prior-work check (`docs/PRIOR_WORK.md`, web search): most biological
  conclusions replicate known results; novelty is methodological (Track 1d
  de-noising, Track 3 TLA+ spec, Track 5 HIV-aware reference). Treat the rest as
  replications and refinements, not discoveries.
