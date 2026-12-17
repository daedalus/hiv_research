# hiv_research — computational research on HIV vaccines and cure

There is no cure for HIV and no protective vaccine yet, and neither will be
solved by a chat. This repository is a small, honest computational toolkit that
contributes to the parts of the problem that *can* be studied in code:
identifying conserved vulnerable sites on Env, comparing cure strategies in a
reservoir model, prioritising bnAb combinations, and mapping the 2026 trial
landscape.

Everything here runs on real public data where data can be fetched (NCBI HIV-1
Env sequences) or on explicitly-labelled illustrative models where it cannot.
No result here is a clinical claim.

Caveat: This is a software perspective led research co-authored with AI to excercise engineering and research skills, it may contain errors and or not acurate claims or data.

## Structure

```
src/
  main.py               # single entry point: python -m src.main <track>
  lib/                  # shared helpers, grouped by domain
    paths.py            # data/ and outputs/ locations
    io.py               # FASTA I/O, NCBI fetches, git clones, downloads
    align.py            # pairwise-alignment mappings onto a reference
    env.py              # Env reference data, cached sequences, conservation
    structure.py        # PDB download, parsing, contacts, SASA
    stats.py            # rank AUC, exact paired tests, power bounds, BH q-values
    validation.py       # feature attribution and ensemble comparison, controls first
    design.py           # Hadamard / Plackett-Burman screening designs
    modeling.py         # standardisation, logistic regression, BLUP, label helpers
    dms.py              # deep-mutational-scanning dataset helpers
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
data/
  env_sequences.fasta   # cached NCBI Env sequences (fetched on first run)
  hxb2_env.fasta        # HxB2 gp160 reference
  trials_2026.csv       # curated 2026 HVTN/IAVI/ACTG pipeline trials
docs/
  research_brief.md     # literature synthesis: state of the field + open problems
  VALIDATION_LOG.md     # before/after evidence for statistical changes
  bug_classes.md        # recurring pipeline/statistics bug patterns
  AB_LEDGER.md          # run-level A/B verdicts, append-only
formal/
  Coverage.tla          # TLA+ specification of the bnAb coverage/durability logic
  CoveragePanel*.tla    # concrete panels model-checked by TLC
  Syscalls.tla          # system-call semantics for extracted process models
  tla_recover.py        # AG EF recoverability over a TLC state graph (wedge finder)
  run_tlc.sh            # pinned TLC version; downloads tla2tools.jar if needed
tools/
  tla.py                # @tla.machine / @tla.entry markers
  tla_extract.py        # extracts a TLA+ model from a marked class and checks it with TLC
outputs/                # generated CSVs, figures, dashboard
tests/
  test_units.py         # fast, network-free unit tests
  test_validation_toolkit.py  # exact tests, attribution, screening, Bayes estimators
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
pytest -q                                 # or: make test (CI runs the same)
```

## What each track actually does

**Track 1 - Env conservation.** Fetches HIV-1 Env proteins from NCBI, maps each
onto the HxB2 reference by pairwise alignment (a reference-anchored alternative
to a full MSA that tolerates hypervariable indels), and computes per-position
identity and Shannon entropy. Known bnAb epitope regions are overlaid, so we can
ask which vulnerable sites are *also* conserved. With n=120 the fusion peptide
and MPER come out most conserved while V1/V2 and the V2 apex are hypervariable,
consistent with the field.

**Track 1b - Vulnerability map.** Extends Track 1: sequences are clustered by
identity (a clade proxy, since NCBI headers lack subtype labels) and a position
must be conserved within *every* well-populated cluster to count as "robustly
conserved". In parallel, relative solvent accessibility is computed on the real
4NCO BG505 SOSIP Env trimer (Fab chains removed) and mapped onto HxB2. The
shortlist is positions that are both cross-cluster conserved and antibody-
accessible - the most defensible immunogen anchors this code can produce.

**Track 1c - Validation (and an honest negative).** Pulls real Env-antibody
complexes from the PDB, identifies Env chains by alignment, extracts residues
within 5 A of a co-crystallised partner, maps them to HxB2, and scores the
shortlist against them. The contact mapping is sound (16/17 canonical CD4bs
landmarks recovered), but the *validation fails*: the combined score recovers
known interface positions at only AUC ~0.56, and the shortlist's precision
(~0.28) is no better than the base rate (~0.27). Antibody footprints are not
concentrated at conserved sites - they also engage variable loops. The lesson:
conserved+exposed is a plausible immunogen heuristic but is not evidence of
antibody vulnerability, and should be validated against neutralization-escape
data rather than all contacts before being trusted.

**Track 1d - Functional-epitope validation (an honest negative, de-noised).**
Uses the bNAb-ReP repository: for the two bnAbs with experimental IC50 labels
(VRC01, VRC34.01) it calls escape positions by Fisher exact test + BH
correction, and repeats the call with a Cochran-Mantel-Haenszel test
stratified by the subtype in each strain header (strains are not independent
samples). The de-noising matters: 229 of VRC01's 253 significant columns and
47 of VRC34.01's 48 are clade-discriminating and vanish within subtype
(controls: random strata keep 266 columns, within-subtype permuted labels give
0). For all 33 bnAbs it uses the repository's feature-importance table as a
model-derived proxy for functional sites. Result: functional escape positions
are *anti-enriched* for conservation - mean AUC 0.26 for fraction identical,
0.33 for cluster robustness, 0.40 for the combined score (chance is 0.5);
solvent accessibility alone is ~0.55. The de-noised VRC01 set is smaller but
more coherent: exposure AUC rises 0.53 -> 0.61 while conservation stays
anti-predictive (0.31 -> 0.29, bootstrap CI excluding 0.5). The de-noised set
also moves toward VRC01's real epitope: CD4-binding-site positions rise from 9%
to 32%, and gp41 (not bound by VRC01) falls from 42% to 12%. Against VRC01's
own 3NGB Fab contacts, the de-noised set is 4.9-fold enriched (10/27 vs 2.04
expected, hypergeometric p 7e-6; exposure-matched permutation p 1e-4) while
the pooled set is not (fold 1.08,
p 0.42) - the Track 1c-vs-1d tension was clade contamination, not a
contradiction. In other words, the
conserved+exposed heuristic points *away* from where neutralization is
actually lost, and that anti-correlation is not explained by clade structure.
Two readings are possible and not yet distinguished: (a) conserved sites are
not functional epitopes, or (b) conserved sites are escape-constrained, which
would make them attractive targets rather than bad ones. Higher-quality
escape maps are needed to tell them apart.

**Track 1e - DMS validation (a decomposition, not a rescue).** Uses BF520 Env
deep mutational scanning: per-position functional effects on entry and averaged
escape for 7 antibodies. Against the 610 mapped positions, the shortlist is
uninformative: score AUC 0.50 for mutation-intolerant positions and 0.50 for
escape-hot positions. The decomposition explains why: conservation alone mildly
predicts mutation intolerance (AUC 0.54) while exposure predicts the opposite
(0.42 - buried residues are the intolerant ones), so the product cancels both
signals. The fix is a stratified model, not a tuned product.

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
antibodies. The independent TRO.11 strain: 0.814 [0.682, 0.936], 5/5 - the
signal transfers, so it is a general mutational-property effect, not a BF520
artifact. The same score gets AUC 0.425 against crystal contacts, confirming
that structural contacts and functional escape are different targets. Caveats:
TRO.11 escape is a cruder single-mutant average and its antibodies are mostly
V3-directed, so the two strains are not equally diverse. Each strain also
reports a paired Wilcoxon of the nested score against exposure alone and the
sign-test power at a 75% win rate: a null there is a bounded null, not a bare
one.

**Track 2 - Reservoir model.** A four-compartment deterministic model
(target CD4 T cells, latent, productively infected, free virus) run through
infection -> ART -> cure intervention -> treatment interruption. It compares
shock-and-kill, block-and-lock, CRISPR excision, antibody (ADCC) killing and
combinations on reservoir reduction and rebound time. It is qualitative:
parameters are literature-typical orders of magnitude, not a patient fit. Its
value is controlled comparison.

The **antibody (ADCC) scenario** is calibrated to the mogamulizumab phase 3
trial in HAM/TSP (-59.39% HTLV-1 proviral load over 24 weeks). In the HIV
model it does not reduce the latent reservoir vs ART alone (log10 reduction
0.48 for both, P(extinct) 0.01 for both): the implied kill rate (~5.4e-3/day)
is far below the natural death of productively infected cells (~1/day), and
under ART the reservoir is set by its own slow decay and reactivation, not
de novo infection. Killing productively infected cells does not substitute
for a cure directed at the latent reservoir.

Two robustness layers sit on the same model:

- A **sensitivity sweep** over the reservoir parameters (`deltaL`, `r`,
  `alpha` at 0.25x/4x). The ranking is stable (minimum Spearman 0.94 at 4x
  alpha, where ART-only and the ADCC scenario - which the model makes
  equivalent - swap by a tie); the ordering of the effective strategies is
  unchanged, so the comparison is not a parameter accident.
- A **folded Plackett-Burman screen** of the same parameters: 8 runs instead of
  the full grid rank their main effects on mean log10 reduction, reported in
  `outputs/reservoir_screening.csv`. Screening only - it ranks knobs, it does
  not locate an optimum.
- A **stochastic cell-level layer** (exact SSA, free virus in quasi-steady
  state, initial counts Poisson-drawn from the ODE means). It shows what the
  mean-field model cannot: with a few latent cells, cure is a coin flip.
  P(reservoir extinct after 2 years of cure) is 0.01 for ART-only and for
  ADCC, 0.99 for shock-and-kill, 0.00 for block-and-lock and 1.00 for
  excision/combination.
  The SSA mean tracks the reduced ODE within 1%, but extinction is near-binary
  in the mean reservoir, so the deterministic ranking hides the discreteness.
  The layer is a qualitative approximation, not a calibrated prediction:
  reservoir sizes are not fitted to measured IUPM.

**Track 3 - bnAb coverage.** Models a strain panel where strains carry epitope
classes and antibodies neutralise only if their target is present. Ranks bnAb
combinations by coverage and by escape resilience (whether a covered strain is
held by more than one epitope class). It accepts a real neutralisation matrix
from CSV. Diversity across epitope classes wins, as the field expects.
`resistance_bounds()` adds resistance-aware coverage: given the fraction of
circulating strains resistant to each bnAb (e.g. CAPRISA 012C), it brackets
expected coverage between independent resistance (optimistic) and fully shared
resistance (pessimistic worst case).

**Track 4 - Trial dashboard.** Curates the 2026 HVTN/IAVI/ACTG pipeline into a
queryable table and produces a markdown briefing plus charts. Counts are
representative of the bnAb-induction pipeline, not a complete registry.

## Formal verification (TLA+)

The discrete logic of `src/bnab_coverage.py` is specified in `formal/Coverage.tla`
and model-checked with TLC against concrete panels. Four properties are checked
over *all* antibody combinations:

- **P1** coverage is monotone when antibodies are added
- **P2** resilient coverage is monotone when antibodies are added
- **P3** resilient strains are always covered
- **P4** a strain is resilient iff it is hit by at least two distinct epitope classes

P4 is the identity that justifies the durability metric
(`durability = |Resilient| / |S|`). `tests/test_spec_consistency.py` then bridges
spec and code: across 200 random panels and every combination it checks that the
Python implementation computes exactly the spec's quantities, and re-checks
P1-P4. This differential test already caught one real edge-case bug (the empty
combination crashed), which is now fixed.

TLA+ verifies the combinatorial logic only. The ODE numerics (Track 2) and the
statistical/biological claims are outside what TLC can check and remain
illustrative.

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
  to clinical data and should not be read as predictions.
- Track 1 regions are coarse residue ranges, not precise contact maps.
- Wet-lab validation, animal models and clinical trials are the real bottleneck;
  nothing here substitutes for them.
