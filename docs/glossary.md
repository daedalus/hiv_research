# Glossary

Shared vocabulary for this repository. Where a term has a project-specific
meaning (a metric, a label convention, a file's status word), that meaning is
stated; otherwise the entry is the standard HIV-research or statistics sense in
which the code uses it. Terms are grouped by domain and alphabetical within a
group.

No entry here is a clinical claim.

---

## HIV biology and immunology

| Term | Meaning |
|---|---|
| **ADCC** | Antibody-dependent cellular cytotoxicity: antibody-coated infected cells are killed by effector cells. In Track 2 it is the "antibody killing" intervention knob (`ab_kill`). |
| **ART** | Antiretroviral therapy. Suppresses replication but does not eliminate the latent reservoir. |
| **ATI** | Analytical treatment interruption: ART is paused under monitoring to measure time to viral rebound. Track 2's final phase. |
| **bNAb** | Broadly neutralising antibody: an antibody that neutralises many HIV-1 strains, usually by targeting a conserved epitope. |
| **bNAb-ReP** | Public repository (RedaRawi et al.) of aligned Env sequences, neutralisation labels and per-bnAb feature importance, cloned into `data/`. Label **1 means sensitive**, not resistant; the code filters direction explicitly. |
| **CATNAP** | LANL's neutralisation database (bnAb x strain IC50 tables), fetched by `tools/fetch_catnap.py`. Track 3's real matrix is 927 bnAbs x 2354 strains. |
| **CD4bs** | CD4-binding site of gp120; one of Track 3's epitope classes. |
| **clade / subtype** | Phylogenetic grouping of HIV-1 (A, B, C, ...). The code often uses sequence-identity clusters as a clade proxy because NCBI headers carry no subtype. |
| **DMS** | Deep mutational scanning: an experimental library of Env mutants scored for entry and for antibody escape, giving per-position functional effects. Track 1e-1g use BF520 and TRO.11 DMS data. |
| **Env** | HIV envelope glycoprotein, the only target of neutralising antibodies. Translated as gp160, cleaved into gp120 (surface) and gp41 (transmembrane). |
| **epitope / epitope class** | The antibody's binding site / its coarse category (CD4bs, V2 apex, V3 glycan, MPER, gp120-gp41 interface). |
| **escape** | Loss of neutralisation by mutation. An "escape position" is a residue whose variation is associated with resistance. Escape is a property of a bnAb-strain pair, not of a position alone. |
| **Fab** | Antigen-binding fragment of an antibody. Env-Fab complexes in the PDB provide the crystal-contact ground truth (Track 1c, 1e). |
| **fusion peptide** | Hydrophobic gp41 region that inserts into the target-cell membrane; an Env vulnerability site and VRC34.01's epitope. |
| **glycan shield / glycan hole** | The carbohydrate layer that hides Env protein surfaces, and the gaps in it that bnAbs exploit. |
| **gp120 / gp41 / gp160** | Env's surface subunit, transmembrane subunit, and uncleaved precursor. |
| **HIVoligoDB** | Curated SQLite catalogue of HIV-1/HIV-2 primers and probes with MSA conservation scores (Carneiro et al., Database 2017), fetched by `tools/fetch_hivoligodb.py`. Its window table is in alignment coordinates, not HXB2 reference positions. |
| **HxB2** | Reference HIV-1 clone whose numbering defines Env positions. All position indices in reports are 1-based HxB2 unless stated otherwise. |
| **IC50** | Half-maximal inhibitory concentration. Lower is more potent; the neutralisation cutoff here is `THRESHOLD = 10 ug/mL`. A missing IC50 stays NaN and is never read as resistance. |
| **immunogen** | The antigen a vaccine delivers to steer a B-cell response. |
| **latent reservoir** | Long-lived CD4 T cells carrying transcriptionally silent integrated provirus. The barrier to cure. |
| **LRA** | Latency-reversing agent: a drug that forces proviral expression (HDAC inhibitors, BET inhibitors, PKC agonists). The `lra` knob in Track 2. |
| **MPER** | Membrane-proximal external region of gp41; a conserved vulnerability site and a Track 3 epitope class. |
| **neutralisation** | Loss of viral infectivity by antibody binding. In the panel model a bnAb neutralises a strain only if its target epitope class is present. |
| **panel** | A set of strains (Track 3) or antibodies used together. The synthetic panel is illustrative; the CATNAP matrix is real but cumulative. |
| **PrEP** | Pre-exposure prophylaxis. Context for how high the bar for a vaccine now is; not modelled here. |
| **provirus** | Viral DNA integrated into a host cell's genome. |
| **qVOA** | Quantitative viral outgrowth assay: the classical, activation-based measure of the infectious reservoir. |
| **SOSIP** | Soluble, cleavable, prefusion-stabilised Env trimer. 4NCO, a BG505 SOSIP, supplies the exposures used throughout Track 1. |
| **solvent accessibility (SASA / relative SASA)** | Per-residue solvent-accessible surface area, and its normalisation to the maximum for that residue type. Used as the exposure feature. |
| **strain** | A viral isolate. Strains are not independent samples: they carry subtype structure, which is why Track 1d stratifies by it. |
| **stretch** | Track 1b: shortlisted positions merged when at most `STRETCH_GAP` (3) apart, transitively, and ranked by mean score. `formal/EnvRobust.tla` models the partition (I5-I9). |
| **V1/V2, V2 apex, V3 glycan** | Hypervariable Env loops and the two epitope classes centred on them. |
| **well-populated cluster** | A sequence cluster with at least `MIN_CLUSTER` (8) members. Only these constrain Track 1b robustness: a smaller cluster is not enough evidence to fail a position. |

## Cure strategies (Track 2)

| Term | Meaning |
|---|---|
| **shock and kill** | Reactivate latent provirus with an LRA, then kill the expressing cell. |
| **block and lock** | Permanently silence the provirus so it never reactivates (`lock`). |
| **CRISPR excision** | Cut the provirus out of the host genome (`edit`); acts per cell, so it survives at body scale. |
| **antibody (ADCC) killing** | Kill productively infected cells with antibody; in Track 2 calibrated illustratively to mogamulizumab in HAM/TSP. |

## Statistics, modelling and machine learning

| Term | Meaning |
|---|---|
| **AUC (rank AUC)** | P(a positive scores higher than a negative), ties counted half. 0.5 is chance; below 0.5 means anti-predictive, not "weakly positive". |
| **base rate** | Prevalence of positives in the evaluated universe; precision is only interpretable against it. |
| **Benjamini-Hochberg (BH)** | Step-up procedure controlling the false discovery rate; its adjusted value is the **q-value**. |
| **Burnside orbit count** | Number of objects up to a symmetry group: here k-bnAb cocktails up to interchange of bnAbs with identical profiles, the coefficient of x^k in prod_c (1 + x + ... + x^{n_c}). | Resampling with replacement to get an interval for a statistic (e.g. AUC). Seeded, so intervals are reproducible. |
| **CMH (Cochran-Mantel-Haenszel)** | Association test stratified by a nuisance variable; here stratifies by subtype so clade discrimination cannot masquerade as escape. |
| **confidence interval** | An interval estimate. The repo reports bootstrap, Wilson, and Woolf (odds-ratio) intervals, always labelled by method. |
| **covering array** | Multi-level design where every t-tuple of columns sees every level combination at least once; exercises all t-way parameter interactions with far fewer runs than the full grid. Greedy gives an upper bound, not a minimal array. | Held-out scoring. Leave-one-antibody-out is the unit here; nested CV tunes on inner folds and scores on outer folds so the score is not selected on the labels it is judged by. |
| **ensemble (parameter-distribution ensemble)** | Many parameter draws from literature-derived priors, with every scenario run on the *same* draw so comparisons are paired. |
| **extinction probability** | P(reservoir reaches zero) in the stochastic model. A per-mL property unless explicitly scaled to body size. For the linearised process it is exact: q_L(t)^L q_I(t)^I q_V(t)^V with q from a 3-D backward ODE (`src/reservoir_model.extinction_q`), and at long horizons only the L-loss rate matters. |
| **excess union coverage (e)** | Track 3b: observed union coverage of a bnAb pair minus the union expected if the two were independent given their breadths, `1-(1-b_i)(1-b_j)`. Negative = redundant, positive = complementary. |
| **strain-difficulty-stratified excess** | Track 3b: the pair excess averaged within strata of strains binned by overall neutralization difficulty (failure fraction across measured bnAbs), weighted by strain count. Removes the redundancy any two bnAbs share just because the same strains are hard to neutralize; what remains is class-specific shared escape. |
| **Fisher exact test** | Exact test of association in a 2x2 table; Track 1d's per-column escape test. |
| **held-out strains / held-out bnAbs** | Out-of-sample splits by the unit named. Held-out strains still share bnAbs, held-out bnAbs still share strains; neither is independent measurement replication. |
| **jackknife** | Leave-one-unit-out spread (here one bnAb) used as a standard error. It reflects the unit it deletes, not clonal structure it keeps. |
| **leakage** | Information from a held-out fold reaching training or selection. `formal/NestedCV.tla` proves an antibody's nested-CV penalty depends only on the other antibodies (I4), and a unit test rewrites the held-out labels to confirm the code obeys it. |
| **stratified rank** | Percentile of a value within its exposure stratum (a quantile bin), so positions are compared only with similar exposure; a singleton stratum scores 1/2. `formal/StratifiedRank.tla` checks within-stratum monotonicity and stratum isolation. |
| **maximum bipartite matching** | The largest injective assignment of expected to called fusion pairs under a compatibility relation; `match_pairs` computes it with Kuhn's augmenting paths and `formal/FusionMatch.tla` checks the matching semantics, the tp/fp/fn accounting and Berge's equivalence (maximum iff no augmenting path). |
| **matched contrast** | Same-class minus different-class pair statistic after nearest-neighbour matching on both bnAb breadths within a caliper. |
| **FDR / q-value** | Expected fraction of false discoveries among rejections; BH's output. |
| **Gillespie SSA** | Exact stochastic simulation of chemical kinetics, with integer molecule counts and no mean-field approximation. |
| **Goulden-Jackson cluster method** | Generating-function method for exact motif statistics with overlaps (words avoiding a set of bad words). The code evaluates the same quantity by the equivalent Aho-Corasick transfer matrix. |
| **Halton sequence / quasi-Monte Carlo** | Deterministic low-discrepancy points from radical inverses in pairwise-coprime bases (the first primes); replaces random Monte Carlo sampling of a parameter box. QMC error is reported as measured, never from the Koksma-Hlawka bound alone. |
| **hitting set / minimal transversal** | A set meeting every edge of a hypergraph, minimal when no subset does. Track 3's cocktails covering all strains are exactly the hitting sets of the strain -> sensitive-bnAb hypergraph. |
| **pivotal strain** | Track 3: a strain whose removal alone lowers the minimum covering-cocktail size, so the cover number is set by a few viruses rather than by the panel as a whole. |
| **hypergeometric test** | Null distribution of an overlap between two fixed-size sets; used for contact enrichment and for ground-truth independence. |
| **inclusion-exclusion (IE)** | P(union) from intersections: sum over non-empty subsets with alternating signs. `exact_coverage` groups subsets by profile class, so the sum has prod(n_c + 1) - 1 terms instead of 2^k - 1. |
| **NTT (number-theoretic transform)** | FFT over a finite field (here mod 998244353, primitive root 3): exact integer convolution with no float rounding. Unwired until a float-rounding failure justifies it. |
| **lognormal prior** | Right-skewed positive prior for rate constants; each parameter's source is cited in the reservoir module. |
| **ODE** | Ordinary differential equation model: deterministic, mean-field. Track 2's four compartments `T, L, I, V`. |
| **odds ratio (OR)** | Enrichment of positives among hits vs non-hits, with interval. |
| **p-value** | Tail probability under the null. Reported exactly, never as "significant" alone. Min-p over variants is itself a selection and is corrected for. |
| **permutation test** | Null built by relabelling or shuffling, recomputing the statistic each time; the +1 correction is used. |
| **PIS / 3'PIS / PPI** | HIVoligoDB conservation metrics: percentage of identical alignment columns in the oligo window, the same over the last 5 nt at the 3' end (critical for polymerase extension), and mean pairwise identity. Their mean is the HIV score. |
| **Plackett-Burman design** | Two-level screening design that estimates main effects in few runs; used to rank reservoir parameters, not to optimise them. |
| **power** | Probability of rejecting under an assumed effect and consistency rate; the ceiling at small n (e.g. 7 antibodies) is reported honestly. |
| **resistance bounds** | Track 3: coverage when strains may resist the bnAbs. Per strain only neutralisers can fail, so with marginals f the Frechet bounds on P(all fail) give sharp endpoints (min f and max(0, sum f - |H| + 1)); the strain-weighted mean is reported, zero resistance reproduces `evaluate_combo` coverage, and `formal/Coverage.tla` P5-P7 checks the bracket arithmetic. |
| **step-up (BH threshold)** | The largest rank i with p_(i) < i*alpha/m; BH rejects every variant at or below it. `formal/EscapeSelection.tla` proves it equivalent to the monotone q-value rule (a non-monotone q violates it). |
| **R0** | Basic reproduction number of the virus in the reservoir model. |
| **RMSE / MAE** | Root-mean-square and mean absolute error of a coverage prediction. |
| **sensitivity sweep** | Re-run the whole comparison with one parameter scaled (0.25x/4x) and rank-correlate against baseline. |
| **stable hash** | Deterministic polynomial hash over the Mersenne prime 2^61-1 with the concatenation identity hash(x + y) = hash(x) * B^len(y) + hash(y); for cache keys and k-mer dedup, not cryptography. |
| **split-half reliability** | Repeat a measurement on two random halves and rank-correlate the repeats; a stability check, not a p-value. |
| **subtype-balanced conservation** | Conservation estimate giving each subtype total weight 1 instead of one weight per sequence, compared with the uniform estimate under a label-shuffled null. |
| **sign test** | Exact binomial test on how many antibodies beat chance; a null with n=7 is a bounded null. |
| **Spearman rank correlation** | Monotone association between two rankings; used for ranking stability. |
| **Wilcoxon signed-rank** | Paired nonparametric test; here nested score vs exposure alone. |
| **Wilson interval** | Score interval for a binomial proportion; used where a count is 0 or n. |

## Formal methods and software verification

| Term | Meaning |
|---|---|
| **TLA+** | Specification language for state machines and temporal properties (`formal/Coverage.tla`, `formal/EscapeSelection.tla`, `formal/EnvRobust.tla`, `formal/Syscalls.tla`). |
| **TLC** | Explicit-state model checker for TLA+, pinned by `formal/run_tlc.sh` (`TLA_VERSION`). |
| **invariant / property** | A predicate required in every reachable state. The coverage spec checks P1-P4 over *all* antibody combinations. |
| **P1-P4** | P1 coverage monotone in antibodies; P2 resilient coverage monotone; P3 resilient => covered; P4 resilient iff hit by >=2 distinct epitope classes. P4 justifies `durability = |Resilient| / |S|`. |
| **P5-P7** | Resistance-bounds invariants: P5 the pessimistic/optimistic assumptions bracket the resistance-free coverage; P6 zero resistance reproduces it exactly; P7 more resistance never increases coverage. Checked by TLC on `CoveragePanel3` and re-checked in Python. |
| **AG EF** | CTL path formula: from every reachable state ("AG"), some path ("EF") reaches a goal. `formal/tla_recover.py` checks it on a TLC state dump. |
| **wedge** | A reachable state with no remaining path to a goal; the failure a bounded run hides. The tool prints the shortest trace. |
| **panel (TLA+ panel)** | A concrete small instance (`CoveragePanel*.tla/.cfg`) that TLC can exhaustively check. |
| **coverage report** | `tools/tla_extract.py --coverage`: which `src/` tracks have a TLA+ model, derived from the module names in the `formal/*.tla` comment headers. File granularity; a `*` marks an unmodeled track that handles threads, processes, signals or shm. |
| **differential test** | Cross-check two implementations of the same semantics against each other over random inputs (`tests/test_spec_consistency.py`: Python vs. the TLA+ operators transcribed by hand). |
| **regression test** | A test named `test_regression_<description>` pinned to a bug that was actually fixed. |

## Public data resources

| Term | Meaning |
|---|---|
| **LANL HIV Databases** | Los Alamos HIV sequence, immunology, neutralization (CATNAP) and vaccine-trial databases; the sequence archive is the reference for subtype and CRF nomenclature. |
| **HIVdb** | Stanford HIV Drug Resistance Database: curated genotype-treatment, genotype-phenotype and in-vitro selection data plus interpretation algorithms. `tools/fetch_hivdb.py` caches the genotype-phenotype TSVs under `data/hivdb/`. |
| **UNAIDS AIDSinfo** | UNAIDS portal for global HIV estimates, databooks and country indicators; `tools/fetch_unaids.py` caches the newest zip per dataset under `data/unaids/`. |
| **PHIA** | Population-based HIV Impact Assessment: nationally representative household surveys measuring HIV prevalence, incidence, viral load suppression, ARV detection and transmitted resistance. |
| **PEPFAR / MER / DATIM** | US global AIDS programme and its Monitoring, Evaluation and Reporting indicators, collected in the DATIM DHIS2 system; Panorama Spotlight publishes a public subset. |
| **TESSy** | The European Surveillance System at ECDC, holding HIV/AIDS case data reported by European countries; the annual ECDC/WHO-Europe reports are public. |
| **AACT** | Aggregate Analysis of ClinicalTrials.gov: the entire registry as a daily relational database for trial-landscape queries. |

## Project vocabulary, labels and files

| Term | Meaning |
|---|---|
| **Track** | One numbered research module (`Track 1` conservation, `1b-1g` its validations and models, `2` reservoir, `3` bnAb coverage, `4` trials, `5` HIV-host fusion). |
| **shortlist** | Env positions that are cross-cluster conserved *and* antibody-accessible; the heuristic whose validation is the subject of Tracks 1c-1g. |
| **fair universe** | The positions on which a comparison is fair: both exposure and conservation are defined (and, for contact tests, the position is resolved in the structure). Every set is restricted to it before scoring. |
| **pooled_fisher** | Track 1d call: Fisher + BH over all strains, ignoring subtype. |
| **cmh_subtype** | Track 1d call: CMH within subtype, with the columnwise min-p procedure. |
| **cmh_subtype_global** | Same as `cmh_subtype`, but corrected over the whole residue-level family, because the min p over a column's variants is itself a selection. |
| **de-noised set** | The positives that survive within-subtype testing. It is not necessarily a subset of the pooled set (the two families differ). |
| **honest negative** | A validation that failed, kept and documented with its numbers rather than tuned away. |
| **coverage** | Track 3: fraction of strains neutralised by at least one bnAb in a combination. |
| **escape resilience** | Among covered strains, the fraction where losing one epitope class would not leave the strain uncovered. |
| **durability score** | `coverage * escape_resilience`. |
| **resistance-aware coverage** | Coverage bracketed by the sharp Frechet bounds over all joint resistance distributions with the given per-bnAb marginals: worst case `1 - min f` (nested resistance), best case `1 - max(0, sum f - |H| + 1)`. The independence value `1 - prod f` is a model estimate inside the bracket, not an endpoint. |
| **hybrid predictor** | Triple-coverage correction that uses pair-specific overlap where a pair was measured and falls back to class means otherwise; the fallback is 3/3 pairs for held-out bnAbs. |
| **external release validation** | Re-running a fitted model on a later CATNAP snapshot and scoring only pairs absent from the fit. The database is cumulative, so this is not independent measurement replication. |
| **status vocabulary** | In `docs/RESULTS.md` / `HYPOTHESES.csv`: **proved** (a controlled test held), **negative** (tested, claim failed), **undecided / need more info** (evidence cannot separate readings), **illustrative** (model-dependent, not a measurement). |
| **stage vocabulary** | **exploratory** (test chosen after earlier results), **confirmatory** (fixed before seeing the data), **replicated** (reproduced on independent data). Currently every experimental row is exploratory. |
| **HYPOTHESES.csv** | The hypothesis ledger: one row per test with conclusion, notes, `kind` (experiment/literature) and `stage`; counts in README/RESULTS/UNCERTAINTY are enforced by a test. |
| **AB_LEDGER.md** | Append-only run-level A/B verdicts for changes. |
| **ROAD_BLOCKERS.md** | Living list of blockers (missing data, inconclusive evidence, external dependencies) with what would unblock each. |
| **0-based vs 1-based** | Structure contacts and array indices are 0-based; HxB2 positions are 1-based. Mixing them caused a real off-by-one bug, now covered by a regression test. |
| **outputs/** | Generated CSVs and figures only; gitignored. `data/` holds downloaded datasets, also gitignored. |
