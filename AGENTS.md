# AGENTS.md — hiv_research

Computational research toolkit on HIV vaccines and cure: Env conserved-site
analysis and its validations (Track 1/1b-1e), a latent-reservoir ODE model of
cure strategies (Track 2), bnAb combination coverage (Track 3, with a TLA+
spec), and the 2026 trial pipeline (Track 4). Runs on real public data where
data can be fetched, on explicitly-labelled illustrative models where it
cannot. No result here is a clinical claim.

This repo turns numbers into biological conclusions: a silent bug in an
alignment, an AUC, or a coverage metric is a wrong claim, not just a wrong
number.

## References (read on demand)

| File | Open when |
|------|-----------|
| `README.md` | Changing what a track does, its claims, or the honest limitations. |
| `docs/research_brief.md` | Grounding a new analysis in the literature. |
| `TODO.md` | Picking up, closing, or reprioritising work. |
| `ROAD_BLOCKERS.md` | Before starting queued work, or when a task stalls on missing data or inconclusive evidence. |
| `formal/Coverage.tla` + `formal/run_tlc.sh` | Touching the bnAb coverage/durability logic or its invariants P1-P4. |
| `docs/*_facts.md` | Needing sourced background facts on a virus or topic (facts section, then labelled cross-reference and hypotheses). |

## Hard Rules

### Scope and conventions

0. Always make surgical changes. Don't touch code unrelated to the change, including comments. Minimise changed lines.
1. **Always follow existing conventions.** Before adding anything, find the closest existing example and match it: module layout, `main()` shape, docstring with Usage/Outputs, output naming (`outputs/<track>_*.csv|png`), error handling. Concretely:
   - Each track is one module in `src/`, named after the track, with a module docstring stating the question, the model, Usage and Outputs.
   - Generated artifacts go to `outputs/` only; never into the source tree.
   - Fetched datasets live under `data/` in gitignored locations (`.gitignore` already encodes them); cache, check for the cache, and fail clearly when offline.
   - If a convention appears wrong, fix it in one place for everything rather than working around it locally, and say so.
2. Never bypass the pre-commit hooks (`--no-verify`). Fix the warnings, then recommit.
3. Always fix impactguard breaking changes.
4. Never commit downloaded data, binaries, or generated output: `data/` fetches (bNAb-ReP, DMS repos, PDB complexes), `formal/tla2tools.jar`, TLC state traces, `outputs/` figures. Write artifacts outside the repo or into gitignored paths.
5. Before deleting code, find where it should be wired first; if not found, clean up. Stay strictly within the scope of the removal.
6. Do not nuke the repo.
7. Always make sure new functionality is wired up where needed: README structure and claims, TODO.md, tests, and the TLA+ spec if the logic is discrete.

### Scientific honesty

8. Never report a result stronger than the evidence: AUCs, precisions, p-values and coverage exactly as computed. Directly below chance is a negative, not "weakly positive".
9. Negative results are kept and documented (README, TODO.md). Never retune until the number turns positive, never drop a failed validation silently. Two readings of an anti-correlation may coexist ("not an epitope" vs "escape-constrained") - state them as undecided until data separates them.
10. Illustrative models stay labelled illustrative: reservoir parameters are literature orders of magnitude, not patient fits; bnAb panels are representative, not a registry. No clinical claims.
11. README claims must match what the code actually computes and what `outputs/` actually contains. If a claim stops being true, fix the claim in the same change.

### Testing

12. Bug fix: write the test first, watch it fail, then fix and watch it pass.
13. New feature: test first (TDD), same loop.
14. Every new feature gets one falsification test and one adversarial test. Think of edge cases: empty input, length 1, all equal, NaN, ties, unhashable elements, the empty antibody combination (it already caught one real bug).
15. Every fixed bug gets a regression test named `test_regression_<brief_description>`.
16. No retry-until-random-hit loops (`for _ in range(N): if cond: break`). Seed the RNG (`random.Random(seed)`), assert the exact output, and derive expected values independently rather than echoing literals.
17. No hardcoded counts in tests (strains, antibodies, positions, AUCs). Use `>=` for minimum bounds; they change whenever a panel or dataset grows.
18. Equivalence assertions derive one side independently of the code under test. `tests/test_spec_consistency.py` transcribes the TLA+ operators by hand - keep it a transcription, never call the implementation to build the expectation.
19. **Always run the control against itself; it's what exposes a broken oracle.** When a test compares against a reference, also compare the reference with a second run of itself and assert that control passes first. An oracle that cannot fail on identical inputs is not an oracle. (Statistical sibling: treating one sample's counts as fixed frequencies halves the variance and doubles chi2.)
20. Every test cleans up after itself (temp files, env vars, caches).
21. `try: ... except: pass` is forbidden. Log or re-raise.
22. Doc-only changes (`*.md`, comments, docstrings) run no tests.

### Formal models

23. **Formal models follow the code.** Any change to the coverage/resilience/durability logic in `src/bnab_coverage.py` updates `formal/Coverage.tla` and its panels, then: `formal/run_tlc.sh` passes every invariant (P1-P4) and `tests/test_spec_consistency.py` is green. Turn any counterexample into a `test_regression_<brief_description>` test. Pure helpers and doc-only changes are exempt; say "exempt: pure function" in the commit message rather than skipping silently.
24. Every time a bug is fixed, ask why the TLA+ models did not find it before, and close that gap in the model.

### Performance

25. Always look for an O(n) version of any O(n²) algorithm being implemented.
26. **Never slower.** Ship a behaviour-preserving speedup only if it is never slower at any realistic input size (interleaved min-of-N; a loss within noise is not slower - re-measure). Gains > 7.5% are meaningful; smaller never-slower gains still ship. Measure before and after; record the numbers.
27. Check that new features and fixes add no speed regression.
28. **Push ifs up, fors down.** Decide modes once and bind the result; hand functions the whole batch (numpy vectorisation) instead of looping per item; hoist loop invariants.
29. Keep memory bounded. The NCBI/PDB caches are large: don't load everything a pass does not need.
30. After a function is correct, try to vectorise it with numpy and keep the faster version.
31. Run `lizard --CCN=15` on changed modules and fix new warnings.

### Code style

32. No magic numbers or strings: extract recurring or meaningful values (IC50 thresholds, cutoffs, seeds, prevalences, epitope classes) into constants or enums. Keep self-explanatory one-offs inline.
33. Reduce indentation. Avoid the arrow anti-pattern; use early return and `continue`.
34. Keep function names short, under 30 characters.
35. Use enums instead of booleans for function parameters.
36. Let the reader breathe: empty lines between logical blocks.
37. Add a short, to-the-point comment per block explaining *what* it does and *why*, with an example when possible.
38. A big class with many members is preferable to a big procedure.
39. Program to levels of abstraction: low-level mechanics in a dedicated layer; expose domain-level APIs (a `Panel`, a combo score) rather than raw arrays everywhere.
40. For random, use a seeded `random.Random(seed)` / `np.random.default_rng(seed)`; never the module-level `random`.
41. Verify claims against code: before acting on behaviour, type or API shape, read the source - don't infer from names.
42. Prefer DP over recursion.
43. Hoist `len(data)` out of scan loops (`n = len(data); while i < n`).

### Process and communication

44. Always create TODOs. `TODO.md` is the living task list: update it every session.
45. Commit and push after tests pass; don't rerun tests after pushing.
46. When told to commit, commit and push. No questions.
47. Use subagents for multi-file exploration or long tasks.
48. Plans include code sketches and a section on wiring the feature in.
49. When planning, test small pieces: copy the function and test it in isolation.
50. Human-facing text (comments, commit messages, replies): as few words as possible. No superlatives or praise - give the cold hard truth.
51. Keep docs brief, current and succinct; update `README.md` for anything user-visible.
52. **Evidence over assumptions. Verification over confidence.**
53. Run the affected tests while iterating; the suite is small, so run `pytest -q` before committing.
54. Always maintain `ROAD_BLOCKERS.md`: record every blocker (missing data, inconclusive evidence, external dependency) with what it blocks and what would unblock it; update it every session and move resolved items to the resolved list.
55. Always create TODOs. Commit and push after tests pass; don't re-run tests after pushing. Do not add already completed items to TODOs only pending, we dont want a false sense of accomplishment, and update TODOs on completion.
56. When claming a breakthrough always make sure to measure significance, uncertainity and exhaustively challenge the claim itself first.
57. Notify `ntfy.sh/hiv_research_breakthrough` (`curl -d "<message>" https://ntfy.sh/hiv_research_breakthrough`) when a breakthrough claim is established - a proved claim with significance and uncertainty measured. Do not notify for routine commits or provisional results.
58. Every time we need to fetch data, make a fetcher script and keep it under tools/.
59. Record every hypothesis outcome in `HYPOTHESES.csv` (`kind` experiment|literature, `stage`) and keep the counts in `README.md`, `docs/RESULTS.md` and `docs/UNCERTAINTY.md` in sync - `tests/test_hypotheses_ledger.py` enforces it. Tool analyses get tests too (`tests/test_lentiviral_tools.py` pattern): import the script by adding `tools/` to `sys.path`, test the pure functions on hand-derived toy inputs, and name a regression test `test_regression_<brief_description>` for every fixed bug.

## Research soundness

* Software correctness: Does the implementation calculate what it claims?
* Scientific validity: Do the calculations support the biological conclusions?
* Research significance: Does the work produce genuinely useful new knowledge?


## Workflow: finish a task

1. Create a TODO tracking the work.
2. Make surgical changes; every fixed bug ships with a regression test.
3. `pytest -q` - must be green.
4. If coverage/durability logic changed: `formal/run_tlc.sh`.
5. Update docs: `README.md` claims if user-visible, `TODO.md` always.
6. `git commit` - fix hook warnings, recommit, never `--no-verify`. Then `git push`.

## Workflow: add or extend a track

1. Read the track's README section and `docs/research_brief.md`; state the question.
2. Fetch real data into `data/` (gitignored), cached; fail clearly when offline.
3. Write `src/<track>.py` with a docstring stating the model, Usage and Outputs; keep `main()` thin over testable functions.
4. Write outputs to `outputs/` only.
5. If the logic is discrete or stateful, add/extend the TLA+ spec, a concrete panel, and the differential test.
6. Add network-free unit tests plus edge cases; update `README.md` (what it does and its honest limitations) and `TODO.md`.

## Commands

| Command | Description |
|---------|-------------|
| `pip install numpy scipy pandas matplotlib biopython tabulate pytest` | Dependencies |
| `python -m pytest -q` | Test suite (network-free; plain `pytest` does not put the repo on `sys.path`) |
| `formal/run_tlc.sh` | Model-check `CoveragePanel*.tla` with TLC (downloads `tla2tools.jar` if missing; needs java) |
| `python -m src.env_conservation --n 120` | Track 1 (needs NCBI once) |
| `python -m src.env_vulnerability --n 150` | Track 1b |
| `python -m src.validate_epitopes --n-structures 16` | Track 1c |
| `python -m src.escape_validation --top-n 20` | Track 1d |
| `python -m src.dms_validation` | Track 1e |
| `python -m src.reservoir_model` | Track 2 |
| `python -m src.bnab_coverage` | Track 3 |
| `python -m src.trial_pipeline` | Track 4 |
| `python3 tools/fetch_vmv_sequences.py` | Visna-maedi sequences from NCBI (cached in `data/vmv/`) |
| `python3 tools/fetch_hiv_env_sequences.py` | HIV-1 Env nucleotide set (cached in `data/hiv_env_nt/`) |
| `python3 tools/compare_vmv_hiv.py` | VMV vs HIV-1 protein homology and 20-mer sharing |
| `python3 tools/vmv_glycan_constraint.py` | Sequon co-preservation, VMV vs HIV-1 |
| `python3 tools/lentiviral_glycan_dnds.py` | Codon-level dN/dS and site-level selection at glycan sequons |
| `lizard --CCN=15 -w src/` | Cyclomatic complexity violations |

## Layout

```
src/            one module per track (env_conservation, env_vulnerability,
                validate_epitopes, escape_validation, dms_validation,
                reservoir_model, bnab_coverage, trial_pipeline)
tests/          test_units.py (fast, network-free), test_spec_consistency.py
                (differential test: Python vs. TLA+ spec semantics)
formal/         Coverage.tla (spec), CoveragePanel*.tla/.cfg (concrete panels),
                run_tlc.sh (downloads TLC if needed and model-checks),
                tla2tools.jar + states/ (gitignored, fetched/generated)
data/           cached public data: Env FASTAs, HxB2 reference, trials CSV,
                PDB complexes, bNAb-ReP, DMS repos, VMV/HIV Env nucleotide
                caches (fetches are gitignored)
docs/           research_brief.md (literature synthesis, state of the field),
                <topic>_facts.md (sourced facts), RESULTS/UNCERTAINTY/PRIOR_WORK
outputs/        generated CSVs, figures, dashboards (gitignored, never committed)
```
