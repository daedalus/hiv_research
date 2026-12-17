# Road blockers

Living list of things that block progress. Every session: add new blockers,
update status, move resolved ones to the bottom. A blocker is anything that
stops a task from being finished honestly - missing data, inconclusive
evidence, external dependency - not just "hard work left".

## Open

| # | Blocker | Blocks | Unblocked by |
|---|---------|--------|--------------|
| 2 | No real neutralisation matrix in the repo for the antibody panel. `data/` has bNAb-ReP training alignments and labels but no panel of bnAb x strain IC50 used by Track 3. | Feeding the real bnAb panel into Track 3 coverage optimisation. | A real bnAb x strain neutralisation CSV (e.g. CATNAP export) dropped into `data/`; `load_matrix` already accepts one. |
| 3 | Only 2 of 33 bnAbs have experimental IC50 labels (VRC01, VRC34.01); the rest of Track 1d rests on the model-derived feature-importance proxy. | Broad experimental validation of the functional-escape claims. | More public neutralisation datasets with aligned Env sequences and per-strain labels. |
| 4 | TRO.11 cross-strain evidence is coarse: escape aggregated from single-mutant barcodes averaged over selections, only 5 evaluable antibodies, mostly V3-directed. | Strength of the Track 1g cross-strain generalisation claim (0.814). | Averaged per-antibody escape tables like the BF520 `cd4` repo, and antibodies spanning more epitope classes. |
| 5 | Surface exposure comes from one closed prefusion trimer (4NCO). | Vulnerability score for open-state / CD4-induced epitopes; any conformation-specific claim. | SASA from additional Env structures (open state, MPER complexes) or a structural ensemble. |
| 6 | Contact ground truth mixes antibody Fab chains with other co-crystallised partners. | Specificity of Track 1c's contact set as an antibody-epitope reference. | A curated bnAb-only complex list or per-chain annotation, then re-run contacts. |
| 7 | Parallel agent shares the same branch and working tree. Commits land mid-task and a repo-wide `git add -A` once swept another agent's file into a commit (this file already got duplicated rows from a concurrent rewrite). | Clean commits and reliable diffs for every track. | One branch/worktree per agent, or serialise the agents. |
| 8 | Generated outputs (`outputs/*.csv`) are tracked in git, so every run leaves the tree dirty and a "commit" cannot finish cleanly without violating rule 4. Currently `bnab_ranking.csv`, `reservoir_summary.csv` and `reservoir_timeseries.csv` sit clobbered to header-only in the working tree (09:55 run), so a commit would either lose them or need regeneration first. | A clean working tree and unambiguous commit scope. | Untrack `outputs/` and add it to `.gitignore`, or explicitly decide to snapshot the outputs; regenerate the three files with `python -m src.reservoir_model` and `python -m src.bnab_coverage` before any snapshot. |
| 9 | No git remote is configured. | Pushing commits - the AGENTS.md workflow step `git push` cannot run; history is local only. | Add a remote: `git remote add origin <url>`. |
| 10 | The exposure+tolerance score (AUC 0.61) was selected on DMS escape labels, and the ground truths are mutually independent (HYPOTHESES.csv H1-H2). | Claiming the score generalises as a vulnerability model. | An independent ground truth not statistically independent of DMS escape, or reframing the score as DMS-escape-specific. |
| 11 | The stochastic extinction layer is not calibrated: latent reservoir sizes are Poisson draws from an ODE mean, not measured IUPM distributions, and free virus is kept in quasi-steady state. | Turning P(extinct) into a quantitative cure prediction rather than a qualitative discreteness demonstration. | Per-scenario reservoir size distributions from patient data (IUPM/IPDA) and a stochastic model with explicit virion dynamics. |
| 12 | Biopython and tabulate are absent from the current interpreter, so 5 unit tests and the Track 1f/1g report writers fail with `ModuleNotFoundError`/`ImportError` (environment, not code). | Running the full suite and the tracks end to end here. | `pip install -r requirements.txt` inside a venv (the system Python is PEP 668 externally managed). |

## Resolved

| # | Blocker | Resolved by |
|---|---------|-------------|
| 1 | VRC01 residual anti-correlation undecided; no tree or clade labels, coarse within-cluster permutation (HYPOTHESES.csv row 11). | Subtype labels were in the bNAb-ReP FASTA headers all along. CMH within subtype removes 229/253 (VRC01) and 47/48 (VRC34.01) pooled positives, and the residual excess over the subtype null is gone at 90%-identity clades (HYPOTHESES.csv rows 36-37). The AUC anti-correlation survives de-noising, so it is not clade structure - it is the rare-variant mechanism of row 12. |
| - | Track 1d anti-correlation could have been a technical bug (alignment offset, misordered labels, lineage-shared positives). | Ruled out in the hypothesis loop: mapping 1-based and monotonic, labels paired with sequences, positive sets antibody-specific. VRC34 explained by variability matching; VRC01 is rare-variant-driven. Not a code defect. See HYPOTHESES.csv rows 7-12. |
