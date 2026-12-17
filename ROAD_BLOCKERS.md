# Road blockers

Living list of things that block progress. Every session: add new blockers,
update status, move resolved ones to the bottom. A blocker is anything that
stops a task from being finished honestly - missing data, inconclusive
evidence, external dependency - not just "hard work left".

## Open

| # | Blocker | Blocks | Unblocked by |
|---|---------|--------|--------------|
| 1 | No phylogenetic tree or clade labels for the bNAb-ReP strain panels. Average-linkage clustering at 0.7 identity collapses 624/640 VRC01 sequences into one cluster, so within-clade permutation cannot separate clade confounding from true escape signal. | Track 1d de-noising (phylogeny-aware escape calling); VRC01 residual anti-correlation stays undecided (HYPOTHESES.csv row 11). | A tree (e.g. FastTree/IQ-TREE on the alignment) or subtype metadata for the panel; then permute within tree clades or fit a phylogenetic mixed model. |
| 2 | No real neutralisation matrix in the repo for the antibody panel. `data/` has bNAb-ReP training alignments and labels but no panel of bnAb x strain IC50 used by Track 3. | Feeding the real bnAb panel into Track 3 coverage optimisation. | A real bnAb x strain neutralisation CSV (e.g. CATNAP export) dropped into `data/`; `load_matrix` already accepts one. |
| 3 | No git remote configured. | Pushing commits - the AGENTS.md workflow step `git push` cannot run; history is local only. | Add a remote: `git remote add origin <url>`. |
| 4 | TRO.11 cross-strain evidence is coarse: escape aggregated from single-mutant barcodes averaged over selections, only 5 evaluable antibodies, mostly V3-directed. | Strength of the Track 1g cross-strain generalisation claim (0.814). | Averaged per-antibody escape tables like the BF520 `cd4` repo, and antibodies spanning more epitope classes. |
| 5 | Surface exposure comes from one closed prefusion trimer (4NCO). | Vulnerability score for open-state / CD4-induced epitopes; any conformation-specific claim. | SASA from additional Env structures (open state, MPER complexes) or a structural ensemble. |
| 6 | Contact ground truth mixes antibody Fab chains with other co-crystallised partners. | Specificity of Track 1c's contact set as an antibody-epitope reference. | A curated bnAb-only complex list or per-chain annotation, then re-run contacts. |
| 3 | Parallel agent shares the same branch and working tree. Commits land mid-task and a repo-wide `git add -A` once swept another agent's file into a commit. | Clean commits and reliable diffs for every track. | One branch/worktree per agent, or serialise the agents. |
| 4 | Generated outputs (`outputs/*.csv`) are tracked in git, so every run leaves the tree dirty and a "commit" cannot finish cleanly without violating rule 4. | A clean working tree and unambiguous commit scope. | Untrack `outputs/` and add it to `.gitignore`, or explicitly decide to snapshot the outputs. |
| 5 | No git remote is configured. | Pushing committed work (rules 45/46). | `git remote add origin <url>`. |
| 6 | The exposure+tolerance score (AUC 0.61) was selected on DMS escape labels, and the ground truths are mutually independent (HYPOTHESES.csv H1-H2). | Claiming the score generalises as a vulnerability model. | An independent ground truth not statistically independent of DMS escape, or reframing the score as DMS-escape-specific.

## Resolved

| # | Blocker | Resolved by |
|---|---------|-------------|
| - | Track 1d anti-correlation could have been a technical bug (alignment offset, misordered labels, lineage-shared positives). | Ruled out in the hypothesis loop: mapping 1-based and monotonic, labels paired with sequences, positive sets antibody-specific. VRC34 explained by variability matching; VRC01 is rare-variant-driven. Not a code defect. See HYPOTHESES.csv rows 7-12. |
