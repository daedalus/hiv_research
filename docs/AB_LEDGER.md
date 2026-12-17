# A/B ledger

Every paired run's result, one row each. Append-only. This is the run-level
record; scientific hypotheses live in `HYPOTHESES.csv` and their conclusions
elsewhere. A run not in the ledger did not happen.

## Row rules

- One row per arm-vs-base comparison per run. Oldest first; add at the bottom.
- Never edit a past row's numbers. A rerun is a new row whose Result names the
  row it supersedes (`supersedes #N`).
- Record every outcome: win, loss, null, aborted, contaminated.
- Result: W/L(/T), test and p, median delta on the stated metric. Interim
  splits are not results.
- A/A: the control's W/L and p (AGENTS rule 19), or `none` - then the verdict
  cannot be WIN or LOSS. An oracle that cannot fail on identical inputs is
  not an oracle.
- Cluster rule: a WIN or LOSS needs the direction to hold in every target
  cluster, or the split explained per cluster. A pooled mean is not a verdict.
- Source: the doc holding the full write-up; it must exist.
- Verdicts:
  - `WIN` / `LOSS` - significant, outside the A/A spread.
  - `NULL-BOUNDED` - null with a stated power bound.
  - `NULL` - inside the A/A spread or not significant.
  - `LEAN+` / `LEAN-` - not significant, point estimate one way; rerun owed.
  - `EXPLORATORY` - no threshold frozen beforehand; cannot adopt.
  - `VOID` - the run was invalid (contaminated, crashed, wrong data).

Checks: `tests/test_ab_ledger.py`.

| # | date | arms | design | result | A/A | verdict | source |
|---|------|------|--------|--------|-----|---------|--------|
