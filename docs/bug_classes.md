# Recurring bug classes

Adapted from the fuzzer's `docs/refs/bug-classes.md`, keeping the classes
that bite a data-analysis pipeline and dropping the process/ptrace ones.
Each names a pattern, not an instance: recognise the class before it
reappears in a new file.

Open this when touching: data fetching and caching, alignment and indexing,
statistical tests, multiple testing, plotting that reads a result back,
saved outputs, dispatch tables, error handling, or test oracles.

## Identity of a position

- **Never conflate HxB2 number, alignment index and array index.** They differ
  by 1-based/0-based and by gaps. Any join that mixes them is silently wrong:
  print the mapping for one known site and assert it end-to-end.
- Labels must stay paired with the sequence they came from through every
  filter, sort and dropna. A permuted label vector still gives a plausible AUC.

## Numeric edge cases

- **Never compute variance as `sum_sq/n - mean**2`.** Catastrophic cancellation:
  at large offsets it returns 0 for a real variance. Use two-pass or Welford.
- Ties: ordinal ranks bias Spearman and AUC. Average them everywhere.
- NaN is not a small number: `nanmean` of an all-nan slice is nan with a
  warning, and comparisons with nan are False, so a `> 0.5` count silently
  treats it as a loss. Decide explicitly.
- A p-value at a boundary (0 or 1) usually means an empty tail or a degenerate
  sample, not a very strong result.

## Multiple testing

- Many AUCs, many bandit arms, many columns: an uncorrected p is optimistic by
  construction. BH q-values are the default; report both.
- A pooled test over stratified data is not the stratified test. Condition on
  the stratum (CMH, per-cluster rule) or say the result is pooled.

## Caching and fetching

- `data/` is a cache: check it, use it offline, and fail clearly when it is
  absent. Never let a failed fetch produce an empty dataframe that flows on.
- Cache invalidation must key off the actual dependency, not a proxy.

## State and outputs

- One source of truth per persisted value. Reloading and re-deriving the same
  state doubles it.
- Generated files under `outputs/` tracked in git make a commit ambiguous.
  Regenerate or untrack; do not hand-edit.

## Silent error swallowing

- Never `except Exception: pass`. Log or re-raise. A broad handler around a
  computation turns a real failure into a plausible-looking number.

## Dispatch tables and half-shipped wiring

- Every registered name has a handler and every imported module exists.
  A registry entry whose handler is missing fails only when selected, which
  unit tests do not exercise. Call every entry once in a smoke test.
- New functionality is wired where it is consumed (README, TODO, CLI, track),
  not just defined.

## Testing oracles

- **A test that compares two computed values must derive one side
  independently of the code under test** (hand-computed literal, another
  library, or a reference implementation). Never validate code against itself.
- **Always run the control against itself.** If a comparison uses a reference,
  run the reference twice and assert that control passes first. An oracle that
  cannot fail on identical inputs is not an oracle.
- Seeded RNG, exact assertion. No retry-until-random-hit loops: they test luck
  and fail unreproducibly.
- Regression tests are named `test_regression_<brief_description>` and stay
  after the fix.

## Return-value API changes

- When a widely used function gains a return value, grep every caller,
  production and tests. Unpacking patterns break silently at the call site.

## Mocks

- A new attribute read by shared code must be mirrored in every test mock,
  or the failure surfaces in an unrelated test.
