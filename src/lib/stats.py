"""Rank-based metrics, exact paired tests, power bounds, multiple testing."""
from __future__ import annotations

import math
from fractions import Fraction

import numpy as np
from scipy.stats import rankdata

# Above this many signed ranks the exact subset-sum null is replaced by the
# normal approximation; 2^20 subsets is still cheap, 2^30 is not.
EXACT_MAX_N = 20

# Dirichlet-Multinomial concentration is clamped here: the MLE diverges at
# the boundaries on degenerate data (one category always wins, or all tied).
MIN_ALPHA = 1e-6
MAX_ALPHA = 1e4


def rank_auc(scores: np.ndarray, labels: np.ndarray) -> float:
    """ROC AUC via the Mann-Whitney rank statistic (ties handled by rankdata)."""
    labels = np.asarray(labels).astype(int)
    pos = labels == 1
    n_pos, n_neg = int(pos.sum()), int((~pos).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = rankdata(scores)
    return float((ranks[pos].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


def spearman(a, b) -> float:
    """Spearman rank correlation with ties averaged; nan if either side is constant.

    Example: spearman([1, 2, 3], [3, 2, 1]) == -1.0
    """
    ra, rb = rankdata(a), rankdata(b)
    if np.std(ra) == 0 or np.std(rb) == 0:
        return float("nan")
    return float(np.corrcoef(ra, rb)[0, 1])


def exact_mcnemar(b: int, c: int) -> float:
    """Two-sided exact McNemar p from the discordant pair counts.

    Under the null each discordant pair is a coin flip, so the smaller count
    is Binomial(b + c, 0.5); the p doubles that tail (capped at 1).
    Example: b=0, c=5 -> 2/32 = 0.0625.
    """
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    tail = sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n
    return min(1.0, 2.0 * tail)


def _subset_sum_counts(weights: np.ndarray) -> np.ndarray:
    """counts[s] = number of subsets of *weights* summing to s (0/1 knapsack)."""
    counts = np.zeros(int(weights.sum()) + 1, dtype=np.int64)
    counts[0] = 1
    for w in weights:
        counts[w:] += counts[:-w].copy()
    return counts


def wilcoxon_signed_rank(x) -> tuple[float, float]:
    """Exact Wilcoxon signed-rank test (normal approximation above EXACT_MAX_N).

    Zero differences are dropped (they carry no sign). Tied absolute values
    take average ranks; the ranks are doubled so the exact null is a subset
    sum over integers. Returns (W+, two-sided p).
    """
    x = np.asarray(x, dtype=float)
    x = x[x != 0]
    n = len(x)
    if n == 0:
        return 0.0, 1.0

    ranks = rankdata(np.abs(x))
    doubled = np.rint(2 * ranks).astype(int)
    w_plus = float(ranks[x > 0].sum())

    if n <= EXACT_MAX_N:
        counts = _subset_sum_counts(doubled)
        obs = int(round(2 * w_plus))
        lower = counts[: obs + 1].sum() / 2 ** n
        upper = counts[obs:].sum() / 2 ** n
        return w_plus, min(1.0, 2.0 * min(lower, upper))

    mean = doubled.sum() / 4.0
    var = float((doubled.astype(float) ** 2).sum()) / 16.0
    if var <= 0:
        return w_plus, 1.0
    z = (abs(w_plus - mean) - 0.5) / math.sqrt(var)
    return w_plus, min(1.0, math.erfc(z / math.sqrt(2)))


def permutation_auc_p(scores, labels, n_perm: int = 2000, seed: int = 0) -> float:
    """One-sided permutation p for AUC > 0.5 (labels shuffled).

    Ranks are fixed under label permutations, so each draw is a sum of n_pos
    ranks: O(n_pos), not a re-sort. Uses the +1 correction (Davison & Hinkley),
    so the p is never 0. Returns nan when one class is missing.
    """
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels).astype(int)
    pos = labels == 1
    n_pos, n_neg = int(pos.sum()), int((~pos).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")

    ranks = rankdata(scores)
    offset = n_pos * (n_pos + 1) / 2
    scale = n_pos * n_neg
    observed = (ranks[pos].sum() - offset) / scale

    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(n_perm):
        draw = ranks[rng.permutation(len(ranks))[:n_pos]].sum()
        hits += (draw - offset) / scale >= observed - 1e-12
    return (1 + hits) / (1 + n_perm)


def sign_test_p(k: int, n: int) -> float:
    """One-sided exact sign-test p: P(Binomial(n, 0.5) >= k)."""
    if n <= 0:
        return 1.0
    k = min(max(k, 0), n + 1)
    if k <= 0:
        return 1.0
    return sum(math.comb(n, i) for i in range(k, n + 1)) / 2 ** n


def sign_test_power(p_effect: float, n: int, alpha: float = 0.05) -> float:
    """P(reject the sign test | each of n pairs wins with probability p_effect).

    The rejection region is fixed by the null first: the smallest k with
    P(Bin(n, 0.5) >= k) <= alpha. Power is then the same tail under p_effect.
    Example: n=7, alpha=0.05 needs 7/7 wins, so power at 0.7 is 0.082.
    """
    if n <= 0:
        return 0.0
    critical = next((k for k in range(1, n + 1) if sign_test_p(k, n) <= alpha), n + 1)
    if critical > n:
        return 0.0
    return sum(math.comb(n, i) * p_effect ** i * (1 - p_effect) ** (n - i)
               for i in range(critical, n + 1))


def hypergeom_sf(k: int, n: int, K: int, N: int) -> float:
    """One-sided exact hypergeometric tail P(X >= k).

    X counts successes in n draws without replacement from N items of which
    K are successes. Every term is an integer ratio of binomials computed
    with math.comb, so large counts keep full precision (no log-gamma
    rounding). Clamped outside the support: 1.0 for k <= the minimum, 0.0
    above the maximum.
    Example: hypergeom_sf(1, 1, 1, 2) == 0.5
    """
    if N < 0 or n < 0 or K < 0 or n > N or K > N:
        raise ValueError("need 0 <= n <= N and 0 <= K <= N")
    lo, hi = max(0, n - (N - K)), min(n, K)
    if k <= lo:
        return 1.0
    if k > hi:
        return 0.0
    num = sum(math.comb(K, i) * math.comb(N - K, n - i) for i in range(k, hi + 1))
    return num / math.comb(N, n)


def fisher_exact_2x2(a: int, b: int, c: int, d: int) -> float:
    """Two-sided Fisher exact p for [[a, b], [c, d]] in exact rational arithmetic.

    Sums the probabilities of every table with the same margins whose
    probability is <= the observed one. Probabilities are Fractions, so tables
    tied with the observed one are included exactly - no float tolerance, no
    rounding at large counts.
    Example: fisher_exact_2x2(3, 0, 0, 3) == 0.1
    """
    if min(a, b, c, d) < 0:
        raise ValueError("counts must be non-negative")
    r1, r2, c1 = a + b, c + d, a + c
    n = r1 + r2
    if n == 0 or c1 == 0 or c1 == n:
        return 1.0  # a degenerate margin carries no information
    denom = math.comb(n, c1)

    def prob(x: int) -> Fraction:
        # x = top-left cell; the margins fix the rest of the table
        return Fraction(math.comb(r1, x) * math.comb(r2, c1 - x), denom)

    observed = prob(a)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    total = sum((prob(x) for x in range(lo, hi + 1) if prob(x) <= observed),
                Fraction(0))
    return float(min(total, Fraction(1)))


def bh_qvalues(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg q-values."""
    m = len(p)
    order = np.argsort(p)
    q = np.empty(m)
    prev = 1.0
    for rank in range(m, 0, -1):
        idx = order[rank - 1]
        val = min(prev, p[idx] * m / rank)
        q[idx] = val
        prev = val
    return q


def cmh_test(a, b, c, d):
    """Cochran-Mantel-Haenszel test over strata (axis 0; extra axes batch).

    a, b, c, d are the per-stratum 2x2 cells: (cases exposed), (cases
    unexposed), (controls exposed), (controls unexposed). Returns
    (chi2, p, sign); sign > 0 means cases carry the exposure more than
    expected. Strata with a null odds ratio contribute nothing, so pure
    confounding gives chi2 == 0.
    Example: cmh_test([1, 81], [9, 9], [9, 9], [81, 1]) -> (0.0, 1.0, 0.0).
    """
    from scipy.stats import chi2 as chi2_dist

    a, b, c, d = (np.asarray(x, dtype=float) for x in (a, b, c, d))
    n = a + b + c + d
    exposed, cases = a + b, a + c
    safe_n = np.where(n > 0, n, 1.0)
    expected = exposed * cases / safe_n
    variance = np.where(
        n > 1,
        exposed * cases * (n - exposed) * (n - cases) / (safe_n ** 2 * np.maximum(n - 1, 1)),
        0.0)
    delta = (a - expected).sum(axis=0)
    total_var = variance.sum(axis=0)
    stat = np.where(total_var > 0, delta ** 2 / np.where(total_var > 0, total_var, 1.0), 0.0)
    p = chi2_dist.sf(stat, 1)
    sign = np.sign(delta)
    if stat.ndim == 0:
        return float(stat), float(p), float(sign)
    return stat, p, sign


def bootstrap_ci(values, n_boot: int = 2000, seed: int = 0) -> tuple[float, float]:
    """95% bootstrap CI of the mean (resampling the input values)."""
    vals = np.asarray([v for v in values if not np.isnan(v)], dtype=float)
    if len(vals) == 0:
        return (float("nan"), float("nan"))
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(vals), size=(n_boot, len(vals)))
    means = vals[idx].mean(axis=1)
    return (float(np.quantile(means, 0.025)), float(np.quantile(means, 0.975)))


def wilson_ci(successes: float, n: float, z: float = 1.96) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion.

    Unlike the normal approximation it stays inside [0, 1] and keeps a
    non-zero width at 0/n and n/n, which is exactly where the stochastic
    cure probabilities sit.
    """
    if n <= 0:
        return (float("nan"), float("nan"))
    ph = successes / n
    denom = 1.0 + z * z / n
    centre = (ph + z * z / (2.0 * n)) / denom
    half = z * math.sqrt(ph * (1.0 - ph) / n + z * z / (4.0 * n * n)) / denom
    return (max(0.0, centre - half), min(1.0, centre + half))


# ---------------------------------------- Dirichlet-Multinomial concentration
# Shift x up to this before the asymptotic series (error < 1e-15 beyond it).
_DIGAMMA_ASYMPTOTIC_MIN = 10.0

# Bisection steps on log alpha: ln(1e10) / 2^40 gives ~2e-11 relative resolution.
_BISECT_STEPS = 40


def digamma(x: float) -> float:
    """psi(x) = d/dx ln Gamma(x) for x > 0 (recurrence + asymptotic series).

    Example: digamma(1.0) == -0.5772156649015329 (-Euler gamma).
    """
    if not x > 0.0:
        raise ValueError(f"digamma needs x > 0, got {x}")

    # Recurrence psi(x) = psi(x+1) - 1/x lifts x into the series' accurate range
    acc = 0.0
    while x < _DIGAMMA_ASYMPTOTIC_MIN:
        acc -= 1.0 / x
        x += 1.0

    # psi(x) ~ ln x - 1/2x - sum B_2n / (2n x^2n)
    inv2 = 1.0 / (x * x)
    series = inv2 * (1 / 12 - inv2 * (1 / 120 - inv2 * (1 / 252 - inv2 * (1 / 240 - inv2 / 132))))
    return acc + math.log(x) - 0.5 / x - series


def _dm_score(rows, k: int, a: float) -> float:
    """d/da of the symmetric Dirichlet-Multinomial log marginal likelihood."""
    score = 0.0
    for row in rows:
        counts = [c for c in row if c > 0]
        total = sum(counts)
        if total < 2:
            continue  # a single observation carries no information on alpha
        score += sum(digamma(c + a) - digamma(a) for c in counts)
        score -= k * (digamma(total + k * a) - digamma(k * a))
    return score


def dm_alpha(rows, k: int, alpha: float = 1.0) -> float:
    """MLE of the symmetric Dirichlet-Multinomial concentration alpha.

    Solves Minka's score equation by bisection on log alpha, so it is
    start-independent: peaked rows drive alpha to 0 (trust the counts),
    flat rows drive it up (fall back to uniform).
    Args:
        rows: per-context category counts (zeros allowed, ignored).
        k: number of categories.
        alpha: returned unchanged when there is nothing to fit.
    """
    rows = [list(r) for r in rows]
    if k < 2 or not any(sum(1 for c in r if c > 0) for r in rows):
        return alpha

    if _dm_score(rows, k, MIN_ALPHA) <= 0.0:
        return MIN_ALPHA
    if _dm_score(rows, k, MAX_ALPHA) >= 0.0:
        return MAX_ALPHA

    lo, hi = math.log(MIN_ALPHA), math.log(MAX_ALPHA)
    for _ in range(_BISECT_STEPS):
        mid = 0.5 * (lo + hi)
        if _dm_score(rows, k, math.exp(mid)) > 0.0:
            lo = mid
        else:
            hi = mid
    return math.exp(0.5 * (lo + hi))
