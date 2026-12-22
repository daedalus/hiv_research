"""Track 3 - Prioritising broadly-neutralising antibody (bnAb) combinations.

Two questions matter when combining bnAbs for prevention/therapy:
  (1) Coverage  - what fraction of circulating strains does a combination
     neutralise?
  (2) Durability - how easily does the virus escape by losing a single epitope?

We model a strain panel where each strain carries a set of epitope classes
(CD4bs, V2 apex, V3 glycan, MPER, gp120/gp41 interface). A bnAb neutralises a
strain only if its target class is present. IC50 values are drawn log-normally
around class-dependent medians so the resulting panel has realistic-looking
potency and breadth. The framework accepts a real neutralisation matrix
(bnAb x strain IC50) from a CSV, e.g. curated from the LANL CATNAP database.

For combinations of size k we report:
  - coverage: fraction of strains neutralised by >=1 bnAb in the combo
  - escape_resilience: among covered strains, the fraction where losing a
    single epitope would *not* leave the strain uncovered (1 - fragile/covered)
  - durability_score = coverage * escape_resilience

resistance_bounds() adds resistance-aware coverage: given the fraction of
circulating strains resistant to each bnAb, it reports the per-strain Frechet
values at q = f (worst case 1 - min f, best case 1 - max(0, sum f - |H| + 1)),
the independence value as a model estimate, and the sharp strain-weighted
mean bracket over physical joint resistance distributions, a linear program
(sharp_mean_coverage). The per-strain values are pointwise, not jointly
attainable when combo members hit different strain subsets.

Exact combinatorial helpers complete the picture: profile_classes() groups
bnAbs that neutralise exactly the same strains (interchangeable for every
metric), cocktail_orbits() counts essentially distinct cocktails after that
grouping (Burnside/multiset coefficient), minimal_covers()/minimum_cover()
enumerate or optimise cocktails that cover every strain (hitting sets over
the strain hypergraph), and exact_coverage() recomputes a combo's coverage by
inclusion-exclusion over profile classes - an exact identity check on
evaluate_combo, with prod(n_c + 1) - 1 terms instead of 2^k - 1. These are
pure helpers: the Hit/Resilient logic that Coverage.tla verifies is untouched.

Usage:
    python -m src.main bnab_coverage
Outputs:
    outputs/bnab_matrix.csv, outputs/bnab_ranking.csv, outputs/bnab_coverage.png
"""
from __future__ import annotations

import itertools
import math
import os
from dataclasses import dataclass

import numpy as np

from .lib import combinatorics, paths, plotting

CLASSES = ["CD4bs", "V2 apex", "V3 glycan", "MPER", "gp120-gp41 interface"]
# probability a strain carries an intact epitope for each class
PREVALENCE = dict(zip(CLASSES, [0.70, 0.50, 0.62, 0.28, 0.42]))
THRESHOLD = 10.0  # ug/mL, neutralisation cutoff
# Cell values meaning "not measured". They stay NaN: a missing IC50 is
# unknown, never resistance, and must not be filled with a large number.
MISSING_TOKENS = frozenset({"", "NA", "N/A", "NaN", "nan", "."})


@dataclass
class Panel:
    bnabs: list[str]
    classes: list[str]
    strains: list[str]
    ic50: np.ndarray          # shape (n_bnabs, n_strains)
    strain_epitopes: np.ndarray  # shape (n_strains, n_classes) bool

    def measured(self) -> np.ndarray:
        """Boolean mask of the IC50 cells that were actually measured."""
        return np.isfinite(self.ic50)

    def suppressed(self, ab_idx, thresh=THRESHOLD):
        # missing values compare False: they are not evidence of sensitivity
        return self.ic50[ab_idx] < thresh

    def breadth(self, ab_idx, thresh=THRESHOLD) -> float:
        """Fraction of measured strains neutralised (NaN if none measured)."""
        m = self.measured()[ab_idx]
        return float((self.ic50[ab_idx][m] < thresh).mean()) if m.any() else float("nan")


def synth_panel(seed: int = 7, n_strains: int = 200) -> Panel:
    rng = np.random.default_rng(seed)
    # strain epitope presence
    strain_ep = np.array([[rng.random() < PREVALENCE[c] for c in CLASSES]
                          for _ in range(n_strains)])
    strains = [f"strain{i:03d}" for i in range(n_strains)]
    # 20 bnAbs, 4 per class, with class-specific potency
    bnabs, classes, rows = [], [], []
    for ci, cname in enumerate(CLASSES):
        for j in range(4):
            bnabs.append(f"{cname.replace(' ', '')}-{j+1}")
            classes.append(cname)
            potency = rng.uniform(0.05, 0.5)  # potent median when epitope present
            row = []
            for s in range(n_strains):
                if strain_ep[s, ci]:
                    ic50 = potency * np.exp(rng.normal(0, 0.6))
                else:
                    ic50 = 100.0 * np.exp(rng.normal(0, 0.7))  # resistant
                row.append(ic50)
            rows.append(row)
    return Panel(bnabs, classes, strains, np.array(rows), strain_ep)


def _fmt_ic50(value: float) -> str:
    """Write a missing IC50 as NA so a round trip keeps it missing.

    %g keeps real potencies (some IC50s are below 1e-3) from rounding to 0.
    """
    return "NA" if not np.isfinite(value) else f"{value:.6g}"


def _parse_ic50(token: str) -> float:
    token = token.strip()
    return np.nan if token in MISSING_TOKENS else float(token)


def save_matrix(panel: Panel, path: str) -> None:
    import csv

    # csv.writer quotes names that contain commas (real CATNAP antibody names
    # do); a plain join would shift every later column by one.
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(["bnab", "class", *panel.strains])
        for i, (ab, cl) in enumerate(zip(panel.bnabs, panel.classes)):
            writer.writerow([ab, cl, *(_fmt_ic50(v) for v in panel.ic50[i])])


def load_matrix(path: str) -> Panel:
    import csv

    with open(path) as fh:
        rows = list(csv.reader(fh))
    header = rows[0]
    strains = header[2:]
    bnabs, classes, vals = [], [], []
    for r in rows[1:]:
        if len(r) - 2 != len(strains):
            raise ValueError(
                f"{r[0]}: {len(r) - 2} IC50 values for {len(strains)} strains")
        bnabs.append(r[0])
        classes.append(r[1])
        vals.append([_parse_ic50(x) for x in r[2:]])
    # epitopes unknown for external data; the matrix may carry NaNs for
    # unmeasured bnAb-strain pairs, which stay NaN
    ic50 = np.array(vals)
    return Panel(bnabs, classes, strains, ic50, np.zeros((len(strains), len(CLASSES)), bool))


def evaluate_combo(panel: Panel, combo, thresh=THRESHOLD) -> dict:
    combo = list(combo)
    if not combo:
        # matches the TLA+ spec: Hit({}) = {}, Resilient({}) = {}
        return {"combo": "", "k": 0, "coverage": 0.0, "covered": 0,
                "escape_resilience": 1.0, "durability_score": 0.0,
                "missing_measurements": 0}
    ic = panel.ic50[combo]                 # (k, n_strains)
    measured = np.isfinite(ic)
    # a missing IC50 is unknown, not resistant: it must not veto a strain that
    # another bnAb in the combo does neutralise (nanmin would, by propagating)
    best = np.where(measured, ic, np.inf).min(axis=0)
    covered = best < thresh
    n_cov = int(covered.sum())
    n = len(panel.strains)
    # single-epitope-loss escape: a covered strain is fragile if all bnAbs that
    # neutralise it target the SAME epitope class (one mutation escapes all).
    fragile = np.zeros(n, bool)
    for s in range(n):
        if not covered[s]:
            continue
        classes_hit = {panel.classes[combo[j]] for j in range(len(combo))
                       if ic[j, s] < thresh}
        if len(classes_hit) <= 1:
            fragile[s] = True
    resilience = 1.0 if n_cov == 0 else 1.0 - fragile.sum() / n_cov
    return {
        "combo": "+".join(panel.bnabs[i] for i in combo),
        "k": len(combo),
        "coverage": n_cov / n,
        "covered": n_cov,
        "escape_resilience": resilience,
        "durability_score": (n_cov / n) * resilience,
        "missing_measurements": int((~measured).sum()),
    }


def _allfail_rows(hit: np.ndarray, k: int, n: int) -> tuple[np.ndarray, np.ndarray]:
    """Frechet rows on each strain's all-fail variable z_s.

    z_s >= sum_{i in H(s)} q(i, s) - (|H(s)| - 1)  (lower bound) and
    z_s <= q(i, s) for every hitter i (upper bound). A strain with no hitter
    gets no row: its z_s is pinned to 1 by the variable bounds instead.
    """
    rows, rhs = [], []
    for s in range(n):
        hitters = np.flatnonzero(hit[:, s])
        if len(hitters) == 0:
            continue
        row = np.zeros(k * n + n)
        row[k * n + s] = -1.0
        for i in hitters:
            row[i * n + s] = 1.0
        rows.append(row)
        rhs.append(len(hitters) - 1.0)
        for i in hitters:
            row = np.zeros(k * n + n)
            row[k * n + s] = 1.0
            row[i * n + s] = -1.0
            rows.append(row)
            rhs.append(0.0)
    if not rows:
        return np.zeros((0, k * n + n)), np.zeros(0)
    return np.array(rows), np.array(rhs)


def sharp_mean_coverage(panel: Panel, combo, resistance, weights=None,
                        thresh=THRESHOLD) -> tuple[float, float, bool]:
    """Sharp strain-weighted mean coverage bracket over physical joints (LP).

    ``resistance[i]`` is the global fraction of circulating strains resistant
    to bnAb i, so the conditional failure probabilities q(i, s) must average
    back to it: sum_s w_s q(i, s) = f_i, with q(i, s) = 0 where bnAb i does not
    neutralise strain s (only a hitter can fail there). On one strain the
    all-fail probability P(all hitters fail) is bracketed by the Frechet
    bounds [max(0, sum q - (|H| - 1)), min q]; minimising (maximising) the
    strain-weighted mean over every feasible q is a linear program, and for
    fixed q each end is attained by some joint on that strain. So the two LP
    optima are the exact bracket on mean coverage over every joint consistent
    with the marginals.

    Returns (best, worst, feasible): the maximum and minimum mean coverage.
    ``feasible`` is False (best/worst NaN) when no such joint exists: some f_i
    exceeds the strain weight bnAb i actually neutralises. This is the sharp
    version of ``resistance_bounds``' per-strain values, which plug q = f at
    every strain and are not jointly attainable in general.
    """
    from scipy.optimize import linprog

    combo = list(combo)
    if not combo:
        return 0.0, 0.0, True
    f = np.asarray(resistance, dtype=float)
    n = len(panel.strains)
    k = len(combo)
    w = (np.ones(n) if weights is None else np.asarray(weights, dtype=float))
    w = w / w.sum()
    hit = panel.ic50[combo] < thresh           # (k, n)

    # variables: q (k*n conditional marginals) then z (n all-fail probabilities)
    bounds = [(0.0, 1.0 if hit[i, s] else 0.0)
              for i in range(k) for s in range(n)]
    # a strain no combo member neutralises is never covered: all-fail is 1
    bounds += [(1.0, 1.0) if not hit[:, s].any() else (0.0, 1.0) for s in range(n)]

    a_eq = np.zeros((k, k * n + n))
    for i in range(k):
        a_eq[i, i * n:(i + 1) * n] = w         # marginal: weighted mean of q = f_i
    b_eq = f[combo]

    a_ub, b_ub = _allfail_rows(hit, k, n)

    optima = []
    for sign in (1.0, -1.0):                   # minimise, then maximise all-fail
        c = np.concatenate([np.zeros(k * n), sign * w])
        res = linprog(c, A_ub=a_ub, b_ub=b_ub, A_eq=a_eq, b_eq=b_eq,
                      bounds=bounds, method="highs")
        if res.status != 0:
            return float("nan"), float("nan"), False
        optima.append(sign * float(res.fun))
    allfail_min, allfail_max = optima
    return 1.0 - allfail_min, 1.0 - allfail_max, True


def resistance_bounds(panel: Panel, combo, resistance, weights=None,
                      thresh=THRESHOLD) -> dict:
    """Coverage when circulating strains may resist each bnAb in the combo.

    ``resistance[i]`` is the fraction of circulating strains resistant to
    bnAb i (e.g. CAPRISA 012C: 0.71 for CAP256V2LS, 0.59 for VRC07-523LS,
    0.41 observed for both). Only bnAbs that neutralise a strain can fail on
    it, so per strain the failing set is the neutralisers H(s). Plugging the
    global marginals f in as the conditional failure probabilities at every
    strain gives the pointwise Frechet values on P(all hitters fail):
      - coverage_pessimistic: 1 - mean_s min_{i in H(s)} f_i (the nested joint
        fail i iff U < f_i). Pointwise only: when combo members hit different
        strain subsets the nested joint fails bnAbs on strains they do not
        neutralise, so this is not a joint floor and the true worst case can
        be lower (see sharp_mean_coverage).
      - coverage_optimistic: 1 - mean_s max(0, sum_{H(s)} f - |H(s)| + 1),
        arranging failures disjointly per strain. Likewise not jointly
        attainable: the sharp mean can be lower.
    coverage_independent (1 - prod f, independent failures) is the old
    "optimistic" value: a model estimate, not an endpoint (f=(0.9, 0.3):
    independence 0.73, but 0.8 is attainable per strain).
    coverage_sharp_optimistic / coverage_sharp_pessimistic are the exact
    strain-weighted mean bracket over physical joints consistent with the
    marginals (linear program, sharp_mean_coverage); sharp_feasible is False
    when the marginals themselves are impossible. Coverage is the
    strain-weighted mean; ``weights=None`` is uniform, so zero resistance
    reproduces ``evaluate_combo(...)["coverage"]``.
    """
    combo = list(combo)
    f = np.asarray(resistance, dtype=float)
    if f.shape != (len(panel.bnabs),):
        raise ValueError("resistance must give one fraction per bnAb")
    if ((f < 0) | (f > 1)).any():
        raise ValueError("resistance fractions must be in [0, 1]")
    w = (np.ones(len(panel.strains)) if weights is None
         else np.asarray(weights, dtype=float))
    if w.shape != (len(panel.strains),):
        raise ValueError("weights must give one value per strain")
    if (w < 0).any() or w.sum() <= 0:
        raise ValueError("weights must be non-negative with a positive sum")

    out = {"combo": "+".join(panel.bnabs[i] for i in combo), "k": len(combo),
           "coverage_sensitive": 0.0, "coverage_pessimistic": 0.0,
           "coverage_optimistic": 0.0, "coverage_independent": 0.0,
           "coverage_sharp_optimistic": 0.0, "coverage_sharp_pessimistic": 0.0,
           "sharp_feasible": True}
    if not combo:
        return out

    # NaN compares False: a missing measurement is neither a hit nor a failure
    hit = panel.ic50[combo] < thresh           # (k, n_strains)
    wsum = w.sum()
    out["coverage_sensitive"] = float((w * hit.any(axis=0)).sum() / wsum)

    # per strain only hitters can fail; the joint dependence is unconstrained
    f_hit = np.where(hit, f[combo, None], 0.0)
    n_hit = hit.sum(axis=0)
    any_hit = n_hit > 0
    min_f = np.where(hit, f[combo, None], np.inf).min(axis=0)
    sum_f = f_hit.sum(axis=0)
    lower = np.where(any_hit, 1.0 - min_f, 0.0)
    upper = np.where(any_hit, 1.0 - np.maximum(0.0, sum_f - n_hit + 1.0), 0.0)
    out["coverage_pessimistic"] = float((w * lower).sum() / wsum)
    out["coverage_optimistic"] = float((w * upper).sum() / wsum)

    # independence model: a scenario value, not a bound
    independent = 1.0 - np.where(hit, f[combo, None], 1.0).prod(axis=0)
    out["coverage_independent"] = float((w * independent).sum() / wsum)

    # exact mean bracket over physical joints with the global marginals
    sharp = sharp_mean_coverage(panel, combo, f, weights=w, thresh=thresh)
    (out["coverage_sharp_optimistic"], out["coverage_sharp_pessimistic"],
     out["sharp_feasible"]) = sharp
    return out


def profile_classes(panel: Panel, thresh: float = THRESHOLD) -> list[list[int]]:
    """Group bnAbs whose neutralisation profile is identical across strains.

    Members of a class are interchangeable for coverage and durability (they
    hit exactly the same strains), so exhaustive search can treat each class
    once instead of each member. Order follows first appearance; a missing
    IC50 compares False, as everywhere in Track 3.
    """
    hit = panel.ic50 < thresh
    groups: dict[tuple, list[int]] = {}
    for i in range(len(panel.bnabs)):
        groups.setdefault(tuple(hit[i].tolist()), []).append(i)
    return list(groups.values())


def _strain_edges(panel: Panel, thresh: float) -> set[frozenset]:
    """Sensitive-bnAb set per strain, deduplicated (NaN is not sensitivity)."""
    hit = panel.ic50 < thresh
    return {frozenset(np.flatnonzero(hit[:, s]).tolist())
            for s in range(len(panel.strains))}


def minimal_covers(panel: Panel, thresh: float = THRESHOLD,
                   max_size: int | None = None) -> list[frozenset]:
    """Every minimal bnAb combination covering all strains.

    A combination covers a strain when some member neutralises it, so it must
    hit the sensitive set of every strain: the minimal covers are exactly the
    minimal transversals of that hypergraph. Strains with identical sensitive
    sets are one edge; a strain nobody neutralises makes coverage impossible
    and returns []. ``max_size`` keeps only covers up to that size (the
    documented exhaustive search stays bounded). Exponential in the worst
    case (the output itself can be).
    """
    return combinatorics.minimal_transversals(_strain_edges(panel, thresh),
                                              max_size=max_size)


def minimum_cover(panel: Panel, thresh: float = THRESHOLD) -> frozenset | None:
    """A smallest minimal cover (None when no combination covers all strains)."""
    try:
        return combinatorics.minimum_hitting_set(_strain_edges(panel, thresh))
    except ValueError:  # a strain is hit by no bnAb
        return None


def cocktail_orbits(panel: Panel, k: int, thresh: float = THRESHOLD) -> int:
    """Distinct k-bnAb cocktails up to interchangeability of identical profiles.

    Within a profile class any choice is equivalent, so the count is the
    Burnside number: coefficient of x^k in prod_c (1 + x + ... + x^{n_c}).
    Far below C(n_bnabs, k) when the panel has redundant antibodies.
    """
    return combinatorics.orbit_subset_count(
        [len(c) for c in profile_classes(panel, thresh)], k)


def exact_coverage(panel: Panel, combo, weights=None,
                   thresh: float = THRESHOLD) -> float:
    """Coverage by inclusion-exclusion over profile classes.

    P(covered) = sum over non-empty class vectors j of
    prod_c C(n_c, j_c) (-1)^(|j|+1) W(j), where the combo's bnAbs are grouped
    into classes of identical hit profiles (n_c members) and W(j) is the
    strain-weighted fraction on which every class with j_c > 0 hits. This is
    the multinomial expansion of the same union probability that
    evaluate_combo counts directly, with prod(n_c + 1) - 1 terms instead of
    2^k - 1: an exact identity check (and a term-shrinking rewrite), not a
    faster count - direct coverage is already O(k * strains).
    """
    combo = list(combo)
    if not combo:
        return 0.0
    w = (np.ones(len(panel.strains)) if weights is None
         else np.asarray(weights, dtype=float))
    if w.shape != (len(panel.strains),):
        raise ValueError("weights must give one value per strain")
    if (w < 0).any() or w.sum() <= 0:
        raise ValueError("weights must be non-negative with a positive sum")
    w = w / w.sum()
    hit = panel.ic50[combo] < thresh     # (k, n_strains), NaN compares False

    # classes of interchangeable bnAbs: identical hit rows inside the combo
    class_ids: dict[tuple, int] = {}
    sizes: list[int] = []
    class_rows: list[np.ndarray] = []
    for row in hit:
        key = tuple(row.tolist())
        if key not in class_ids:
            class_ids[key] = len(sizes)
            sizes.append(0)
            class_rows.append(row)
        sizes[class_ids[key]] += 1
    hit_classes = np.array(class_rows)  # (m, n_strains)

    total = 0.0
    for j in itertools.product(*(range(m + 1) for m in sizes)):
        support = [c for c, jc in enumerate(j) if jc > 0]
        if not support:
            continue
        w_hit = float(w[hit_classes[support].all(axis=0)].sum())
        coeff = (-1) ** (sum(j) + 1)
        for jc, m in zip(j, sizes):
            coeff *= math.comb(m, jc)
        total += coeff * w_hit
    return total


def rank_all(panel: Panel, k: int, top: int = 10) -> list[dict]:
    n = len(panel.bnabs)
    results = [evaluate_combo(panel, combo)
               for combo in itertools.combinations(range(n), k)]
    results.sort(key=lambda r: r["durability_score"], reverse=True)
    return results[:top]


def plot(panel: Panel, path: str) -> None:
    plt = plotting.pyplot()

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
    # breadth per bnAb grouped by class
    breadth = [panel.breadth(i) for i in range(len(panel.bnabs))]
    colors = {c: plt.cm.tab10(i) for i, c in enumerate(CLASSES)}
    xs = np.arange(len(panel.bnabs))
    axes[0].bar(xs, breadth, color=[colors[c] for c in panel.classes])
    axes[0].set_xticks(xs)
    axes[0].set_xticklabels([b.replace(' interface', '') for b in panel.bnabs],
                           rotation=90, fontsize=6)
    axes[0].set_ylabel("breadth (fraction of strains)")
    axes[0].set_title(f"Per-bnAb breadth (threshold {THRESHOLD} ug/mL)")
    for c in CLASSES:
        axes[0].bar([], [], color=colors[c], label=c)
    axes[0].legend(fontsize=6)

    # best scores per k: evaluate each combination once for both curves
    ks = range(1, 6)
    best_cov, best_dur = [], []
    for k in ks:
        evals = [evaluate_combo(panel, c)
                 for c in itertools.combinations(range(len(panel.bnabs)), k)]
        best_cov.append(max(r["coverage"] for r in evals))
        best_dur.append(max(r["durability_score"] for r in evals))
    axes[1].plot(list(ks), best_cov, "o-", label="best coverage")
    axes[1].plot(list(ks), best_dur, "s-", label="best durability")
    axes[1].set_xlabel("combination size k")
    axes[1].set_ylabel("score")
    axes[1].set_ylim(0, 1.02)
    axes[1].set_title("Best achievable score vs. combination size")
    axes[1].legend()
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def run() -> None:
    paths.ensure_dir(paths.OUT)
    panel = synth_panel()
    save_matrix(panel, os.path.join(paths.OUT, "bnab_matrix.csv"))
    plot(panel, os.path.join(paths.OUT, "bnab_coverage.png"))

    rows = []
    for k in range(1, 5):
        rows.extend(rank_all(panel, k, top=5))
    with open(os.path.join(paths.OUT, "bnab_ranking.csv"), "w") as fh:
        fh.write("k,combo,coverage,covered,escape_resilience,durability_score\n")
        for r in rows:
            fh.write(f"{r['k']},{r['combo']},{r['coverage']:.4f},{r['covered']},"
                     f"{r['escape_resilience']:.4f},{r['durability_score']:.4f}\n")

    print(f"Panel: {len(panel.bnabs)} bnAbs x {len(panel.strains)} strains")
    for k in range(1, 5):
        print(f"\nTop combinations with k={k}:")
        for r in rank_all(panel, k, top=3):
            print(f"  cov={r['coverage']:.2f} resilience={r['escape_resilience']:.2f} "
                  f"dur={r['durability_score']:.2f}  {r['combo']}")
