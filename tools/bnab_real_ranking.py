#!/usr/bin/env python3
"""Track 3e - rank bnAb combinations on a real common-strain CATNAP panel.

Question: Track 3's ranking has only ever run on the synthetic panel. Which
combinations actually win when every bnAb is measured against the same real
viruses, and do the numbers hold up under strain resampling?

Model: the 2025-04 CATNAP matrix is sparse, but a large block shares one exact
strain set. Take the largest such block: every bnAb measured on all of those
strains. On it, coverage = fraction of strains neutralised by >=1 member,
escape resilience = among covered strains the fraction hit by bnAbs of >=2
distinct epitope classes (the TLA+ P4 definition), durability = their product.
Pairs use `bnab_coverage.evaluate_combo` (the spec's own code); triples are
vectorised and cross-checked against it. Per-bnAb resistance fractions from the
same block give the optimistic/pessimistic bounds for the best combinations,
and a strain bootstrap gives intervals.

Usage:
    python tools/bnab_real_ranking.py [--top 10] [--bootstrap 500]

Outputs:
    outputs/bnab_real_ranking.csv, outputs/bnab_real_ranking_summary.csv
"""
import argparse
import itertools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.bnab_coverage import (THRESHOLD, Panel, evaluate_combo,  # noqa: E402
                               resistance_bounds)
from src.lib import paths  # noqa: E402

from bnab_real_panel import MIN_COMMON, coarse_class, load_panel  # noqa: E402

PANEL = os.path.join(paths.DATA, "catnap", "2025", "panel_matrix.csv")
TOP = 10
N_BOOT = 500
SEED = 0


def common_panel(panel: Panel, min_common: int = MIN_COMMON) -> Panel:
    """The bnAbs and strains of the largest exactly-shared strain block.

    Only single antibodies are kept (regimens such as '3BNC117/10-1074' are
    not bnAbs), and classes are the coarse epitope classes so the resilience
    definition matches the TLA+ P4 one; an unknown class is one shared group,
    never a class of its own.
    """
    measured = panel.measured()
    groups: dict[bytes, list[tuple[int, int]]] = {}
    for a, b in itertools.combinations(range(len(panel.bnabs)), 2):
        common = measured[a] & measured[b]
        # the same floor as pair_rows: a handful of strains shared by everyone
        # would otherwise win on pair count and make coverage trivially 1
        if common.sum() >= min_common:
            groups.setdefault(common.tobytes(), []).append((a, b))
    key, pairs = max(groups.items(), key=lambda kv: len(kv[1]))
    strains = np.frombuffer(key, dtype=bool)
    members = sorted({i for pair in pairs for i in pair
                      if not any(sep in panel.bnabs[i] for sep in ("+", "/"))})
    # every endpoint must be measured on every shared strain
    assert measured[np.ix_(members, np.flatnonzero(strains))].all()
    classes = [coarse_class(panel.classes[i]) or "unknown" for i in members]
    return Panel([panel.bnabs[i] for i in members], classes,
                 [panel.strains[j] for j in np.flatnonzero(strains)],
                 panel.ic50[np.ix_(members, np.flatnonzero(strains))],
                 np.zeros((int(strains.sum()), len(set(classes))), bool))


def triple_metrics(panel: Panel, chunk: int = 20000) -> tuple[np.ndarray, np.ndarray]:
    """Triples and their (coverage, resilience, durability), vectorised."""
    hit = panel.ic50 < THRESHOLD
    classes = np.array(panel.classes)
    triples = np.array(list(itertools.combinations(range(len(panel.bnabs)), 3)))
    out = np.empty((len(triples), 3))
    for start in range(0, len(triples), chunk):
        t = triples[start:start + chunk]
        h = hit[t]                                   # (m, 3, strains)
        covered = h.any(axis=1)
        n_covered = covered.sum(axis=1)
        resilient = np.zeros_like(covered)
        for i, j in ((0, 1), (0, 2), (1, 2)):
            different = classes[t[:, i]] != classes[t[:, j]]
            resilient |= (h[:, i] & h[:, j]) & different[:, None]
        n_res = (resilient & covered).sum(axis=1)
        resilience = np.divide(n_res, n_covered, out=np.zeros(len(t), float),
                               where=n_covered > 0)
        coverage = covered.mean(axis=1)
        out[start:start + len(t)] = np.column_stack([coverage, resilience,
                                                    coverage * resilience])
    return triples, out


def bootstrap_ci(panel: Panel, combo: tuple[int, ...], n_boot: int = N_BOOT,
                 seed: int = SEED) -> tuple[float, float]:
    """Percentile interval for durability under a strain bootstrap."""
    rng = np.random.default_rng(seed)
    hit = panel.ic50[list(combo)] < THRESHOLD
    classes = [coarse_class(panel.classes[i]) or panel.classes[i] for i in combo]
    values = []
    for _ in range(n_boot):
        idx = rng.integers(0, hit.shape[1], hit.shape[1])
        h = hit[:, idx]
        covered = h.any(axis=0)
        if not covered.any():
            values.append(0.0)
            continue
        two = np.zeros(covered.sum(), bool)
        for i, j in itertools.combinations(range(len(combo)), 2):
            if classes[i] != classes[j]:
                two |= h[i][covered] & h[j][covered]
        values.append(covered.mean() * two.mean())
    return float(np.percentile(values, 2.5)), float(np.percentile(values, 97.5))


def pair_table(panel: Panel) -> list[dict]:
    rows = []
    for combo in itertools.combinations(range(len(panel.bnabs)), 2):
        r = evaluate_combo(panel, combo)
        rows.append({"combo": r["combo"], "members": combo, "k": 2,
                     "coverage": r["coverage"],
                     "escape_resilience": r["escape_resilience"],
                     "durability_score": r["durability_score"]})
    return rows


def resistance_fractions(panel) -> list[float]:
    """Per-bnAb resistant fraction over *measured* strains only.

    A missing IC50 is not resistance (same rule as bnab_coverage.breadth):
    averaging over all strains counted every NaN as a non-hit and inflated
    the fraction by the missingness, median +0.46 on the real panel.
    """
    measured = panel.measured()
    return [float(((panel.ic50[i] >= THRESHOLD) & measured[i]).sum()
                  / measured[i].sum()) if measured[i].any() else 0.0
            for i in range(len(panel.bnabs))]


def run(top: int = TOP, bootstrap: int = N_BOOT, seed: int = SEED) -> None:
    paths.ensure_dir(paths.OUT)
    panel = common_panel(load_panel(PANEL))
    print(f"common panel: {len(panel.bnabs)} bnAbs x {len(panel.strains)} strains")

    pairs = pair_table(panel)
    triples, metrics = triple_metrics(panel)
    triple_rows = [{"combo": "+".join(panel.bnabs[i] for i in t), "members": t,
                    "k": 3, "coverage": float(m), "escape_resilience": float(r),
                    "durability_score": float(d)}
                   for t, (m, r, d) in zip(triples, metrics)]
    ranking = sorted(pairs + triple_rows,
                     key=lambda r: r["durability_score"], reverse=True)[:top]
    best_by_k = {k: max((r for r in pairs + triple_rows if r["k"] == k),
                        key=lambda r: r["durability_score"]) for k in (2, 3)}
    resistance = resistance_fractions(panel)
    # the best rows of each k need the same uncertainty columns as the top list
    by_id = {id(r): r for r in ranking + list(best_by_k.values())}
    for r in by_id.values():
        bounds = resistance_bounds(panel, r["members"], resistance)
        r["optimistic"] = bounds["coverage_optimistic"]
        r["pessimistic"] = bounds["coverage_pessimistic"]
        r["boot_lo"], r["boot_hi"] = bootstrap_ci(panel, r["members"], bootstrap, seed)

    with open(os.path.join(paths.OUT, "bnab_real_ranking.csv"), "w") as fh:
        keys = ["combo", "k", "coverage", "escape_resilience", "durability_score",
                "optimistic", "pessimistic", "boot_lo", "boot_hi"]
        fh.write(",".join(keys) + "\n")
        for r in ranking:
            fh.write(",".join(r[k] if isinstance(r[k], str) else f"{r[k]:.5g}"
                              for k in keys) + "\n")
    with open(os.path.join(paths.OUT, "bnab_real_ranking_summary.csv"), "w") as fh:
        fh.write("metric,value\n")
        fh.write(f"n_bnabs,{len(panel.bnabs)}\nn_strains,{len(panel.strains)}\n")
        fh.write(f"n_pairs,{len(pairs)}\nn_triples,{len(triples)}\n")
        for k, r in best_by_k.items():
            fh.write(f'best_k{k},{r["durability_score"]:.5g}\n')
            fh.write(f'best_k{k}_combo,"{r["combo"]}"\n')

    for k, r in best_by_k.items():
        print(f"best k={k}: durability {r['durability_score']:.3f} "
              f"coverage {r['coverage']:.3f} resilience {r['escape_resilience']:.3f} "
              f"[{r['boot_lo']:.3f}, {r['boot_hi']:.3f}]  {r['combo']}")
    print(f"{'combo':60s} {'k':>2s} {'cover':>6s} {'resil':>6s} {'dur':>6s}")
    for r in ranking[:5]:
        print(f"{r['combo'][:60]:60s} {r['k']:2d} {r['coverage']:6.3f} "
              f"{r['escape_resilience']:6.3f} {r['durability_score']:6.3f}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--top", type=int, default=TOP)
    ap.add_argument("--bootstrap", type=int, default=N_BOOT)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    run(top=args.top, bootstrap=args.bootstrap, seed=args.seed)


if __name__ == "__main__":
    main()
