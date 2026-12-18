#!/usr/bin/env python3
"""Exact bnAb cocktail optimisation on the real CATNAP panel.

Question: Track 3's real-data ranking searches a breadth-prefix pool with a
combination budget. Are its winners exact optima, and is the minimum
full-coverage cocktail an identifiable property of the panel?

Model: a strain is covered when at least one cocktail member neutralises it
(IC50 < THRESHOLD); a missing IC50 is not sensitivity. A full-coverage
cocktail is therefore a hitting set of the strain hypergraph: its minimum
size is exact by branch and bound and every minimum cover is the shared Berge
enumeration used by `tools/bnab_exact_covers.py`. This tool adds the
identifiability layer around that result. For k = 2, 3 the whole bnAb set is
searched in closed form with intersection counts (no prefix, no budget).
Durability = coverage x escape resilience, and resilience counts strains
covered by >= 2 distinct epitope classes, so for a pair the durability
numerator is just the cross-class co-neutralisation count and for a triple it
is a combination of pairwise and triple intersections.

Checks:
  - leave-one-strain-out: which strains, alone, force the cover number;
  - strain bootstrap: distribution of the minimum cover size and of the best
    pair, i.e. how identifiable the point estimate is;
  - profile symmetry: minimum covers grouped by interchangeable bnAbs.

Usage:
    python tools/bnab_exact.py [--matrix FILE] [--tag SUFFIX] [--common]
        [--bootstrap 300] [--seed 0]

Outputs:
    outputs/bnab_exact[_tag].csv   long format: tag, metric, value, detail
"""
from __future__ import annotations

import argparse
import csv
import itertools
import os
import sys
from collections import Counter

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tools"))

from src.bnab_coverage import (THRESHOLD, Panel, evaluate_combo,  # noqa: E402
                               load_matrix, profile_classes)
from src.lib import combinatorics, paths  # noqa: E402

MATRIX = os.path.join(paths.DATA, "catnap", "panel_matrix.csv")
BOOTSTRAP_REPS = 300
SEED = 0
CHUNK = 2048
KEEP_TOP = 100          # durability values kept to count near-optima exactly
DUR_MARGINS = (0.001, 0.005, 0.01)


# --------------------------------------------------------------- hypergraph
def strain_edges(panel: Panel, thresh: float = THRESHOLD) -> list[frozenset]:
    """Sensitive-bnAb set per strain (index order preserved, not deduplicated)."""
    hit = panel.ic50 < thresh
    return [frozenset(np.flatnonzero(hit[:, s]).tolist())
            for s in range(len(panel.strains))]


def min_cover_size(edges) -> int | None:
    """Smallest hitting-set size, or None when some edge cannot be hit."""
    if any(not e for e in edges):
        return None
    return len(combinatorics.minimum_hitting_set(edges))


def minimum_covers(edges, k: int) -> list[frozenset]:
    """Every size-k hitting set, via the shared Berge enumeration.

    At the minimum size k a hitting set is necessarily minimal (a smaller
    hitting set would contradict minimality), so filtering the minimal
    transversals of size <= k loses nothing.
    """
    if k < 0 or any(not e for e in edges):
        return []
    covers = combinatorics.minimal_transversals(edges, max_size=k)
    return sorted((c for c in covers if len(c) == k),
                  key=lambda s: (len(s), sorted(s)))


def pivotal_strains(edges) -> list[int]:
    """Strain indices whose removal alone lowers the minimum cover size."""
    base = min_cover_size(edges)
    if base is None:
        return []
    out = []
    for s in range(len(edges)):
        if min_cover_size(edges[:s] + edges[s + 1:]) < base:
            out.append(s)
    return out


def bootstrap_cover_sizes(edges, reps: int = BOOTSTRAP_REPS,
                          seed: int = SEED) -> np.ndarray:
    """Minimum cover size under a strain bootstrap (resample edges)."""
    rng = np.random.default_rng(seed)
    n = len(edges)
    out = []
    for _ in range(reps):
        idx = rng.integers(0, n, n)
        out.append(min_cover_size([edges[s] for s in idx]))
    return np.array(out, dtype=int)


# ---------------------------------------------------- exact pair and triple
def hit_counts(panel: Panel, thresh: float = THRESHOLD):
    """(breadth per bnAb, co-neutralisation matrix G = hit @ hit.T)."""
    hit = panel.ic50 < thresh
    H = hit.astype(np.float32)  # counts < 2**24, exact in float32
    return hit.sum(axis=1), H @ H.T


def best_pair(panel: Panel, thresh: float = THRESHOLD) -> dict:
    """Exact best pair by coverage and by durability over every bnAb pair.

    For a pair, durability = resilience / n_strains because the coverage
    factor cancels: resilient strains are a subset of covered ones. For two
    bnAbs of the same class resilience is 0, otherwise it is the number of
    strains both neutralise.
    """
    n = len(panel.strains)
    breadth, G = hit_counts(panel, thresh)
    classes = np.array(panel.classes)
    coverage = breadth[:, None] + breadth[None, :] - G
    durability = np.where(classes[:, None] != classes[None, :], G, 0.0)
    iu = np.triu_indices(len(panel.bnabs), 1)
    out = {}
    for key, matrix in (("coverage", coverage), ("durability", durability)):
        j = int(np.argmax(matrix[iu]))
        i, x = int(iu[0][j]), int(iu[1][j])
        out[key] = {"pair": (i, x), "value": float(matrix[i, x]) / n}
    return out


def best_triple(panel: Panel, thresh: float = THRESHOLD,
                chunk: int = CHUNK) -> dict:
    """Exact best triple by coverage and by durability over every bnAb triple.

    Chunks of pairs are processed with matrix products, so the cost is the
    same as C(n, 3) boolean intersections without a Python loop per triple.
    """
    hit = panel.ic50 < thresh
    nb, nst = hit.shape
    H = hit.astype(np.float32)
    breadth = hit.sum(axis=1).astype(np.int64)
    G = H @ H.T
    classes = np.array(panel.classes)
    pairs = np.array(list(itertools.combinations(range(nb), 2)), dtype=np.int64)
    xs = np.arange(nb)
    best_cov = (-1.0, None)
    best_dur = (-1.0, None)
    dur_tops: list[np.ndarray] = []
    cands: list[tuple[float, int, int, int]] = []
    for start in range(0, len(pairs), chunk):
        I, J = pairs[start:start + chunk, 0], pairs[start:start + chunk, 1]
        T = (H[I] * H[J]).astype(np.float32) @ H.T  # triple intersections
        valid = xs[None, :] > J[:, None]
        Gij = G[I, J][:, None]
        Gi, Gj = G[I], G[J]

        cov = (breadth[I][:, None] + breadth[J][:, None] + breadth[None, :]
               - Gij - Gi - Gj + T)
        cov = np.where(valid, cov, -1.0)
        loc = np.unravel_index(int(np.argmax(cov)), cov.shape)
        if cov[loc] > best_cov[0]:
            best_cov = (float(cov[loc]), (int(I[loc[0]]), int(J[loc[0]]),
                                          int(loc[1])))

        ci, cj = classes[I][:, None], classes[J][:, None]
        ck = classes[None, :]
        all_diff = (ci != cj) & (ci != ck) & (cj != ck)
        ij_same = (ci == cj) & (ci != ck)
        ik_same = (ci == ck) & (ci != cj)
        jk_same = (cj == ck) & (ci != cj)
        res = np.select(
            [all_diff, ij_same, ik_same, jk_same],
            [Gij + Gi + Gj - 2 * T, Gi + Gj - T, Gij + Gj - T, Gij + Gi - T],
            default=0.0)
        res = np.where(valid, res, -1.0)
        vals = res[valid]
        if vals.size:  # keep the top values to count near-optima afterwards
            keep = min(KEEP_TOP, vals.size)
            dur_tops.append(np.partition(vals, -keep)[-keep:])
            rows_i, cols_x = np.nonzero(valid)
            for t in np.argpartition(vals, -keep)[-keep:]:
                cands.append((float(vals[t]), int(I[rows_i[t]]),
                              int(J[rows_i[t]]), int(cols_x[t])))
        loc = np.unravel_index(int(np.argmax(res)), res.shape)
        if res[loc] > best_dur[0]:
            best_dur = (float(res[loc]), (int(I[loc[0]]), int(J[loc[0]]),
                                          int(loc[1])))
    top = (np.sort(np.concatenate(dur_tops))[-KEEP_TOP:] / nst
           if dur_tops else np.array([]))
    within = ({m: int((top >= top.max() - m).sum()) for m in DUR_MARGINS}
              if top.size else {m: 0 for m in DUR_MARGINS})
    cands.sort(key=lambda c: -c[0])
    return {"coverage": {"triple": best_cov[1], "value": best_cov[0] / nst},
            "durability": {"triple": best_dur[1], "value": best_dur[0] / nst,
                           "within": within, "n_top": int(top.size),
                           "top": [(v / nst, (i, j, x))
                                   for v, i, j, x in cands[:KEEP_TOP]]}}


def coarse_classes(panel: Panel) -> np.ndarray:
    """Coarse epitope class per bnAb; an ambiguous binding type is 'unknown'."""
    from bnab_real_panel import coarse_class
    return np.array([coarse_class(c) or "unknown" for c in panel.classes])


def pair_winner(G: np.ndarray, classes: np.ndarray) -> tuple[tuple[str, str], float]:
    """(sorted class pair, hit count) with the largest cross-class co-neutralisation."""
    iu = np.triu_indices(len(classes), 1)
    scores = np.where(classes[:, None] != classes[None, :], G, 0.0)[iu]
    j = int(np.argmax(scores))
    return tuple(sorted((classes[iu[0][j]], classes[iu[1][j]]))), float(scores[j])


def class_pair_stats(panel: Panel, reps: int = BOOTSTRAP_REPS,
                     seed: int = SEED, classes=None) -> dict:
    """Best class pair, its strain-bootstrap stability and a class-label null.

    The permutation null keeps the class sizes and G fixed and shuffles the
    labels, so it asks whether the winning pair is special beyond how many
    bnAbs each class has. A pair that wins in reality but never in the null is
    specific; a value below the null mean is not evidence of exceptional
    complementarity.
    """
    hit = panel.ic50 < THRESHOLD
    n = hit.shape[1]
    H = hit.astype(np.float32)
    G = H @ H.T
    classes = coarse_classes(panel) if classes is None else np.asarray(classes)
    observed, observed_hits = pair_winner(G, classes)

    iu = np.triu_indices(len(classes), 1)
    scores = np.where(classes[:, None] != classes[None, :], G, 0.0)[iu]
    best: dict[tuple[str, str], float] = {}
    for a, b, value in zip(iu[0], iu[1], scores):
        key = tuple(sorted((classes[a], classes[b])))
        if value > best.get(key, -1.0):
            best[key] = float(value) / n

    rng = np.random.default_rng(seed)
    boot: Counter = Counter()
    for _ in range(reps):
        Hb = hit[:, rng.integers(0, n, n)].astype(np.float32)
        boot[pair_winner(Hb @ Hb.T, classes)[0]] += 1

    null: Counter = Counter()
    null_values = []
    for _ in range(reps):
        perm = rng.permutation(classes)
        winner, value = pair_winner(G, perm)
        null[winner] += 1
        null_values.append(value / n)
    null_values = np.array(null_values)

    return {
        "observed": observed,
        "observed_value": observed_hits / n,
        "best_by_class_pair": dict(sorted(best.items(), key=lambda kv: -kv[1])),
        "bootstrap_winner_freq": boot[observed] / reps,
        "permutation_winner_freq": null[observed] / reps,
        "permutation_mean": float(null_values.mean()),
        "permutation_sd": float(null_values.std()),
        "z": (float((observed_hits / n - null_values.mean()) / null_values.std())
              if null_values.std() > 0 else float("nan")),
    }


def bootstrap_best_pair(panel: Panel, reps: int = BOOTSTRAP_REPS,
                        seed: int = SEED, thresh: float = THRESHOLD
                        ) -> Counter:
    """Counts of the best-durability pair under a strain bootstrap."""
    rng = np.random.default_rng(seed)
    hit = panel.ic50 < thresh
    n = hit.shape[1]
    classes = np.array(panel.classes)
    diff = classes[:, None] != classes[None, :]
    iu = np.triu_indices(len(panel.bnabs), 1)
    counts: Counter = Counter()
    for _ in range(reps):
        H = hit[:, rng.integers(0, n, n)].astype(np.float32)
        dur = np.where(diff, H @ H.T, 0.0)
        j = int(np.argmax(dur[iu]))
        counts[(int(iu[0][j]), int(iu[1][j]))] += 1
    return counts


def bootstrap_triple_winner(panel: Panel, candidates,
                            reps: int = BOOTSTRAP_REPS,
                            seed: int = SEED) -> Counter:
    """How often each candidate triple ties for best under a strain bootstrap.

    Candidates are the exact top triples from ``best_triple``; scoring them on
    resampled strains gives the tie frequency without re-scanning every
    triple. Ties count for every tied candidate, so the counts sum to at least
    ``reps`` (more when the panel has many equally good triples).
    """
    hit = panel.ic50 < THRESHOLD
    n = hit.shape[1]
    classes = np.array(panel.classes)
    triples = [triple for _, triple in candidates]
    rng = np.random.default_rng(seed)
    counts: Counter = Counter()
    for _ in range(reps):
        Hb = hit[:, rng.integers(0, n, n)].astype(np.float32)
        Gb = Hb @ Hb.T
        scored = []
        for i, j, x in triples:
            t = float((Hb[i] * Hb[j]) @ Hb[x])
            gij, gix, gjx = float(Gb[i, j]), float(Gb[i, x]), float(Gb[j, x])
            ci, cj, ck = classes[i], classes[j], classes[x]
            if ci != cj and ci != ck and cj != ck:
                value = gij + gix + gjx - 2 * t
            elif ci == cj and ci != ck:
                value = gix + gjx - t
            elif ci == ck and ci != cj:
                value = gij + gjx - t
            elif cj == ck and ci != cj:
                value = gij + gix - t
            else:
                value = 0.0
            scored.append((value, (i, j, x)))
        top = max(value for value, _ in scored)
        for value, triple in scored:
            if value == top:
                counts[triple] += 1
    return counts


# ------------------------------------------------------------------ report
def _row(tag: str, metric: str, value, detail: str = "") -> dict:
    if isinstance(value, (float, np.floating)):
        value = f"{float(value):.6g}"
    return {"tag": tag, "metric": metric, "value": value, "detail": detail}


def analyse(panel: Panel, tag: str = "", bootstrap: int = BOOTSTRAP_REPS,
            seed: int = SEED) -> list[dict]:
    """Every exact statistic for one panel, as long-format rows."""
    edges = strain_edges(panel)
    k = min_cover_size(edges)
    names = panel.bnabs
    rows = [
        _row(tag, "n_bnabs", len(panel.bnabs)),
        _row(tag, "n_strains", len(panel.strains)),
        _row(tag, "n_distinct_edges", len(set(edges))),
        _row(tag, "min_cover_size", k),
    ]
    covers = minimum_covers(edges, k) if k else []
    if covers:
        rows.append(_row(tag, "min_cover_example",
                         "+".join(names[i] for i in sorted(covers[0]))))
        rows.append(_row(tag, "n_minimum_covers", len(covers)))
        class_of = {i: c for c, members in enumerate(profile_classes(panel))
                    for i in members}
        orbits = {tuple(sorted(Counter(class_of[i] for i in cover).items()))
                  for cover in covers}
        rows.append(_row(tag, "n_minimum_covers_up_to_symmetry", len(orbits)))
        members = sorted({i for cover in covers for i in cover})
        rows.append(_row(tag, "n_bnabs_in_some_minimum_cover", len(members),
                         ";".join(names[i] for i in members[:10])
                         + (";..." if len(members) > 10 else "")))

    if len(panel.bnabs) >= 2:
        pair = best_pair(panel)
        for key, val in pair.items():
            rows.append(_row(tag, f"best_pair_{key}",
                             "+".join(names[i] for i in val["pair"]),
                             f"{val['value']:.6f}"))
        pair_counts = bootstrap_best_pair(panel, bootstrap, seed)
        top_pair = pair["durability"]["pair"]
        rows.append(_row(tag, "bootstrap_best_pair_winner_freq",
                         pair_counts[top_pair] / bootstrap,
                         "+".join(names[i] for i in top_pair)))
        rows.append(_row(tag, "bootstrap_n_distinct_best_pairs", len(pair_counts)))
    if len(panel.bnabs) >= 3:
        triple = best_triple(panel)
        for key in ("coverage", "durability"):
            val = triple[key]
            rows.append(_row(tag, f"best_triple_{key}",
                             "+".join(names[i] for i in val["triple"]),
                             f"{val['value']:.6f}"))
        for margin, count in triple["durability"]["within"].items():
            note = "lower bound" if count >= KEEP_TOP else "exact"
            rows.append(_row(tag, f"n_triples_within_{margin:g}", count, note))
        triple_wins = bootstrap_triple_winner(
            panel, triple["durability"]["top"], bootstrap, seed)
        winner = triple["durability"]["triple"]
        rows.append(_row(tag, "bootstrap_best_triple_winner_freq",
                         triple_wins[winner] / bootstrap,
                         "+".join(names[i] for i in winner)))
        rows.append(_row(tag, "bootstrap_n_distinct_best_triples",
                         len(triple_wins)))
    if len(panel.bnabs) >= 2:
        cp = class_pair_stats(panel, bootstrap, seed)
        rows.append(_row(tag, "class_pair_best", "+".join(cp["observed"]),
                         f"{cp['observed_value']:.6f}"))
        rows.append(_row(tag, "class_pair_bootstrap_winner_freq",
                         cp["bootstrap_winner_freq"], "+".join(cp["observed"])))
        rows.append(_row(tag, "class_pair_permutation_winner_freq",
                         cp["permutation_winner_freq"], "+".join(cp["observed"])))
        rows.append(_row(tag, "class_pair_permutation_z", cp["z"],
                         f"null mean {cp['permutation_mean']:.6f} "
                         f"sd {cp['permutation_sd']:.6f}"))
        for key, value in list(cp["best_by_class_pair"].items())[:8]:
            rows.append(_row(tag, "class_pair_value", value, "+".join(key)))

    pivotal = pivotal_strains(edges)
    rows.append(_row(tag, "n_pivotal_strains", len(pivotal),
                     ";".join(panel.strains[s] for s in pivotal)))
    boot = bootstrap_cover_sizes(edges, bootstrap, seed)
    for size in np.unique(boot):
        rows.append(_row(tag, f"bootstrap_min_cover_{int(size)}",
                         float((boot == size).mean()), f"n={bootstrap}"))
    return rows


def write_rows(path: str, rows: list[dict]) -> None:
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["tag", "metric", "value", "detail"],
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(matrix: str = MATRIX, tag: str = "", bootstrap: int = BOOTSTRAP_REPS,
        seed: int = SEED, common: bool = False) -> list[dict]:
    panel = load_matrix(matrix)
    if common:
        from bnab_real_ranking import common_panel
        panel = common_panel(panel)
    else:
        from bnab_real_cocktails import working_panel
        panel = working_panel(panel)
    rows = analyse(panel, tag, bootstrap, seed)
    paths.ensure_dir(paths.OUT)
    out = os.path.join(paths.OUT, f"bnab_exact{('_' + tag) if tag else ''}.csv")
    write_rows(out, rows)
    for r in rows:
        print(f"{r['metric']:38s} {r['value']} {r['detail']}")
    print(f"wrote {out}")
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--matrix", default=MATRIX)
    ap.add_argument("--tag", default="")
    ap.add_argument("--common", action="store_true",
                    help="use the exactly shared strain block instead of the "
                         "documented working panel")
    ap.add_argument("--bootstrap", type=int, default=BOOTSTRAP_REPS)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    run(args.matrix, args.tag, args.bootstrap, args.seed, args.common)


if __name__ == "__main__":
    main()
