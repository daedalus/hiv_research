#!/usr/bin/env python3
"""How portable is the CATNAP neutralization structure across held-out units?

Question: if a bnAb's breadth, or a strain's difficulty, is measured on half
the panel, does it predict the other half - and does the answer replicate
across CATNAP releases?

Model: the common panel is the largest exactly shared strain block, so every
bnAb x strain cell is measured. Split strains (or bnAbs) in half, score each
held-out cell with the row mean (breadth) or column mean (difficulty) from the
other half, and take the rank AUC of that score for the held-out hits. AUC 0.5
means the summary does not transfer; 1.0 means the matrix is perfectly nested
on that axis. A score shuffle is the null. Panel compression is the same
question from the other side: Spearman of m-strain breadth with full breadth.

Usage:
    python tools/catnap_transfer.py [--splits 100] [--compression-reps 50]
        [--seed 0]

Outputs:
    outputs/catnap_transfer.csv
"""
from __future__ import annotations

import argparse
import csv
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tools"))

from src.bnab_coverage import THRESHOLD, load_matrix  # noqa: E402
from src.lib import paths, stats  # noqa: E402
from bnab_real_ranking import common_panel  # noqa: E402

RELEASES = {
    "2025": os.path.join(paths.DATA, "catnap", "panel_matrix.csv"),
    "2020": os.path.join(paths.DATA, "catnap", "2020", "panel_matrix.csv"),
}
SPLITS = 100
COMPRESSION_REPS = 50
COMPRESSION_SIZES = (5, 10, 20, 50)
SEED = 0


def half_split(n: int, rng) -> tuple[np.ndarray, np.ndarray]:
    """Random halves of range(n)."""
    perm = rng.permutation(n)
    return perm[: n // 2], perm[n // 2:]


def score_labels(hit: np.ndarray, axis: int, train: np.ndarray,
                 test: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Flattened (score, label) over held-out cells.

    axis=1 splits strains: score = bnAb breadth on the training strains.
    axis=0 splits bnAbs: score = strain difficulty on the training bnAbs.
    """
    if axis == 1:
        score = hit[:, train].mean(axis=1)
        labels = hit[:, test]
        scores = np.repeat(score[:, None], len(test), axis=1)
    else:
        score = hit[train, :].mean(axis=0)
        labels = hit[test, :]
        scores = np.repeat(score[None, :], len(test), axis=0)
    return scores.ravel(), labels.ravel().astype(int)


def transfer_auc(hit: np.ndarray, axis: int, rng,
                 shuffle: bool = False) -> float:
    """Rank AUC of the half-panel summary for the held-out hits.

    ``shuffle`` permutes the scores, which keeps the label balance and gives
    the null value of the same statistic.
    """
    train, test = half_split(hit.shape[axis], rng)
    scores, labels = score_labels(hit, axis, train, test)
    if shuffle:
        scores = rng.permutation(scores)
    return stats.rank_auc(scores, labels)


def transfer_distribution(hit: np.ndarray, axis: int, splits: int = SPLITS,
                          seed: int = SEED, shuffle: bool = False) -> np.ndarray:
    rng = np.random.default_rng(seed)
    return np.array([transfer_auc(hit, axis, rng, shuffle) for _ in range(splits)])


def pair_durability(hit: np.ndarray, classes: np.ndarray,
                    strains) -> np.ndarray:
    """Durability numerator per bnAb pair: cross-class co-hits / |strains|."""
    sub = hit[:, list(strains)].astype(np.float32)
    G = sub @ sub.T
    iu = np.triu_indices(len(classes), 1)
    return np.where((classes[:, None] != classes[None, :])[iu], G[iu], 0.0) / len(strains)


def select_strains(hit: np.ndarray, classes: np.ndarray, bnabs, m: int) -> list[int]:
    """Greedily pick m strains that preserve the pair-durability ranking.

    The target is the full-panel durability over the pairs of ``bnabs``; each
    step adds the strain with the highest Spearman. Nan (a constant vector) is
    treated as the worst score, never as a win.
    """
    B = hit[bnabs].astype(np.float32)
    cb = classes[bnabs]
    iu = np.triu_indices(len(bnabs), 1)
    diff = cb[:, None] != cb[None, :]
    contrib = np.einsum('is,js->sij', B, B)
    target = np.where(diff[iu], contrib.sum(axis=0)[iu], 0.0) / hit.shape[1]
    chosen: list[int] = []
    G = np.zeros((len(bnabs),) * 2)
    for _ in range(min(m, hit.shape[1])):
        best_rho, best_strain = -np.inf, None
        for strain in range(hit.shape[1]):
            if strain in chosen:
                continue
            values = np.where(diff[iu], (G + contrib[strain])[iu], 0.0) / (len(chosen) + 1)
            rho = stats.spearman(values, target)
            rho = -np.inf if np.isnan(rho) else rho
            if best_strain is None or rho > best_rho:
                best_rho, best_strain = rho, strain
        chosen.append(best_strain)
        G += contrib[best_strain]
    return chosen


def cocktail_compression(hit: np.ndarray, classes: np.ndarray, m: int = 10,
                         splits: int = 20, seed: int = SEED) -> dict:
    """Does an m-strain panel preserve the durability ranking and the winner?

    H1: held-out-bnAb Spearman between the m-strain and full-panel durability
    rankings. H2: the m-strain best pair equals the full-panel best pair.
    """
    rng = np.random.default_rng(seed)
    full = pair_durability(hit, classes, np.arange(hit.shape[1]))
    rhos, matches = [], []
    for _ in range(splits):
        perm = rng.permutation(len(classes))
        train, test = perm[: len(perm) // 2], perm[len(perm) // 2:]
        strains = select_strains(hit, classes, train, m)
        rho = stats.spearman(pair_durability(hit[test], classes[test], strains),
                             pair_durability(hit[test], classes[test],
                                             np.arange(hit.shape[1])))
        rhos.append(rho)
        matches.append(int(np.argmax(pair_durability(hit, classes, strains))
                           == int(np.argmax(full))))
    rhos = np.array(rhos, dtype=float)
    valid = rhos[~np.isnan(rhos)]
    return {"h1_rho_mean": float(valid.mean()) if valid.size else float("nan"),
            "h1_rho_lo": float(np.percentile(valid, 2.5)) if valid.size else float("nan"),
            "h1_rho_hi": float(np.percentile(valid, 97.5)) if valid.size else float("nan"),
            "h1_rho_min": float(valid.min()) if valid.size else float("nan"),
            "h1_n_valid": int(valid.size),
            "h2_winner_match": float(np.mean(matches))}


def compression_rho(hit: np.ndarray, size: int, rng) -> float:
    """Spearman of breadth on ``size`` random strains with full breadth."""
    subset = rng.choice(hit.shape[1], size, replace=False)
    return stats.spearman(hit[:, subset].mean(axis=1), hit.mean(axis=1))


def compression_curve(hit: np.ndarray, sizes=COMPRESSION_SIZES,
                      reps: int = COMPRESSION_REPS, seed: int = SEED) -> dict[int, float]:
    rng = np.random.default_rng(seed)
    return {m: float(np.mean([compression_rho(hit, m, rng) for _ in range(reps)]))
            for m in sizes}


def summarise(values: np.ndarray) -> tuple[float, float, float]:
    """(mean, 2.5th, 97.5th percentile)."""
    return (float(values.mean()), float(np.percentile(values, 2.5)),
            float(np.percentile(values, 97.5)))


def run(splits: int = SPLITS, compression_reps: int = COMPRESSION_REPS,
        seed: int = SEED) -> list[dict]:
    rows = []
    for release, path in RELEASES.items():
        panel = common_panel(load_matrix(path))
        hit = panel.ic50 < THRESHOLD
        classes = np.array(panel.classes)
        rows += [{"release": release, "metric": "n_bnabs", "value": hit.shape[0]},
                 {"release": release, "metric": "n_strains", "value": hit.shape[1]}]
        for axis, name in ((1, "heldout_strains"), (0, "heldout_bnabs")):
            mean, lo, hi = summarise(transfer_distribution(hit, axis, splits, seed))
            rows += [{"release": release, "metric": f"{name}_auc_mean", "value": mean},
                     {"release": release, "metric": f"{name}_auc_lo", "value": lo},
                     {"release": release, "metric": f"{name}_auc_hi", "value": hi}]
            n_mean, n_lo, n_hi = summarise(
                transfer_distribution(hit, axis, splits, seed, shuffle=True))
            rows += [{"release": release, "metric": f"{name}_null_mean", "value": n_mean},
                     {"release": release, "metric": f"{name}_null_lo", "value": n_lo},
                     {"release": release, "metric": f"{name}_null_hi", "value": n_hi}]
        for size, rho in compression_curve(hit, reps=compression_reps, seed=seed).items():
            rows.append({"release": release, "metric": f"breadth_rho_{size}_strains",
                         "value": rho})
        for key, value in cocktail_compression(hit, classes).items():
            rows.append({"release": release, "metric": f"cocktail10_{key}",
                         "value": value})
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--splits", type=int, default=SPLITS)
    ap.add_argument("--compression-reps", type=int, default=COMPRESSION_REPS)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()

    rows = run(args.splits, args.compression_reps, args.seed)
    for r in rows:
        print(f"{r['release']:5s} {r['metric']:28s} {r['value']:.4f}")

    paths.ensure_dir(paths.OUT)
    out = os.path.join(paths.OUT, "catnap_transfer.csv")
    with open(out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["release", "metric", "value"],
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
