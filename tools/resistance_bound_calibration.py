#!/usr/bin/env python3
"""Where measured CATNAP pairs sit between the resistance bounds.

Question: for a bnAb pair, the measured strain union lies between full sharing
of resistance (the lower end, max of the breadths) and independence (the upper
end, 1 - (1-b_a)(1-b_b)). Which assumption does the measured data support, and
does it depend on epitope class? Note this interval is not resistance_bounds()'
Frechet bracket: it compares the two classical coupling assumptions directly.

Method: for a bnAb pair with breadths b_a, b_b and measured union u, the
interval [max(b_a,b_b), 1-(1-b_a)(1-b_b)] runs from full sharing to
independence. Position = (u - max) / (independence - max), in [0, 1]: 0 is full sharing,
1 is independence. Reported as the median position of
same-class minus different-class pairs, with a class-label permutation null.

Usage:
    python tools/resistance_bound_calibration.py [--permutations 2000]

Outputs:
    outputs/resistance_bound_calibration.csv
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

import bnab_real_panel as brp  # noqa: E402
from src.bnab_coverage import load_matrix  # noqa: E402
from src.lib import paths  # noqa: E402

PANEL = os.path.join(paths.DATA, "catnap", "panel_matrix.csv")
MIN_STRAINS, MIN_COMMON = brp.MIN_STRAINS, brp.MIN_COMMON
N_PERM = 2000
SEED = 0


def position(breadth_a: float, breadth_b: float, union: float) -> float:
    """Where the union sits between full sharing (0) and independence (1)."""
    independence = 1.0 - (1.0 - breadth_a) * (1.0 - breadth_b)
    shared = max(breadth_a, breadth_b)
    if independence - shared <= 0.0:
        return float("nan")
    return (union - shared) / (independence - shared)


def pair_positions(panel, cutoff: float = 10.0) -> list[dict]:
    """One row per comparable pair: bnAb ids, class relation, position."""
    measured = panel.measured()
    hit = panel.ic50 < cutoff
    eligible = [i for i in range(len(panel.bnabs))
                if measured[i].sum() >= MIN_STRAINS
                and brp.coarse_class(panel.classes[i])]
    rows = []
    for ai in range(len(eligible)):
        for bi in range(ai + 1, len(eligible)):
            a, b = eligible[ai], eligible[bi]
            common = measured[a] & measured[b]
            if common.sum() < MIN_COMMON:
                continue
            ba = float(hit[a, common].mean())
            bb = float(hit[b, common].mean())
            union = float((hit[a, common] | hit[b, common]).mean())
            pos = position(ba, bb, union)
            if np.isnan(pos):
                continue
            rows.append({"a": a, "b": b, "a_name": panel.bnabs[a],
                         "b_name": panel.bnabs[b],
                         "a_class": brp.coarse_class(panel.classes[a]),
                         "b_class": brp.coarse_class(panel.classes[b]),
                         "same": brp.coarse_class(panel.classes[a])
                                 == brp.coarse_class(panel.classes[b]),
                         "position": pos})
    return rows


def median_difference(rows: list[dict], class_rel: dict[int, str] | None = None
                      ) -> float:
    """Median position of same-class pairs minus different-class pairs."""
    if class_rel is None:
        same = np.array([r["same"] for r in rows])
    else:
        same = np.array([class_rel[r["a"]] == class_rel[r["b"]] for r in rows])
    pos = np.array([r["position"] for r in rows])
    if not same.any() or same.all():
        return float("nan")
    return float(np.median(pos[same]) - np.median(pos[~same]))


def permutation_p(rows: list[dict], observed: float, n_perm: int = N_PERM,
                  seed: int = SEED) -> tuple[float, float]:
    """(two-sided p, null sd) under class-label permutations."""
    rng = np.random.default_rng(seed)
    ids = sorted({r["a"] for r in rows} | {r["b"] for r in rows})
    classes = {}
    for r in rows:
        classes[r["a"]], classes[r["b"]] = r["a_class"], r["b_class"]
    labels = [classes[i] for i in ids]
    null = np.empty(n_perm)
    for k in range(n_perm):
        shuffled = dict(zip(ids, rng.permutation(labels)))
        null[k] = median_difference(rows, shuffled)
    p = (1 + np.sum(np.abs(null) >= abs(observed))) / (1 + len(null))
    return float(p), float(np.nanstd(null))


def _write_csv(name: str, rows: list[dict]) -> str:
    path = os.path.join(paths.OUT, name)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (v if isinstance(v, str) else f"{v:.6g}")
                        for k, v in r.items()})
    return path


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--panel", default=PANEL)
    args = ap.parse_args()
    paths.ensure_dir(paths.OUT)
    rows = pair_positions(load_matrix(args.panel))
    observed = median_difference(rows)
    p, sd = permutation_p(rows, observed, args.permutations)
    same = np.array([r["same"] for r in rows])
    pos = np.array([r["position"] for r in rows])
    out = [{"variant": "all", "n_pairs": len(rows), "n_same": int(same.sum()),
            "median_same": float(np.median(pos[same])),
            "median_diff": float(np.median(pos[~same])),
            "difference": observed, "perm_p": p, "null_sd": sd},
           {"variant": "same_at_independence", "n_pairs": int(same.sum()),
            "n_same": int(np.sum(pos[same] >= 1.0)),
            "median_same": float("nan"), "median_diff": float("nan"),
            "difference": float("nan"), "perm_p": float("nan"),
            "null_sd": float("nan")},
           {"variant": "diff_at_independence", "n_pairs": int((~same).sum()),
            "n_same": int(np.sum(pos[~same] >= 1.0)),
            "median_same": float("nan"), "median_diff": float("nan"),
            "difference": float("nan"), "perm_p": float("nan"),
            "null_sd": float("nan")}]
    for r in out:
        print(f"{r['variant']:20s} n {r['n_pairs']:5d}  median same "
              f"{r['median_same']:6.3f}  diff {r['median_diff']:6.3f}  "
              f"difference {r['difference']:+.3f}  p {r['perm_p']:.4f}")
    print(f"wrote {_write_csv('resistance_bound_calibration.csv', out)}")


if __name__ == "__main__":
    main()
