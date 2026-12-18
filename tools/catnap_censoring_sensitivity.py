#!/usr/bin/env python3
"""Does CATNAP IC50 censoring drive the bnAb class-redundancy contrast?

Question: the panel stores censored IC50s at their bounds ("<.05" -> 0.05,
">50" -> 50). At the 10 ug/mL cutoff a bound can fail to decide the hit call:
">x" with x < 10 (the true value could be on either side) or "<x" with x > 10.
Every coverage statistic silently reads these optimistically. Does the
same-class redundancy contrast survive the pessimistic reading?

Method: count the ambiguous measurements, impute the ambiguous panel cells as
resistant (20 ug/mL), and rerun the documented pair-excess contrast (breadth
matching, class-label permutations, bnAb jackknife). The unmodified panel is
the control and must reproduce -0.0272.

Usage:
    python tools/catnap_censoring_sensitivity.py [--permutations 2000]

Outputs:
    outputs/catnap_censoring_sensitivity.csv
"""
from __future__ import annotations

import argparse
import csv
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tools"))

import bnab_real_panel as brp  # noqa: E402
from src.lib import paths  # noqa: E402

LONG_PATH = os.path.join(paths.DATA, "catnap", "ic50_long.csv")
CUTOFF = 10.0
RESISTANT = 20.0
N_PERM = 2000


def ambiguous_mask(df: pd.DataFrame, cutoff: float = CUTOFF) -> pd.Series:
    """Measurements whose censored bound cannot decide the hit call at cutoff."""
    censor, value = df["censoring"], df["ic50"]
    return ((censor == "lt") & (value > cutoff)) | \
           ((censor == "gt") & (value < cutoff))


def impute_resistant(ic50: np.ndarray, cells, value: float = RESISTANT
                     ) -> np.ndarray:
    """Copy of ``ic50`` with the given (row, col) cells set to ``value``."""
    out = ic50.copy()
    for a, s in cells:
        out[a, s] = value
    return out


def _write_csv(name: str, rows: list[dict]) -> str:
    path = os.path.join(paths.OUT, name)
    keys: list[str] = []
    for r in rows:
        keys.extend(k for k in r if k not in keys)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (v if isinstance(v, str) else f"{v:.6g}")
                        for k, v in r.items()})
    return path


def _contrast(panel, n_perm: int) -> dict:
    rows = brp.pair_rows(panel)
    labels = {i: brp.coarse_class(panel.classes[i])
              for i in {r["a"] for r in rows} | {r["b"] for r in rows}}
    null = brp.permutation_null(rows, labels, n_perm, brp.SEED)
    _, se = brp.jackknife_contrast(rows, sorted(labels))
    return {"contrast": brp.matched_contrast(rows), "jack_se": se,
            "null_mean": float(null.mean()), "null_sd": float(null.std())}


def ranking_rows(panel, cells) -> list[dict]:
    """k=2/k=3 durability winners under the optimistic and pessimistic bounds.

    The documented ranking rule (tools/bnab_real_cocktails.py) is re-run after
    resolving every ambiguous cell at each bound, so the spread is the
    censoring-identifiability range of the pick.
    """
    import bnab_real_cocktails as rc

    out = []
    for tag, value in (("optimistic", 0.01), ("pessimistic", RESISTANT)):
        p = type(panel)(panel.bnabs, panel.classes, panel.strains,
                        impute_resistant(panel.ic50, cells, value),
                        panel.strain_epitopes)
        wp = rc.working_panel(p)
        breadth = np.array([wp.breadth(i) for i in range(len(wp.bnabs))])
        order = np.argsort(-breadth)
        for k in (2, 3):
            pool = order[:rc.pool_size(len(wp.bnabs), k)]
            rows, _ = rc.rank(wp, pool, k)
            dur, cov, _, combo = rows[0]
            out.append({"variant": tag, "k": k,
                        "winner": "+".join(wp.bnabs[i] for i in combo),
                        "durability": dur, "coverage": cov})
    return out


def run(n_perm: int = N_PERM, ranking: bool = False) -> list[dict]:
    panel = brp.load_panel()
    base = _contrast(panel, n_perm)
    df = pd.read_csv(LONG_PATH)
    amb = df[ambiguous_mask(df)]
    ab_idx = {a: i for i, a in enumerate(panel.bnabs)}
    s_idx = {s: i for i, s in enumerate(panel.strains)}
    cells = [(ab_idx[a], s_idx[v]) for a, v in zip(amb["antibody"], amb["virus"])
             if a in ab_idx and v in s_idx]
    worst = (pd.Series([a for a, _ in cells]).value_counts().head(3)
             if cells else pd.Series(dtype=int))
    measured = panel.measured()
    pessimistic = brp.Panel(panel.bnabs, panel.classes, panel.strains,
                            impute_resistant(panel.ic50, cells),
                            panel.strain_epitopes)
    pess = _contrast(pessimistic, n_perm)
    rows = [{"variant": "control (as stored)", **base},
            {"variant": "pessimistic (ambiguous -> resistant)", **pess},
            {"variant": "ambiguous cells", "contrast": float("nan"),
             "jack_se": float("nan"), "null_mean": float("nan"),
             "null_sd": float("nan"), "cells": len(cells),
             "bnabs": len({a for a, _ in cells}),
             "strains": len({s for _, s in cells}),
             "note": "gt bound below the cutoff, or lt bound above it"}]
    for a, n in worst.items():
        n_meas = max(int(measured[a].sum()), 1)
        rows.append({"variant": f"worst bnAb {panel.bnabs[a]}",
                     "contrast": float("nan"), "jack_se": float("nan"),
                     "null_mean": float("nan"), "null_sd": float("nan"),
                     "cells": int(n), "bnabs": n_meas, "strains": float("nan"),
                     "note": f"max breadth shift {n / n_meas:.3f}"})
    if ranking:
        rows += ranking_rows(panel, cells)
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--ranking", action="store_true",
                    help="also re-run the durability ranking at both bounds (slow)")
    args = ap.parse_args()
    paths.ensure_dir(paths.OUT)
    rows = run(args.permutations, ranking=args.ranking)
    for r in rows:
        if "winner" in r:
            print(f"{r['variant']:42s} k={r['k']} {'+'.join(r['winner'].split('+')):32s} "
                  f"durability {r['durability']:.4f} coverage {r['coverage']:.4f}")
        elif np.isnan(r["contrast"]):
            print(f"{r['variant']:42s} cells {r['cells']} of {r['bnabs']} "
                  f"- {r['note']}")
        else:
            print(f"{r['variant']:42s} contrast {r['contrast']:+.4f} "
                  f"se {r['jack_se']:.4f} null {r['null_mean']:+.4f} "
                  f"+/- {r['null_sd']:.4f}")
    print(f"wrote {_write_csv('catnap_censoring_sensitivity.csv', rows)}")


if __name__ == "__main__":
    main()
