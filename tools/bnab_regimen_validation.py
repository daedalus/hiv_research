#!/usr/bin/env python3
"""Track 3f - validate the combination model against measured bnAb cocktails.

Question: Track 3 predicts a combination's coverage as the union of its members'
hits, but the only direct evidence has been pairs measured separately. CATNAP
also assays cocktails (regimens such as '10-1074+10E8+3BNC117'). Does the
measured cocktail equal the union of its components, and does the class-pair
redundancy matrix predict its deviation from independence?

Model: for each regimen whose components are all in the panel, restrict to
strains where the regimen and every component were measured. On them:
  concordance    = fraction of strains where the regimen hit equals the union
                   of component hits (the model's core assumption);
  excess         = union coverage - independence coverage
                   1 - prod(1 - breadth_c) (the redundancy);
  class_sum      = summed class-pair mean excess of the component pairs,
                   estimated from all separately measured pairs.
If class_sum predicts excess, the redundancy structure generalises to real
cocktails. Spearman with a permutation null and the minimal detectable rho.

Usage:
    python tools/bnab_regimen_validation.py

Outputs:
    outputs/bnab_regimen_validation.csv
"""
import itertools
import os
import re
import sys

import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.bnab_coverage import THRESHOLD  # noqa: E402
from src.lib import paths  # noqa: E402

from bnab_real_panel import coarse_class, load_panel, pair_rows  # noqa: E402
from strain_features import min_detectable_rho  # noqa: E402

PANEL = os.path.join(paths.DATA, "catnap", "2025", "panel_matrix.csv")
SEPARATOR = re.compile(r"[/+]")
MIN_COMMON = 30
SEED = 0
N_PERM = 10000


def regimen_components(name: str, known: set[str]) -> list[str] | None:
    """Components of a cocktail name, or None when one is not a panel antibody."""
    parts = [p for p in SEPARATOR.split(name) if p]
    if len(parts) < 2 or not all(p in known for p in parts):
        return None
    return parts


def class_means(rows: list[dict]) -> dict[str, float]:
    """Mean pair excess per unordered class pair."""
    groups: dict[str, list[float]] = {}
    for r in rows:
        groups.setdefault("|".join(sorted((r["a_class"], r["b_class"]))), []).append(r["excess"])
    return {key: float(np.mean(v)) for key, v in groups.items()}


def regimen_metrics(panel, regimen: str, components: list[str],
                    means: dict[str, float], min_common: int = MIN_COMMON) -> dict | None:
    """Concordance, redundancy excess and the class-sum prediction for one regimen."""
    idx = [panel.bnabs.index(regimen)] + [panel.bnabs.index(c) for c in components]
    common = panel.measured()[idx].all(axis=0)
    n = int(common.sum())
    if n < min_common:
        return None
    hit = panel.ic50[idx][:, common] < THRESHOLD
    regimen_hit, component_hit = hit[0], hit[1:]
    union = component_hit.any(axis=0)
    independence = 1.0 - np.prod(1.0 - component_hit.mean(axis=1))
    classes = [coarse_class(panel.classes[i]) or "unknown" for i in idx[1:]]
    class_sum_value = sum(
        means.get("|".join(sorted((classes[a], classes[b]))), 0.0)
        for a, b in itertools.combinations(range(len(components)), 2))
    return {"regimen": regimen, "k": len(components), "n": n,
            "concordance": float((regimen_hit == union).mean()),
            "regimen_coverage": float(regimen_hit.mean()),
            "union_coverage": float(union.mean()),
            "independence": float(independence),
            "excess_union": float(union.mean() - independence),
            "excess_measured": float(regimen_hit.mean() - independence),
            "class_sum": float(class_sum_value)}


def run(seed: int = SEED, n_perm: int = N_PERM) -> None:
    paths.ensure_dir(paths.OUT)
    panel = load_panel(PANEL)
    known = set(panel.bnabs)
    means = class_means(pair_rows(panel))
    rows = []
    for name in panel.bnabs:
        components = regimen_components(name, known)
        if components:
            r = regimen_metrics(panel, name, components, means)
            if r:
                rows.append(r)
    if not rows:
        raise RuntimeError("no measurable regimens - is the CATNAP matrix complete?")

    with open(os.path.join(paths.OUT, "bnab_regimen_validation.csv"), "w") as fh:
        keys = list(rows[0])
        fh.write(",".join(keys) + "\n")
        for r in rows:
            fh.write(",".join(r[k] if isinstance(r[k], str) else f"{r[k]:.6g}"
                             for k in keys) + "\n")

    class_sum_values = np.array([r["class_sum"] for r in rows])
    concordance = np.array([r["concordance"] for r in rows])
    print(f"{len(rows)} regimens: concordance {concordance.mean():.3f} "
          f"(sd {concordance.std():.3f}); min detectable |rho| "
          f"{min_detectable_rho(len(rows)):.3f}")
    for target in ("excess_union", "excess_measured"):
        values = np.array([r[target] for r in rows])
        rho = float(spearmanr(values, class_sum_values).statistic)
        rng = np.random.default_rng(seed)
        null = np.array([spearmanr(values, rng.permutation(class_sum_values)).statistic
                         for _ in range(n_perm)])
        p = (1 + np.sum(np.abs(null) >= abs(rho))) / (1 + len(null))
        print(f"{target}: mean {values.mean():+.4f} (sd {values.std():.4f}); "
              f"class_sum rho {rho:+.3f}, permutation p {p:.4f}; MAE "
              f"{np.abs(class_sum_values - values).mean():.4f} vs "
              f"{np.abs(values).mean():.4f} for 0")


def main() -> None:
    import argparse

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--permutations", type=int, default=N_PERM)
    args = ap.parse_args()
    run(seed=args.seed, n_perm=args.permutations)


if __name__ == "__main__":
    main()
