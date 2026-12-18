#!/usr/bin/env python3
"""Track 3c - do per-strain Env features predict neutralisation resistance?

Question: the CATNAP panel measures how many bnAbs neutralise each virus. Is a
strain's resistance explained by simple Env features - PNGS (N-glycosylation
sequon) count, Env length, subtype - as the glycan-shield picture predicts?

Model: pair the 2025-04 CATNAP assay with the archived Env alignment (matching
each fasta record to the panel by its virus name) and the virus metadata table.
For each strain measured against at least MIN_ABS bnAbs, resistance is the
fraction of measured bnAbs with IC50 >= THRESHOLD. PNGS is counted as N-X-S/T
with X != P on the ungapped sequence. Associations are Spearman rho with a
permutation null; the minimal detectable rho at 80% power is reported so a
null is not confused with an underpowered test. Subtypes are compared with a
Kruskal-Wallis statistic and a permutation null.

Usage:
    python tools/strain_features.py [--min-abs 10] [--permutations 10000]

Outputs:
    outputs/strain_features.csv, outputs/strain_feature_summary.csv
"""
import argparse
import csv
import os
import re
import sys

import numpy as np
from scipy.stats import kruskal, spearmanr

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.lib import paths  # noqa: E402

from bnab_real_panel import THRESHOLD, load_panel  # noqa: E402

PANEL = os.path.join(paths.DATA, "catnap", "2025", "panel_matrix.csv")
SEQS = os.path.join(paths.DATA, "catnap", "2025", "raw", "2025_virseqs_aa.txt")
VIRUSES = os.path.join(paths.DATA, "catnap", "2025", "raw", "2025_viruses.txt")
MIN_ABS = 10
N_PERM = 10000
SEED = 0
PNGS_RE = re.compile(r"N[^P][ST]")


def match_strain(header: str, known: set[str]) -> str | None:
    """Panel strain named in a virseqs header like 'C.IN.2000.0013095_2_11.EF117267'."""
    return next((part for part in header.lstrip(">").strip().split(".") if part in known),
                None)


def read_sequences(path: str, known: set[str]) -> dict[str, str]:
    """Strain -> aligned Env sequence, keeping only records matched to the panel."""
    out: dict[str, str] = {}
    current = None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                current = match_strain(line, known)
            elif current:
                out[current] = out.get(current, "") + line.strip()
    return out


def pngs_count(seq: str) -> int:
    """N-X-S/T sequons (X != P) on the ungapped sequence."""
    return len(PNGS_RE.findall(seq.replace("-", "").replace(".", "")))


def strain_table(panel, seqs: dict[str, str], virus_meta: dict[str, dict],
                 min_abs: int = MIN_ABS) -> list[dict]:
    """One row per strain with a sequence and enough measured bnAbs."""
    measured, hit = panel.measured(), panel.ic50 < THRESHOLD
    rows = []
    for j, strain in enumerate(panel.strains):
        n = int(measured[:, j].sum())
        if strain not in seqs or n < min_abs:
            continue
        seq = seqs[strain].replace("-", "").replace(".", "")
        rows.append({"strain": strain, "n_abs": n,
                     "resistance": float((~hit[:, j][measured[:, j]]).mean()),
                     "pngs": pngs_count(seqs[strain]), "length": len(seq),
                     "subtype": virus_meta.get(strain, {}).get("Subtype", "")})
    return rows


def permutation_p(x, y, n_perm: int = N_PERM, seed: int = SEED) -> float:
    """Two-sided permutation p for the Spearman rho of x and y."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    observed = spearmanr(x, y).statistic
    rng = np.random.default_rng(seed)
    hits = sum(abs(spearmanr(x, rng.permutation(y)).statistic) >= abs(observed)
               for _ in range(n_perm))
    return (1 + hits) / (1 + n_perm)


def min_detectable_rho(n: int, power: float = 0.8, alpha: float = 0.05) -> float:
    """Smallest |rho| a two-sided correlation test reaches at the given power."""
    if n <= 4:
        return float("nan")
    return float(np.tanh((1.959964 + 0.841621) / np.sqrt(n - 3)))


def subtype_test(rows: list[dict], n_perm: int = N_PERM, seed: int = SEED) -> dict:
    """Kruskal-Wallis over subtypes with a permutation p (groups of >= MIN_GROUP)."""
    groups: dict[str, list[float]] = {}
    for r in rows:
        groups.setdefault(r["subtype"], []).append(r["resistance"])
    kept = [v for v in groups.values() if len(v) >= 10]
    if len(kept) < 2:
        return {"h": float("nan"), "p": float("nan"), "n_groups": len(kept)}
    observed = kruskal(*kept).statistic
    labels = np.array([r["subtype"] for r in rows])
    values = np.array([r["resistance"] for r in rows])
    keep_labels = {s for s, v in groups.items() if len(v) >= 10}
    mask = np.isin(labels, list(keep_labels))
    labels, values = labels[mask], values[mask]
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(n_perm):
        perm = rng.permutation(values)
        stat = kruskal(*[perm[labels == s] for s in sorted(keep_labels)]).statistic
        hits += stat >= observed
    return {"h": float(observed), "p": (1 + hits) / (1 + n_perm),
            "n_groups": len(kept)}


def run(min_abs: int = MIN_ABS, permutations: int = N_PERM, seed: int = SEED) -> None:
    paths.ensure_dir(paths.OUT)
    panel = load_panel(PANEL)
    seqs = read_sequences(SEQS, set(panel.strains))
    with open(VIRUSES) as fh:
        virus_meta = {r["---Virus name"]: r for r in csv.DictReader(fh, delimiter="\t")}
    rows = strain_table(panel, seqs, virus_meta, min_abs)
    if not rows:
        raise RuntimeError("no matched strains - run tools/fetch_catnap.py first")

    with open(os.path.join(paths.OUT, "strain_features.csv"), "w") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    resistance = [r["resistance"] for r in rows]
    summary = [{"metric": "n_strains", "value": len(rows)},
               {"metric": "min_abs", "value": min_abs},
               {"metric": "min_detectable_rho", "value": min_detectable_rho(len(rows))}]
    for feature in ("pngs", "length"):
        values = [r[feature] for r in rows]
        rho = spearmanr(values, resistance).statistic
        summary.append({"metric": f"rho_{feature}", "value": float(rho)})
        summary.append({"metric": f"p_{feature}",
                        "value": permutation_p(values, resistance, permutations, seed)})
    sub = subtype_test(rows, permutations, seed)
    summary.extend([{"metric": "subtype_h", "value": sub["h"]},
                    {"metric": "subtype_p", "value": sub["p"]},
                    {"metric": "subtype_groups", "value": sub["n_groups"]}])
    with open(os.path.join(paths.OUT, "strain_feature_summary.csv"), "w") as fh:
        writer = csv.DictWriter(fh, fieldnames=["metric", "value"], lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary)

    print(f"{len(rows)} strains, resistance mean "
          f"{np.mean(resistance):.3f} (range {min(resistance):.2f}-{max(resistance):.2f})")
    print(f"min detectable |rho| at 80% power: {min_detectable_rho(len(rows)):.3f}")
    for r in summary[3:]:
        print(f"  {r['metric']:12s} {r['value']:.4f}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--min-abs", type=int, default=MIN_ABS)
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    run(min_abs=args.min_abs, permutations=args.permutations, seed=args.seed)


if __name__ == "__main__":
    main()
