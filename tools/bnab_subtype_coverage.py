#!/usr/bin/env python3
"""Track 3d - subtype-resolved bnAb coverage on the real CATNAP panel.

Question: Track 3 ranks bnAbs on the whole neutralisation panel, but HIV-1
subtypes are unevenly distributed worldwide and a bnAb need not cover them
equally. Is an epitope class's coverage subtype-specific, and does the panel's
own strain composition misstate global coverage?

Model: cells are bnAb x strain neutralisation calls (IC50 < THRESHOLD). For
each class x subtype family the contrast is paired within bnAb: a bnAb
contributes (hit rate on the family) - (hit rate on subtype B) only when
measured on at least MIN_ABS strains of both, so the bnAb mix cancels. A
Mantel-Haenszel variant stratifies strains by overall resistance: strain
difficulty cannot carry the contrast by itself. The permutation null shuffles
subtype labels among strains, keeping each strain's whole column (its
difficulty and its bnAb pattern); the reported CI is the normal approximation
over bnAbs. Reference-weighted breadth replaces the panel's family mix by the
LANL HIV-DB Nextstrain frequencies (renormalised over the families the bnAb
was measured on), so a bnAb's global coverage is comparable to its panel
number. BH q-values control the class x family multiplicity.

Usage:
    python tools/bnab_subtype_coverage.py [--panel PATH] [--viruses PATH]
        [--permutations 1000] [--seed 0] [--one-per-patient]

Outputs:
    outputs/bnab_subtype_coverage.csv (class x family cells),
    outputs/bnab_reference_coverage.csv (per bnAb),
    outputs/bnab_subtype_summary.csv (per class)
"""
import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.bnab_coverage import THRESHOLD, Panel, load_matrix  # noqa: E402
from src.lib import paths  # noqa: E402

import bnab_real_panel as br  # noqa: E402
from lanl_reference_weights import (family, load_panel,  # noqa: E402
                                   reference_weights)

PANEL = os.path.join(paths.DATA, "catnap", "2025", "panel_matrix.csv")
VIRUSES = os.path.join(paths.DATA, "catnap", "2025", "raw", "2025_viruses.txt")
LANL_PANEL = os.path.join(paths.DATA, "nextstrain_lanl", "env_panel.tsv")
BASELINE = "B"
FAMILIES = ("C", "A", "01_AE", "02_AG", "D", "G", "07_BC", "08_BC", "F")
MIN_ABS = 10   # measured strains per side for one bnAb to count
MIN_PAIRS = 5  # bnAbs needed before a cell is reported
N_BINS = 10    # difficulty strata
N_PERM = 1000
SEED = 0


def virus_subtypes(path: str) -> dict[str, str | None]:
    """CATNAP virus metadata: strain -> subtype family (None when unresolvable)."""
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    name_col = next(c for c in rows[0] if "Virus name" in c)
    return {r[name_col]: family(r.get("Subtype", "")) for r in rows}


def virus_patients(path: str) -> dict[str, str]:
    """CATNAP virus metadata: strain -> patient key (the strain if unknown)."""
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    name_col = next(c for c in rows[0] if "Virus name" in c)
    return {r[name_col]: r.get("Patient code(ID)") or r[name_col] for r in rows}


def collapse_patients(panel, patient_of: dict[str, str]):
    """Keep the first virus per patient, in panel column order.

    Multi-clonal viruses from one patient are not independent samples, so
    this is the conservative version of every strain-counted statistic.
    """
    seen, keep = set(), []
    for j, strain in enumerate(panel.strains):
        key = patient_of.get(strain) or strain
        if key in seen:
            continue
        seen.add(key)
        keep.append(j)
    return Panel(panel.bnabs, panel.classes,
                 [panel.strains[j] for j in keep],
                 panel.ic50[:, keep], panel.strain_epitopes[keep])


def load_inputs(panel_path: str = PANEL, viruses_path: str = VIRUSES,
                one_per_patient: bool = False):
    """(panel, strain subtype array, bnAb -> coarse class) from the CATNAP files."""
    panel = load_matrix(panel_path)
    if one_per_patient:
        panel = collapse_patients(panel, virus_patients(viruses_path))
    subtype_of = virus_subtypes(viruses_path)
    subtypes = np.array([subtype_of.get(s) or "" for s in panel.strains])
    classes = {b: br.coarse_class(t) for b, t in zip(panel.bnabs, panel.classes)}
    return panel, subtypes, classes


def strain_difficulty(hit, measured) -> np.ndarray:
    """Per strain: fraction of its measured bnAbs that fail to neutralise."""
    n = measured.sum(axis=0)
    return 1 - (hit & measured).sum(axis=0) / np.maximum(n, 1)


def difficulty_bins(difficulty: np.ndarray, n_bins: int = N_BINS) -> np.ndarray:
    """Quantile bin index per strain (0..n_bins-1), ties kept together."""
    edges = np.quantile(difficulty, np.linspace(0, 1, n_bins + 1))
    return np.clip(np.searchsorted(edges, difficulty, side="right") - 1,
                   0, n_bins - 1)


def paired_diff(hit, measured, idx, cols_f, cols_b,
                min_abs: int = MIN_ABS) -> np.ndarray:
    """Per-bnAb (rate on cols_f - rate on cols_b) where both sides have data."""
    diffs = []
    for i in idx:
        mf, mb = measured[i, cols_f], measured[i, cols_b]
        if mf.sum() < min_abs or mb.sum() < min_abs:
            continue
        diffs.append(hit[i, cols_f][mf].mean() - hit[i, cols_b][mb].mean())
    return np.array(diffs, dtype=float)


def summarize(diffs: np.ndarray) -> dict:
    """Mean, normal-approximation CI and sign count of paired differences."""
    n = len(diffs)
    nan = float("nan")
    if n == 0:
        return {"n_abs": 0, "mean": nan, "se": nan, "ci_low": nan,
                "ci_high": nan, "frac_pos": nan}
    mean = float(diffs.mean())
    se = float(diffs.std(ddof=1) / np.sqrt(n)) if n > 1 else nan
    return {"n_abs": n, "mean": mean, "se": se,
            "ci_low": mean - 1.96 * se if n > 1 else nan,
            "ci_high": mean + 1.96 * se if n > 1 else nan,
            "frac_pos": float((diffs > 0).mean())}


def mh_paired_diff(hit, measured, idx, cols_f, cols_b, bin_of) -> float:
    """Difficulty-stratified paired difference (Mantel-Haenszel style).

    Within each difficulty bin each bnAb's (rate_f - rate_b) is weighted by
    the smaller of its two measured counts, so well-measured strata carry
    more; bins without both families contribute nothing.
    """
    num = den = 0.0
    for d in np.unique(bin_of):
        cf = cols_f[bin_of[cols_f] == d]
        cb = cols_b[bin_of[cols_b] == d]
        if len(cf) == 0 or len(cb) == 0:
            continue
        for i in idx:
            mf, mb = measured[i, cf], measured[i, cb]
            if mf.sum() == 0 or mb.sum() == 0:
                continue
            w = min(mf.sum(), mb.sum())
            num += w * (hit[i, cf][mf].mean() - hit[i, cb][mb].mean())
            den += w
    return num / den if den else float("nan")


def permutation_p(hit, measured, subtypes, idx, fam, observed,
                  n_perm: int = N_PERM, seed: int = SEED,
                  min_abs: int = MIN_ABS, baseline: str = BASELINE) -> float:
    """Two-sided p: shuffle subtype labels among strains, keep each column.

    Both sides of the contrast move with the shuffled labels, so the null
    keeps the strain set, its difficulty structure and every bnAb pattern.
    """
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(n_perm):
        shuffled = subtypes[rng.permutation(len(subtypes))]
        cols_f = np.flatnonzero(shuffled == fam)
        cols_b = np.flatnonzero(shuffled == baseline)
        diffs = paired_diff(hit, measured, idx, cols_f, cols_b, min_abs)
        value = diffs.mean() if diffs.size else 0.0
        hits += abs(value) >= abs(observed)
    return (1 + hits) / (1 + n_perm)


def reference_breadth(hit_row, measured_row, subtypes, weights,
                      min_abs: int = MIN_ABS) -> float:
    """Hit fraction renormalised over families with enough measured strains.

    Families absent from the panel drop their weight instead of counting as
    zero coverage; with nothing usable it falls back to the plain breadth.
    """
    num = den = 0.0
    for fam, w in weights.items():
        if w <= 0:
            continue
        cols = np.flatnonzero(subtypes == fam)
        m = measured_row[cols]
        if m.sum() < min_abs:
            continue
        num += w * hit_row[cols][m].mean()
        den += w
    if den == 0:
        return float(hit_row[measured_row].mean()) if measured_row.any() else float("nan")
    return num / den


def coverage_table(panel, subtypes, classes, weights,
                   min_abs: int = MIN_ABS) -> list[dict]:
    """One row per measured bnAb: panel breadth vs LANL-reference breadth."""
    hit, measured = panel.ic50 < THRESHOLD, panel.measured()
    rows = []
    for i, bnab in enumerate(panel.bnabs):
        m = measured[i]
        if m.sum() < min_abs:
            continue
        rows.append({"bnab": bnab, "class": classes[bnab] or "",
                     "n_measured": int(m.sum()),
                     "breadth_panel": float(hit[i][m].mean()),
                     "breadth_lanl": reference_breadth(hit[i], m, subtypes,
                                                      weights, min_abs),
                     "n_families": int(len({t for t in subtypes[m] if t}))})
    return rows


def bh_adjust(pvalues: list[float]) -> list[float]:
    """Benjamini-Hochberg q-values, order restored."""
    p = np.asarray(pvalues, dtype=float)
    m = len(p)
    if m == 0:
        return []
    order = np.argsort(p)
    q = np.minimum.accumulate((p[order] * m / np.arange(1, m + 1))[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.clip(q, 0, 1)
    return out.tolist()


def cell_rows(panel, subtypes, classes, bin_of, n_perm: int,
              seed: int) -> list[dict]:
    """Class x family table with the paired, stratified and null statistics."""
    hit, measured = panel.ic50 < THRESHOLD, panel.measured()
    rows = []
    for cname in sorted({c for c in classes.values() if c}):
        idx = [i for i, b in enumerate(panel.bnabs) if classes[b] == cname]
        cols_b = np.flatnonzero(subtypes == BASELINE)
        for fam in FAMILIES:
            cols_f = np.flatnonzero(subtypes == fam)
            if len(cols_f) == 0 or len(cols_b) == 0:
                continue
            diffs = paired_diff(hit, measured, idx, cols_f, cols_b)
            if diffs.size < MIN_PAIRS:
                continue
            s = summarize(diffs)
            rows.append({
                "class": cname, "family": fam, "n_abs": s["n_abs"],
                "n_strains": len(cols_f), "diff_mean": s["mean"],
                "diff_se": s["se"], "ci_low": s["ci_low"],
                "ci_high": s["ci_high"], "frac_pos": s["frac_pos"],
                "mh_diff": mh_paired_diff(hit, measured, idx, cols_f, cols_b,
                                          bin_of),
                "perm_p": permutation_p(hit, measured, subtypes, idx, fam,
                                        s["mean"], n_perm, seed)})
    for row, q in zip(rows, bh_adjust([r["perm_p"] for r in rows])):
        row["bh_q"] = q
    return rows


def summary_rows(coverage: list[dict]) -> list[dict]:
    """Per class: mean panel and LANL breadth and their paired difference."""
    out = []
    for cname in sorted({r["class"] for r in coverage if r["class"]}):
        subset = [r for r in coverage if r["class"] == cname]
        delta = np.array([r["breadth_lanl"] - r["breadth_panel"]
                          for r in subset])
        s = summarize(delta)
        out.append({"class": cname, "n_abs": s["n_abs"],
                    "breadth_panel": float(np.mean([r["breadth_panel"]
                                                    for r in subset])),
                    "breadth_lanl": float(np.mean([r["breadth_lanl"]
                                                   for r in subset])),
                    "delta_mean": s["mean"], "delta_ci_low": s["ci_low"],
                    "delta_ci_high": s["ci_high"]})
    return out


def write_rows(rows: list[dict], path: str) -> None:
    with open(path, "w") as fh:
        keys = list(rows[0])
        fh.write(",".join(keys) + "\n")
        for row in rows:
            fh.write(",".join(
                row[k] if isinstance(row[k], str) else f"{row[k]:.6g}"
                for k in keys) + "\n")


def report(cells: list[dict], summary: list[dict]) -> None:
    print("\nclass x family paired contrasts vs B (hit-rate difference):")
    for r in sorted(cells, key=lambda r: r["diff_mean"]):
        print(f"  {r['class']:18s} {r['family']:6s} n_abs={r['n_abs']:3d} "
              f"diff {r['diff_mean']:+.3f} [{r['ci_low']:+.3f}, "
              f"{r['ci_high']:+.3f}] mh {r['mh_diff']:+.3f} "
              f"p {r['perm_p']:.4f} q {r['bh_q']:.4f}")
    print("\nreference-weighted breadth (LANL composition - panel composition):")
    for r in sorted(summary, key=lambda r: r["delta_mean"]):
        print(f"  {r['class']:18s} n={r['n_abs']:3d} panel {r['breadth_panel']:.3f} "
              f"LANL {r['breadth_lanl']:.3f} delta {r['delta_mean']:+.3f} "
              f"[{r['delta_ci_low']:+.3f}, {r['delta_ci_high']:+.3f}]")


def run(panel_path: str = PANEL, viruses_path: str = VIRUSES,
        n_perm: int = N_PERM, seed: int = SEED,
        one_per_patient: bool = False) -> None:
    paths.ensure_dir(paths.OUT)
    panel, subtypes, classes = load_inputs(panel_path, viruses_path,
                                           one_per_patient)
    weights = reference_weights(load_panel(LANL_PANEL))
    hit, measured = panel.ic50 < THRESHOLD, panel.measured()
    bin_of = difficulty_bins(strain_difficulty(hit, measured))
    n_sub = int((subtypes != "").sum())
    print(f"panel {len(panel.bnabs)} bnAbs x {len(panel.strains)} strains, "
          f"{n_sub} with a subtype family; {len(weights)} LANL reference families")
    cells = cell_rows(panel, subtypes, classes, bin_of, n_perm, seed)
    coverage = coverage_table(panel, subtypes, classes, weights)
    summary = summary_rows(coverage)
    report(cells, summary)
    write_rows(cells, os.path.join(paths.OUT, "bnab_subtype_coverage.csv"))
    write_rows(coverage, os.path.join(paths.OUT, "bnab_reference_coverage.csv"))
    write_rows(summary, os.path.join(paths.OUT, "bnab_subtype_summary.csv"))
    print(f"\nwrote bnab_subtype_coverage.csv, bnab_reference_coverage.csv, "
          f"bnab_subtype_summary.csv to {paths.OUT}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--panel", default=PANEL)
    ap.add_argument("--viruses", default=VIRUSES)
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--one-per-patient", action="store_true",
                    help="collapse multi-clonal viruses to one per patient")
    args = ap.parse_args()
    run(args.panel, args.viruses, args.permutations, args.seed,
        args.one_per_patient)


if __name__ == "__main__":
    main()
