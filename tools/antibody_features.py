#!/usr/bin/env python3
"""Track 3d - do antibody sequence features predict neutralisation breadth?

Question: CATNAP measures how many strains each bnAb neutralises, and archives
the antibody heavy/light variable sequences. Is breadth explained by simple
sequence features - CDR3 length, VH/VL length, light-chain type? Germline
divergence is not computable from the archived data: `ab_germlines.txt` lists
gene names, not germline sequences.

Model: match each archived sequence to the CATNAP panel by name, take heavy and
light CDR3 lengths with a documented heuristic (between the last Cys before the
J-region motif WGxG / FGxG and that motif), and correlate each feature with
breadth (fraction of measured strains neutralised, 2025-04 panel). Spearman rho
with a permutation null and the minimal detectable rho at 80% power; the
strongest feature is re-checked after greedy 90%-k-mer clonal de-duplication
and within epitope classes.

Usage:
    python tools/antibody_features.py [--permutations 10000]

Outputs:
    outputs/antibody_features.csv, outputs/antibody_feature_summary.csv
"""
import argparse
import csv
import os
import re
import sys
import urllib.request

import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.bnab_coverage import THRESHOLD  # noqa: E402
from src.lib import paths  # noqa: E402

from bnab_real_panel import coarse_class, load_panel  # noqa: E402
from strain_features import min_detectable_rho  # noqa: E402

PANEL = os.path.join(paths.DATA, "catnap", "2025", "panel_matrix.csv")
SEQ_DIR = os.path.join(paths.DATA, "catnap", "antibody")
# Wayback captures of the LANL files (the live site is under maintenance).
# A year-prefixed stamp resolves to the closest capture, which cannot move
# earlier as new captures appear.
HEAVY_URL = ("https://web.archive.org/web/2024id_/https://www.hiv.lanl.gov"
             "/cgi-bin/common_code/download.cgi?/scratch/NEUTRALIZATION/heavy_seqs_aa.fasta")
LIGHT_URL = ("https://web.archive.org/web/2024id_/https://www.hiv.lanl.gov"
             "/cgi-bin/common_code/download.cgi?/scratch/NEUTRALIZATION/light_seqs_aa.fasta")
HEAVY_MOTIF = re.compile(r"[FW]G.G")
LIGHT_MOTIF = re.compile(r"FG.G")
KMER = 3
DEDUPE_CUT = 0.9
MIN_CLASS = 10
N_PERM = 10000
SEED = 0


def fetch(path: str, url: str, force: bool = False) -> str:
    """Download once into SEQ_DIR and return the local path."""
    local = os.path.join(SEQ_DIR, os.path.basename(path))
    if os.path.exists(local) and not force:
        return local
    paths.ensure_dir(SEQ_DIR)
    req = urllib.request.Request(url, headers={"User-Agent": "hiv_research-fetch/1.0"})
    with urllib.request.urlopen(req, timeout=180) as resp, open(local, "wb") as fh:
        fh.write(resp.read())
    return local


def parse_sequences(path: str, chain: str, known: set[str]) -> dict[str, str]:
    """Name -> sequence; the header repeats the name around an optional alias."""
    out: dict[str, str] = {}
    name = None
    for line in open(path):
        if line.startswith(">"):
            body = re.sub(rf"_{chain}_chain_variable_region_ImmDBID\d+$", "",
                          line[1:].strip())
            hits = [n for n in known if body.startswith(n + "_") or body == n]
            name = max(hits, key=len) if hits else None
        elif name:
            out[name] = out.get(name, "") + line.strip()
    return out


def cdr_length(seq: str, motif: re.Pattern) -> int | None:
    """Residues between the last Cys before the J motif and the motif (heuristic)."""
    last = None
    for last in motif.finditer(seq):
        pass
    if last is None:
        return None
    cys = seq.rfind("C", 0, last.start())
    return None if cys < 0 else last.start() - cys - 1


def feature_table(panel, heavy: dict[str, str], light: dict[str, str]) -> list[dict]:
    """One row per bnAb with breadth and sequence features."""
    measured, hit = panel.measured(), panel.ic50 < THRESHOLD
    rows = []
    for i, ab in enumerate(panel.bnabs):
        if ab not in heavy or not measured[i].any():
            continue
        rows.append({
            "bnab": ab,
            "breadth": float(hit[i][measured[i]].mean()),
            "n_measured": int(measured[i].sum()),
            "class": coarse_class(panel.classes[i]) or "",
            "vh_len": len(heavy[ab]),
            "vh_cdr3": cdr_length(heavy[ab], HEAVY_MOTIF),
            "vl_len": len(light[ab]) if ab in light else None,
            "vl_cdr3": cdr_length(light[ab], LIGHT_MOTIF) if ab in light else None,
        })
    return rows


def dedupe_by_kmer(rows: list[dict], seqs: dict[str, str], k: int = KMER,
                  cut: float = DEDUPE_CUT) -> list[dict]:
    """Greedy one-representative-per-cluster de-duplication on k-mer Jaccard."""
    kept, reps = [], []
    for row in rows:
        s = seqs[row["bnab"]]
        ks = {s[i:i + k] for i in range(len(s) - k + 1)}
        if all(len(ks & rep) / len(ks | rep) < cut for rep in reps):
            reps.append(ks)
            kept.append(row)
    return kept


def permutation_p(x, y, n_perm: int = N_PERM, seed: int = SEED) -> float:
    """Two-sided permutation p for the Spearman rho of x and y."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    observed = spearmanr(x, y).statistic
    rng = np.random.default_rng(seed)
    hits = sum(abs(spearmanr(x, rng.permutation(y)).statistic) >= abs(observed)
               for _ in range(n_perm))
    return (1 + hits) / (1 + n_perm)


def within_class_rho(rows: list[dict], feature: str) -> float:
    """Size-weighted mean of the within-class Spearman rhos."""
    groups: dict[str, list[dict]] = {}
    for r in rows:
        if r["class"]:
            groups.setdefault(r["class"], []).append(r)
    vals = [(spearmanr([r[feature] for r in g], [r["breadth"] for r in g]).statistic,
             len(g)) for g in groups.values() if len(g) >= MIN_CLASS]
    if not vals:
        return float("nan")
    weights = np.array([v[1] for v in vals], float)
    return float(np.average([v[0] for v in vals], weights=weights))


def run(permutations: int = N_PERM, seed: int = SEED) -> None:
    paths.ensure_dir(paths.OUT)
    panel = load_panel(PANEL)
    known = set(panel.bnabs)
    heavy = parse_sequences(fetch("heavy_seqs_aa.fasta", HEAVY_URL), "heavy", known)
    light = parse_sequences(fetch("light_seqs_aa.fasta", LIGHT_URL), "light", known)
    rows = feature_table(panel, heavy, light)
    if not rows:
        raise RuntimeError("no matched antibodies - is the CATNAP cache present?")

    with open(os.path.join(paths.OUT, "antibody_features.csv"), "w") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    summary = [{"metric": "n_bnabs", "value": len(rows)},
               {"metric": "min_detectable_rho",
                "value": min_detectable_rho(len(rows))}]
    for feature in ("vh_len", "vh_cdr3", "vl_len", "vl_cdr3"):
        sub = [r for r in rows if r[feature] is not None]
        rho = spearmanr([r[feature] for r in sub], [r["breadth"] for r in sub]).statistic
        summary.append({"metric": f"n_{feature}", "value": len(sub)})
        summary.append({"metric": f"rho_{feature}", "value": float(rho)})
        summary.append({"metric": f"p_{feature}",
                        "value": permutation_p([r[feature] for r in sub],
                                               [r["breadth"] for r in sub],
                                               permutations, seed)})
    deduped = dedupe_by_kmer(rows, heavy)
    summary.extend([
        {"metric": "n_deduped", "value": len(deduped)},
        {"metric": "rho_vh_len_deduped",
         "value": float(spearmanr([r["vh_len"] for r in deduped],
                                  [r["breadth"] for r in deduped]).statistic)},
        {"metric": "p_vh_len_deduped",
         "value": permutation_p([r["vh_len"] for r in deduped],
                                [r["breadth"] for r in deduped], permutations, seed)},
        {"metric": "rho_vh_len_within_class", "value": within_class_rho(rows, "vh_len")},
    ])
    with open(os.path.join(paths.OUT, "antibody_feature_summary.csv"), "w") as fh:
        writer = csv.DictWriter(fh, fieldnames=["metric", "value"], lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary)

    print(f"{len(rows)} bnAbs with breadth + heavy sequence; min detectable "
          f"|rho| {min_detectable_rho(len(rows)):.3f}")
    for r in summary[2:]:
        print(f"  {r['metric']:24s} {r['value']:.4f}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    run(permutations=args.permutations, seed=args.seed)


if __name__ == "__main__":
    main()
