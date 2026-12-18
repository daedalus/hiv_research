#!/usr/bin/env python3
"""Untargeted vulnerability patches: conserved, exposed, glycan-accessible, no bnAb.

Priority 1 deliverable from docs/research_brief.md §3: "conserved accessible
patches with no known bnAb class". Uses only local, already-derived data:
  - the fair universe from outputs/env_vulnerability.csv (Track 1b: per HxB2
    position cluster robustness, relative SASA, region);
  - Env-antibody contact positions from every annotated Env-Fab complex in
    data/complexes/ (src.lib.structure.contacts_for_structure);
  - glycan occlusion from 4NCO (tools/labelfree_structural_score.py).
A position is a candidate when it is robustly conserved (>= ROBUST_THRESH),
exposed (>= EXPOSED_THRESH), not glycan-occluded (<= MAX_OCCLUSION) and not in
any known bnAb footprint. Candidates are clustered into patches (contiguous
HxB2 positions, gap <= PATCH_GAP).

Controls:
  - positive control: known footprint positions must have a higher
    exposure*robustness rank than non-footprint positions (AUC);
  - seeded permutation of the footprint label (same count, positions with
    rel_sasa >= EXPOSED_THRESH): p for the best candidate score and for the
    number of candidates.

Usage:
    python tools/env_untargeted_atlas.py [--permutations 1000]
Outputs:
    outputs/env_untargeted_atlas.csv    per position with all components
    outputs/env_untargeted_patches.csv  candidate patches, best first
"""
from __future__ import annotations

import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tools"))

from src.lib import env, paths, structure  # noqa: E402
import labelfree_structural_score as lfs  # noqa: E402

ROBUST_THRESH = env.ROBUST_THRESH
EXPOSED_THRESH = env.EXPOSED_THRESH
MAX_OCCLUSION = 0.5
PATCH_GAP = 3
SEED = 0


def candidate_score(robustness, exposure, occlusion, contact):
    """Label-free score per position: conserved x exposed x clear x untargeted."""
    return (np.asarray(robustness) * np.asarray(exposure)
            * (1.0 - np.asarray(occlusion)) * (1.0 - np.asarray(contact)))


def patches(positions, gap=PATCH_GAP):
    """Split sorted positions into contiguous patches (consecutive gap <= gap)."""
    out = []
    for pos in sorted(positions):
        if out and pos - out[-1][-1] <= gap:
            out[-1].append(pos)
        else:
            out.append([pos])
    return out


def footprint_union(ref):
    """Union of HxB2 contact positions over the annotated complexes."""
    contact, used = set(), []
    for path in sorted(glob.glob(os.path.join(paths.DATA, "complexes", "*.pdb"))):
        try:
            pdb_id, hits, partners = structure.contacts_for_structure(path, ref)
        except (KeyError, ValueError, OSError):
            continue
        if partners and hits:
            contact |= hits
            used.append(pdb_id)
    return contact, used


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--permutations", type=int, default=1000)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    paths.ensure_dir(paths.OUT)

    ref = env.load_or_fetch_hxb2()[1]
    universe = env.load_fair_universe().set_index("hxb2_pos")
    contact, used = footprint_union(ref)
    glycan = lfs.score_table(lfs.env_residues(lfs.PDB_PATH, ref), ref)
    print(f"fair universe {len(universe)} positions; complexes used {len(used)}; "
          f"footprint positions {len(contact)}")

    table = universe.join(glycan[["occlusion"]], how="inner")
    table["contact"] = table.index.isin(contact).astype(int)
    table["candidate_score"] = candidate_score(
        table["cluster_robustness"], table["rel_sasa"],
        table["occlusion"], table["contact"])
    table.to_csv(os.path.join(paths.OUT, "env_untargeted_atlas.csv"),
                 index_label="hxb2_pos")

    # positive control: the footprint positions should rank high on
    # exposure*robustness, or the contact set or the universe is broken
    from src.lib import stats
    rank_score = table["rel_sasa"] * table["cluster_robustness"]
    control_auc = stats.rank_auc(rank_score.to_numpy(), table["contact"].to_numpy())
    print(f"positive control: AUC(exposure*robustness | contact) = {control_auc:.3f}")

    eligible = table[table["rel_sasa"] >= EXPOSED_THRESH]
    candidates = eligible[
        (eligible["cluster_robustness"] >= ROBUST_THRESH)
        & (eligible["occlusion"] <= MAX_OCCLUSION)
        & (eligible["contact"] == 0)]
    patch_rows = []
    for patch in patches(candidates.index):
        sub = table.loc[patch]
        patch_rows.append({
            "start": patch[0], "end": patch[-1], "length": len(patch),
            "region": sub["region"].mode()[0],
            "mean_robustness": round(float(sub["cluster_robustness"].mean()), 4),
            "mean_exposure": round(float(sub["rel_sasa"].mean()), 4),
            "mean_occlusion": round(float(sub["occlusion"].mean()), 4),
            "mean_score": round(float(sub["candidate_score"].mean()), 4)})
    patch_df = pd.DataFrame(patch_rows).sort_values("mean_score", ascending=False)
    patch_df.to_csv(os.path.join(paths.OUT, "env_untargeted_patches.csv"), index=False)
    print(f"candidates {len(candidates)} in {len(patch_df)} patches; "
          f"best patch {patch_df.iloc[0]['start']}-{patch_df.iloc[0]['end']} "
          f"({patch_df.iloc[0]['region']}, score {patch_df.iloc[0]['mean_score']})"
          if len(patch_df) else "no candidate patches")

    # permutation: shuffle the footprint label, recompute candidates
    pool = eligible.index.to_numpy()
    n_contact = int(eligible["contact"].sum())
    observed_score = float(candidates["candidate_score"].max()) if len(candidates) else 0.0
    observed_n = len(candidates)
    exceed_score = exceed_n = 0
    labels = eligible["contact"].to_numpy().copy()
    base = eligible[["cluster_robustness", "rel_sasa", "occlusion"]].to_numpy()
    for _ in range(args.permutations):
        perm = rng.permutation(labels)
        scores = candidate_score(base[:, 0], base[:, 1], base[:, 2], perm)
        keep = ((base[:, 0] >= ROBUST_THRESH) & (base[:, 2] <= MAX_OCCLUSION)
                & (perm == 0))
        exceed_score += scores[keep].max() >= observed_score if keep.any() else 0
        exceed_n += keep.sum() >= observed_n
    print(f"permutation: best-score p = {(exceed_score + 1) / (args.permutations + 1):.4f}, "
          f"candidate-count p = {(exceed_n + 1) / (args.permutations + 1):.4f} "
          f"(observed {observed_n})")


if __name__ == "__main__":
    main()
