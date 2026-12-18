#!/usr/bin/env python3
"""Label-free structural score (exposure + glycan occlusion) and its transfer.

Attacks the Track 1d generalization blocker (ROAD_BLOCKERS 10) without any
learned labels: the score is computed from structure alone and is then
evaluated - never trained - against the BF520 (007 and CD4bs sera) and
TRO.11 DMS escape labels.

Structure: 4NCO (closed prefusion Env trimer). Per HxB2 position:
  exposure   relative SASA of each Env chain, averaged over chains
  occlusion  mean exp(-d / DECAY) where d is the distance from the residue's
             CA to the nearest CA of a sequon Asn (N of N-X-S/T) in the whole
             Env model - a proxy for burial under the glycan shield, since
             glycans themselves are not resolved in the PDB file
  glycan_clear  1 - occlusion
  combined   exposure * glycan_clear

Transfer test per DMS dataset and antibody: rank AUC of each score against
the top-quartile escape labels (src.lib.modeling.antibody_labels). No score
uses the labels. Significance is a seeded permutation of the labels within
each antibody, and the reported max-statistic p accounts for picking the
best of the four scores. The stratified control repeats the AUC within
exposure deciles, where exposure is nearly constant, so it measures what
the glycan term adds beyond exposure alone.

Usage:
    python tools/labelfree_structural_score.py [--permutations 1000]
Outputs:
    outputs/labelfree_score_positions.csv  per HxB2 position
    outputs/labelfree_score_transfer.csv   per dataset and score
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src.lib import dms, env, modeling, paths, stats, structure  # noqa: E402

PDB_ID = "4NCO"
PDB_PATH = os.path.join(paths.DATA, "4nco.pdb")
GLYCAN_DECAY = 10.0   # Angstrom length scale of the glycan-occlusion proxy
N_STRATA = 10
SEED = 0
SCORES = ("exposure", "occlusion", "glycan_clear", "combined")


def glycan_occlusion(distances: np.ndarray, decay: float = GLYCAN_DECAY) -> np.ndarray:
    """Decaying burial score from CA-to-glycan-anchor distances."""
    return np.exp(-np.asarray(distances, dtype=float) / decay)


def stratified_auc(score: np.ndarray, labels: np.ndarray,
                   strata: np.ndarray) -> float:
    """Size-weighted mean AUC within strata (nan when a stratum is degenerate)."""
    aucs, weights = [], []
    for s in np.unique(strata):
        idx = strata == s
        if len(np.unique(labels[idx])) < 2:
            continue
        aucs.append(stats.rank_auc(score[idx], labels[idx]))
        weights.append(int(idx.sum()))
    if not aucs:
        return float("nan")
    return float(np.average(aucs, weights=weights))


def env_residues(path: str, ref: str) -> dict[str, list[tuple[int, str, np.ndarray, float]]]:
    """Per Env chain: (HxB2 pos 0-based, aa, CA coord, relative SASA)."""
    from Bio.PDB import PDBParser
    from Bio.PDB.SASA import ShrakeRupley

    model = PDBParser(QUIET=True).get_structure(PDB_ID, path)[0]
    chains = structure.chain_data(model)
    molecules = structure.chain_molecules(path)
    mapping = structure.env_chains(chains, ref, molecules)

    # keep only Env chains so antibody Fabs do not shield the surface
    for ch in list(model):
        if ch.id not in mapping:
            model.detach_child(ch.id)
    ShrakeRupley().compute(model, level="R")

    out = {}
    for cid, hxb2 in mapping.items():
        residues = []
        ordered = [r for r in model[cid]
                   if r.id[0] == " " and structure.THREE_TO_ONE.get(r.resname)]
        for idx, res in enumerate(ordered):
            if idx not in hxb2 or "CA" not in res:
                continue
            aa = structure.THREE_TO_ONE[res.resname]
            residues.append((hxb2[idx], aa, res["CA"].coord.copy(),
                             res.sasa / structure.MAX_ASA[aa]))
        out[cid] = residues
    return out


def score_table(env_res: dict, ref: str) -> pd.DataFrame:
    """Per HxB2 position (1-based): exposure, glycan occlusion and scores."""
    sequons = {i + 1 for i in range(len(ref) - 2)
               if ref[i] == "N" and ref[i + 2] in "ST"}
    anchors = [ca for residues in env_res.values()
               for pos, _, ca, _ in residues if pos + 1 in sequons]
    if not anchors:
        raise SystemExit("no sequon Asn mapped onto the structure")
    anchors = np.array(anchors)

    exposure, occlusion = {}, {}
    for residues in env_res.values():
        for pos, _, ca, rel in residues:
            key = pos + 1
            exposure.setdefault(key, []).append(rel)
            occlusion.setdefault(key, []).append(
                glycan_occlusion(np.linalg.norm(anchors - ca, axis=1).min()))
    table = pd.DataFrame({
        "hxb2_pos": sorted(exposure),
        "exposure": [np.mean(exposure[p]) for p in sorted(exposure)],
        "occlusion": [np.mean(occlusion[p]) for p in sorted(exposure)],
    }).set_index("hxb2_pos")
    table["glycan_clear"] = 1.0 - table["occlusion"]
    table["combined"] = table["exposure"] * table["glycan_clear"]
    return table


def evaluate(table: pd.DataFrame, esc: pd.DataFrame, permutations: int,
             rng: np.random.Generator) -> list[dict]:
    """Transfer test: label AUCs, permutation p per score and for the max."""
    universe = table.index.intersection(esc.index)
    strata_all = pd.qcut(table.loc[universe, "exposure"], N_STRATA,
                         labels=False, duplicates="drop").to_numpy()
    per_ab = {name: [] for name in SCORES}
    per_ab_strat = {name: [] for name in ("occlusion", "glycan_clear")}
    kept = []
    for ab in esc.columns:
        series = esc.loc[universe, ab]
        mask, y = modeling.antibody_labels(series)
        if y.sum() == 0 or y.sum() == len(y):
            continue
        kept.append((mask, y, strata_all[mask]))
        for name in SCORES:
            per_ab[name].append(stats.rank_auc(
                table.loc[universe, name].to_numpy()[mask], y))
        for name in per_ab_strat:
            per_ab_strat[name].append(stratified_auc(
                table.loc[universe, name].to_numpy()[mask], y, strata_all[mask]))

    observed = {name: float(np.nanmean(vals)) for name, vals in per_ab.items()}
    exceed = {name: 0 for name in SCORES}
    exceed_max = 0
    for _ in range(permutations):
        means = {name: [] for name in SCORES}
        for mask, y, _ in kept:
            y_perm = rng.permutation(y)
            for name in SCORES:
                means[name].append(stats.rank_auc(
                    table.loc[universe, name].to_numpy()[mask], y_perm))
        means = {name: float(np.nanmean(v)) for name, v in means.items()}
        for name in SCORES:
            if means[name] >= observed[name]:
                exceed[name] += 1
        if max(means.values()) >= max(observed.values()):
            exceed_max += 1

    rows = []
    for name in SCORES:
        row = {"score": name, "mean_auc": round(observed[name], 4),
               "n_antibodies": len(kept),
               "perm_p": round((exceed[name] + 1) / (permutations + 1), 4),
               "max_perm_p": round((exceed_max + 1) / (permutations + 1), 4)}
        if name in per_ab_strat:
            row["stratified_auc"] = round(float(np.nanmean(per_ab_strat[name])), 4)
        rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--permutations", type=int, default=1000)
    args = ap.parse_args()
    paths.ensure_dir(paths.OUT)
    rng = np.random.default_rng(SEED)

    ref = env.load_or_fetch_hxb2()[1]
    table = score_table(env_residues(PDB_PATH, ref), ref)
    table.to_csv(os.path.join(paths.OUT, "labelfree_score_positions.csv"),
                 index_label="hxb2_pos")
    print(f"scored {len(table)} HxB2 positions on {PDB_ID}")

    repos = dms.ensure_repos()
    datasets = []
    for name, loader in (
            # the 007 repo uses the same by_selection layout as TRO.11
            ("BF520-007", lambda: dms.tro11_escape_matrix(repos["007"])),
            ("BF520-CD4bs", lambda: dms.escape_matrix(repos["cd4"])),
            ("TRO11", lambda: dms.tro11_escape_matrix(dms.ensure_tro11()))):
        try:
            datasets.append((name, loader()))
        except FileNotFoundError:
            print(f"skipping {name}: expected DMS files missing in data/dms/")
    rows = []
    for name, esc in datasets:
        for row in evaluate(table, esc, args.permutations, rng):
            rows.append({"dataset": name, **row})
            print({"dataset": name, **row})
    pd.DataFrame(rows).to_csv(
        os.path.join(paths.OUT, "labelfree_score_transfer.csv"), index=False)
    print("wrote outputs/labelfree_score_{positions,transfer}.csv")


if __name__ == "__main__":
    main()
