#!/usr/bin/env python3
"""Track 1e+c - antibody-specific structural contacts vs DMS escape.

Question: Track 1c validated Env-antibody contacts for the pooled VRC01 set and
Track 1e found the conserved+exposed shortlist at chance against DMS escape.
With an Env-Fab structure per DMS antibody, does the antibody's own contact
footprint predict its DMS escape positions better than generic exposure or its
coarse epitope region?

Model: contacts are HxB2 positions within CONTACT_CUT of an antibody chain,
using Track 1c's chain classification. For every DMS antibody with such a
structure, escape-hot positions are the top quartile of the DMS escape matrix;
the score of a position set is the Mann-Whitney AUC. Controls: the antibody's
coarse epitope region, rel_sasa exposure, and another antibody's contacts.
The permutation null shuffles the contact set among the measured positions.

Caveat: the structures are of other Env strains than BF520/TRO.11, so contacts
transfer only through the HxB2 alignment; multi-Fab entries can add another
antibody's footprint (intersection across an antibody's structures limits it).

Usage:
    python tools/dms_contact_validation.py [--permutations 2000]

Outputs:
    outputs/dms_contact_validation.csv
"""
import argparse
import csv
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.lib import dms, env, paths, stats, structure  # noqa: E402
from bnab_real_panel import coarse_class  # noqa: E402

PDB_DIR = os.path.join(paths.DATA, "complexes")
VULN_PATH = os.path.join(paths.OUT, "env_vulnerability.csv")
HOT_QUANTILE = 0.75
N_PERM = 2000
SEED = 0
# Env-Fab entries from each antibody's CATNAP Structure field, screened for an
# Env-antibody interface by structure.contacts_for_structure.
STRUCTURES = {
    "3BNC117": ["4JPV", "4LSV", "5V8L"],
    "PGT151": ["6DCQ"],
    "10-1074": ["5T3Z", "6OKP"],
    "PGT121": ["3TYG"],
    "PGT128": ["5C7K"],
    "BG18": ["6CH7", "6CH8", "6CH9"],
}
# coarse class -> the repo's approximate HxB2 epitope region
CLASS_REGION = {
    "CD4bs": "CD4 binding site",
    "V3 glycan": "V3 glycan (N332)",
    "V2 apex": "V2 apex",
    "MPER": "MPER (gp41)",
    "fusion/interface": "Fusion peptide",
    "gp41 interface": "MPER (gp41)",
}


def contacts_for(pdb_ids: list[str], ref: str, pdb_dir: str = PDB_DIR,
                 mode: str = "intersection") -> set[int]:
    """HxB2 (1-based) contact positions for one antibody, across its structures."""
    sets = []
    for pid in pdb_ids:
        path = structure.fetch_pdb(pid, pdb_dir)
        if path is None:
            continue
        _, positions, _ = structure.contacts_for_structure(path, ref)
        if positions:
            sets.append({p + 1 for p in positions})
    if not sets:
        return set()
    out = sets[0]
    for s in sets[1:]:
        out = out & s if mode == "intersection" else out | s
    return out


def escape_hot(series: pd.Series, quantile: float = HOT_QUANTILE) -> np.ndarray:
    """Top-quartile escape positions as a 0/1 label over the measured positions."""
    return (series >= series.quantile(quantile)).astype(int).to_numpy()


def set_auc(series: pd.Series, positions) -> float:
    """AUC of membership in ``positions`` for escape-hot labels."""
    inside = np.isin(series.index.to_numpy(), list(positions)).astype(float)
    return stats.rank_auc(inside, escape_hot(series))


def permutation_p(series: pd.Series, positions, n_perm: int = N_PERM,
                  seed: int = SEED) -> float:
    """One-sided p: how often a random set of the same size scores at least as high."""
    observed = set_auc(series, positions)
    if not np.isfinite(observed):
        return float("nan")
    labels = escape_hot(series)
    size = int(np.isin(series.index.to_numpy(), list(positions)).sum())
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(n_perm):
        draw = np.zeros(len(labels), int)
        draw[rng.choice(len(labels), size=size, replace=False)] = 1
        hits += stats.rank_auc(draw.astype(float), labels) >= observed
    return (1 + hits) / (1 + n_perm)


def load_escape() -> dict[str, pd.Series]:
    """Measured escape per antibody from the BF520 and TRO.11 panels."""
    panels = [dms.escape_matrix(os.path.join(paths.DATA, "dms", "cd4")),
              dms.tro11_escape_matrix(os.path.join(paths.DATA, "dms", "tro11"))]
    out = {}
    for panel in panels:
        for ab in panel.columns:
            out[ab] = panel[ab].dropna()
    return out


def load_exposure() -> pd.Series:
    if not os.path.exists(VULN_PATH):
        return pd.Series(dtype=float)
    vuln = pd.read_csv(VULN_PATH).dropna(subset=["rel_sasa"])
    return vuln.set_index("hxb2_pos")["rel_sasa"]


def run(permutations: int = N_PERM, seed: int = SEED) -> None:
    paths.ensure_dir(paths.OUT)
    _, ref = env.load_or_fetch_hxb2()
    escape = load_escape()
    exposure = load_exposure()
    rows = []
    for ab, pdb_ids in STRUCTURES.items():
        if ab not in escape:
            continue
        series = escape[ab]
        contacts = contacts_for(pdb_ids, ref)
        binding = _binding_type(ab)
        region = env.EPITOPE_REGIONS.get(CLASS_REGION.get(binding, ""), (0, -1))
        in_region = {p for p in series.index if region[0] <= p <= region[1]}
        sasa = exposure.reindex(series.index)
        # rank_auc ranks NaN scores, so the exposure baseline needs the
        # positions with a measured SASA only
        ok = sasa.notna().to_numpy()
        exposure_auc = (stats.rank_auc(sasa.to_numpy()[ok], escape_hot(series)[ok])
                        if ok.sum() > 20 else float("nan"))
        rows.append({
            "antibody": ab, "n_positions": len(series),
            "n_contacts": len(contacts),
            "n_contacts_measured": int(np.isin(series.index.to_numpy(), list(contacts)).sum()),
            "auc_contact": set_auc(series, contacts),
            "perm_p_contact": permutation_p(series, contacts, permutations, seed),
            "n_epitope_region": len(in_region),
            "auc_epitope_region": set_auc(series, in_region) if in_region else float("nan"),
            "auc_exposure": exposure_auc,
        })
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(paths.OUT, "dms_contact_validation.csv"), index=False)
    print(out.to_string(index=False))
    mean_contact = out["auc_contact"].mean()
    print(f"\nmean AUC: contact {mean_contact:.3f}, "
          f"epitope region {out['auc_epitope_region'].mean():.3f}, "
          f"exposure {out['auc_exposure'].mean():.3f}")


def _binding_type(antibody: str) -> str:
    """Coarse class from the CATNAP antibody table (empty when unavailable)."""
    path = os.path.join(paths.DATA, "catnap", "raw", "abs.txt")
    if not os.path.exists(path):
        return ""
    with open(path) as fh:
        meta = {r["Name"]: r for r in csv.DictReader(fh, delimiter="\t")}
    binding = (meta.get(antibody, {}).get("Binding Type")
               or meta.get(antibody, {}).get("Type") or "")
    return coarse_class(binding) or ""


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    run(permutations=args.permutations, seed=args.seed)


if __name__ == "__main__":
    main()
