"""Replicate the VRC01 contact validation across VRC01-Env structures.

The Track 1d de-noised VRC01 set is validated against 3NGB (HYPOTHESES row 39).
This repeats the same hypergeometric + exposure-matched test against a fixed
list of RCSB entries returned by the full-text query "VRC01 HIV envelope":
VRC01, VRC01-lineage and VRC01-class CD4bs Fab complexes on several Env
constructs. Entries whose chain classification yields no Env-antibody
interface are skipped.

Caveat: several structures share the 93TH057 gp120 core, so the tests are not
independent; per-structure p-values are reported, never combined.

Usage:
    python tools/vrc01_structure_replication.py [--n-perm 10000]
Outputs:
    outputs/vrc01_structure_replication.csv and a stdout table.
"""
from __future__ import annotations

import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import escape_validation as esv  # noqa: E402
from src.lib import env, paths, structure  # noqa: E402

PDB_DIR = os.path.join(paths.DATA, "complexes")

# RCSB full-text hits for "VRC01 HIV envelope", relevance order, fixed so the
# run is reproducible.
IDS = ["4XVT", "4LST", "4XVS", "4S1Q", "4S1R", "4S1S", "4LSS", "3NGB", "8SAT",
       "4JPK", "8VGW", "4OLU", "4OLV", "4OLW", "4OLX"]

METHOD = "cmh_subtype_global"  # selection-aware de-noised set
CONTROL = "pooled_fisher"
# non-CD4bs interface (BG505 SOSIP with PGT122 V3 and 35O22 Fabs): the same
# test must stay null here, or the enrichment is not epitope-specific
NEG_CONTROL = "4NCO"


def title_of(path: str) -> str:
    """PDB TITLE record, joined."""
    title = ""
    for line in open(path, errors="ignore"):
        if line.startswith("TITLE"):
            title += line[10:].strip() + " "
        elif line.startswith("ATOM"):
            break
    return title.strip()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--n-perm", type=int, default=10000,
                    help="exposure-matched permutation draws")
    args = ap.parse_args()

    paths.ensure_dir(paths.OUT)
    uni = env.load_fair_universe()
    sets = {m: pos for m, (pos, _) in esv.experimental_escape("VRC01").items()}
    _, ref = env.load_or_fetch_hxb2()

    rows = []
    entries = [(pid, None) for pid in IDS] + [
        (NEG_CONTROL, os.path.join(paths.DATA, "4nco.pdb"))]
    for pid, fixed_path in entries:
        path = fixed_path if fixed_path else structure.fetch_pdb(pid, PDB_DIR)
        if path is None:
            print(f"{pid}: fetch failed")
            continue
        if not os.path.exists(path):
            print(f"{pid}: not cached (run the owning track once); skipping")
            continue
        _, contacts, partners = structure.contacts_for_structure(path, ref)
        if not contacts:
            print(f"{pid}: no Env-antibody interface (skip)")
            continue
        hit = esv.contact_enrichment(uni, sets[METHOD], contacts, n_perm=args.n_perm)
        ctl = esv.contact_enrichment(uni, sets[CONTROL], contacts, n_perm=args.n_perm)
        rows.append({"pdb": pid, "n_partner_chains": len(partners),
                     **{f"denoised_{k}": v for k, v in hit.items()},
                     **{f"pooled_{k}": v for k, v in ctl.items()},
                     "title": title_of(path)})
        print(f"{pid}: chains {len(partners):2d} contacts {hit['n_contacts_fair']:3d} | "
              f"de-noised {hit['hits']:2d}/{hit['n_fair']:2d} fold {hit['fold']:5.2f} "
              f"p {hit['p_hyper']:.4f} matched {hit['p_matched']:.4f} | "
              f"pooled {ctl['hits']:3d}/{ctl['n_fair']:3d} fold {ctl['fold']:4.2f}")

    out = os.path.join(paths.OUT, "vrc01_structure_replication.csv")
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"\nWrote {out}")


if __name__ == "__main__":
    main()
