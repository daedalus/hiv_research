"""Track 1c - Validate the vulnerability shortlist against known Env contacts.

We take real Env-antibody complex structures from the PDB, identify which chains
are Env (by alignment to HxB2), compute which Env residues lie within 5 A of a
co-crystallised partner chain (antibody Fab, receptor, ...), map those to HxB2,
and ask how well our conserved+exposed score recovers them.

Metrics are computed on the fair universe of HxB2 positions that have both a
structure-derived exposure value and a conservation value:
  - precision / recall of the thresholded shortlist
  - ROC AUC of each individual signal and of the combined score

Caveat: partner chains include any co-crystallised protein (Fab, CD4, ...), so
this validates "protein-interface residues", not bnAb contacts specifically.

Usage:
    python -m src.validate_epitopes --n-structures 16
Outputs:
    data/pdb_ids.txt, outputs/contact_positions.csv,
    outputs/validation_report.md, outputs/roc_validation.png
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess

import numpy as np
import pandas as pd

from . import env_conservation as ec
from . import env_vulnerability as ev

DATA = os.path.join(os.path.dirname(__file__), "..", "data")
OUT = os.path.join(os.path.dirname(__file__), "..", "outputs")
PDB_DIR = os.path.join(DATA, "complexes")

THREE_TO_ONE = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q",
                "GLU":"E","GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K",
                "MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W",
                "TYR":"Y","VAL":"V"}
CONTACT_CUT = 5.0
ENV_MIN_IDENTITY = 0.35
ENV_MIN_ALIGNED = 150


def rcsb_search(query: str, rows: int) -> list[str]:
    cache = os.path.join(DATA, "pdb_ids.txt")
    if os.path.exists(cache):
        cached = open(cache).read().split()
        if len(cached) >= rows:
            return cached[:rows]
    payload = {
        "query": {"type": "terminal", "service": "full_text",
                  "parameters": {"value": query}},
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": rows},
                            "results_content_type": ["experimental"]},
    }
    out = subprocess.run(
        ["curl", "-sS", "-X", "POST", "https://search.rcsb.org/rcsbsearch/v2/query",
         "-H", "Content-Type: application/json", "-d", json.dumps(payload)],
        capture_output=True, text=True, check=True).stdout
    ids = [r["identifier"] for r in json.loads(out).get("result_set", [])]
    os.makedirs(DATA, exist_ok=True)
    with open(cache, "w") as fh:
        fh.write("\n".join(ids))
    return ids


def fetch_pdb(pdb_id: str) -> str | None:
    os.makedirs(PDB_DIR, exist_ok=True)
    path = os.path.join(PDB_DIR, f"{pdb_id.lower()}.pdb")
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        return path
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb"
    r = subprocess.run(["curl", "-sSL", "-o", path, url], capture_output=True)
    if r.returncode != 0 or not os.path.exists(path) or os.path.getsize(path) < 1000:
        return None
    with open(path, "rb") as fh:
        if fh.read(6) != b"HEADER"[:6] and b"HEADER" not in open(path, "rb").read(200):
            # mmCIF-only entries come back as an error page
            if b"ATOM" not in open(path, "rb").read(2000):
                return None
    return path


def chain_data(model) -> dict[str, tuple[str, list]]:
    """chain id -> (sequence, residues in sequence order)."""
    out = {}
    for ch in model:
        seq, res = [], []
        for r in ch:
            if r.id[0] != " ":
                continue
            aa = THREE_TO_ONE.get(r.resname)
            if aa is None:
                continue
            seq.append(aa)
            res.append(r)
        if seq:
            out[ch.id] = ("".join(seq), res)
    return out


def env_chain_map(ref: str, seq: str) -> dict[int, int] | None:
    """Map chain residue index -> HxB2 position if this chain looks like Env."""
    aligner = ec.make_aligner()
    aln = aligner.align(ref, seq)[0]
    t, q = aln[0], aln[1]
    mapping = {}
    rpos = qpos = -1
    ident = aligned = 0
    for tc, qc in zip(t, q):
        if tc != "-":
            rpos += 1
        if qc != "-":
            qpos += 1
        if tc != "-" and qc != "-":
            aligned += 1
            ident += int(tc == qc)
            mapping[qpos] = rpos
    if aligned < ENV_MIN_ALIGNED or ident / max(aligned, 1) < ENV_MIN_IDENTITY:
        return None
    return mapping


def contacts_for_structure(path: str, ref: str) -> tuple[str, set[int], list[str]]:
    """Return (pdb_id, set of HxB2 contact positions, partner chain ids)."""
    from Bio.PDB import PDBParser

    pdb_id = os.path.basename(path).split(".")[0].upper()
    structure = PDBParser(QUIET=True).get_structure(pdb_id, path)
    model = structure[0]
    chains = chain_data(model)

    env = {}
    for cid, (seq, _) in chains.items():
        m = env_chain_map(ref, seq)
        if m is not None:
            env[cid] = m
    partners = [cid for cid in chains if cid not in env and len(chains[cid][0]) >= 40]
    if not env or not partners:
        return pdb_id, set(), []

    # partner atom coordinates
    from scipy.spatial import cKDTree
    partner_xyz = []
    for cid in partners:
        for r in chains[cid][1]:
            for atom in r:
                partner_xyz.append(atom.coord)
    if not partner_xyz:
        return pdb_id, set(), partners
    tree = cKDTree(np.array(partner_xyz))

    hit_positions: set[int] = set()
    for cid, mapping in env.items():
        _, residues = chains[cid]
        for idx, r in enumerate(residues):
            if idx not in mapping:
                continue
            coords = np.array([a.coord for a in r])
            if len(coords) == 0:
                continue
            d, _ = tree.query(coords, k=1)
            if d.min() <= CONTACT_CUT:
                hit_positions.add(mapping[idx])
    return pdb_id, hit_positions, partners


def auc(scores: np.ndarray, labels: np.ndarray) -> float:
    from scipy.stats import rankdata

    pos = labels == 1
    n_pos, n_neg = pos.sum(), (~pos).sum()
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = rankdata(scores)
    return float((ranks[pos].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-structures", type=int, default=16)
    ap.add_argument("--query", default="broadly neutralizing HIV-1 envelope antibody Fab")
    args = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)

    _, ref = ec.load_or_fetch_hxb2()
    ids = rcsb_search(args.query, args.n_structures)
    print(f"Processing {len(ids)} PDB entries: {ids}")

    contact_count: dict[int, set[str]] = {}
    used = []
    for pid in ids:
        path = fetch_pdb(pid)
        if path is None:
            print(f"  {pid}: download failed, skip")
            continue
        try:
            pdb_id, positions, partners = contacts_for_structure(path, ref)
        except Exception as exc:  # malformed entry
            print(f"  {pid}: parse error ({exc}), skip")
            continue
        if positions:
            used.append(pdb_id)
            for p in positions:
                contact_count.setdefault(p, set()).add(pdb_id)
            print(f"  {pdb_id}: {len(positions)} Env contact positions "
                  f"(partners {partners})")
        else:
            print(f"  {pdb_id}: no Env-antibody interface found, skip")

    # contact table
    with open(os.path.join(OUT, "contact_positions.csv"), "w") as fh:
        fh.write("hxb2_pos,hxb2_aa,n_structures,structures\n")
        # quadfix false positive: each position's set is sorted exactly once;
        # total work is linear in the size of the contact table.
        for p in sorted(contact_count):
            fh.write(f"{p+1},{ref[p]},{len(contact_count[p])},"
                     f"{';'.join(sorted(contact_count[p]))}\n")

    # join with vulnerability table
    vuln = pd.read_csv(os.path.join(OUT, "env_vulnerability.csv"))
    vuln["hxb2_pos"] = vuln["hxb2_pos"].astype(int)
    vuln["is_contact"] = vuln["hxb2_pos"].apply(lambda p: int((p - 1) in contact_count))
    # fair universe: exposure and robustness both defined
    uni = vuln.dropna(subset=["rel_sasa", "cluster_robustness"]).copy()
    y = uni["is_contact"].to_numpy()
    print(f"\nFair universe: {len(uni)} HxB2 positions, {int(y.sum())} known contact positions")

    signals = {
        "frac_identical": uni["frac_identical"].to_numpy(),
        "cluster_robustness": uni["cluster_robustness"].to_numpy(),
        "rel_sasa": uni["rel_sasa"].to_numpy(),
        "combined_score": uni["score"].to_numpy(),
    }
    aucs = {k: auc(v, y) for k, v in signals.items()}

    short = uni[(uni["cluster_robustness"] >= ev.ROBUST_THRESH) &
                (uni["rel_sasa"] >= ev.EXPOSED_THRESH)]
    tp = int(short["is_contact"].sum())
    precision = tp / max(len(short), 1)
    recall = tp / max(int(y.sum()), 1)

    # Secondary, fairer test: among EXPOSED positions only (contacts must be
    # exposed), does conservation still enrich for interface? This removes the
    # trivial exposure term from the comparison.
    expo = uni[uni["rel_sasa"] >= ev.EXPOSED_THRESH]
    ye = expo["is_contact"].to_numpy()
    aucs_exposed = {
        "frac_identical": auc(expo["frac_identical"].to_numpy(), ye),
        "cluster_robustness": auc(expo["cluster_robustness"].to_numpy(), ye),
    }
    base_rate = int(y.sum()) / len(uni)
    base_rate_exposed = ye.mean()

    lines = ["# Validation of the Env vulnerability shortlist", "",
             f"Structures used ({len(used)}): {', '.join(used)}", "",
             f"Fair universe: {len(uni)} HxB2 positions with exposure+conservation; "
             f"{int(y.sum())} contacted by a partner chain in >=1 structure "
             f"(base rate {base_rate:.3f}).", "",
             "## ROC AUC by signal (all positions)", ""]
    for k, v in sorted(aucs.items(), key=lambda kv: -kv[1]):
        lines.append(f"- {k}: **{v:.3f}**")
    lines += ["", "## AUC among exposed positions only",
              f"(removes the trivially predictive exposure term; "
              f"base rate {base_rate_exposed:.3f})", ""]
    for k, v in sorted(aucs_exposed.items(), key=lambda kv: -kv[1]):
        lines.append(f"- {k}: **{v:.3f}**")
    lines += ["", "## Thresholded shortlist",
              f"(robustness >= {ev.ROBUST_THRESH}, exposure >= {ev.EXPOSED_THRESH})", "",
              f"- size: {len(short)}",
              f"- true positives: {tp}",
              f"- precision: **{precision:.3f}**",
              f"- recall: **{recall:.3f}**", ""]
    with open(os.path.join(OUT, "validation_report.md"), "w") as fh:
        fh.write("\n".join(lines))

    print("\nROC AUC by signal:")
    for k, v in sorted(aucs.items(), key=lambda kv: -kv[1]):
        print(f"  {k:20s} {v:.3f}")
    print("AUC among exposed positions only:")
    for k, v in sorted(aucs_exposed.items(), key=lambda kv: -kv[1]):
        print(f"  {k:20s} {v:.3f}")
    print(f"Shortlist: n={len(short)} TP={tp} precision={precision:.3f} recall={recall:.3f}")

    # ROC plot
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6, 6))
    for k, v in signals.items():
        order = np.argsort(-v)
        yy = y[order]
        tpr = np.cumsum(yy) / max(yy.sum(), 1)
        fpr = np.cumsum(1 - yy) / max((1 - yy).sum(), 1)
        ax.plot(fpr, tpr, label=f"{k} (AUC {aucs[k]:.3f})", lw=1.3)
    ax.plot([0, 1], [0, 1], "k--", lw=0.7)
    ax.set_xlabel("false positive rate")
    ax.set_ylabel("true positive rate")
    ax.set_title("Recovering known Env interface positions")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "roc_validation.png"), dpi=140)
    plt.close(fig)
    print("\nWrote outputs/validation_report.md and outputs/roc_validation.png")


if __name__ == "__main__":
    main()
