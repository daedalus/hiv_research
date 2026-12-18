"""Track 1c - Validate the vulnerability shortlist against known Env contacts.

We take real Env-antibody complex structures from the PDB, identify which chains
are Env (by alignment to HxB2), compute which Env residues lie within 5 A of a
co-crystallised partner chain (antibody Fab, receptor, ...), map those to HxB2,
and ask how well our conserved+exposed score recovers them.

Metrics are computed on the fair universe of HxB2 positions that have both a
structure-derived exposure value and a conservation value:
  - precision / recall of the thresholded shortlist
  - ROC AUC of each individual signal and of the combined score

Caveat: only chains annotated as antibody (COMPND molecule names: Fab,
immunoglobulin, nanobody...) count as partners, so a co-crystallised receptor
like CD4 is not mistaken for an antibody footprint. Entries without COMPND
annotations fall back to every long non-Env chain and are labelled as such.

Usage:
    python -m src.main validate_epitopes --n-structures 16
Outputs:
    data/pdb_ids.txt, outputs/contact_positions.csv,
    outputs/validation_report.md, outputs/roc_validation.png
"""
from __future__ import annotations

import json
import os
import subprocess

import numpy as np

from .lib import env, paths, plotting, stats, structure

PDB_DIR = os.path.join(paths.DATA, "complexes")


def is_contact(hxb2_pos: int, contacts0: set[int]) -> int:
    """1 when a 1-based HxB2 position is a contact (0-based structure index).

    Structure contacts are 0-based HxB2 indices while hxb2_pos is 1-based:
    a contact at index 5 is position 6. Comparing p with the 0-based set is
    the off-by-one that `tests/test_units.py` pins as a regression.
    """
    return int((hxb2_pos - 1) in contacts0)


def rcsb_search(query: str, rows: int) -> list[str]:
    cache = os.path.join(paths.DATA, "pdb_ids.txt")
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
    paths.ensure_dir(paths.DATA)
    with open(cache, "w") as fh:
        fh.write("\n".join(ids))
    return ids


def run(n_structures: int = 16,
        query: str = "broadly neutralizing HIV-1 envelope antibody Fab") -> None:
    paths.ensure_dir(paths.OUT)

    _, ref = env.load_or_fetch_hxb2()
    ids = rcsb_search(query, n_structures)
    print(f"Processing {len(ids)} PDB entries: {ids}")

    contact_count: dict[int, set[str]] = {}
    used = []
    for pid in ids:
        path = structure.fetch_pdb(pid, PDB_DIR)
        if path is None:
            print(f"  {pid}: download failed, skip")
            continue
        try:
            pdb_id, positions, partners = structure.contacts_for_structure(path, ref)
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
    with open(os.path.join(paths.OUT, "contact_positions.csv"), "w") as fh:
        fh.write("hxb2_pos,hxb2_aa,n_structures,structures\n")
        # quadfix false positive: each position's set is sorted exactly once;
        # total work is linear in the size of the contact table.
        for p in sorted(contact_count):
            fh.write(f"{p+1},{ref[p]},{len(contact_count[p])},"
                     f"{';'.join(sorted(contact_count[p]))}\n")

    # join with vulnerability table
    vuln = env.load_vulnerability_table()
    vuln["is_contact"] = vuln["hxb2_pos"].apply(
        lambda p: is_contact(p, contact_count))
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
    aucs = {k: stats.rank_auc(v, y) for k, v in signals.items()}

    short = uni[(uni["cluster_robustness"] >= env.ROBUST_THRESH) &
                (uni["rel_sasa"] >= env.EXPOSED_THRESH)]
    tp = int(short["is_contact"].sum())
    precision = tp / max(len(short), 1)
    recall = tp / max(int(y.sum()), 1)

    # Secondary, fairer test: among EXPOSED positions only (contacts must be
    # exposed), does conservation still enrich for interface? This removes the
    # trivial exposure term from the comparison.
    expo = uni[uni["rel_sasa"] >= env.EXPOSED_THRESH]
    ye = expo["is_contact"].to_numpy()
    aucs_exposed = {
        "frac_identical": stats.rank_auc(expo["frac_identical"].to_numpy(), ye),
        "cluster_robustness": stats.rank_auc(expo["cluster_robustness"].to_numpy(), ye),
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
              f"(robustness >= {env.ROBUST_THRESH}, exposure >= {env.EXPOSED_THRESH})", "",
              f"- size: {len(short)}",
              f"- true positives: {tp}",
              f"- precision: **{precision:.3f}**",
              f"- recall: **{recall:.3f}**", ""]
    with open(os.path.join(paths.OUT, "validation_report.md"), "w") as fh:
        fh.write("\n".join(lines))

    print("\nROC AUC by signal:")
    for k, v in sorted(aucs.items(), key=lambda kv: -kv[1]):
        print(f"  {k:20s} {v:.3f}")
    print("AUC among exposed positions only:")
    for k, v in sorted(aucs_exposed.items(), key=lambda kv: -kv[1]):
        print(f"  {k:20s} {v:.3f}")
    print(f"Shortlist: n={len(short)} TP={tp} precision={precision:.3f} recall={recall:.3f}")

    # ROC plot
    plt = plotting.pyplot()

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
    fig.savefig(os.path.join(paths.OUT, "roc_validation.png"), dpi=140)
    plt.close(fig)
    print("\nWrote outputs/validation_report.md and outputs/roc_validation.png")
