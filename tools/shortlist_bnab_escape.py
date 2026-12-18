#!/usr/bin/env python3
"""Cross-track: does the vulnerable shortlist concentrate bNAb neutralisation signal?

Question: independent of DMS, do the experimental IC50 labels in bNAb-ReP
(VRC01, VRC34.01) show that shortlisted positions are where neutralisation
resistance varies? The shortlist is Track 1b's output (robustly conserved and
exposed).

Model: for every HXB2 column of a labelled Env alignment, the association
between residue variants and resistance is the maximum absolute risk
difference over variants with at least MIN_N strains on both sides. Shortlist
positions are matched to non-shortlist exposed positions on the number of
variants (conserved shortlist positions simply have fewer), and the mean
shortlist-minus-matched association is compared with a sign-permutation null.

Usage:
    python tools/shortlist_bnab_escape.py [--permutations 2000]

Outputs:
    outputs/shortlist_bnab_escape.csv
"""
import argparse
import csv
import os
import sys

import numpy as np
from Bio import SeqIO

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import escape_validation as ev  # noqa: E402
from src.lib import align, env, io, paths  # noqa: E402

MIN_N = 5
SEED = 0
N_PERM = 2000


def max_risk_diff(values, resistant, min_n=MIN_N):
    """Max |P(resistant|variant) - P(resistant|rest)| over well-sampled variants."""
    best = 0.0
    values = np.asarray(values)
    resistant = np.asarray(resistant)
    present = np.array([v not in "-.X" for v in values])
    for v in set(values):
        if v in "-.X":
            continue
        hit = present & (values == v)
        rest = present & ~hit
        if hit.sum() < min_n or rest.sum() < min_n:
            continue
        best = max(best, abs(resistant[hit].mean() - resistant[rest].mean()))
    return best


def hxb2_columns(hxb2_row, ref, aligner):
    """Alignment column -> 0-based HXB2 position, from the alignment's HXB2 row."""
    ungapped = hxb2_row.replace("-", "").replace(".", "")
    ug = {qp: rp for rp, qp, _, _ in align.aligned_pairs(aligner, ref, ungapped)}
    columns, k = {}, 0
    for col, aa in enumerate(hxb2_row):
        if aa not in "-.":
            columns[col] = ug[k]
            k += 1
    return columns


def matched_deltas(variants, assoc, in_set, out_set, rng):
    """Association of each shortlist position minus one nvar-matched control."""
    deltas = []
    for p in sorted(in_set):
        mates = [q for q in out_set if variants[q] == variants[p]]
        if mates:
            deltas.append(assoc[p] - assoc[mates[rng.integers(len(mates))]])
    return np.array(deltas)


def sign_permutation_p(deltas, n_perm=N_PERM, seed=SEED):
    """Two-sided p for the mean of paired deltas, flipping each sign."""
    deltas = np.asarray(deltas, float)
    if deltas.size == 0:
        return float("nan")
    rng = np.random.default_rng(seed)
    null = np.array([np.mean(deltas * rng.choice([-1, 1], deltas.size))
                     for _ in range(n_perm)])
    return float((np.abs(null) >= abs(deltas.mean()) - 1e-12).mean())


def column_table(A, y, col_to_gp):
    """HXB2 position (1-based) -> (max risk difference, number of variants)."""
    rows = {}
    for col, pos in col_to_gp.items():
        values = A[:, col]
        nvar = len({v for v in values if v not in "-.X"})
        rd = max_risk_diff(values, y)
        if rd > rows.get(pos + 1, (-1.0, 0))[0]:
            rows[pos + 1] = (rd, nvar)
    return rows


def load_shortlist(vulnerability_csv):
    """Track 1b shortlist: HXB2 positions robustly conserved and exposed."""
    shortlist = set()
    with open(vulnerability_csv) as fh:
        for row in csv.DictReader(fh):
            if (float(row["cluster_robustness"]) >= env.ROBUST_THRESH
                    and float(row["rel_sasa"]) >= env.EXPOSED_THRESH):
                shortlist.add(int(row["hxb2_pos"]))
    return shortlist


def load_panel(bnab, gp160, aligner):
    """(residue matrix, resistance labels, column -> HXB2 map) for one bNAb."""
    base = os.path.join(ev.REPO_DIR, "training", "example")
    recs = list(SeqIO.parse(os.path.join(
        base, f"{bnab}_IC50_50_alignment.fasta"), "fasta"))
    ids = [r.id for r in recs]
    A = np.array([list(str(r.seq)) for r in recs])
    # bNAb-ReP label 1 = sensitive, so resistance is 1 - label
    y = np.array([1 - int(x) for x in open(os.path.join(
        base, f"{bnab}_IC50_50_neutralization.txt")).read().split()])
    hrow = "".join(A[next(i for i, rid in enumerate(ids) if "HXB2" in rid)])
    return A, y, hxb2_columns(hrow, gp160, aligner)


def panel_result(bnab, gp160, aligner, exposed, shortlist,
                 n_perm=N_PERM, seed=SEED):
    """One bNAb row: matched deltas and the sign-permutation p."""
    A, y, col_to_gp = load_panel(bnab, gp160, aligner)
    rows = column_table(A, y, col_to_gp)

    pool = [p for p in rows if p in exposed]
    in_set = {p for p in pool if p in shortlist}
    out_set = set(pool) - in_set
    variants = {p: rows[p][1] for p in pool}
    assoc = {p: rows[p][0] for p in pool}
    deltas = matched_deltas(variants, assoc, in_set, out_set,
                            np.random.default_rng(seed))
    p = sign_permutation_p(deltas, n_perm=n_perm, seed=seed)
    return {"bnab": bnab, "n_pool": len(pool), "n_shortlist": len(in_set),
            "n_pairs": len(deltas),
            "median_nvar_shortlist": int(np.median([variants[q] for q in in_set])),
            "median_nvar_other": int(np.median([variants[q] for q in out_set])),
            "mean_delta": round(float(deltas.mean()), 4) if len(deltas) else "",
            "perm_p": round(p, 4) if p == p else ""}


def run(permutations: int = N_PERM, seed: int = SEED) -> list[dict]:
    paths.ensure_dir(paths.OUT)
    gp160 = next(s for rid, s in io.read_fasta(os.path.join(
        paths.DATA, "hxb2", "hxb2_cds_aa.fasta")) if "NP_057856.1" in rid)
    aligner = align.make_aligner()
    universe = env.load_fair_universe().set_index("hxb2_pos")
    exposed = set(universe.index[universe["rel_sasa"] >= env.EXPOSED_THRESH])
    shortlist = load_shortlist(os.path.join(paths.OUT, "env_vulnerability.csv"))

    out = [panel_result(bnab, gp160, aligner, exposed, shortlist,
                        permutations, seed) for bnab in ev.EXPERIMENTAL]
    for row in out:
        print(row)
    with open(os.path.join(paths.OUT, "shortlist_bnab_escape.csv"), "w",
              newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(out[0]))
        writer.writeheader()
        writer.writerows(out)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    run(permutations=args.permutations, seed=args.seed)


if __name__ == "__main__":
    main()


def position_association(profiles, labels, min_n=MIN_N):
    """HXB2 pos -> (max |label risk difference|, variants)."""
    strains = sorted(profiles)
    y = np.array([labels[s] for s in strains])
    last = max((max(p) for p in profiles.values() if p), default=-1)
    rows = {}
    for p in range(last + 1):
        vals = [profiles[s].get(p) for s in strains]
        present = np.array([v is not None for v in vals])
        if present.sum() < 2 * min_n:
            continue
        arr = np.array([v if v is not None else "" for v in vals])
        best = 0.0
        for v in set(arr[present]):
            hit = present & (arr == v)
            if hit.sum() < min_n or (present & ~hit).sum() < min_n:
                continue
            best = max(best, abs(y[hit].mean() - y[present & ~hit].mean()))
        rows[p + 1] = (best, len(set(arr[present])))
    return rows
