"""Pre-registered CATNAP strain-breadth test for the Track 1b shortlist."""
import glob
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from src import bnab_coverage as bc
from src.lib import align, env, io

gp160 = next(s for rid, s in io.read_fasta("data/hxb2/hxb2_cds_aa.fasta")
             if "NP_057856.1" in rid)
aligner = align.make_aligner()
panel = bc.load_matrix("data/catnap/panel_matrix.csv")
measured = ~np.isnan(panel.ic50)
# IC50 == THRESHOLD is not a hit (bnab_coverage.hit is "<"), so it is
# resistant: "> THRESHOLD" misread the bound-censored cells stored exactly at
# the cutoff (1,937 of 99,058).
resistant = measured & (panel.ic50 >= bc.THRESHOLD)
n_meas = measured.sum(axis=0)
breadth = np.where(n_meas > 0, resistant.sum(axis=0) / np.maximum(n_meas, 1), np.nan)
strain_breadth = {s: breadth[k] for k, s in enumerate(panel.strains)
                  if not np.isnan(breadth[k])}
print("strains with breadth:", len(strain_breadth))

by_name = {}
for path in sorted(glob.glob("data/bNAb-ReP/alignments/*.fasta")):
    recs = io.read_fasta(path)
    hxb2 = next((s for rid, s in recs if rid.startswith("B.FR.HXB2")), None)
    if hxb2 is None:
        continue
    ug = {qp: rp for rp, qp, _, _ in align.aligned_pairs(
        aligner, gp160, hxb2.replace("-", "").replace(".", ""))}
    col_to_gp, k = {}, 0
    for col, aa in enumerate(hxb2, 1):
        if aa not in "-.":
            col_to_gp[col] = ug[k]
            k += 1
    for rid, seq in recs:
        parts = rid.split(".")
        if len(parts) < 4 or parts[2] not in strain_breadth:
            continue
        by_name.setdefault(parts[2], {
            col_to_gp[c]: aa for c, aa in enumerate(seq, 1)
            if c in col_to_gp and aa not in "-.X"})
strains = sorted(by_name)
print("bridged strains with sequence and breadth:", len(strains))
y = np.array([strain_breadth[s] for s in strains])
print("breadth: mean %.3f sd %.3f range %.2f-%.2f"
      % (y.mean(), y.std(), y.min(), y.max()))

from shortlist_bnab_escape import position_association
rows = position_association(by_name, strain_breadth)
print("scored positions:", len(rows))

uni = env.load_fair_universe().set_index("hxb2_pos")
exposed = set(uni.index[uni["rel_sasa"] >= env.EXPOSED_THRESH])
shortlist = set()
for line in open("outputs/env_vulnerability.csv").read().splitlines()[1:]:
    f = line.split(",")
    if float(f[4]) >= env.ROBUST_THRESH and float(f[5]) >= env.EXPOSED_THRESH:
        shortlist.add(int(f[0]))
pool = [p for p in rows if p in exposed]
in_s = {p for p in pool if p in shortlist}
out_s = set(pool) - in_s
print("pool %d, shortlist %d" % (len(pool), len(in_s)))
rng = np.random.default_rng(0)
deltas = []
for p in sorted(in_s):
    mates = [q for q in out_s if rows[q][1] == rows[p][1]]
    if mates:
        deltas.append(rows[p][0] - rows[mates[rng.integers(len(mates))]][0])
deltas = np.array(deltas)
null = np.array([np.mean(deltas * rng.choice([-1, 1], len(deltas)))
                 for _ in range(2000)])
print("n_pairs %d mean_delta %+.4f one-sided p %.4f two-sided p %.4f"
      % (len(deltas), deltas.mean(), (null >= deltas.mean()).mean(),
         (np.abs(null) >= abs(deltas.mean())).mean()))
