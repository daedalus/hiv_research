#!/usr/bin/env python3
"""Subtype-stratified Env conservation with equal-group weighting.

Blocker 13 (ROAD_BLOCKERS.md): the NCBI Env FASTA headers carry no subtype
metadata, so the conservation map may be dominated by whichever subtypes
were sampled most. Subtype/country metadata is now fetched from the GenBank
records (tools/fetch_hiv_env_metadata.py); this tool maps every cached Env
nucleotide sequence onto HxB2 Env, computes per-position conservation pooled
and with equal weight per subtype group (groups with >= MIN_GROUP sequences),
and tests whether the difference exceeds a seeded permutation null that
shuffles subtype labels across sequences while keeping group sizes.

Usage:
    python tools/env_conservation_stratified.py [--permutations 200]
Outputs:
    outputs/env_conservation_stratified.csv   per-position pooled and
        equal-group conservation
    stdout: Spearman map comparison and permutation p
"""
from __future__ import annotations

import argparse
import collections
import csv
import os
import random
import sys

import numpy as np
from Bio import SeqIO

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tools"))

from src.lib import env as envlib, paths, stats  # noqa: E402
import vmv_glycan_constraint as glycan  # noqa: E402

FASTA = os.path.join(paths.DATA, "hiv_env_nt", "hiv1_env_nuccore.fasta")
META = os.path.join(paths.DATA, "hiv_env_nt", "hiv1_env_metadata.tsv")
MIN_GROUP = 10
SEED = 0


def load_maps(ref):
    """(list of {HxB2 pos: residue}, subtype per sequence) for cached records."""
    meta = {r["accession"].split(".")[0]: r
            for r in csv.DictReader(open(META), delimiter="\t")}
    aligner = glycan.make_aligner()
    maps, groups = [], []
    for rec in SeqIO.parse(FASTA, "fasta"):
        acc = rec.id.split(".")[0]
        mapping = glycan.env_map(str(rec.seq), ref, aligner, True)
        if mapping and acc in meta:
            maps.append(mapping)
            groups.append(meta[acc]["subtype"])
    return maps, np.array(groups)


def frac_map(maps, ref, idx):
    """Per-position fraction of sequences matching the reference residue."""
    cols = collections.defaultdict(list)
    for i in idx:
        for pos, res in maps[i].items():
            cols[pos].append(res)
    return {p: sum(1 for x in v if x == ref[p]) / len(v) for p, v in cols.items()}


def equal_group_map(maps, ref, groups, kept):
    """Average of the per-group conservation maps (equal group weight)."""
    per = {g: frac_map(maps, ref, np.where(groups == g)[0]) for g in kept}
    out = {}
    for pos in frac_map(maps, ref, range(len(maps))):
        vals = [per[g][pos] for g in kept if pos in per[g]]
        if vals:
            out[pos] = float(np.mean(vals))
    return out


def shortlist_report(maps, groups, kept, ref, permutations, rng):
    """Track 1b shortlist under equal-group vs pooled conservation."""
    import csv as _csv

    universe = {int(r["hxb2_pos"]) - 1: r for r in _csv.DictReader(
        open(os.path.join(paths.OUT, "env_vulnerability.csv")))}
    sasa = {p: float(r["rel_sasa"]) for p, r in universe.items()
            if r["rel_sasa"] not in ("", "nan")}
    original = {p for p, r in universe.items()
                if r["cluster_robustness"] not in ("", "nan")
                and float(r["cluster_robustness"]) >= envlib.ROBUST_THRESH
                and p in sasa and sasa[p] >= envlib.EXPOSED_THRESH}

    def shortlist(eq):
        return {p for p in sasa if p in eq
                and eq[p] >= envlib.ROBUST_THRESH
                and sasa[p] >= envlib.EXPOSED_THRESH}

    eq = equal_group_map(maps, ref, groups, kept)
    new = shortlist(eq)
    observed = len(original ^ new)
    null = []
    for _ in range(permutations):
        perm = np.array(rng.sample(list(groups), len(groups)))
        null.append(len(original ^ shortlist(
            equal_group_map(maps, ref, perm, kept))))
    null = np.array(null)
    print(f"Track 1b shortlist {len(original)} -> {len(new)} positions under "
          f"equal-group conservation; changed {observed}")
    print(f"label-permutation null {null.mean():.1f} +/- {null.std():.1f}; "
          f"p(upper) = {(null >= observed).mean():.2f}")
    return {"shortlist_original": len(original), "shortlist_equal_group": len(new),
            "changed": observed, "null_mean": round(float(null.mean()), 1),
            "null_sd": round(float(null.std()), 1),
            "p_upper": round(float((null >= observed).mean()), 2)}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--permutations", type=int, default=200)
    ap.add_argument("--shortlist", action="store_true",
                    help="also rerun the Track 1b shortlist with equal-group "
                         "conservation against a label-permutation null")
    args = ap.parse_args()
    paths.ensure_dir(paths.OUT)
    ref = envlib.load_or_fetch_hxb2()[1]
    maps, groups = load_maps(ref)
    kept = sorted(g for g, c in collections.Counter(groups).items()
                  if g and c >= MIN_GROUP)
    print(f"{len(maps)} sequences; groups >= {MIN_GROUP}: "
          f"{ {g: int((groups == g).sum()) for g in kept} }")

    pooled = frac_map(maps, ref, range(len(maps)))
    eq = equal_group_map(maps, ref, groups, kept)
    common = sorted(set(eq) & set(pooled))
    obs = stats.spearman(np.array([eq[p] for p in common]),
                        np.array([pooled[p] for p in common]))

    rng = random.Random(SEED)
    null = []
    for _ in range(args.permutations):
        perm = np.array(rng.sample(list(groups), len(groups)))
        e = equal_group_map(maps, ref, perm, kept)
        c = sorted(set(e) & set(pooled))
        null.append(stats.spearman(np.array([e[p] for p in c]),
                                   np.array([pooled[p] for p in c])))
    null = np.array(null)
    top = sorted(((abs(eq[p] - pooled[p]), p) for p in common), reverse=True)[:10]
    print(f"equal-group vs pooled Spearman {obs:.3f}; null {null.mean():.3f} "
          f"+/- {null.std():.3f}; p(lower) = {(null <= obs).mean():.3f}")
    print("largest shifts (|delta|, HxB2 pos, region):",
          [(round(d, 3), p + 1, envlib.region_of(p + 1)) for d, p in top[:5]])

    with open(os.path.join(paths.OUT, "env_conservation_stratified.csv"),
              "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["hxb2_pos", "region", "frac_identical_pooled",
                         "frac_identical_equal_group"])
        for p in common:
            writer.writerow([p + 1, envlib.region_of(p + 1),
                             round(pooled[p], 4), round(eq[p], 4)])
    if args.shortlist:
        shortlist_report(maps, groups, kept, ref, args.permutations, rng)


if __name__ == "__main__":
    main()
