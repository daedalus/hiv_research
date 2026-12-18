#!/usr/bin/env python3
"""Track 1 - subtype-balanced conservation of HIV-1 Env.

Question: Track 1's conservation map averages every NCBI Env sequence equally.
The sampling is not subtype-balanced (subtype B dominates the cached set), so
is the map a property of Env or of the subtype mix? ROAD_BLOCKERS #13 recorded
this as untestable without metadata; the GenBank protein records do carry
`subtype:` notes, so it can be tested now.

Model: map each sequence onto HxB2, then at every covered position compare the
uniform identity estimate with an equal-group-weight estimate (each subtype
contributes total weight 1). Subtypes with fewer than MIN_GROUP sequences are
dropped so a singleton cannot carry a full group's weight. The permutation
null shuffles subtype labels among the same sequences, preserving group sizes:
it asks whether the observed shift is more than the weighting scheme's own
noise.

Usage:
    python tools/subtype_balanced_conservation.py [--permutations 200]

Outputs:
    data/env_subtypes.json (NCBI cache), outputs/subtype_balance.csv
"""
import argparse
import json
import os
import re
import sys
import urllib.request

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.lib import align, env, paths, stats  # noqa: E402

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
SUBTYPE_CACHE = os.path.join(paths.DATA, "env_subtypes.json")
SUBTYPE_RE = re.compile(r"subtype:\s*([A-Za-z0-9_]+)")
BATCH = 50
MIN_GROUP = 3
MIN_COVERAGE = 20
N_PERM = 200
SEED = 0


def parse_subtypes(genbank_text: str) -> dict[str, str | None]:
    """Accession -> subtype from `/note="... subtype: X ..."` in GenBank records."""
    out = {}
    for record in genbank_text.split("//\n"):
        acc = re.search(r"ACCESSION\s+(\S+)", record)
        if acc:
            hit = SUBTYPE_RE.search(record)
            out[acc.group(1)] = hit.group(1) if hit else None
    return out


def fetch_subtypes(ids: list[str], cache: str = SUBTYPE_CACHE,
                   force: bool = False) -> dict[str, str | None]:
    """Subtype per accession, cached so the analysis runs offline afterwards."""
    if os.path.exists(cache) and not force:
        return json.load(open(cache))
    out: dict[str, str | None] = {}
    for start in range(0, len(ids), BATCH):
        url = (f"{EFETCH}?db=protein&rettype=gb&retmode=text&id="
               + ",".join(ids[start:start + BATCH]))
        with urllib.request.urlopen(url, timeout=180) as resp:
            out.update(parse_subtypes(resp.read().decode()))
    paths.ensure_dir(os.path.dirname(cache))
    json.dump(out, open(cache, "w"))
    return out


def kept_groups(counts: dict[str, int], min_group: int = MIN_GROUP) -> set[str]:
    """Subtypes with at least ``min_group`` sequences."""
    return {s for s, n in counts.items() if n >= min_group}


def identity_estimates(entries, labels: dict[str, str], ref_aa: str) -> tuple[float, float]:
    """(uniform identity, equal-group-weight identity) at one position.

    ``entries`` is a list of (residue, sequence id).
    """
    by_group: dict[str, list[bool]] = {}
    for aa, rid in entries:
        by_group.setdefault(labels[rid], []).append(aa == ref_aa)
    uniform = float(np.mean([v for group in by_group.values() for v in group]))
    balanced = float(np.mean([np.mean(group) for group in by_group.values()]))
    return uniform, balanced


def compare_columns(columns: dict[int, list], labels: dict[str, str], ref: str,
                    min_coverage: int = MIN_COVERAGE) -> list[dict]:
    """Per HxB2 position: coverage, group count and the two identity estimates."""
    rows = []
    for p in sorted(columns):
        entries = columns[p]
        if len(entries) < min_coverage:
            continue
        # p is a 0-based index into ref; displays are 1-based HxB2
        uniform, balanced = identity_estimates(entries, labels, ref[p])
        rows.append({"hxb2_pos": p + 1, "hxb2_aa": ref[p],
                     "region": env.region_of(p + 1), "coverage": len(entries),
                     "n_groups": len({labels[rid] for _, rid in entries}),
                     "identity_uniform": uniform, "identity_balanced": balanced,
                     "delta": balanced - uniform})
    return rows


def permutation_p(columns: dict[int, list], labels: dict[str, str], ref: str,
                  observed: float, n_perm: int = N_PERM, seed: int = SEED) -> float:
    """p for mean |delta| under shuffled subtype labels (group sizes kept)."""
    rng = np.random.default_rng(seed)
    ids = list(labels)
    values = [labels[i] for i in ids]
    hits = 0
    for _ in range(n_perm):
        perm = rng.permutation(len(values))
        shuffled = dict(zip(ids, [values[j] for j in perm]))
        deltas = [abs(b - u) for row in compare_columns(columns, shuffled, ref)
                  for u, b in [(row["identity_uniform"], row["identity_balanced"])]]
        hits += np.mean(deltas) >= observed
    return (1 + hits) / (1 + n_perm)


def run(permutations: int = N_PERM, seed: int = SEED) -> None:
    paths.ensure_dir(paths.OUT)
    seqs = {}
    for block in open(os.path.join(paths.DATA, "env_sequences.fasta")).read().split(">")[1:]:
        header, *rest = block.splitlines()
        seqs[header.split()[0].split(".")[0]] = "".join(rest)

    subtypes = fetch_subtypes(sorted(seqs))
    counts: dict[str, int] = {}
    for rid, s in subtypes.items():
        if s and rid in seqs:
            counts[s] = counts.get(s, 0) + 1
    keep = kept_groups(counts)
    records = [(rid, seqs[rid], subtypes[rid]) for rid in subtypes
               if subtypes[rid] in keep and rid in seqs]
    labels = {rid: s for rid, _, s in records}
    print(f"{len(seqs)} sequences, {len(subtypes)} accessions with a record; "
          f"groups kept {sorted(keep)} over {len(records)} sequences")

    _, ref = env.load_or_fetch_hxb2()
    aligner = align.make_aligner()
    columns: dict[int, list] = {}
    for rid, seq, _ in records:
        for rp, aa in align.map_to_reference(aligner, ref, seq).items():
            columns.setdefault(rp, []).append((aa, rid))
    rows = compare_columns(columns, labels, ref)
    delta = np.array([r["delta"] for r in rows])
    observed = float(np.abs(delta).mean())
    p = permutation_p(columns, labels, ref, observed, permutations, seed)
    crossings = sum(1 for r in rows
                    if (r["identity_uniform"] >= env.ROBUST_THRESH) !=
                    (r["identity_balanced"] >= env.ROBUST_THRESH))
    print(f"uniform vs balanced: Spearman "
          f"{stats.spearman([r['identity_uniform'] for r in rows], [r['identity_balanced'] for r in rows]):.4f}, "
          f"mean |delta| {observed:.4f}, max {np.abs(delta).max():.4f}, "
          f">0.05: {int((np.abs(delta) > 0.05).sum())}, "
          f"robust-threshold crossings: {crossings}")
    print(f"label-shuffled p = {p:.3f} ({permutations} permutations)")

    with open(os.path.join(paths.OUT, "subtype_balance.csv"), "w") as fh:
        keys = list(rows[0])
        fh.write(",".join(keys) + "\n")
        for r in rows:
            fh.write(",".join(r[k] if isinstance(r[k], str) else f"{r[k]:.6g}"
                             for k in keys) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    run(permutations=args.permutations, seed=args.seed)


if __name__ == "__main__":
    main()
