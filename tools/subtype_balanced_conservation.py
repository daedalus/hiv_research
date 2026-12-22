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
noise. Labels come from the GenBank protein notes, with curated LANL-style
bNAb-ReP headers filling the gaps when data/bNAb-ReP is present; the two
sources agree on their overlap. Exposure is independent of the labels, so the
crossings among exposed positions are exactly the Track 1b shortlist changes.

Usage:
    python tools/subtype_balanced_conservation.py [--permutations 200]

Outputs:
    data/env_subtypes.json (NCBI cache), outputs/subtype_balance.csv
"""
import argparse
import csv
import glob
import json
import os
import re
import sys
import urllib.request

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.lib import align, env, io, paths, stats  # noqa: E402

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
SUBTYPE_CACHE = os.path.join(paths.DATA, "env_subtypes.json")
SUBTYPE_RE = re.compile(r"subtype:\s*([A-Za-z0-9_]+)")
BATCH = 50
MIN_GROUP = 3
MIN_COVERAGE = 20
N_PERM = 200
SEED = 0
# Curated labels: the bNAb-ReP Env alignments carry LANL-style headers
# (subtype.country.name.accession) and are local, unlike LANL itself.
BNAB_REP = os.path.join(paths.DATA, "bNAb-ReP", "alignments")
MATCH_IDENTITY = 0.90  # identical fraction on shared HXB2 positions
MIN_SHARED = 100       # shared positions needed before an identity counts
EXPOSURE_CSV = os.path.join(paths.OUT, "env_vulnerability.csv")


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


def header_subtype(rid: str) -> str:
    """LANL subtype field of a bNAb-ReP header: C.IN.0013095_2_11.EF117267 -> C.

    Used verbatim; odd thin groups are dropped later by kept_groups.
    """
    return rid.split(".")[0]


def identities(b, C, min_shared: int = MIN_SHARED):
    """Identity of one residue profile against a matrix of profiles.

    Profiles are residue-code rows with -1 at missing positions; entries with
    fewer than min_shared shared positions are NaN rather than a spurious match.
    """
    shared = (b >= 0) & (C >= 0)
    n = shared.sum(axis=1)
    match = ((b == C) & shared).sum(axis=1)
    out = np.full(len(C), np.nan)
    ok = n >= min_shared
    out[ok] = match[ok] / n[ok]
    return out


def merge_labels(ncbi: dict, curated: dict) -> dict[str, str]:
    """NCBI notes first, curated labels fill the gaps (they agree on overlap)."""
    merged = {acc: ncbi.get(acc) or curated.get(acc)
              for acc in set(ncbi) | set(curated)}
    return {acc: sub for acc, sub in merged.items() if sub}


def _column_map(recs, ref: str, aligner) -> dict[int, int]:
    """Alignment column -> gp160 position, anchored on the file's HXB2 row."""
    hxb2 = next((s for rid, s in recs if rid.startswith("B.FR.HXB2")), None)
    if hxb2 is None:
        return {}
    ug = {qp: rp for rp, qp, _, _ in align.aligned_pairs(
        aligner, ref, hxb2.replace("-", "").replace(".", ""))}
    col_to_gp, k = {}, 0
    for col, aa in enumerate(hxb2, 1):
        if aa not in "-.":
            col_to_gp[col] = ug[k]
            k += 1
    return col_to_gp


def _profile(seq: str, col_to_gp: dict[int, int], length: int):
    """Residue-code row at gp160 positions; -1 where absent or unknown."""
    b = np.full(length, -1, dtype=np.int16)
    for col, aa in enumerate(seq, 1):
        if col in col_to_gp and aa not in "-.X":
            b[col_to_gp[col]] = ord(aa)
    return b


def _file_matches(path: str, C, ref: str, aligner):
    """Best (identity, strain) per cached row from one alignment file."""
    recs = io.read_fasta(path)
    col_to_gp = _column_map(recs, ref, aligner)
    best = np.full(len(C), np.nan)
    rids = [""] * len(C)
    if not col_to_gp:
        return best, rids
    for rid, seq in recs:
        ident = identities(_profile(seq, col_to_gp, len(ref)), C)
        upd = ~np.isnan(ident) & ~(ident <= np.nan_to_num(best, nan=-1))
        best[upd] = ident[upd]
        for i in np.flatnonzero(upd):
            rids[i] = rid
    return best, rids


def match_bnab_rep(seqs: dict[str, str], ref: str, aln_dir: str = BNAB_REP,
                   min_identity: float = MATCH_IDENTITY) -> dict:
    """accession -> (subtype, identity, strain) from the bNAb-ReP Env alignments.

    Each alignment file is its own MSA, so the HXB2 row anchors columns to gp160
    positions file by file; a cached protein keeps its best match.
    """
    if not os.path.isdir(aln_dir):
        return {}
    aligner = align.make_aligner()
    cached = list(seqs.items())
    C = np.full((len(cached), len(ref)), -1, dtype=np.int16)
    for i, (_, seq) in enumerate(cached):
        for pos, aa in align.map_to_reference(aligner, ref, seq).items():
            C[i, pos] = ord(aa)
    best = np.full(len(cached), -1.0)
    best_rid = [""] * len(cached)
    for path in sorted(glob.glob(os.path.join(aln_dir, "*.fasta"))):
        file_best, file_rid = _file_matches(path, C, ref, aligner)
        upd = ~np.isnan(file_best) & (file_best > best)
        best[upd] = file_best[upd]
        for i in np.flatnonzero(upd):
            best_rid[i] = file_rid[i]
    return {cached[i][0]: (header_subtype(best_rid[i]), float(best[i]),
                          best_rid[i])
            for i in range(len(cached)) if best[i] >= min_identity}


def shortlist_crossings(rows, csv_path: str = EXPOSURE_CSV,
                        column: str = "identity_balanced"):
    """0.85-threshold crossings among exposed positions, or None without the CSV.

    Exposure is independent of the labels, so these crossings are exactly the
    Track 1b vulnerable-shortlist positions that change under ``column``.
    """
    if not os.path.exists(csv_path):
        return None
    exposure = {}
    with open(csv_path) as fh:
        for row in csv.DictReader(fh):
            exposure[int(row["hxb2_pos"])] = float(row["rel_sasa"])
    crossings = 0
    for r in rows:
        if exposure.get(r["hxb2_pos"], float("nan")) < env.EXPOSED_THRESH:
            continue
        if (r["identity_uniform"] >= env.ROBUST_THRESH) != \
                (r[column] >= env.ROBUST_THRESH):
            crossings += 1
    return crossings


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


def read_cached_env(path: str | None = None) -> dict[str, str]:
    """Accession (without version) -> Env protein from the cached FASTA."""
    path = path or os.path.join(paths.DATA, "env_sequences.fasta")
    seqs = {}
    for block in open(path).read().split(">")[1:]:
        header, *rest = block.splitlines()
        seqs[header.split()[0].split(".")[0]] = "".join(rest)
    return seqs


def prepare(seqs: dict[str, str], ref: str) -> tuple[list, dict[str, str]]:
    """(records, labels) after merging the NCBI and curated subtype sources."""
    subtypes = fetch_subtypes(sorted(seqs))
    curated = {acc: sub for acc, (sub, _, _) in match_bnab_rep(seqs, ref).items()}
    overlap = [acc for acc in curated if subtypes.get(acc)]
    agree = sum(subtypes[acc] == curated[acc] for acc in overlap)
    print(f"curated bNAb-ReP: {len(curated)} matches at identity >= "
          f"{MATCH_IDENTITY}, {sum(1 for a in curated if not subtypes.get(a))} "
          f"new, agreement {agree}/{len(overlap)}")
    subtypes = merge_labels(subtypes, curated)
    counts: dict[str, int] = {}
    for rid, s in subtypes.items():
        if rid in seqs:
            counts[s] = counts.get(s, 0) + 1
    keep = kept_groups(counts)
    records = [(rid, seqs[rid], subtypes[rid]) for rid in subtypes
               if subtypes[rid] in keep and rid in seqs]
    labels = {rid: s for rid, _, s in records}
    print(f"{len(seqs)} sequences, {len(subtypes)} with a subtype; "
          f"groups kept {sorted(keep)} over {len(records)} sequences")
    return records, labels


def conservation_columns(records: list, ref: str) -> dict[int, list]:
    """gp160 position -> [(residue, sequence id)] over the aligned records."""
    aligner = align.make_aligner()
    columns: dict[int, list] = {}
    for rid, seq, _ in records:
        for rp, aa in align.map_to_reference(aligner, ref, seq).items():
            columns.setdefault(rp, []).append((aa, rid))
    return columns


def report_balance(rows: list[dict], observed: float, p: float,
                   permutations: int) -> None:
    delta = np.array([r["delta"] for r in rows])
    crossings = sum(1 for r in rows
                    if (r["identity_uniform"] >= env.ROBUST_THRESH) !=
                    (r["identity_balanced"] >= env.ROBUST_THRESH))
    print(f"uniform vs balanced: Spearman "
          f"{stats.spearman([r['identity_uniform'] for r in rows], [r['identity_balanced'] for r in rows]):.4f}, "
          f"mean |delta| {observed:.4f}, max {np.abs(delta).max():.4f}, "
          f">0.05: {int((np.abs(delta) > 0.05).sum())}, "
          f"robust-threshold crossings: {crossings}")
    exposed = shortlist_crossings(rows)
    if exposed is not None:
        print(f"shortlist crossings (exposed, rel_sasa >= {env.EXPOSED_THRESH}): "
              f"{exposed}")
    print(f"label-shuffled p = {p:.3f} ({permutations} permutations)")


def write_rows(rows: list[dict], path: str | None = None) -> None:
    path = path or os.path.join(paths.OUT, "subtype_balance.csv")
    with open(path, "w") as fh:
        keys = list(rows[0])
        fh.write(",".join(keys) + "\n")
        for r in rows:
            fh.write(",".join(r[k] if isinstance(r[k], str) else f"{r[k]:.6g}"
                             for k in keys) + "\n")


def run(permutations: int = N_PERM, seed: int = SEED) -> None:
    paths.ensure_dir(paths.OUT)
    seqs = read_cached_env()
    _, ref = env.load_or_fetch_hxb2()
    records, labels = prepare(seqs, ref)

    columns = conservation_columns(records, ref)
    rows = compare_columns(columns, labels, ref)
    observed = float(np.abs(np.array([r["delta"] for r in rows])).mean())
    p = permutation_p(columns, labels, ref, observed, permutations, seed)
    report_balance(rows, observed, p, permutations)
    write_rows(rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    run(permutations=args.permutations, seed=args.seed)


if __name__ == "__main__":
    main()
