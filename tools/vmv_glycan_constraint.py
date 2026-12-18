#!/usr/bin/env python3
"""N-glycosylation sequon co-preservation in Visna-maedi virus vs HIV Env.

Tests hypothesis H10 (docs/visna_maedi_facts.md): if VMV Env glycans are an
entry handle (mannose receptor) the sequon should behave as a co-preserved
unit, whereas HIV-1 Env glycans are thought to turn over under antibody
pressure.

For every available Env sequence (VMV: all nuccore records in data/vmv/;
HIV-1: data/env_sequences.fasta; HIV-2: data/hiv_env_nt/hiv2_env_nuccore.fasta) the protein is mapped onto its reference
Env (VMV KV1772 NC_001452.1; HIV-1 HXB2 NP_057856.1) by global alignment
with end-gap penalties. A reference sequon is N at reference position p and
S/T at p+2. For each sequon with enough coverage:
  observed   = fraction of covering sequences keeping N(p) AND S/T(p+2)
  expected   = f_N(p) * f_ST(p+2)   (independence from the marginals)
The aggregate excess (mean observed - mean expected) is tested by a seeded
permutation that shuffles N/not-N labels across sequences within each sequon
keeping every marginal fixed. Sequences are also greedily clustered at 97%
identity over shared positions to remove near-clones.

Usage:
  vmv_glycan_constraint.py [--out-dir outputs] [--permutations 10000]

Outputs:
  outputs/vmv_glycan_sequons.csv   one row per reference sequon (both viruses)
  outputs/vmv_glycan_summary.csv   per-virus aggregates with permutation p
"""
import argparse
import csv
import os
import random
import warnings

from Bio import SeqIO
from Bio.Align import substitution_matrices, PairwiseAligner
from Bio.Seq import Seq


MIN_COVER = 10
MIN_ALIGNED = 100
MIN_IDENTITY = 0.35
CLUSTER_IDENTITY = 0.97
MIN_SHARED = 50
PROTEIN_ALPHABET = set("ARNDCQEGHILKMFPSTWYV")
SEED = 0


def make_aligner():
    a = PairwiseAligner()
    a.substitution_matrix = substitution_matrices.load("BLOSUM62")
    a.mode = "global"
    a.open_gap_score, a.extend_gap_score = -10.0, -0.5
    a.open_end_gap_score, a.extend_end_gap_score = -5.0, -0.5
    return a


def frame_proteins(nt):
    """Six-frame translation with (strand, frame, protein, nucleotide view)."""
    nt = "".join(c if c in "ACGT" else "N" for c in nt.upper())
    rc = str(Seq(nt).reverse_complement())
    for strand, seq in (("+", nt), ("-", rc)):
        for frame in range(3):
            prot = str(Seq(seq[frame:]).translate())
            yield strand, frame, prot, seq


def _pairs(aln, ref):
    pairs, rpos, qpos = [], -1, -1
    for rc, qc in zip(aln[0], aln[1]):
        if rc != "-":
            rpos += 1
        if qc != "-":
            qpos += 1
        if rc != "-" and qc != "-" and qc in PROTEIN_ALPHABET:
            pairs.append((rpos, qc))
    if len(pairs) < MIN_ALIGNED:
        return None
    identity = sum(1 for rp, qc in pairs if ref[rp] == qc) / len(pairs)
    return dict(pairs) if identity >= MIN_IDENTITY else None


def env_map(seq, ref, aligner, is_nucleotide):
    """Best mapping ref_pos -> residue for one Env sequence, or None."""
    if not is_nucleotide:
        query = "".join(c if c in PROTEIN_ALPHABET else "X" for c in seq.upper())
        return _pairs(aligner.align(ref, query)[0], ref)
    best = None
    for _, _, prot, _ in frame_proteins(seq):
        if len(prot) < 50:
            continue
        mapping = _pairs(aligner.align(ref, prot)[0], ref)
        if mapping and (best is None or len(mapping) > len(best)):
            best = mapping
    return best


def collect(records, ref, aligner, is_nucleotide):
    """Deduplicated (record_id, {ref_pos: residue}) list."""
    out, seen = [], set()
    for rid, seq in records:
        mapping = env_map(seq, ref, aligner, is_nucleotide)
        if not mapping:
            continue
        signature = "".join(mapping[p] for p in sorted(mapping))
        if signature in seen:
            continue
        seen.add(signature)
        out.append((rid, mapping))
    return out


def identity(a, b):
    shared = set(a) & set(b)
    if len(shared) < MIN_SHARED:
        return 0.0
    return sum(a[p] == b[p] for p in shared) / len(shared)


def cluster(maps, threshold=CLUSTER_IDENTITY):
    """Greedy clustering: keep the first (longest) sequence of each cluster."""
    kept = []
    for rid, mapping in sorted(maps, key=lambda x: -len(x[1])):
        if all(identity(mapping, k[1]) < threshold for k in kept):
            kept.append((rid, mapping))
    return kept


def sequon_rows(maps, ref):
    """Per sequon: preserving sequences and marginals, plus permutation draws."""
    rows = []
    for p in range(len(ref) - 2):
        if ref[p] != "N" or ref[p + 2] not in "ST":
            continue
        keep = [tuple(m[q] for q in (p, p + 1, p + 2))
                for _, m in maps if p in m and p + 1 in m and p + 2 in m]
        if len(keep) < MIN_COVER:
            continue
        rows.append({"ref_pos": p + 1, "ref_sequon": ref[p:p + 3],
                     "keep": keep})
    return rows


def controls(maps, ref):
    """Mean N and S/T preservation at non-sequon positions (context)."""
    cover = {}
    for _, m in maps:
        for pos, res in m.items():
            cover.setdefault(pos, []).append(res)
    n_vals, st_vals = [], []
    for p, entries in cover.items():
        if len(entries) < MIN_COVER:
            continue
        if ref[p] == "N" and (p + 2 >= len(ref) or ref[p + 2] not in "ST"):
            n_vals.append(sum(1 for r in entries if r == "N") / len(entries))
        if ref[p] in "ST" and (p - 2 < 0 or ref[p - 2] != "N"):
            st_vals.append(sum(1 for r in entries if r in "ST") / len(entries))
    return {"N_not_sequon": n_vals, "ST_not_sequon": st_vals}


def aggregate(rows, permutations, rng):
    """Mean observed and mean independence expectation, with permutation p."""
    if not rows:
        return None
    n = len(rows)
    observed = sum(sum(1 for r0, _, r2 in r["keep"] if r0 == "N" and r2 in "ST")
                   / len(r["keep"]) for r in rows) / n
    expected = 0.0
    for r in rows:
        k = r["keep"]
        f_n = sum(1 for r0, _, _ in k if r0 == "N") / len(k)
        f_st = sum(1 for _, _, r2 in k if r2 in "ST") / len(k)
        expected += f_n * f_st
    expected /= n
    exceed = 0
    for _ in range(permutations):
        stat = 0.0
        for r in rows:
            k = r["keep"]
            labels = [r0 == "N" for r0, _, _ in k]
            rng.shuffle(labels)
            stat += sum(1 for lab, (_, _, r2) in zip(labels, k)
                        if lab and r2 in "ST") / len(k)
        if stat / n >= observed:
            exceed += 1
    return {"sequons": n, "observed": round(observed, 4),
            "expected_indep": round(expected, 4),
            "excess": round(observed - expected, 4),
            "perm_p": round((exceed + 1) / (permutations + 1), 4)}


def vmv_records():
    return [(r.id, str(r.seq).upper())
            for r in SeqIO.parse("data/vmv/vmv_nuccore.fasta", "fasta")]


def hiv_records():
    return [(r.id, str(r.seq).upper())
            for r in SeqIO.parse("data/env_sequences.fasta", "fasta")]


def vmv_ref():
    for rec in SeqIO.parse("data/vmv/vmv_refseq.gb", "genbank"):
        for f in rec.features:
            if f.type == "CDS" and f.qualifiers.get("gene", [""])[0] == "env":
                return f.qualifiers["translation"][0]
    raise SystemExit("no env CDS in data/vmv/vmv_refseq.gb; run the fetcher")


def hiv_ref():
    return str(next(SeqIO.parse("data/hxb2_env.fasta", "fasta")).seq)


def hiv2_records(path="data/hiv_env_nt/hiv2_env_nuccore.fasta"):
    return [(r.id, str(r.seq).upper()) for r in SeqIO.parse(path, "fasta")]


def hiv2_ref(path="data/hiv_env_nt/hiv2.gb"):
    """HIV-2 Env from the reference record (annotated by product, not gene)."""
    for rec in SeqIO.parse(path, "genbank"):
        for f in rec.features:
            if f.type == "CDS" and any(
                    p.lower().startswith("env")
                    for p in f.qualifiers.get("product", [])):
                return f.qualifiers["translation"][0]
    raise SystemExit("no env CDS in %s; run the fetcher" % path)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", default="outputs")
    ap.add_argument("--permutations", type=int, default=10000)
    ap.add_argument("--bins", default="0.35,0.55,0.75,1.01",
                    help="identity-to-reference bin edges for stratification")
    args = ap.parse_args()
    warnings.filterwarnings("ignore")
    aligner = make_aligner()
    rng = random.Random(SEED)
    os.makedirs(args.out_dir, exist_ok=True)

    summary = []
    sequon_out = []
    bins = [float(x) for x in args.bins.split(",")]
    for name, ref, records, is_nucleotide in (
            ("VMV", vmv_ref(), vmv_records(), True),
            ("HIV1", hiv_ref(), hiv_records(), False),
            ("HIV2", hiv2_ref(), hiv2_records(), True)):
        maps = collect(records, ref, aligner, is_nucleotide)
        clustered = cluster(maps)
        ctrl = controls(maps, ref)
        context = {
            "N_not_sequon": round(sum(ctrl["N_not_sequon"])
                                  / max(len(ctrl["N_not_sequon"]), 1), 4),
            "ST_not_sequon": round(sum(ctrl["ST_not_sequon"])
                                   / max(len(ctrl["ST_not_sequon"]), 1), 4)}
        for label, subset in (("all", maps), ("clustered97", clustered)):
            rows = sequon_rows(subset, ref)
            agg = aggregate(rows, args.permutations, rng)
            if agg is None:
                continue
            summary.append({"virus": name, "set": label,
                            "bin_lo": "", "bin_hi": "",
                            "sequences": len(subset), **agg, **context})
            print(summary[-1])
            if label == "clustered97":
                for r in rows:
                    k = r["keep"]
                    sequon_out.append({
                        "virus": name, "ref_pos": r["ref_pos"],
                        "ref_sequon": r["ref_sequon"], "cover": len(k),
                        "observed": round(sum(1 for r0, _, r2 in k
                                              if r0 == "N" and r2 in "ST") / len(k), 4),
                        "f_N": round(sum(1 for r0, _, _ in k if r0 == "N") / len(k), 4),
                        "f_ST": round(sum(1 for _, _, r2 in k if r2 in "ST") / len(k), 4)})
        # stratification by identity to the reference: the aggregate excess
        # can be a mixture of very different divergence levels
        with_id = [(rid, m, sum(m[p] == ref[p] for p in m) / len(m))
                   for rid, m in clustered]
        for lo, hi in zip(bins, bins[1:]):
            subset = [(rid, m) for rid, m, ident in with_id if lo <= ident < hi]
            rows = sequon_rows(subset, ref)
            agg = aggregate(rows, args.permutations, rng) if rows else None
            if agg is None:
                continue
            summary.append({"virus": name, "set": "clustered97_bin",
                            "bin_lo": lo, "bin_hi": hi,
                            "sequences": len(subset), **agg})
            print(summary[-1])

    with open(os.path.join(args.out_dir, "vmv_glycan_sequons.csv"), "w",
              newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(sequon_out[0]))
        writer.writeheader()
        writer.writerows(sequon_out)
    with open(os.path.join(args.out_dir, "vmv_glycan_summary.csv"), "w",
              newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)


if __name__ == "__main__":
    main()
