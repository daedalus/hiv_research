#!/usr/bin/env python3
"""Codon-level dN/dS at N-glycosylation sequons in VMV and HIV Env.

For each virus, Env nucleotide sequences are mapped onto the reference Env
protein (VMV KV1772, HIV-1 HXB2, HIV-2 NC_001722), keeping the codon at
every aligned position. Codon pairs (reference codon vs query codon) are scored with the
Nei-Gojobori method (sites from each codon; differences averaged over
shortest mutational paths), accumulating synonymous/nonsynonymous sites and
differences per reference position. Positions are grouped into sequon
codons (N of N-X-S/T and the S/T) versus all other covered positions, and
stratified by the query's identity to the reference. The group contrast is
tested by permutation with coverage-matched controls.

Usage:
  lentiviral_glycan_dnds.py [--permutations 1000]

Outputs:
  outputs/lentiviral_dnds_positions.csv  per reference position
  outputs/lentiviral_dnds_groups.csv     aggregate pS, pN, omega, permutation p
"""
import argparse
import csv
import functools
import itertools
import os
import random
import warnings

from Bio import SeqIO
from Bio.Align import substitution_matrices, PairwiseAligner
from Bio.Data import CodonTable
from Bio.Seq import Seq


MIN_COVER = 10
MIN_ALIGNED = 100
MIN_IDENTITY = 0.35
CLUSTER_IDENTITY = 0.97
MAX_BIN_EDGES = (0.35, 0.55, 0.75, 1.01)
SEED = 0
HIV_DIR = "data/hiv_env_nt"
# (label, file prefix, reference GenBank file) per HIV type; HIV has no type 3
HIV_INPUTS = (("HIV1", "hiv1", "hxb2.gb"), ("HIV2", "hiv2", "hiv2.gb"))
PROTEIN_ALPHABET = set("ARNDCQEGHILKMFPSTWYV")
STANDARD = CodonTable.standard_dna_table
STOPS = set(STANDARD.stop_codons)


def make_aligner():
    a = PairwiseAligner()
    a.substitution_matrix = substitution_matrices.load("BLOSUM62")
    a.mode = "global"
    a.open_gap_score, a.extend_gap_score = -10.0, -0.5
    a.open_end_gap_score, a.extend_end_gap_score = -5.0, -0.5
    return a


@functools.lru_cache(maxsize=None)
def aa(codon):
    return str(Seq(codon).translate())


@functools.lru_cache(maxsize=None)
def codon_sites(codon):
    """(S, N): synonymous and nonsynonymous sites of one codon."""
    syn = 0.0
    for i in range(3):
        changes = [codon[:i] + b + codon[i + 1:] for b in "TCAG" if b != codon[i]]
        syn += sum(1 for c in changes if aa(c) == aa(codon)) / len(changes)
    return syn, 3.0 - syn


@functools.lru_cache(maxsize=None)
def path_diffs(c1, c2):
    """(syn, nonsyn) differences averaged over shortest paths, or None."""
    diff = [i for i in range(3) if c1[i] != c2[i]]
    if not diff:
        return 0.0, 0.0
    syn = non = paths = 0.0
    for order in itertools.permutations(diff):
        current = list(c1)
        s = n = 0
        usable = True
        for i in order:
            before = "".join(current)
            current[i] = c2[i]
            after = "".join(current)
            if after in STOPS:
                usable = False
                break
            if aa(before) == aa(after):
                s += 1
            else:
                n += 1
        if usable:
            syn += s
            non += n
            paths += 1
    if not paths:
        return None
    return syn / paths, non / paths


def frame_proteins(nt):
    nt = "".join(c if c in "ACGT" else "N" for c in nt.upper())
    rc = str(Seq(nt).reverse_complement())
    for seq in (nt, rc):
        for frame in range(3):
            prot = str(Seq(seq[frame:]).translate())
            yield frame, prot, seq


def env_codons(nt, ref, aligner):
    """Best mapping ref_pos -> (residue, codon) over the six frames."""
    best = None
    for frame, prot, seq in frame_proteins(nt):
        if len(prot) < 50:
            continue
        aln = aligner.align(ref, prot)[0]
        pairs, rpos, qpos = [], -1, -1
        for rc, qc in zip(aln[0], aln[1]):
            if rc != "-":
                rpos += 1
            if qc != "-":
                qpos += 1
            if rc == "-" or qc == "-" or qc not in PROTEIN_ALPHABET:
                continue
            start = frame + 3 * qpos
            codon = seq[start:start + 3]
            if len(codon) == 3 and codon not in STOPS:
                pairs.append((rpos, qc, codon))
        if len(pairs) < MIN_ALIGNED:
            continue
        identity = sum(1 for rp, qc, _ in pairs if ref[rp] == qc) / len(pairs)
        if identity >= MIN_IDENTITY and (best is None or len(pairs) > len(best)):
            best = pairs
    return best


def ref_codons_from_cds(cds_nt, ref_protein):
    cds_nt = cds_nt.upper()
    codons = [cds_nt[i:i + 3] for i in range(0, len(cds_nt) - 2, 3)]
    translated = "".join(aa(c) for c in codons).rstrip("*")
    if not translated.startswith(ref_protein.rstrip("*")):
        raise SystemExit("reference CDS translation does not match the protein")
    return codons[:len(ref_protein)]


def cluster(maps):
    def identity(a, b):
        shared = set(a) & set(b)
        if len(shared) < 50:
            return 0.0
        return sum(a[p][0] == b[p][0] for p in shared) / len(shared)

    kept = []
    for rid, mapping in sorted(maps, key=lambda x: -len(x[1])):
        if all(identity(mapping, k[1]) < CLUSTER_IDENTITY for k in kept):
            kept.append((rid, mapping))
    return kept


def accumulate(maps, ref_codons, bins=None):
    """Per position stats, optionally restricted to one identity bin."""
    stats = {}
    for rid, mapping in maps:
        shared = set(mapping) & set(range(len(ref_codons)))
        if not shared:
            continue
        identity = sum(mapping[p][0] == ref_protein_residue(p, mapping, ref_codons)
                       for p in shared) / len(shared)
        if bins is not None and not (bins[0] <= identity < bins[1]):
            continue
        for p in shared:
            ref_c = ref_codons[p]
            query_c = mapping[p][1]
            if ref_c in STOPS or query_c in STOPS:
                continue
            s_ref, _ = codon_sites(ref_c)
            s_q, _ = codon_sites(query_c)
            s_sites = (s_ref + s_q) / 2
            diffs = path_diffs(ref_c, query_c)
            if diffs is None:
                continue
            row = stats.setdefault(p, {"cover": 0, "S": 0.0, "N": 0.0,
                                       "Sd": 0.0, "Nd": 0.0,
                                       "Sd1": 0, "Nd1": 0})
            row["cover"] += 1
            row["S"] += s_sites
            row["N"] += 3 - s_sites
            row["Sd"] += diffs[0]
            row["Nd"] += diffs[1]
            # integer counts from unambiguous single-difference codons,
            # for the site-level selection test
            if len([i for i in range(3) if ref_c[i] != query_c[i]]) == 1:
                row["Sd1"] += int(diffs[0])
                row["Nd1"] += int(diffs[1])
    return stats


def bh_adjust(pvals):
    """Benjamini-Hochberg q-values for {key: p}, monotone from the top."""
    m = len(pvals)
    ranked = sorted(pvals, key=pvals.get)
    q, q_min = {}, 1.0
    for i in range(m, 0, -1):
        key = ranked[i - 1]
        q_min = min(q_min, pvals[key] * m / i)
        q[key] = q_min
    return q


def site_tests(stats):
    """Per-position binomial test of omega != 1 (FEL-like), then BH q.

    Under omega = 1 a change is nonsynonymous with probability N/(N+S);
    positive selection is an excess of nonsynonymous changes. Only
    single-difference codon pairs (integer counts) are used.
    """
    from math import comb

    def binom_upper(k, n, q):
        if n == 0:
            return 1.0
        return sum(comb(n, i) * q ** i * (1 - q) ** (n - i) for i in range(k, n + 1))

    tested = []
    for p, row in stats.items():
        n = row["Sd1"] + row["Nd1"]
        if row["cover"] < MIN_COVER or n < 5:
            row["site_p"] = ""
            row["site_q"] = ""
            continue
        q = row["N"] / (row["N"] + row["S"])
        row["site_p"] = min(1.0, binom_upper(row["Nd1"], n, q))
        tested.append(p)
    qvals = bh_adjust({p: stats[p]["site_p"] for p in tested})
    for p, q_val in qvals.items():
        stats[p]["site_q"] = round(q_val, 4)
    return stats


def ref_protein_residue(p, mapping, ref_codons):
    return aa(ref_codons[p])


def aggregate(stats, positions):
    total = {"S": 0.0, "N": 0.0, "Sd": 0.0, "Nd": 0.0}
    used = 0
    for p in positions:
        row = stats.get(p)
        if row is None or row["cover"] < MIN_COVER:
            continue
        used += 1
        for key in total:
            total[key] += row[key]
    p_s = total["Sd"] / total["S"] if total["S"] else 0.0
    p_n = total["Nd"] / total["N"] if total["N"] else 0.0
    omega = p_n / p_s if p_s else float("inf")
    return {**{k: round(v, 3) for k, v in total.items()},
            "pS": round(p_s, 4), "pN": round(p_n, 4),
            "omega": round(omega, 3) if omega != float("inf") else "inf",
            "used": used}


def permutation(stats, sequon_positions, rng, draws):
    """Coverage-matched control contrast: omega(sequon) - omega(control)."""
    eligible = [p for p, r in stats.items()
                if r["cover"] >= MIN_COVER and p not in sequon_positions]
    seq = [p for p in sequon_positions if p in stats and stats[p]["cover"] >= MIN_COVER]
    if not seq or not eligible:
        return None
    matched = {}
    for p in eligible:
        matched[p] = [q for q in seq
                      if 0.9 <= stats[p]["cover"] / max(stats[q]["cover"], 1) <= 1.1]
    controls = [p for p in eligible if matched[p]]

    def omega(positions):
        agg = aggregate(stats, positions)
        return agg["pN"] - agg["pS"]  # pN - pS is finite and monotone in omega

    observed = omega(seq) - omega(controls)
    exceed = 0
    pool = list(controls)
    for _ in range(draws):
        sample = rng.sample(pool, min(len(seq), len(pool)))
        if omega(sample) - omega(controls) >= observed:
            exceed += 1
    return {"sequon_positions": len(seq), "control_positions": len(controls),
            "delta_pN_minus_pS": round(observed, 4),
            "perm_p": round((exceed + 1) / (draws + 1), 4)}


def is_env(feature):
    """CDS of the env gene, by /gene or by /product (HIV-2 has no /gene)."""
    if feature.type != "CDS":
        return False
    if feature.qualifiers.get("gene", [""])[:1] == ["env"]:
        return True
    return any(p.lower().startswith(("env", "envelope"))
               for p in feature.qualifiers.get("product", []))


def vmv_inputs():
    ref = None
    cds = None
    for rec in SeqIO.parse("data/vmv/vmv_refseq.gb", "genbank"):
        for f in rec.features:
            if is_env(f):
                ref = f.qualifiers["translation"][0]
                cds = str(f.extract(rec.seq))
    records = [(r.id, str(r.seq)) for r in
               SeqIO.parse("data/vmv/vmv_nuccore.fasta", "fasta")]
    return ref, cds, records


def hiv_inputs(prefix="hiv1", ref_path=os.path.join(HIV_DIR, "hxb2.gb"),
               nt_dir=HIV_DIR):
    rec = next(SeqIO.parse(ref_path, "genbank"))
    ref = cds = None
    for f in rec.features:
        if is_env(f):
            ref = f.qualifiers["translation"][0]
            cds = str(f.extract(rec.seq))
    records = [(r.id, str(r.seq)) for r in
               SeqIO.parse(os.path.join(nt_dir, prefix + "_env_nuccore.fasta"),
                           "fasta")]
    return ref, cds, records


def hiv_virus_inputs():
    """(label, inputs) per HIV type whose cached reference exists."""
    viruses = []
    for name, prefix, ref_name in HIV_INPUTS:
        ref_path = os.path.join(HIV_DIR, ref_name)
        if not os.path.exists(ref_path):
            print("%s skipped: missing %s (fetch it with "
                  "tools/fetch_hiv_env_sequences.py)" % (name, ref_path))
            continue
        viruses.append((name, hiv_inputs(prefix, ref_path)))
    return viruses


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", default="outputs")
    ap.add_argument("--permutations", type=int, default=1000)
    args = ap.parse_args()
    warnings.filterwarnings("ignore")
    aligner = make_aligner()
    rng = random.Random(SEED)
    os.makedirs(args.out_dir, exist_ok=True)

    viruses = [("VMV", vmv_inputs())] + hiv_virus_inputs()

    position_rows, group_rows = [], []
    for name, (ref, cds, records) in viruses:
        ref_codons = ref_codons_from_cds(cds, ref)
        maps = []
        for rid, nt in records:
            pairs = env_codons(nt, ref, aligner)
            if not pairs:
                continue
            maps.append((rid, {rp: (qc, codon) for rp, qc, codon in pairs}))
        maps = cluster(maps)
        sequons = {p for p in range(len(ref) - 2)
                   if ref[p] == "N" and ref[p + 2] in "ST"}
        sequon_positions = sequons | {p + 2 for p in sequons}
        for label, bins in [("all", None)] + [
                ("identity %.2f-%.2f" % (lo, hi), (lo, hi))
                for lo, hi in zip(MAX_BIN_EDGES, MAX_BIN_EDGES[1:])]:
            stats = accumulate(maps, ref_codons, bins)
            site_tests(stats)
            for p in sorted(stats):
                row = stats[p]
                if row["cover"] < MIN_COVER:
                    continue
                position_rows.append({
                    "virus": name, "stratum": label, "ref_pos": p + 1,
                    "group": "sequon" if p in sequon_positions else "other",
                    "cover": row["cover"],
                    **{k: (round(v, 3) if isinstance(v, float) else v)
                       for k, v in row.items() if k != "cover"}})
            for group, positions in (
                    ("sequon", sorted(sequon_positions)),
                    ("other", sorted(p for p in stats if p not in sequon_positions))):
                agg = aggregate(stats, positions)
                if not agg["used"]:
                    continue
                group_rows.append({"virus": name, "stratum": label,
                                   "group": group, "positions": len(positions),
                                   **agg})
                print(group_rows[-1])
            perm = permutation(stats, sequon_positions, rng, args.permutations)
            if perm:
                group_rows.append({"virus": name, "stratum": label,
                                   "group": "permutation", "positions": "",
                                   "S": "", "N": "", "Sd": "", "Nd": "",
                                   "pS": "", "pN": "", "omega": "", **perm})
                print(group_rows[-1])
            hits = [p for p, r in stats.items()
                    if r.get("site_q", "") != "" and r["site_q"] < 0.05]
            print({"virus": name, "stratum": label, "site_q<0.05": len(hits),
                   "sequon_hits": sum(1 for p in hits if p in sequon_positions),
                   "positions_tested": sum(1 for r in stats.values()
                                           if r.get("site_q", "") != "")})

    with open(os.path.join(args.out_dir, "lentiviral_dnds_positions.csv"),
              "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(position_rows[0]))
        writer.writeheader()
        writer.writerows(position_rows)
    with open(os.path.join(args.out_dir, "lentiviral_dnds_groups.csv"),
              "w", newline="") as fh:
        fields = []
        for row in group_rows:
            fields += [k for k in row if k not in fields]
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(group_rows)


if __name__ == "__main__":
    main()
