#!/usr/bin/env python3
"""Compare Visna-maedi virus (VMV) and HIV-1 (HXB2) sequences.

VMV proteins come from the RefSeq GenBank record cached by
tools/fetch_vmv_sequences.py (data/vmv/vmv_refseq.gb, NC_001452.1).
HIV-1 HXB2 (NC_001802.1) is fetched once into data/hxb2/ and cached.

Comparison: every VMV CDS product is locally aligned (BLOSUM62, BLAST-like
gap costs) against every HXB2 CDS product; the best hit per VMV protein is
reported with its identity and a z-score against a null of shuffled VMV
sequences (same amino-acid composition). Nucleotide relatedness is measured
as the fraction of VMV 20-mers present in HXB2 (both strands) versus the
same fraction for a shuffled HXB2 control.

Usage:
  compare_vmv_hiv.py [--vmv-gb data/vmv/vmv_refseq.gb] [--force]

Outputs:
  outputs/vmv_hiv_proteins.csv   best HXB2 hit per VMV protein + null stats
  outputs/vmv_hiv_kmers.csv      nucleotide 20-mer sharing vs shuffled null
"""
import argparse
import csv
import os
import random
import urllib.parse
import urllib.request

from Bio import SeqIO
from Bio.Align import substitution_matrices
from Bio.Align import PairwiseAligner


EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
HXB2 = "NC_001802.1"
K = 20
SHUFFLES = 50
SEED = 0


def fetch_hxb2(out_dir):
    """Cache the HXB2 genome and its CDS protein translations."""
    genome = os.path.join(out_dir, "hxb2.fa")
    proteins = os.path.join(out_dir, "hxb2_cds_aa.fasta")
    os.makedirs(out_dir, exist_ok=True)
    for path, rettype in ((genome, "fasta"), (proteins, "fasta_cds_aa")):
        if os.path.exists(path):
            continue
        query = urllib.parse.urlencode({
            "db": "nuccore", "id": HXB2, "rettype": rettype,
            "retmode": "text", "tool": "hiv_research_vmv_fetch"})
        try:
            with urllib.request.urlopen("%s/efetch.fcgi?%s" % (EUTILS, query),
                                        timeout=60) as fh:
                body = fh.read()
        except urllib.error.URLError as exc:
            raise SystemExit("cannot fetch HXB2 (%s); offline?" % exc.reason)
        with open(path, "wb") as fh:
            fh.write(body)
    return genome, proteins


def cds_proteins(path, fmt):
    """gene:product -> protein sequence for every annotated CDS."""
    out = {}
    for rec in SeqIO.parse(path, fmt):
        if fmt == "fasta":
            out[rec.id] = str(rec.seq)
            continue
        for feature in rec.features:
            if feature.type != "CDS" or "translation" not in feature.qualifiers:
                continue
            gene = feature.qualifiers.get("gene", ["?"])[0]
            product = feature.qualifiers.get("product", [gene])[0].split()[0]
            key, i = "%s:%s" % (gene, product), 1
            while key in out:
                i += 1
                key = "%s:%s#%d" % (gene, product, i)
            out[key] = feature.qualifiers["translation"][0]
    return out


def make_aligner():
    aligner = PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score, aligner.extend_gap_score = -11, -1
    aligner.mode = "local"
    return aligner


def score_pair(aligner, a, b):
    """(score, identities, aligned residues) of the best local alignment."""
    aln = max(aligner.align(a, b), key=lambda x: x.score)
    ident = length = 0
    for (a0, a1), (b0, b1) in zip(aln.aligned[0], aln.aligned[1]):
        sa, sb = a[int(a0):int(a1)], b[int(b0):int(b1)]
        length += len(sa)
        ident += sum(x == y for x, y in zip(sa, sb))
    return aln.score, ident, length


def kmers(seq, k=K):
    return {seq[i:i + k] for i in range(len(seq) - k + 1)}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--vmv-gb", default="data/vmv/vmv_refseq.gb")
    ap.add_argument("--hxb2-dir", default="data/hxb2")
    ap.add_argument("--out-dir", default="outputs")
    ap.add_argument("--force", action="store_true", help="refetch HXB2")
    args = ap.parse_args()
    if args.force:
        for name in ("hxb2.fa", "hxb2_cds_aa.fasta"):
            path = os.path.join(args.hxb2_dir, name)
            if os.path.exists(path):
                os.remove(path)
    genome_path, protein_path = fetch_hxb2(args.hxb2_dir)

    aligner = make_aligner()

    vmv = cds_proteins(args.vmv_gb, "genbank")
    hiv = cds_proteins(protein_path, "fasta")
    rng = random.Random(SEED)
    os.makedirs(args.out_dir, exist_ok=True)
    with open(os.path.join(args.out_dir, "vmv_hiv_proteins.csv"), "w",
              newline="") as fh, open(os.path.join(
                  args.out_dir, "vmv_hiv_allpairs.csv"), "w", newline="") as fh_all:
        writer = csv.writer(fh)
        writer.writerow(["vmv_protein", "vmv_len", "hxb2_hit", "aligned",
                         "identity_pct", "score", "null_mean", "null_sd", "z"])
        writer_all = csv.writer(fh_all)
        writer_all.writerow(["vmv_protein", "hxb2_hit", "aligned",
                             "identity_pct", "score", "z"])
        for name in sorted(vmv):
            seq = vmv[name]
            pairs = {hname: score_pair(aligner, seq, h)
                     for hname, h in hiv.items()}
            (score, ident, length), hit = max(
                (value, hname) for hname, value in pairs.items())
            null = []
            for _ in range(SHUFFLES):
                shuffled = list(seq)
                rng.shuffle(shuffled)
                null.append(max(score_pair(aligner, "".join(shuffled), h)[0]
                                for h in hiv.values()))
            mean = sum(null) / len(null)
            sd = (sum((x - mean) ** 2 for x in null) / len(null)) ** 0.5
            z = (score - mean) / sd if sd else float("nan")
            writer.writerow([name, len(seq), hit, length,
                             round(100 * ident / max(length, 1), 1),
                             round(score, 1), round(mean, 1), round(sd, 1),
                             round(z, 1)])
            for hname, (s, i, ln) in pairs.items():
                writer_all.writerow([name, hname, ln,
                                     round(100 * i / max(ln, 1), 1),
                                     round(s, 1),
                                     round((s - mean) / sd, 1) if sd else ""])

    vmv_nt = str(next(SeqIO.parse(args.vmv_gb, "genbank")).seq).upper()
    hiv_nt = str(next(SeqIO.parse(genome_path, "fasta")).seq).upper()
    complement = str.maketrans("ACGT", "TGCA")

    def both_strands(seq):
        return kmers(seq) | kmers(seq.translate(complement)[::-1])

    vmv_set = kmers(vmv_nt)
    shared = len(vmv_set & both_strands(hiv_nt)) / len(vmv_set)
    shuffled = list(hiv_nt)
    rng.shuffle(shuffled)
    null_shared = len(vmv_set & both_strands("".join(shuffled))) / len(vmv_set)
    with open(os.path.join(args.out_dir, "vmv_hiv_kmers.csv"), "w",
              newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["k", "vmv_kmers", "shared_fraction",
                         "shuffled_hxb2_fraction"])
        writer.writerow([K, len(vmv_set), round(shared, 5),
                         round(null_shared, 5)])
    print("wrote %s/vmv_hiv_{proteins,kmers}.csv" % args.out_dir)


if __name__ == "__main__":
    main()
