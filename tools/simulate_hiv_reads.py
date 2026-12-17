#!/usr/bin/env python3
"""Simulate realistic paired-end RNA-seq reads containing HIV-host chimeras.

Produces Illumina-style FASTQ (with sequencing errors and quality strings),
plus a truth table of the fusion events injected, so JAFFA calls can be
validated for sensitivity and false positives.

Usage:
  simulate_hiv_reads.py --ref-dir DIR --out-dir DIR [--pairs 100000] [--seed 7]
"""
import argparse
import gzip
import os
import random


def read_fasta(path):
    seqs, name, chunks = {}, None, []
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name, chunks = line[1:], []
            else:
                chunks.append(line)
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(COMP)[::-1]


def make_quality(length, rng):
    """Illumina-ish quality: high in the middle, dropping towards the end."""
    qs = []
    for i in range(length):
        q = int(rng.gauss(36 - 8 * (i / max(1, length - 1)) ** 2, 2.5))
        qs.append(chr(33 + max(20, min(40, q))))
    return "".join(qs)


def mutate(seq, rng, rate=0.01):
    out = []
    for b in seq:
        if rng.random() < rate:
            out.append(rng.choice([x for x in "ACGT" if x != b]))
        else:
            out.append(b)
    return "".join(out)


def write_record(fh, name, seq, rng):
    fh.write("@%s\n%s\n+\n%s\n" % (name, seq, make_quality(len(seq), rng)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--pairs", type=int, default=100000)
    ap.add_argument("--read-len", type=int, default=150)
    ap.add_argument("--frag-mean", type=int, default=300)
    ap.add_argument("--frag-sd", type=int, default=50)
    ap.add_argument("--error-rate", type=float, default=0.01)
    ap.add_argument("--fusions-per-event", type=int, default=8)
    ap.add_argument("--no-fusions", action="store_true",
                    help="background reads only (negative control)")
    ap.add_argument("--seed", type=int, default=7)
    args = ap.parse_args()
    rng = random.Random(args.seed)
    R = args.ref_dir
    os.makedirs(args.out_dir, exist_ok=True)

    host = read_fasta(os.path.join(R, "hg38_gencode49.fa"))
    hiv = read_fasta(os.path.join(R, "hiv", "hiv_transcripts.fa"))
    host_items = [(k, v) for k, v in host.items() if len(v) > 2 * args.read_len]
    # length-weighted sampling ~ expression
    host_weights = [len(v) for _, v in host_items]
    hiv_items = [(k, v) for k, v in hiv.items() if len(v) > args.read_len]

    # fusion events: (host transcript id, HIV transcript name)
    events = [
        ("ENST00000292303.5", "HIV1_gag"),   # CCR5 :: gag
        ("ENST00000292303.5", "HIV1_tat"),   # CCR5 :: tat (spliced)
        ("ENST00000309983.5", "HIV1_rev"),   # TPMT :: rev (spliced)
        ("ENST00000309983.5", "HIV1_env"),   # TPMT :: env
    ]

    fq1 = gzip.open(os.path.join(args.out_dir, "reads_1.fastq.gz"), "wt")
    fq2 = gzip.open(os.path.join(args.out_dir, "reads_2.fastq.gz"), "wt")
    truth = []
    n = 0

    def emit(frag, tag=None):
        nonlocal n
        n += 1
        frag = mutate(frag, rng, args.error_rate)
        if rng.random() < 0.5:
            frag = revcomp(frag)
        r1 = frag[:args.read_len]
        r2 = revcomp(frag[-args.read_len:])
        write_record(fq1, "sim_%07d/1" % n, r1, rng)
        write_record(fq2, "sim_%07d/2" % n, r2, rng)
        return n

    # ---- background reads ----
    # One batched weighted draw: random.choices rebuilds its cumulative weight
    # table per call, so drawing 100k transcripts one at a time is O(n*pairs).
    drawn = rng.choices(host_items, weights=host_weights, k=args.pairs)
    for tid, tseq in drawn:
        flen = max(2 * args.read_len, int(rng.gauss(args.frag_mean, args.frag_sd)))
        flen = min(flen, len(tseq))
        p = rng.randint(0, len(tseq) - flen)
        emit(tseq[p:p + flen])

    # ---- chimeric reads ----
    for host_id, hiv_name in ([] if args.no_fusions else events):
        host_t = next(v for k, v in host.items() if k.split("|")[0] == host_id)
        hiv_t = hiv[[k for k in hiv if k.startswith(hiv_name + "|")][0]]
        # chimeric mRNA: 5' host part + 3' HIV part, junction in the middle
        j_host = min(len(host_t), 800)
        j_hiv = min(len(hiv_t), 800)
        chim = host_t[:j_host] + hiv_t[:j_hiv]
        junction = j_host
        made = 0
        # spanning fragments: the junction is placed at a random offset inside
        # the fragment so reads frequently straddle it (JAFFA assembles those;
        # a junction exactly between the mates is filtered away as known reads)
        for _ in range(args.fusions_per_event):
            flen = max(2 * args.read_len, int(rng.gauss(args.frag_mean, args.frag_sd)))
            flen = min(flen, len(chim))
            j = rng.randint(30, flen - 30)
            p = max(0, min(junction - j, len(chim) - flen))
            emit(chim[p:p + flen])
            made += 1
        truth.append((host_id, hiv_name, made))

    fq1.close()
    fq2.close()

    with open(os.path.join(args.out_dir, "truth.csv"), "w") as fh:
        fh.write("host_transcript,hiv_transcript,fragments\n")
        for h, v, m in truth:
            fh.write("%s,%s,%d\n" % (h, v, m))
    print("wrote %d read pairs (%d fusion fragments)" % (n, sum(t[2] for t in truth)))


if __name__ == "__main__":
    main()
