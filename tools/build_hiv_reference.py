#!/usr/bin/env python3
"""Build an HIV-1-aware JAFFA transcriptome and synthetic HIV-host chimeras.

The JAFFA reference is hg38 + GENCODE49 (human). To detect HIV-host fusions we
append HIV-1 (HXB2, NC_001802.1) transcripts to the transcriptome FASTA and the
gene table (.tab), and build chimeric transcripts (host 5' + HIV 3' and vice
versa) used as a positive-control input for JAFFA_direct.

The .tab uses the UCSC-genePred-like columns read by JAFFA's C++ helpers:
  name name2 chrom strand txStart txEnd exonCount exonStarts exonEnds exonFrames
(exon coordinates are 0-based half-open, as in genePred).

Usage:
  build_hiv_reference.py --ref-dir DIR [--gtf GTF]
"""
import argparse
import os


def read_fasta(path):
    seqs, name, chunks = {}, None, []
    with open(path) as fh:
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


def write_fasta(path, records):
    with open(path, "w") as fh:
        for header, seq in records:
            fh.write(">%s\n%s\n" % (header, seq))


# HIV-1 HXB2 transcripts (1-based, inclusive), from the NCBI RefSeq feature
# table (NC_001802.1). Joins are the spliced CDS exons; the genome and the
# 5' leader are added for coverage.
HIV_TRANSCRIPTS = {
    "HIV1_genome": [(1, 9181)],
    "HIV1_leader": [(1, 336)],
    "HIV1_gag": [(336, 1838)],
    "HIV1_gagpol": [(336, 4642)],
    "HIV1_vif": [(4587, 5165)],
    "HIV1_vpr": [(5105, 5319)],
    "HIV1_vpu": [(5608, 5856)],
    "HIV1_env": [(5771, 8341)],
    "HIV1_nef": [(8343, 8963)],
    "HIV1_tat": [(5377, 5591), (7925, 7970)],
    "HIV1_rev": [(5516, 5591), (7925, 8199)],
}

TAB_HEADER = ("name", "name2", "chrom", "strand", "txStart", "txEnd",
              "exonCount", "exonStarts", "exonEnds", "exonFrames")


def gtf_transcript_table(gtf_path):
    """name -> (name2, chrom, strand, txStart, txEnd, exonStarts, exonEnds, exonFrames)"""
    rows = {}
    with open(gtf_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            attrs = f[8]
            tid = attrs.split('transcript_id "')[1].split('"')[0]
            gene = attrs.split('gene_name "')[1].split('"')[0]
            chrom, start, end, strand, frame = f[0], int(f[3]) - 1, int(f[4]), f[6], f[7]
            r = rows.get(tid)
            if r is None:
                r = rows[tid] = [gene, chrom, strand, []]
            r[3].append((start, end, frame))
    out = {}
    for tid, r in rows.items():
        gene, chrom, strand, exons = r
        exons.sort()
        starts = ",".join(str(e[0]) for e in exons)
        ends = ",".join(str(e[1]) for e in exons)
        frames = ",".join(e[2] for e in exons)
        out[tid] = (gene, chrom, strand, exons[0][0], exons[-1][1],
                    len(exons), starts, ends, frames)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref-dir", required=True)
    ap.add_argument("--gtf", default=None, help="GENCODE GTF(.gz handled by caller)")
    ap.add_argument("--out-prefix", default="hg38_gencode49_hiv")
    args = ap.parse_args()
    R = args.ref_dir

    host_fa = read_fasta(os.path.join(R, "hg38_gencode49.fa"))
    hiv = read_fasta(os.path.join(R, "hiv", "hiv1_hxb2.fa"))
    hiv_seq = list(hiv.values())[0]

    # --- HIV transcripts (real HXB2 coordinates on the chrHIV contig) ---
    hiv_records, hiv_tab = [], []
    for name, segs in HIV_TRANSCRIPTS.items():
        seq = "".join(hiv_seq[a - 1:b] for a, b in segs)
        starts = [a - 1 for a, b in segs]
        ends = [b for a, b in segs]
        hiv_records.append(("%s|HIV1|chrHIV:%d-%d" % (name, min(starts) + 1, max(ends)), seq))
        hiv_tab.append((name, "HIV1", "chrHIV", "+", min(starts), max(ends),
                        len(segs), ",".join(map(str, starts)), ",".join(map(str, ends)),
                        ",".join("." for _ in segs)))
    write_fasta(os.path.join(R, "hiv", "hiv_transcripts.fa"), hiv_records)
    hiv_trans = {name: "".join(hiv_seq[a - 1:b] for a, b in segs)
                 for name, segs in HIV_TRANSCRIPTS.items()}

    # --- combined transcriptome fasta ---
    combined = list(host_fa.items()) + \
        [("%s|HIV1|" % n.split("|")[0], s) for n, s in hiv_records]
    write_fasta(os.path.join(R, args.out_prefix + ".fa"), combined)

    # --- annotation tables (human from GTF, then HIV rows) ---
    gtf = args.gtf or os.path.join(R, "gencode.v49.annotation.gtf")
    human = gtf_transcript_table(gtf)
    order = {"name": 0, "name2": 1, "chrom": 2, "strand": 3, "txStart": 4,
             "txEnd": 5, "exonCount": 6, "exonStarts": 7, "exonEnds": 8,
             "exonFrames": 9}
    with open(os.path.join(R, "hg38_gencode49.tab"), "w") as fh:
        fh.write("\t".join(TAB_HEADER) + "\n")
        for tid in sorted(human):
            fh.write("\t".join([tid] + [str(x) for x in human[tid]]) + "\n")
    with open(os.path.join(R, args.out_prefix + ".tab"), "w") as fh:
        fh.write("\t".join(TAB_HEADER) + "\n")
        for tid in sorted(human):
            fh.write("\t".join([tid] + [str(x) for x in human[tid]]) + "\n")
        for row in hiv_tab:
            fh.write("\t".join(str(x) for x in row) + "\n")

    # --- synthetic chimeras (positive controls) ---
    # Junctions are placed exactly at exon boundaries so JAFFA's overhang
    # correction can reconcile the two breakpoints (overhang must be < 20 bp).
    def by_id(prefix):
        for k, v in host_fa.items():
            if k.split("|")[0] == prefix:
                return v
        raise KeyError(prefix)

    def exon_boundaries(tid):
        with open(os.path.join(R, "hg38_gencode49.tab")) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            col = {n: i for i, n in enumerate(header)}
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[col["name"]] == tid:
                    starts = [int(x) for x in f[col["exonStarts"]].split(",")]
                    ends = [int(x) for x in f[col["exonEnds"]].split(",")]
                    cum = [0]
                    for s, e in zip(starts, ends):
                        cum.append(cum[-1] + (e - s))
                    return cum  # transcript-space exon boundaries
        raise KeyError(tid)

    ccr5 = by_id("ENST00000292303.5")
    tpmt = by_id("ENST00000309983.5")
    bc = exon_boundaries("ENST00000292303.5")   # CCR5
    bt = exon_boundaries("ENST00000309983.5")   # TPMT
    host5 = ccr5[:bc[1]]                        # 5' part up to end of exon 1
    host3 = tpmt[bt[-2]:]                       # 3' part from start of last exon

    def copies(name, seq, n=3):
        base, genes = name.split("|")[0], name.split("|")[1]
        return [("%s_%d|%s|" % (base, i + 1, genes), seq) for i in range(n)]

    chimeras = []
    # human control: CCR5 :: TPMT
    chimeras += copies("chim_CCR5_TPMT|CCR5-TPMT|", host5 + host3)
    # host 5' -> HIV 3' (junction at HIV exon start)
    chimeras += copies("chim_CCR5_HIV1gag|CCR5-HIV1|", host5 + hiv_trans["HIV1_gag"][:400])
    chimeras += copies("chim_CCR5_HIV1tat|CCR5-HIV1|", host5 + hiv_trans["HIV1_tat"][:215])
    # HIV 5' -> host 3' (full spliced HIV transcript :: TPMT)
    chimeras += copies("chim_HIV1env_TPMT|HIV1-TPMT|", hiv_trans["HIV1_env"] + host3)
    chimeras += copies("chim_HIV1rev_TPMT|HIV1-TPMT|", hiv_trans["HIV1_rev"] + host3)
    write_fasta(os.path.join(R, "hiv", "chimeras.fasta"), chimeras)
    write_fasta(os.path.join(R, "hiv", "human_chimera.fasta"),
                copies("chim_CCR5_TPMT|CCR5-TPMT|", host5 + host3))
    print("wrote transcriptomes and .tab files (", len(human), "human transcripts )")
    print("wrote", os.path.join(R, "hiv", "chimeras.fasta"))


if __name__ == "__main__":
    main()
