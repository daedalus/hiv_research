#!/usr/bin/env python3
"""HIV-associated read extraction and host-junction scan for one RNA-seq run.

Question: does a run contain reads that are chimeric between an HIV transcript
and a host transcript?

Model: reads are locally aligned to an HIV-only index (bowtie2 --local), the
HIV-associated reads are extracted by ID, and those reads are split-aligned
against the combined host+HIV transcriptome (minimap2). Gene pairs come from
Track 5's SAM parsing. This is the targeted version of the full JAFFA pipeline:
it concentrates the junction search on the small HIV-containing fraction.

Usage:
    python tools/junction_scan.py --reads1 R1.fastq.gz --reads2 R2.fastq.gz \
        --workdir DIR --jaffa-home PATH --hiv-index PATH --combined-ref PATH \
        --tab PATH --out pairs.csv
"""
import argparse
import gzip
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import hiv_fusion_detect as hfd  # noqa: E402

MIN_HIV_SCORE = 40  # bowtie2 AS:i: minimum for an HIV segment to count


def shell(cmd, log_path):
    with open(log_path, "a") as out:
        subprocess.run(cmd, shell=True, check=True, stdout=out, stderr=out)


def done(path):
    """A stage is complete only if its output and its .done marker exist."""
    return os.path.exists(path) and os.path.exists(path + ".done")


def finish(path):
    open(path + ".done", "w").close()


def count_records(path):
    n = 0
    with gzip.open(path, "rt") as fh:
        for _ in fh:
            n += 1
    return n // 4  # FASTQ


def hiv_read_ids(sam_paths, min_score=MIN_HIV_SCORE):
    """Read IDs with a local HIV alignment scoring >= min_score."""
    ids = set()
    for path in sam_paths:
        with open(path) as fh:
            for line in fh:
                if line.startswith("@"):
                    continue
                fields = line.split("\t")
                for field in fields[11:]:
                    if field.startswith("AS:i:") and int(field[5:]) >= min_score:
                        ids.add(fields[0])
                        break
    return ids


def extract_pairs(ids, src, dst):
    """Keep full FASTQ records whose ID is in ids; returns kept count."""
    kept = 0
    with gzip.open(src, "rt") as fh, gzip.open(dst, "wt") as out:
        while True:
            header = fh.readline()
            if not header:
                break
            record = header + fh.readline() + fh.readline() + fh.readline()
            if header[1:].split()[0] in ids:
                out.write(record)
                kept += 1
    return kept


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--reads1", required=True)
    ap.add_argument("--reads2", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--jaffa-home", required=True, help="JAFFA install (external)")
    ap.add_argument("--hiv-index", required=True, help="bowtie2 index of HIV transcripts")
    ap.add_argument("--combined-ref", required=True, help="host+HIV transcriptome FASTA")
    ap.add_argument("--tab", required=True, help="annotation .tab")
    ap.add_argument("--out", required=True, help="output gene-pair counts CSV")
    ap.add_argument("--threads", type=int, default=8, help="alignment threads (lower = less RAM)")
    ap.add_argument("--index-cap", default=None,
                    help="minimap2 -I value (e.g. 1G) to cap reference index RAM")
    ap.add_argument("--min-seg-len", type=int, default=0,
                    help="drop SAM segments aligning fewer than this many query bases")
    ap.add_argument("--min-mapq", type=int, default=0,
                    help="drop SAM segments below this MAPQ (applies to SA segments too)")
    args = ap.parse_args()
    os.makedirs(args.workdir, exist_ok=True)
    w = args.workdir
    tools = os.path.join(args.jaffa_home, "tools", "bin")

    # 1. local alignment of both mates against the HIV-only index
    sams = []
    for mate, reads in ((1, args.reads1), (2, args.reads2)):
        sam = os.path.join(w, f"mate{mate}_hivlocal.sam")
        if not done(sam):
            tmp = sam + ".tmp"
            shell(f"zcat {reads} | {tools}/bowtie2 --local -p {args.threads} -x {args.hiv_index} "
                  f"-U - --no-unal -S {tmp}", os.path.join(w, f"mate{mate}.log"))
            os.replace(tmp, sam)
            finish(sam)
        sams.append(sam)

    # 2. extract the HIV-associated read pairs
    ids = hiv_read_ids(sams)
    sub1, sub2 = os.path.join(w, "subset_1.fastq.gz"), os.path.join(w, "subset_2.fastq.gz")
    if not done(sub1):
        extract_pairs(ids, args.reads1, sub1)
        finish(sub1)
    if not done(sub2):
        extract_pairs(ids, args.reads2, sub2)
        finish(sub2)
    n1, n2 = count_records(sub1), count_records(sub2)

    # 3. split-align the subset against the combined host+HIV transcriptome
    sub_sam = os.path.join(w, "subset.minimap2.sam")
    if not done(sub_sam):
        tmp = sub_sam + ".tmp"
        cap = f"-I {args.index_cap} " if args.index_cap else ""
        shell(f"zcat {sub1} {sub2} | {tools}/minimap2 -t {args.threads} {cap}-x sr -a --secondary=no "
              f"{args.combined_ref} - > {tmp}", os.path.join(w, "minimap2.log"))
        os.replace(tmp, sub_sam)
        finish(sub_sam)

    # 4. gene-pair counts (Track 5 parsing)
    tx = hfd.transcript_genes(args.tab)
    segments = hfd.parse_sam_segments(sub_sam, min_seg_len=args.min_seg_len,
                                      min_mapq=args.min_mapq)
    counts = hfd.chimera_gene_pair_counts(segments, tx)
    with open(args.out, "w") as out:
        out.write("gene1,gene2,reads\n")
        for (g1, g2), n in sorted(counts.items(), key=lambda kv: -kv[1]):
            out.write(f"{g1},{g2},{n}\n")
    viral = sum(n for (g1, g2), n in counts.items() if "HIV1" in (g1, g2))
    print(f"hiv ids {len(ids)} (mate1 {n1}, mate2 {n2}); "
          f"pairs {len(counts)}, HIV1-containing reads {viral}")


if __name__ == "__main__":
    main()
