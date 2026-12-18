#!/usr/bin/env python3
"""Map visna-maedi ORFs onto HIV-1 genome coordinates (Tat vs Vpr).

Question: the VMV RefSeq annotation names the only accessory ORF between
vif and env "tat" (94 aa), while Villet et al., J Virol 2003 report a
Vpr-like protein and no Tat. Sequence homology cannot decide it (Tat
z +1.5, Vpr z -1.7, both null). Position can: in HIV-1 the same interval
holds vpr, tat, rev, vpu in that order, and the 5'-most ORF overlapping
vif is vpr.

Method: normalise each ORF start as (start - vif_end) / (env_start -
vif_end), so the window is 0 (vif 3' end) to 1 (env start), and compare
with the HIV-1 gene starts (parsed from the HxB2 CDS headers). Also compare
protein lengths, since Vpr (96 aa) and Tat (86 aa) differ in HXB2.

Usage:
    python tools/vmv_orf_colinearity.py

Outputs:
    outputs/vmv_orf_colinearity.csv
"""
from __future__ import annotations

import csv
import os
import re
import sys

from Bio import SeqIO
from Bio.Seq import Seq

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src.lib import paths  # noqa: E402

VMV_GB = os.path.join(paths.DATA, "vmv", "vmv_refseq.gb")
HXB2_AA = os.path.join(paths.DATA, "hxb2", "hxb2_cds_aa.fasta")
MIN_AA = 50
STOPS = {"TAA", "TAG", "TGA"}
HIV_ACCESSORY = ("vpr", "tat", "rev", "vpu")


def find_orfs(seq: str, min_aa: int = MIN_AA) -> list[dict]:
    """All ATG...stop ORFs of >= min_aa in the six frames (0-based, half-open)."""
    out = []
    seq = str(seq)
    for strand, s in ((1, seq), (-1, str(Seq(seq).reverse_complement()))):
        n = len(s)
        for frame in range(3):
            start = None
            for i in range(frame, n - 2, 3):
                codon = s[i:i + 3]
                if codon == "ATG" and start is None:
                    start = i
                elif codon in STOPS and start is not None:
                    length = (i + 3 - start) // 3
                    if length >= min_aa:
                        a, b = start, i + 3
                        if strand < 0:
                            a, b = n - b, n - a
                        out.append({"start": a, "end": b, "aa": length,
                                    "strand": strand})
                    start = None
    return sorted(out, key=lambda o: (o["start"], o["strand"]))


def normalised(start: int, vif_end: int, env_start: int) -> float:
    """Position in the vif->env window: 0 at the vif 3' end, 1 at env start."""
    return (start - vif_end) / (env_start - vif_end)


def hiv_gene_starts(path: str) -> dict[str, int]:
    """First-exon start of each HIV-1 gene, from the HxB2 CDS headers."""
    starts = {}
    for rec in SeqIO.parse(path, "fasta"):
        meta = dict(re.findall(r"\[(\w+)=([^\]]+)\]", rec.description))
        gene, loc = meta.get("gene"), meta.get("location", "")
        m = re.search(r"(\d+)\.\.", loc)
        if gene and m and gene not in starts:
            starts[gene] = int(m.group(1))
    return starts


def cds_bounds(rec, gene: str) -> tuple[int, int]:
    """(start, end) of the named CDS in a GenBank record."""
    for fe in rec.features:
        if fe.type == "CDS" and fe.qualifiers.get("gene", [""])[0] == gene:
            return int(fe.location.start), int(fe.location.end)
    raise KeyError(gene)


def colinearity_rows(vmv, hiv_starts, hiv_window) -> list[dict]:
    """Distance of each VMV ORF start to each HIV-1 accessory gene start."""
    vif_end = cds_bounds(vmv, "vif")[1]
    env_start = cds_bounds(vmv, "env")[0]
    orfs = [o for o in find_orfs(vmv.seq)
            if o["end"] > vif_end - 300 and o["start"] < env_start + 50]
    hiv_norm = {g: normalised(hiv_starts[g], *hiv_window)
                for g in HIV_ACCESSORY if g in hiv_starts}
    rows = []
    for o in orfs:
        x = normalised(o["start"], vif_end, env_start)
        nearest = min(hiv_norm, key=lambda g: abs(hiv_norm[g] - x))
        rows.append({"orf_start": o["start"], "orf_end": o["end"],
                     "aa": o["aa"], "strand": o["strand"],
                     "norm_pos": round(x, 4),
                     "nearest_hiv_gene": nearest,
                     "distance": round(abs(hiv_norm[nearest] - x), 4),
                     **{f"hiv_{g}": round(v, 4) for g, v in hiv_norm.items()}})
    return rows


def _write_csv(name: str, rows: list[dict]) -> str:
    path = os.path.join(paths.OUT, name)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return path


def main() -> None:
    paths.ensure_dir(paths.OUT)
    vmv = SeqIO.read(VMV_GB, "genbank")
    hiv_starts = hiv_gene_starts(HXB2_AA)
    # HxB2 window boundaries are the vif 3' end and the env start
    vif_end, env_start = 5165, 5771
    rows = colinearity_rows(vmv, hiv_starts, (vif_end, env_start))
    print(f"{'start':>6s} {'end':>6s} {'aa':>4s} {'strand':>6s} {'norm':>7s} "
          f"{'nearest':>8s} {'dist':>6s}")
    for r in rows:
        print(f"{r['orf_start']:6d} {r['orf_end']:6d} {r['aa']:4d} "
              f"{r['strand']:6d} {r['norm_pos']:7.3f} "
              f"{r['nearest_hiv_gene']:>8s} {r['distance']:6.3f}")
    print(f"wrote {_write_csv('vmv_orf_colinearity.csv', rows)}")


if __name__ == "__main__":
    main()
