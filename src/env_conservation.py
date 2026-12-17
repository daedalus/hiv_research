"""Track 1 - Conserved-site analysis of HIV-1 Env.

Fetches HIV-1 Env protein sequences from NCBI, maps each onto the HxB2
reference by pairwise alignment (a reference-anchored alternative to a full
MSA that is robust to hypervariable indels), and computes per-position
conservation. Known broadly-neutralizing-antibody (bnAb) epitope regions are
overlaid so we can ask: which vulnerable sites are also conserved?

Usage:
    python -m src.env_conservation --n 150
Outputs:
    data/env_sequences.fasta, data/hxb2_env.fasta, outputs/env_conservation.csv,
    outputs/env_conservation.png
"""
from __future__ import annotations

import argparse
import math
import os
import time
from collections import Counter, defaultdict
from dataclasses import dataclass

import numpy as np

DATA = os.path.join(os.path.dirname(__file__), "..", "data")
OUT = os.path.join(os.path.dirname(__file__), "..", "outputs")

# HxB2 gp160 reference (Env). Fetched from NCBI by accession; see fetch functions.
HXB2_ACCESSION = "NP_057856.1"

# Approximate HxB2 (gp160) residue ranges for bnAb epitope regions.
# Ranges are deliberately coarse; they are used to aggregate conservation,
# not to claim precise contact residues.
EPITOPE_REGIONS: dict[str, tuple[int, int]] = {
    "V1/V2 loop": (131, 196),
    "V2 apex": (160, 181),
    "V3 loop": (296, 331),
    "V3 glycan (N332)": (300, 334),
    "CD4 binding site": (355, 430),
    "CD4bs loop D": (365, 375),
    "Fusion peptide": (512, 527),
    "MPER (gp41)": (660, 683),
}

# Non-epitope reference landmarks for context.
LANDMARKS: dict[str, tuple[int, int]] = {
    "Signal peptide": (1, 30),
    "gp120": (31, 511),
    "gp41": (512, 856),
}


def _entrez():
    from Bio import Entrez

    Entrez.email = os.environ.get("NCBI_EMAIL", "research@example.org")
    Entrez.tool = "hiv_research_conservation"
    return Entrez


def fetch_fasta(query: str, n: int, db: str = "protein") -> list[tuple[str, str]]:
    """Fetch up to n FASTA records for a query, return [(id, seq)]."""
    Entrez = _entrez()
    from Bio import SeqIO
    import io

    h = Entrez.esearch(db=db, term=query, retmax=n)
    ids = Entrez.read(h)["IdList"]
    h.close()
    if not ids:
        return []
    h = Entrez.efetch(db=db, id=",".join(ids), rettype="fasta", retmode="text")
    text = h.read()
    h.close()
    recs = []
    for r in SeqIO.parse(io.StringIO(text), "fasta"):
        recs.append((r.id, str(r.seq).upper().replace("*", "")))
    return recs


def read_fasta(path: str) -> list[tuple[str, str]]:
    from Bio import SeqIO

    return [(r.id, str(r.seq).upper()) for r in SeqIO.parse(path, "fasta")]


def write_fasta(recs: list[tuple[str, str]], path: str, width: int = 60) -> None:
    with open(path, "w") as fh:
        for rid, seq in recs:
            fh.write(f">{rid}\n")
            # quadfix false positive: the chunks tile the sequence, so the
            # copied slices total O(len(seq)) per record, not a pass per chunk.
            for i in range(0, len(seq), width):
                fh.write(seq[i : i + width] + "\n")


def load_or_fetch_env(n: int) -> list[tuple[str, str]]:
    path = os.path.join(DATA, "env_sequences.fasta")
    if os.path.exists(path):
        recs = read_fasta(path)
        if len(recs) >= min(n, 20):
            return recs[:n]
    query = "txid11676[Organism] AND env[Title] AND 800:900[Sequence Length]"
    recs = fetch_fasta(query, n)
    # de-duplicate identical sequences
    seen, uniq = set(), []
    for rid, seq in recs:
        if seq not in seen:
            seen.add(seq)
            uniq.append((rid, seq))
    os.makedirs(DATA, exist_ok=True)
    write_fasta(uniq, path)
    return uniq


def load_or_fetch_hxb2() -> tuple[str, str]:
    path = os.path.join(DATA, "hxb2_env.fasta")
    if os.path.exists(path):
        return read_fasta(path)[0]
    recs = fetch_fasta(HXB2_ACCESSION, 1, db="protein")
    if not recs:
        raise RuntimeError("Could not fetch HxB2 reference")
    os.makedirs(DATA, exist_ok=True)
    write_fasta(recs, path)
    return recs[0]


def make_aligner():
    from Bio.Align import PairwiseAligner, substitution_matrices

    a = PairwiseAligner()
    a.substitution_matrix = substitution_matrices.load("BLOSUM62")
    a.mode = "global"
    a.open_gap_score = -10.0
    a.extend_gap_score = -0.5
    a.open_end_gap_score = -5.0
    a.extend_end_gap_score = -0.5
    return a


VALID_AA = set("ARNDCQEGHILKMFPSTWYVBZX*")


def sanitize(seq: str) -> str:
    """Replace residues outside the BLOSUM62 alphabet with X."""
    return "".join(c if c in VALID_AA else "X" for c in seq)


def map_to_reference(aligner, ref: str, query: str) -> dict[int, str]:
    """Return {ref_pos(0-based): query_residue} for aligned (non-gap) pairs."""
    query = sanitize(query)
    aln = aligner.align(ref, query)[0]
    t = aln[0]
    q = aln[1]
    mapping: dict[int, str] = {}
    rpos = -1
    for tc, qc in zip(t, q):
        if tc != "-":
            rpos += 1
        if tc != "-" and qc != "-":
            mapping[rpos] = qc
    return mapping


@dataclass
class PositionStat:
    hxb2_pos: int  # 1-based
    hxb2_aa: str
    coverage: int
    frac_identical: float
    entropy: float
    region: str


def region_of(pos1: int) -> str:
    hits = [name for name, (lo, hi) in EPITOPE_REGIONS.items() if lo <= pos1 <= hi]
    if hits:
        return ";".join(hits)
    for name, (lo, hi) in LANDMARKS.items():
        if lo <= pos1 <= hi:
            return name
    return "other"


def compute_conservation(ref: str, seqs: list[str]) -> list[PositionStat]:
    aligner = make_aligner()
    col: dict[int, list[str]] = defaultdict(list)
    for i, s in enumerate(seqs):
        m = map_to_reference(aligner, ref, s)
        for rpos, aa in m.items():
            col[rpos].append(aa)
    stats: list[PositionStat] = []
    for rpos in range(len(ref)):
        residues = col.get(rpos, [])
        cov = len(residues)
        if cov == 0:
            stats.append(PositionStat(rpos + 1, ref[rpos], 0, float("nan"), float("nan"),
                                      region_of(rpos + 1)))
            continue
        counts = Counter(residues)
        frac_id = counts.get(ref[rpos], 0) / cov
        probs = np.array([c / cov for c in counts.values()])
        ent = float(-(probs * np.log2(probs)).sum())
        stats.append(PositionStat(rpos + 1, ref[rpos], cov, frac_id, ent, region_of(rpos + 1)))
    return stats


def summarize(stats: list[PositionStat]) -> dict[str, dict[str, float]]:
    """Aggregate conservation per epitope region (weighted by coverage)."""
    by_region: dict[str, list[PositionStat]] = defaultdict(list)
    for s in stats:
        if s.coverage > 0 and not math.isnan(s.frac_identical):
            for reg in s.region.split(";"):
                by_region[reg].append(s)
    out = {}
    for reg, items in by_region.items():
        fi = np.array([s.frac_identical for s in items])
        en = np.array([s.entropy for s in items])
        out[reg] = {
            "n_positions": len(items),
            "mean_frac_identical": float(fi.mean()),
            "mean_entropy": float(en.mean()),
            "n_highly_conserved(>0.9)": int((fi > 0.9).sum()),
        }
    return out


def write_csv(stats: list[PositionStat], path: str) -> None:
    with open(path, "w") as fh:
        fh.write("hxb2_pos,hxb2_aa,region,coverage,frac_identical,entropy\n")
        for s in stats:
            fh.write(f"{s.hxb2_pos},{s.hxb2_aa},{s.region},{s.coverage},"
                     f"{s.frac_identical:.4f},{s.entropy:.4f}\n")


def plot(stats: list[PositionStat], path: str, n_seq: int) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    pos = np.array([s.hxb2_pos for s in stats])
    fi = np.array([s.frac_identical for s in stats])
    fig, ax = plt.subplots(figsize=(14, 5))
    ax.plot(pos, fi, lw=0.7, color="#1f4e79")
    ax.fill_between(pos, 0, fi, alpha=0.15, color="#1f4e79")
    colors = plt.cm.tab10(np.linspace(0, 1, len(EPITOPE_REGIONS)))
    for (name, (lo, hi)), c in zip(EPITOPE_REGIONS.items(), colors):
        ax.axvspan(lo, hi, color=c, alpha=0.18, label=name)
    ax.set_xlabel("HxB2 gp160 position")
    ax.set_ylabel("Fraction identical to HxB2")
    ax.set_title(f"HIV-1 Env per-position conservation (n={n_seq} sequences, reference-anchored)")
    ax.set_ylim(0, 1)
    ax.legend(fontsize=6, ncol=4, loc="lower right")
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=150)
    ap.add_argument("--offline", action="store_true", help="use cached data only")
    args = ap.parse_args()
    os.makedirs(DATA, exist_ok=True)
    os.makedirs(OUT, exist_ok=True)

    if args.offline and not os.path.exists(os.path.join(DATA, "env_sequences.fasta")):
        raise SystemExit("No cached sequences; run without --offline first.")
    ref_id, ref = load_or_fetch_hxb2()
    recs = load_or_fetch_env(args.n)
    seqs = [s for _, s in recs]
    print(f"Reference HxB2 ({ref_id}) length {len(ref)}; aligning {len(seqs)} Env sequences...")
    t0 = time.time()
    stats = compute_conservation(ref, seqs)
    print(f"Done in {time.time()-t0:.1f}s")
    write_csv(stats, os.path.join(OUT, "env_conservation.csv"))
    plot(stats, os.path.join(OUT, "env_conservation.png"), len(seqs))

    summ = summarize(stats)
    print("\nRegion conservation summary (mean fraction identical to HxB2):")
    for reg in sorted(summ, key=lambda r: -summ[r]["mean_frac_identical"]):
        d = summ[reg]
        print(f"  {reg:28s} n={d['n_positions']:3d}  "
              f"mean_id={d['mean_frac_identical']:.3f}  "
              f"mean_H={d['mean_entropy']:.2f}  "
              f"highly_conserved={d['n_highly_conserved(>0.9)']}")


if __name__ == "__main__":
    main()
