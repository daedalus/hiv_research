"""HIV-1 Env reference data, cached datasets and conservation analysis."""
from __future__ import annotations

import os
from collections import Counter, defaultdict
from dataclasses import dataclass

import numpy as np

from . import io, paths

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

# Thresholds defining the candidate vulnerable shortlist (Track 1b), shared
# with the validations that score it (Tracks 1c-1g).
ROBUST_THRESH = 0.85   # per-cluster identity for "robustly conserved"
EXPOSED_THRESH = 0.20  # relative SASA considered antibody-accessible


def region_of(pos1: int) -> str:
    """Epitope region(s) or landmark containing a 1-based HxB2 position."""
    hits = [name for name, (lo, hi) in EPITOPE_REGIONS.items() if lo <= pos1 <= hi]
    if hits:
        return ";".join(hits)
    for name, (lo, hi) in LANDMARKS.items():
        if lo <= pos1 <= hi:
            return name
    return "other"


def load_or_fetch_hxb2() -> tuple[str, str]:
    """Cached HxB2 gp160 reference, fetched from NCBI once if missing."""
    path = os.path.join(paths.DATA, "hxb2_env.fasta")
    if os.path.exists(path):
        return io.read_fasta(path)[0]
    recs = io.fetch_fasta(HXB2_ACCESSION, 1)
    if not recs:
        raise RuntimeError("Could not fetch HxB2 reference")
    paths.ensure_dir(paths.DATA)
    io.write_fasta(recs, path)
    return recs[0]


def load_or_fetch_env(n: int) -> list[tuple[str, str]]:
    """Cached HIV-1 Env sequences (deduplicated), fetched from NCBI once if missing."""
    path = os.path.join(paths.DATA, "env_sequences.fasta")
    if os.path.exists(path):
        recs = io.read_fasta(path)
        if len(recs) >= min(n, 20):
            return recs[:n]
    query = "txid11676[Organism] AND env[Title] AND 800:900[Sequence Length]"
    recs = io.fetch_fasta(query, n)
    # de-duplicate identical sequences
    seen, uniq = set(), []
    for rid, seq in recs:
        if seq not in seen:
            seen.add(seq)
            uniq.append((rid, seq))
    paths.ensure_dir(paths.DATA)
    io.write_fasta(uniq, path)
    return uniq


# Near-identical sequences come from the same individual or transmission
# cluster; identical-sequence dedup keeps them, so conservation can be
# dominated by repeated sampling. 99% identity is the collapse threshold.
DEDUP_IDENTITY = 0.99


def _map_identity(a: dict[int, str], b: dict[int, str]) -> float:
    """Identity over the reference positions both mappings cover."""
    common = a.keys() & b.keys()
    if not common:
        return 0.0
    return sum(a[p] == b[p] for p in common) / len(common)


def dedup_by_identity(ref: str, seqs: list[str],
                      cut: float = DEDUP_IDENTITY) -> list[str]:
    """Greedy one-representative-per-cluster dedup at an identity threshold.

    Each sequence is mapped onto the reference once; two sequences are then
    compared only on positions both cover. The first sequence of a cluster is
    its representative, so the result is order-dependent (documented, and the
    sensitivity check compares conservation, not the choice of representative).
    """
    from .align import make_aligner, map_to_reference

    aligner = make_aligner()
    kept_maps: list[dict[int, str]] = []
    kept: list[str] = []
    for s in seqs:
        m = map_to_reference(aligner, ref, s)
        if all(_map_identity(m, k) < cut for k in kept_maps):
            kept_maps.append(m)
            kept.append(s)
    return kept


@dataclass
class PositionStat:
    hxb2_pos: int  # 1-based
    hxb2_aa: str
    coverage: int
    frac_identical: float
    entropy: float
    region: str


def compute_conservation(ref: str, seqs: list[str]) -> list[PositionStat]:
    """Per reference position: coverage, fraction identical and Shannon entropy."""
    from .align import make_aligner, map_to_reference

    aligner = make_aligner()
    col: dict[int, list[str]] = defaultdict(list)
    for s in seqs:
        for rpos, aa in map_to_reference(aligner, ref, s).items():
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


def load_vulnerability_table():
    """The per-position vulnerability table written by Track 1b."""
    import pandas as pd

    vuln = pd.read_csv(os.path.join(paths.OUT, "env_vulnerability.csv"))
    vuln["hxb2_pos"] = vuln["hxb2_pos"].astype(int)
    return vuln


def load_fair_universe():
    """Vulnerability table restricted to positions with exposure + conservation."""
    return load_vulnerability_table().dropna(subset=["rel_sasa", "cluster_robustness"])
