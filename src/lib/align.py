"""Pairwise-alignment helpers mapping sequences onto a reference.

Every mapping function shares one walk over the alignment: only aligned,
non-gap pairs are kept, so positions in the reference or the query that fall
into gaps are skipped rather than shifted.
"""
from __future__ import annotations

from collections.abc import Iterator

VALID_AA = set("ARNDCQEGHILKMFPSTWYVBZX*")

# a chain counts as Env when it aligns well enough to HxB2
ENV_MIN_IDENTITY = 0.35
ENV_MIN_ALIGNED = 150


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


def sanitize(seq: str) -> str:
    """Replace residues outside the BLOSUM62 alphabet with X."""
    return "".join(c if c in VALID_AA else "X" for c in seq)


def aligned_pairs(aligner, ref: str,
                  query: str) -> Iterator[tuple[int, int, str, str]]:
    """Yield (ref_pos, query_pos, ref_res, query_res) for aligned non-gap pairs.

    Positions are 0-based indices into ``ref`` and ``query``.
    """
    aln = aligner.align(ref, query)[0]
    rpos = qpos = -1
    for rc, qc in zip(aln[0], aln[1]):
        if rc != "-":
            rpos += 1
        if qc != "-":
            qpos += 1
        if rc != "-" and qc != "-":
            yield rpos, qpos, rc, qc


def map_to_reference(aligner, ref: str, query: str) -> dict[int, str]:
    """Return {ref_pos(0-based): query_residue} for aligned (non-gap) pairs."""
    query = sanitize(query)
    return {rp: qc for rp, _, _, qc in aligned_pairs(aligner, ref, query)}


def map_struct_to_ref(ref: str, struct_seq: str) -> dict[int, int]:
    """Map structure residue index -> reference position (0-based)."""
    return {qp: rp for rp, qp, _, _ in aligned_pairs(make_aligner(), ref, struct_seq)}


def env_chain_map(ref: str, seq: str,
                  min_aligned: int = ENV_MIN_ALIGNED,
                  min_identity: float = ENV_MIN_IDENTITY) -> dict[int, int] | None:
    """Map chain residue index -> reference position if this chain looks like Env."""
    pairs = list(aligned_pairs(make_aligner(), ref, seq))
    aligned = len(pairs)
    if aligned < min_aligned:
        return None
    identity = sum(rc == qc for _, _, rc, qc in pairs) / aligned
    if identity < min_identity:
        return None
    return {qp: rp for rp, qp, _, _ in pairs}
