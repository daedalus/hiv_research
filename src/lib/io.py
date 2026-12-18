"""File and network I/O helpers shared by the tracks."""
from __future__ import annotations

import io
import os
import subprocess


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


def fetch_fasta(query: str, n: int, db: str = "protein") -> list[tuple[str, str]]:
    """Fetch up to ``n`` FASTA records for an Entrez query, return [(id, seq)]."""
    from Bio import Entrez, SeqIO

    Entrez.email = os.environ.get("NCBI_EMAIL", "research@example.org")
    Entrez.tool = "hiv_research_conservation"
    h = Entrez.esearch(db=db, term=query, retmax=n)
    ids = Entrez.read(h)["IdList"]
    h.close()
    if not ids:
        return []
    h = Entrez.efetch(db=db, id=",".join(ids), rettype="fasta", retmode="text")
    text = h.read()
    h.close()
    return [(r.id, str(r.seq).upper().replace("*", ""))
            for r in SeqIO.parse(io.StringIO(text), "fasta")]


def fetch_url(url: str, path: str) -> bool:
    """Download ``url`` to ``path`` with curl; return True on success."""
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    r = subprocess.run(["curl", "-sSL", "-o", path, url], capture_output=True)
    return r.returncode == 0 and os.path.exists(path)


def ensure_git_repo(url: str, path: str) -> str:
    """Shallow-clone ``url`` into ``path`` once; return ``path``."""
    if not os.path.isdir(os.path.join(path, ".git")):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        subprocess.run(["git", "clone", "--depth", "1", "-q", url, path], check=True)
    return path


# Content hashing for cache keys: a polynomial hash over the Mersenne prime
# 2^61-1 keeps the map algebraic (hash(x + y) composes) and reproducible across
# processes, unlike the salted builtin hash().
HASH_MOD = (1 << 61) - 1
HASH_BASE = 1_000_003


def stable_hash(data: bytes) -> int:
    """Deterministic polynomial hash of bytes, in [0, 2^61 - 1).

    Horner's rule over HASH_BASE modulo the Mersenne prime HASH_MOD:
    hash(x + y) == hash(x) * HASH_BASE^len(y) + hash(y) (mod HASH_MOD), the
    property cache keys and k-mer dedup can rely on. Not cryptographic.
    """
    h = 0
    for b in data:
        h = (h * HASH_BASE + b) % HASH_MOD
    return h
