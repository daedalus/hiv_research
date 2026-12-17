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
