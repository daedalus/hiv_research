"""Protein-structure helpers: PDB download, parsing, contacts and SASA."""
from __future__ import annotations

import os

import numpy as np

from . import align, io

THREE_TO_ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
                "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
                "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
                "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
                "UNK": "X"}

# Tien et al. (2013) theoretical maximum ASA per residue (A^2)
MAX_ASA = {
    "A": 129, "R": 274, "N": 195, "D": 193, "C": 167, "Q": 225, "E": 223,
    "G": 104, "H": 224, "I": 197, "L": 201, "K": 236, "M": 224, "F": 240,
    "P": 159, "S": 155, "T": 172, "W": 285, "Y": 263, "V": 174,
    "X": 200,
}

CONTACT_CUT = 5.0      # A between Env atoms and partner atoms counts as a contact
MIN_PARTNER_LEN = 40   # shorter chains are peptides/ligands, not antibody partners

# A "partner" must be an antibody chain, not any co-crystallised protein:
# an Env-CD4 complex would otherwise contaminate the antibody-epitope ground
# truth. The PDB COMPND annotation names the molecule of every chain.
ANTIBODY_KEYWORDS = ("antibody", "immunoglobulin", "fab", "fv", "scfv",
                     "single-chain", "nanobody", "vhh", "heavy chain",
                     "light chain", "kappa", "lambda")


def fetch_pdb(pdb_id: str, dest_dir: str) -> str | None:
    """Download a PDB entry once; return the path or None if unavailable."""
    path = os.path.join(dest_dir, f"{pdb_id.lower()}.pdb")
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        return path
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb"
    if not io.fetch_url(url, path) or os.path.getsize(path) < 1000:
        return None
    with open(path, "rb") as fh:
        head = fh.read(2000)
    # mmCIF-only entries come back as an error page
    if b"HEADER" not in head[:200] and b"ATOM" not in head:
        return None
    return path


def chain_data(model) -> dict[str, tuple[str, list]]:
    """chain id -> (sequence, residues in sequence order)."""
    out = {}
    for ch in model:
        seq, res = [], []
        for r in ch:
            if r.id[0] != " ":
                continue
            aa = THREE_TO_ONE.get(r.resname)
            if aa is None:
                continue
            seq.append(aa)
            res.append(r)
        if seq:
            out[ch.id] = ("".join(seq), res)
    return out


def chain_molecules(path: str) -> dict[str, str]:
    """chain id -> molecule name from the PDB COMPND records.

    COMPND blocks look like ``MOL_ID: 2; MOLECULE: ...; CHAIN: H, B;`` and are
    wrapped over many lines, so the records are joined before parsing.
    """
    import re

    records = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("COMPND"):
                records.append(line[10:].strip())
            elif records:
                break
    names: dict[str, str] = {}
    for block in " ".join(records).split("MOL_ID:"):
        # KEY: value; fields, in order; a molecule name can itself contain
        # "CHAIN:" text, so the last CHAIN field is the real chain list
        fields = dict(re.findall(r"([A-Z_]+):\s*(.*?);", block))
        if "MOLECULE" not in fields or "CHAIN" not in fields:
            continue
        for cid in fields["CHAIN"].split(","):
            names[cid.strip()] = fields["MOLECULE"].strip()
    return names


def is_antibody_chain(molecule: str) -> bool:
    """True when a COMPND molecule name describes an antibody (Fab, nanobody...)."""
    m = molecule.lower()
    return any(key in m for key in ANTIBODY_KEYWORDS)


def antibody_partners(chains: dict, env_chains: dict,
                      molecules: dict[str, str]) -> list[str]:
    """Non-Env chains that are antibodies.

    Without COMPND annotations the old behaviour (every long non-Env chain) is
    kept, since a headerless file gives no way to tell a Fab from a receptor.
    """
    return [cid for cid in chains
            if cid not in env_chains and len(chains[cid][0]) >= MIN_PARTNER_LEN
            and (is_antibody_chain(molecules[cid]) if cid in molecules else True)]


def env_chains(chains: dict, ref: str, molecules: dict[str, str]) -> dict[str, dict]:
    """chain id -> HxB2 mapping for chains that are Env, not antibody.

    Alignment alone is too permissive: a 224-aa Fab heavy chain aligns to
    HxB2 over its whole length and passes the identity threshold. A chain the
    PDB annotates as antibody is therefore vetoed before the alignment test.
    """
    out = {}
    for cid, (seq, _) in chains.items():
        if is_antibody_chain(molecules.get(cid, "")):
            continue
        m = align.env_chain_map(ref, seq)
        if m is not None:
            out[cid] = m
    return out


def contacts_for_structure(path: str, ref: str) -> tuple[str, set[int], list[str]]:
    """Return (pdb_id, set of HxB2 contact positions, partner chain ids)."""
    from Bio.PDB import PDBParser
    from scipy.spatial import cKDTree

    pdb_id = os.path.basename(path).split(".")[0].upper()
    structure = PDBParser(QUIET=True).get_structure(pdb_id, path)
    model = structure[0]
    chains = chain_data(model)
    molecules = chain_molecules(path)

    env = env_chains(chains, ref, molecules)
    partners = antibody_partners(chains, env, molecules)
    if not env or not partners:
        return pdb_id, set(), []

    # partner atom coordinates
    partner_xyz = []
    for cid in partners:
        for r in chains[cid][1]:
            for atom in r:
                partner_xyz.append(atom.coord)
    if not partner_xyz:
        return pdb_id, set(), partners
    tree = cKDTree(np.array(partner_xyz))

    hit_positions: set[int] = set()
    for cid, mapping in env.items():
        _, residues = chains[cid]
        for idx, r in enumerate(residues):
            if idx not in mapping:
                continue
            coords = np.array([a.coord for a in r])
            if len(coords) == 0:
                continue
            d, _ = tree.query(coords, k=1)
            if d.min() <= CONTACT_CUT:
                hit_positions.add(mapping[idx])
    return pdb_id, hit_positions, partners


def residue_exposure(pdb_id: str, path: str, env_chains: list[str],
                     protomer_chains: tuple[str, ...] = ("A", "C")):
    """Return (protomer sequence, relative SASA), computed on the Env trimer.

    Only ``env_chains`` are kept for the SASA calculation, so antibody Fabs in
    the deposited structure do not shield the Env surface. ``protomer_chains``
    select one gp120/gp41 pair to return as the profile.
    """
    from Bio.PDB import PDBParser
    from Bio.PDB.SASA import ShrakeRupley

    structure = PDBParser(QUIET=True).get_structure(pdb_id, path)
    model = structure[0]
    for ch in list(model):
        if ch.id not in env_chains:
            model.detach_child(ch.id)
    sr = ShrakeRupley()
    sr.compute(model, level="R")

    seq, rel = [], []
    for chain_id in protomer_chains:
        for res in model[chain_id]:
            if res.id[0] != " ":
                continue
            aa = THREE_TO_ONE.get(res.resname)
            if aa is None:
                continue
            seq.append(aa)
            rel.append(res.sasa / MAX_ASA[aa])
    return "".join(seq), np.array(rel)
