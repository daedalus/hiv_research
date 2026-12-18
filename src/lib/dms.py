"""Deep-mutational-scanning dataset helpers (BF520 and TRO.11).

Both repositories come from dms-vep and use HxB2 numbering through their
site-numbering maps; every loader here normalises positions to HxB2 integers.
"""
from __future__ import annotations

import glob
import os
import re

import pandas as pd

from . import io, paths

DMS_DIR = os.path.join(paths.DATA, "dms")
REPOS = {
    "007": "https://github.com/dms-vep/HIV_Envelope_BF520_DMS_007",
    "cd4": "https://github.com/dms-vep/HIV_Envelope_BF520_DMS_CD4bs_sera",
}
TRO11_URL = "https://github.com/dms-vep/HIV_Envelope_TRO11_DMS_007"
TRO11_DIR = os.path.join(DMS_DIR, "tro11")
MUT_RE = re.compile(r"([A-Z])(\d+)([A-Z])")
AB_RE = re.compile(r"rescue_\d+(?:_ultra)?-(.+?)-\d+$")


def ensure_repos() -> dict[str, str]:
    """Clone the BF520 DMS repositories once; return key -> path."""
    return {key: io.ensure_git_repo(url, os.path.join(DMS_DIR, key))
            for key, url in REPOS.items()}


def ensure_tro11() -> str:
    return io.ensure_git_repo(TRO11_URL, TRO11_DIR)


NUMBERING_FILES = ("results/site_numbering/site_numbering_map.csv",
                   "data/site_numbering_map.csv")


def numbering_path(repo: str) -> str:
    """Site-numbering map inside a dms-vep repository (layout varies)."""
    for rel in NUMBERING_FILES:
        path = os.path.join(repo, rel)
        if os.path.exists(path):
            return path
    raise FileNotFoundError(f"no site numbering map in {repo}")


def numbering(path: str) -> pd.DataFrame:
    """Site-numbering map with HxB2 integer positions (insertion codes dropped)."""
    df = pd.read_csv(path)
    # reference_site can contain insertion codes like "4a"; keep the HxB2 integer
    df["hxb2_pos"] = (df["reference_site"].astype(str).str.extract(r"^(\d+)")[0]
                      .astype(float))
    df = df.dropna(subset=["hxb2_pos"])
    return df[["sequential_site", "hxb2_pos", "region"]].astype({"hxb2_pos": int})


def mutation_tolerance(path: str) -> pd.DataFrame:
    """Per HxB2 position: median functional effect and fraction deleterious."""
    num = numbering(os.path.join(path, "data", "site_numbering_map.csv"))
    eff = pd.read_csv(os.path.join(path, "data", "TZM-bl_entry_func_effects.csv"))
    eff["site"] = pd.to_numeric(eff["site"], errors="coerce")
    eff = eff.dropna(subset=["site"]).astype({"site": int})
    eff = eff.merge(num, left_on="site", right_on="sequential_site")
    g = eff.groupby("hxb2_pos")["effect"]
    return pd.DataFrame({
        "median_effect": g.median(),
        "frac_deleterious": g.apply(lambda x: float((x <= -0.5).mean())),
        "n_mutants": g.size(),
    })


def escape_matrix(path: str) -> pd.DataFrame:
    """(HxB2 position x antibody) matrix of max escape over mutations."""
    num = numbering(numbering_path(path))
    files = sorted(glob.glob(os.path.join(path, "results", "antibody_escape", "*_avg.csv")))
    cols = {}
    for f in files:
        ab = os.path.basename(f)[: -len("_avg.csv")]
        e = pd.read_csv(f)[["site", "escape_mean"]]
        e["site"] = pd.to_numeric(e["site"], errors="coerce")
        e = e.dropna(subset=["site"]).astype({"site": int})
        e = e.merge(num, left_on="site", right_on="sequential_site")
        per_pos = e.groupby("hxb2_pos")["escape_mean"].max()
        cols[ab] = per_pos
    return pd.DataFrame(cols)


def parse_positions(subs: str) -> list[int]:
    """Positions from an aa_substitutions string like 'V245L,G123A'."""
    if not isinstance(subs, str) or not subs or subs == "nan":
        return []
    return [int(m.group(2)) for m in MUT_RE.finditer(subs)]


def antibody_from_path(path: str) -> str | None:
    m = AB_RE.search(os.path.basename(os.path.dirname(path)))
    return m.group(1) if m else None


def tro11_escape_matrix(path: str) -> pd.DataFrame:
    """Per-antibody escape by HxB2 position from TRO.11 prob_escape files.

    Only single-mutation barcodes are used (a multi-mutant's escape cannot be
    attributed to one position), averaged across barcodes and selections.
    Taking the max instead saturates every position at 1.0.
    """
    num = numbering(os.path.join(path, "data", "site_numbering_map.csv"))
    seq2h = dict(zip(num["sequential_site"], num["hxb2_pos"]))
    files = glob.glob(os.path.join(path, "results", "antibody_escape", "by_selection",
                                  "*", "*_prob_escape.csv"))
    collected: dict[str, list[pd.Series]] = {}
    for f in files:
        ab = antibody_from_path(f)
        if ab is None:
            continue
        df = pd.read_csv(f, usecols=["aa_substitutions", "prob_escape"])
        pos, val = [], []
        for subs, pe in zip(df["aa_substitutions"], df["prob_escape"]):
            ps = parse_positions(subs)
            if len(ps) == 1:  # single mutants only
                pos.append(ps[0])
                val.append(pe)
        if not pos:
            continue
        s = pd.Series(val, index=pos, dtype=float).groupby(level=0).mean()
        collected.setdefault(ab, []).append(s)

    out = {}
    for ab, series_list in collected.items():
        s = pd.concat(series_list, axis=1).mean(axis=1)  # mean across selections
        mapped = pd.Series(s.to_numpy(), index=[seq2h.get(p) for p in s.index])
        mapped = mapped[mapped.index.notna()]
        out[ab] = mapped.groupby(level=0).mean()
    return pd.DataFrame(out)
