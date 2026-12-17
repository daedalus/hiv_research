"""Track 1 - Conserved-site analysis of HIV-1 Env.

Fetches HIV-1 Env protein sequences from NCBI, maps each onto the HxB2
reference by pairwise alignment (a reference-anchored alternative to a full
MSA that is robust to hypervariable indels), and computes per-position
conservation. Known broadly-neutralizing-antibody (bnAb) epitope regions are
overlaid so we can ask: which vulnerable sites are also conserved?

Usage:
    python -m src.main env_conservation --n 150
Outputs:
    data/env_sequences.fasta, data/hxb2_env.fasta, outputs/env_conservation.csv,
    outputs/env_conservation.png
"""
from __future__ import annotations

import math
import os
import time
from collections import defaultdict

import numpy as np

from .lib import env, paths, plotting


def summarize(stats: list[env.PositionStat]) -> dict[str, dict[str, float]]:
    """Aggregate conservation per epitope region (weighted by coverage)."""
    by_region: dict[str, list[env.PositionStat]] = defaultdict(list)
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


def write_csv(stats: list[env.PositionStat], path: str) -> None:
    with open(path, "w") as fh:
        fh.write("hxb2_pos,hxb2_aa,region,coverage,frac_identical,entropy\n")
        for s in stats:
            fh.write(f"{s.hxb2_pos},{s.hxb2_aa},{s.region},{s.coverage},"
                     f"{s.frac_identical:.4f},{s.entropy:.4f}\n")


def plot(stats: list[env.PositionStat], path: str, n_seq: int) -> None:
    plt = plotting.pyplot()

    pos = np.array([s.hxb2_pos for s in stats])
    fi = np.array([s.frac_identical for s in stats])
    fig, ax = plt.subplots(figsize=(14, 5))
    ax.plot(pos, fi, lw=0.7, color="#1f4e79")
    ax.fill_between(pos, 0, fi, alpha=0.15, color="#1f4e79")
    colors = plt.cm.tab10(np.linspace(0, 1, len(env.EPITOPE_REGIONS)))
    for (name, (lo, hi)), c in zip(env.EPITOPE_REGIONS.items(), colors):
        ax.axvspan(lo, hi, color=c, alpha=0.18, label=name)
    ax.set_xlabel("HxB2 gp160 position")
    ax.set_ylabel("Fraction identical to HxB2")
    ax.set_title(f"HIV-1 Env per-position conservation (n={n_seq} sequences, reference-anchored)")
    ax.set_ylim(0, 1)
    ax.legend(fontsize=6, ncol=4, loc="lower right")
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def run(n: int = 150, offline: bool = False) -> None:
    paths.ensure_dir(paths.DATA)
    paths.ensure_dir(paths.OUT)

    if offline and not os.path.exists(os.path.join(paths.DATA, "env_sequences.fasta")):
        raise SystemExit("No cached sequences; run without --offline first.")
    ref_id, ref = env.load_or_fetch_hxb2()
    recs = env.load_or_fetch_env(n)
    seqs = [s for _, s in recs]
    print(f"Reference HxB2 ({ref_id}) length {len(ref)}; aligning {len(seqs)} Env sequences...")
    t0 = time.time()
    stats = env.compute_conservation(ref, seqs)
    print(f"Done in {time.time()-t0:.1f}s")
    write_csv(stats, os.path.join(paths.OUT, "env_conservation.csv"))
    plot(stats, os.path.join(paths.OUT, "env_conservation.png"), len(seqs))

    summ = summarize(stats)
    print("\nRegion conservation summary (mean fraction identical to HxB2):")
    for reg in sorted(summ, key=lambda r: -summ[r]["mean_frac_identical"]):
        d = summ[reg]
        print(f"  {reg:28s} n={d['n_positions']:3d}  "
              f"mean_id={d['mean_frac_identical']:.3f}  "
              f"mean_H={d['mean_entropy']:.2f}  "
              f"highly_conserved={d['n_highly_conserved(>0.9)']}")
