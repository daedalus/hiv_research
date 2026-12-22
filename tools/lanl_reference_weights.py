#!/usr/bin/env python3
"""Track 1 - does the conservation map survive the LANL reference subtype mix?

Question: Track 1 averages every NCBI Env sequence equally, and B dominates
the cached set. The LANL HIV-DB Nextstrain tree is a curated reference panel
of ~4700 Env strains with subtype, country and date. Reweighted to that
subtype mix, does the conservation map move - and does the vulnerability
shortlist change?

Model: at every covered HxB2 position the cached sequences are grouped by
subtype family (A1/A6 -> A, F1/F2 -> F, CRFs keep their NN_XX name), averaged
within group, and the group means are combined with LANL's family frequencies,
renormalised over the groups present at the position. The permutation null
shuffles subtype labels among the same sequences: group sizes are kept and
the weight vector stays attached to the labels, so the test asks whether the
observed shift exceeds the weighting scheme's own noise. Composition is
compared by total variation distance against a Monte Carlo null that
resamples our n from the LANL distribution (chi-square is unusable at these
group sizes).

Usage:
    python tools/lanl_reference_weights.py [--permutations 200] [--seed 0]

Needs the Track 1 cache (data/env_sequences.fasta, data/env_subtypes.json) and
the LANL panel from tools/fetch_nextstrain_lanl.py.

Outputs:
    outputs/lanl_reference_weights.csv (per position),
    outputs/lanl_composition.csv (per subtype family)
"""
import argparse
import csv
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.lib import env, paths, stats  # noqa: E402
import subtype_balanced_conservation as sbc  # noqa: E402

PANEL_PATH = os.path.join(paths.DATA, "nextstrain_lanl", "env_panel.tsv")
MIN_COVERAGE = sbc.MIN_COVERAGE
N_PERM = 1000  # the p sits near 0.07; 200 permutations cannot resolve it (SE 0.02)
N_SIM = 2000
SEED = sbc.SEED
# LANL labels are sub-subtype aware (A1, A6, F1); GenBank notes are not.
PURE_SUBTYPE = re.compile(r"[A-K]\d*")    # A, A1, A6 -> the A family
CRF_NAME = re.compile(r"\d{1,2}_[A-Z]{1,2}")  # 01_AE, 07_BC, 20_BG


def family(label: str | None) -> str | None:
    """Canonical subtype family of a LANL or GenBank subtype label.

    Pure subtypes merge to their letter; CRFs keep the NN_XX name with or
    without the CRF prefix (CRF01_AE -> 01_AE). Labels that cannot be
    resolved - a bare mosaic like BF, a truncated CRF - return None and are
    excluded from the reference weights rather than guessed.
    """
    if not label:
        return None
    text = str(label).strip().upper().removeprefix("CRF")
    if PURE_SUBTYPE.fullmatch(text):
        return text[0]
    if CRF_NAME.fullmatch(text):
        return text
    return None


def load_panel(path: str = PANEL_PATH) -> list[dict]:
    """Rows of the fetcher's panel TSV."""
    if not os.path.exists(path):
        raise SystemExit(
            f"no panel at {path}; run tools/fetch_nextstrain_lanl.py first")
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def reference_weights(rows: list[dict]) -> dict[str, float]:
    """LANL family frequencies, normalised over the resolvable labels."""
    counts: dict[str, int] = {}
    for row in rows:
        fam = family(row.get("subtype"))
        if fam:
            counts[fam] = counts.get(fam, 0) + 1
    total = sum(counts.values())
    return {fam: n / total for fam, n in counts.items()} if total else {}


def weighted_identity(entries: list[tuple[str, str]], labels: dict[str, str],
                      ref_aa: str, weights: dict[str, float]) -> tuple[float, float, float]:
    """(uniform, equal-group, reference-weighted) identity at one position.

    ``entries`` is a list of (residue, sequence id). A group absent from
    ``weights`` or at weight 0 carries no reference mass, and the remaining
    weights are renormalised; with no positive weight at all the weighted
    estimate falls back to the uniform one.
    """
    by_group: dict[str, list[bool]] = {}
    for aa, rid in entries:
        by_group.setdefault(labels[rid], []).append(aa == ref_aa)
    matches = np.array([v for group in by_group.values() for v in group],
                       dtype=float)
    if matches.size == 0:
        return (float("nan"),) * 3
    uniform = float(matches.mean())
    means = {group: float(np.mean(v)) for group, v in by_group.items()}
    balanced = float(np.mean(list(means.values())))
    present = {g: w for g, w in weights.items() if g in means and w > 0}
    total = sum(present.values())
    weighted = (float(sum(w * means[g] for g, w in present.items()) / total)
                if total > 0 else uniform)
    return uniform, balanced, weighted


def compare_columns(columns: dict[int, list], labels: dict[str, str], ref: str,
                    weights: dict[str, float],
                    min_coverage: int = MIN_COVERAGE) -> list[dict]:
    """Per HxB2 position: coverage, groups, the three estimates and the shift."""
    rows = []
    for p in sorted(columns):
        entries = columns[p]
        if len(entries) < min_coverage:
            continue
        uniform, balanced, weighted = weighted_identity(
            entries, labels, ref[p], weights)
        rows.append({"hxb2_pos": p + 1, "hxb2_aa": ref[p],
                     "region": env.region_of(p + 1),
                     "coverage": len(entries),
                     "n_groups": len({labels[rid] for _, rid in entries}),
                     "identity_uniform": uniform,
                     "identity_balanced": balanced,
                     "identity_lanl": weighted,
                     "delta_lanl": weighted - uniform})
    return rows


def permutation_p(columns: dict[int, list], labels: dict[str, str], ref: str,
                  weights: dict[str, float], observed: float,
                  n_perm: int = N_PERM, seed: int = SEED) -> float:
    """p for mean |weighted - uniform| under shuffled subtype labels."""
    rng = np.random.default_rng(seed)
    # sorted ids: the labels dict comes from set iteration elsewhere, and hash
    # randomisation would otherwise change the seeded permutations run to run
    ids = sorted(labels)
    values = [labels[i] for i in ids]
    hits = 0
    for _ in range(n_perm):
        perm = rng.permutation(len(values))
        shuffled = dict(zip(ids, [values[j] for j in perm]))
        deltas = [abs(w - u) for row in compare_columns(columns, shuffled, ref, weights)
                  for u, w in [(row["identity_uniform"], row["identity_lanl"])]]
        hits += np.mean(deltas) >= observed
    return (1 + hits) / (1 + n_perm)


def tv_distance(counts: dict[str, int], weights: dict[str, float]) -> float:
    """Total variation distance between counted labels and a reference.

    Both sides are normalised, so counts and frequencies are both accepted.
    """
    n = sum(counts.values())
    total = sum(weights.values())
    if not n or not total:
        return float("nan")
    families = set(counts) | set(weights)
    return 0.5 * sum(abs(counts.get(f, 0) / n - weights.get(f, 0.0) / total)
                     for f in families)


def tv_mc_p(counts: dict[str, int], weights: dict[str, float],
            n_sim: int = N_SIM, seed: int = SEED) -> float:
    """Monte Carlo p for the observed TV under draws from the reference."""
    n = sum(counts.values())
    if not weights or not n:
        return float("nan")
    observed = tv_distance(counts, weights)
    families, probs = zip(*sorted(weights.items()))
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(n_sim):
        idx, cnt = np.unique(rng.choice(len(families), size=n, p=probs),
                             return_counts=True)
        sim = {families[i]: int(c) for i, c in zip(idx, cnt)}
        hits += tv_distance(sim, weights) >= observed
    return (1 + hits) / (1 + n_sim)


def write_positions(rows: list[dict], path: str | None = None) -> None:
    path = path or os.path.join(paths.OUT, "lanl_reference_weights.csv")
    with open(path, "w") as fh:
        keys = list(rows[0])
        fh.write(",".join(keys) + "\n")
        for row in rows:
            fh.write(",".join(
                row[k] if isinstance(row[k], str) else f"{row[k]:.6g}"
                for k in keys) + "\n")


def write_composition(counts: dict[str, int], weights: dict[str, float],
                      path: str | None = None) -> None:
    path = path or os.path.join(paths.OUT, "lanl_composition.csv")
    n = sum(counts.values())
    with open(path, "w") as fh:
        fh.write("family,lanl_fraction,cached_count,cached_fraction\n")
        for fam in sorted(set(counts) | set(weights)):
            cached = counts.get(fam, 0)
            frac = cached / n if n else float("nan")
            fh.write(f"{fam},{weights.get(fam, 0.0):.6g},{cached},{frac:.6g}\n")


def report(rows: list[dict], observed: float, p: float, permutations: int) -> None:
    uniform = [r["identity_uniform"] for r in rows]
    lanl = [r["identity_lanl"] for r in rows]
    delta = np.abs([r["delta_lanl"] for r in rows])
    crossings = sum(1 for r in rows
                    if (r["identity_uniform"] >= env.ROBUST_THRESH) !=
                    (r["identity_lanl"] >= env.ROBUST_THRESH))
    balanced = np.array([r["identity_balanced"] - r["identity_uniform"]
                         for r in rows])
    print(f"uniform vs LANL-weighted: Spearman "
          f"{stats.spearman(uniform, lanl):.4f}, mean |delta| {observed:.4f}, "
          f"max {delta.max():.4f}, >0.05: {int((delta > 0.05).sum())}, "
          f"robust-threshold crossings: {crossings}")
    print(f"LANL vs equal-group shift agreement: signed Spearman "
          f"{stats.spearman(balanced, [r['delta_lanl'] for r in rows]):.4f}, "
          f"magnitude Spearman "
          f"{stats.spearman(np.abs(balanced), delta):.4f}")
    exposed = sbc.shortlist_crossings(rows, column="identity_lanl")
    if exposed is not None:
        print(f"shortlist crossings (exposed, rel_sasa >= {env.EXPOSED_THRESH}): "
              f"{exposed}")
    print(f"label-shuffled p = {p:.3f} ({permutations} permutations)")


def run(permutations: int = N_PERM, seed: int = SEED) -> None:
    paths.ensure_dir(paths.OUT)
    panel = load_panel()
    weights = reference_weights(panel)
    seqs = sbc.read_cached_env()
    _, ref = env.load_or_fetch_hxb2()
    records, labels = sbc.prepare(seqs, ref)
    counts: dict[str, int] = {}
    for label in labels.values():
        fam = family(label)
        if fam:
            counts[fam] = counts.get(fam, 0) + 1
    tv = tv_distance(counts, weights)
    p_tv = tv_mc_p(counts, weights)
    print(f"LANL reference: {len(panel)} strains, {len(weights)} families; "
          f"cached panel: {sum(counts.values())} labelled strains in "
          f"{len(counts)} families")
    print(f"subtype composition: TV {tv:.3f} (Monte Carlo p {p_tv:.4f})")

    columns = sbc.conservation_columns(records, ref)
    rows = compare_columns(columns, labels, ref, weights)
    if not rows:
        print("no position covered by enough sequences; nothing written")
        return
    observed = float(np.abs([r["delta_lanl"] for r in rows]).mean())
    p = permutation_p(columns, labels, ref, weights, observed, permutations, seed)
    report(rows, observed, p, permutations)
    write_positions(rows)
    write_composition(counts, weights)
    print(f"wrote {os.path.join(paths.OUT, 'lanl_reference_weights.csv')} "
          f"and lanl_composition.csv")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    run(permutations=args.permutations, seed=args.seed)


if __name__ == "__main__":
    main()
