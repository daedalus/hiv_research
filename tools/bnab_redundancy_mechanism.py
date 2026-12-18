#!/usr/bin/env python3
"""Track 3b - is bnAb class redundancy explained by general strain difficulty?

Question: same-class bnAb pairs are more redundant than breadth-matched
different-class pairs (HYPOTHESES.csv, replicated across CATNAP releases).
Two readings survive the breadth match: (a) bnAbs of one epitope class share
escape pathways, or (b) hard strains resist many bnAbs at once, so any pair
overlapping on them looks redundant. This tool separates them.

Model: for a pair on its common strains, excess e = P(both hit) - b_a b_b.
Every strain is binned by overall difficulty d = failure fraction across all
measured bnAbs (deciles). Under a Rasch-style model, hits of two bnAbs are
independent within a difficulty stratum, so the within-stratum excess
measures pair-specific interaction. The stratified excess is the
strain-count-weighted mean over strata (unknown-difficulty strains form their
own stratum, so every pair keeps the same strains as the raw excess).

Statistics: the same nearest-neighbour matching on both breadths, class-label
permutation null, and leave-one-bnAb-out jackknife as bnab_real_panel.py.
Challenges: 5/10/20 difficulty bins, IC50 thresholds 1/10/50, near-clonal
pairs removed (heavy-chain 3-mer Jaccard >= 0.9), a strain split-half repeat
of every pair, strain families at 90% Env identity weighted as one unit
(with a relatedness-balance check), and the contrast inside each subtype
block.

Usage:
    bnab_redundancy_mechanism.py [--permutations 10000] [--seed 0]

Outputs:
    outputs/bnab_redundancy_summary.csv   metric/value rows
    outputs/bnab_redundancy_classes.csv   per-class-pair mean stratified excess
"""
import argparse
import csv
import itertools
import os
import sys

import numpy as np
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import bnab_real_panel as brp  # noqa: E402
from src.bnab_coverage import THRESHOLD, load_matrix  # noqa: E402
from src.lib import env as envlib  # noqa: E402
from src.lib import paths, stats  # noqa: E402

PANEL_PATH = os.path.join(paths.DATA, "catnap", "panel_matrix.csv")
HEAVY_PATH = os.path.join(paths.DATA, "catnap", "antibody", "heavy_seqs_aa.fasta")
VIRUS_META = os.path.join(paths.DATA, "catnap", "raw", "viruses.txt")
HXB2_ENV = os.path.join(paths.DATA, "hxb2_env.fasta")
MIN_MEASURED = 10       # measured bnAbs for a strain's difficulty to be defined
N_BINS = 10            # difficulty deciles
MIN_STRATUM = 2        # a stratum needs this many common strains to count
KMER = 3
CLONAL_CUT = 0.9
FAMILY_CUT = 0.9      # Env identity for a strain family
MIN_BLOCK_PAIRS = 50  # pairs needed for a per-subtype block contrast
SUBTYPE_MIN_COMMON = 30  # common strains for a pair inside one subtype block
MIN_N_PROFILE = 60     # measured sequenced strains for a positional profile
MIN_ALLELE = 5         # carriers for an allele to enter the association
MIN_SHARED_SEQ = 50    # common sequenced strains for a pair's profile correlation
N_PROFILE_PERM = 5     # resistance permutations behind each pair's z score
TREE_CUTS = (0.05, 0.10, 0.15, 0.20)  # p-distance cuts for tree clades
TOP_POSITIONS = 20    # top positions per class in the epitope control
MIN_CLASS_MEMBERS = 5  # bnAbs behind a class mean profile
N_PERM = 10_000
SEED = 0


# Coarse CATNAP class -> approximate HxB2 epitope region (src/lib/env.py)
CLASS_REGIONS = {
    "V3 glycan": ("V3 loop", "V3 glycan (N332)"),
    "V2 apex": ("V2 apex",),
    "CD4bs": ("CD4 binding site",),
    "MPER": ("MPER (gp41)",),
}


def strain_difficulty(panel, min_measured: int = MIN_MEASURED) -> np.ndarray:
    """Failure fraction per strain over its measured bnAbs (NaN if too sparse)."""
    measured = panel.measured()
    failed = (panel.ic50 >= THRESHOLD) & measured
    n_meas = measured.sum(axis=0)
    d = np.full(len(panel.strains), np.nan)
    ok = n_meas >= min_measured
    d[ok] = failed[:, ok].sum(axis=0) / n_meas[ok]
    return d


def difficulty_strata(d: np.ndarray, n_bins: int = N_BINS) -> np.ndarray:
    """Quantile bin per strain; -1 for strains with undefined difficulty."""
    strata = np.full(len(d), -1, dtype=int)
    ok = np.isfinite(d)
    if ok.any() and n_bins > 1:
        edges = np.quantile(d[ok], np.linspace(0, 1, n_bins + 1)[1:-1])
        strata[ok] = np.searchsorted(edges, d[ok], side="right")
    return strata


def stratified_excess(ic50, measured, a: int, b: int, strata: np.ndarray,
                      thresh: float = THRESHOLD,
                      min_stratum: int = MIN_STRATUM) -> float:
    """Strain-weighted within-stratum union excess for one bnAb pair."""
    return stratified_cover(ic50, measured, a, b, strata, thresh,
                            min_stratum)[0]


def stratified_cover(ic50, measured, a: int, b: int, strata: np.ndarray,
                     thresh: float = THRESHOLD,
                     min_stratum: int = MIN_STRATUM,
                     weights: np.ndarray | None = None) -> tuple[float, float]:
    """(stratified excess, fraction of common strains in counted strata).

    ``weights`` (per strain, default 1) let related strains count as one
    unit; the excess then uses weighted means inside each stratum.
    """
    common = measured[a] & measured[b]
    if weights is None:
        weights = np.ones(len(strata))
    total = weight = 0.0
    for q in np.unique(strata[common]):
        cells = common & (strata == q)
        w = weights[cells]
        n = float(w.sum())
        if n < min_stratum:
            continue
        ha = ic50[a, cells] < thresh
        hb = ic50[b, cells] < thresh
        ba, bb = float((w * ha).sum() / n), float((w * hb).sum() / n)
        union = float((w * (ha | hb)).sum() / n)
        total += n * (union - (1.0 - (1.0 - ba) * (1.0 - bb)))
        weight += n
    n_common = int(common.sum())
    return (float(total / weight) if weight else float("nan"),
            float(weight / n_common) if n_common else float("nan"))


def subtype_names(panel, path: str = VIRUS_META) -> list[str]:
    """Subtype label per strain from the CATNAP virus metadata ('?' if absent)."""
    if not os.path.exists(path):
        return ["?"] * len(panel.strains)
    meta = list(csv.reader(open(path), delimiter="\t"))
    subtype = {r[0]: r[1] for r in meta[1:] if len(r) > 1}
    return [subtype.get(s, "?") for s in panel.strains]


def subtype_codes(panel, path: str = VIRUS_META) -> np.ndarray:
    """Integer subtype code per strain (-1 when metadata is missing)."""
    codes: dict[str, int] = {}
    return np.array([codes.setdefault(n, len(codes)) if n != "?" else -1
                     for n in subtype_names(panel, path)])


def family_ids(seqs: dict[str, str], strains: list[str],
               cut: float = FAMILY_CUT) -> np.ndarray:
    """Greedy identity family per strain; unsequenced strains are singletons."""
    index = {s: i for i, s in enumerate(strains)}
    ids = np.arange(len(strains))
    reps: list[tuple[np.ndarray, np.ndarray]] = []
    order = sorted((s for s in seqs if s in index),
                   key=lambda s: -len(seqs[s].replace("-", "").replace(".", "")))
    for strain in order:
        arr = np.frombuffer(seqs[strain].upper().encode(), dtype="S1")
        mask = (arr != b"-") & (arr != b".") & (arr != b"X") & (arr != b"*")
        family = None
        if reps:
            ref = np.stack([r for r, _ in reps])
            ref_mask = np.stack([m for _, m in reps])
            shared = ref_mask & mask
            identity = (((ref == arr) & shared).sum(axis=1)
                        / np.maximum(shared.sum(axis=1), 1))
            best = int(identity.argmax())
            if identity[best] >= cut:
                family = best
        if family is None:
            reps.append((arr, mask))
            family = len(reps) - 1
        ids[index[strain]] = len(strains) + family
    return ids


def pair_rows_stratified(panel, strata, thresh: float = THRESHOLD,
                         min_strains: int = brp.MIN_STRAINS,
                         min_common: int = brp.MIN_COMMON,
                         strain_mask: np.ndarray | None = None) -> list[dict]:
    """One row per comparable pair with raw and stratified excess."""
    full = panel.measured()
    measured = full & strain_mask[None, :] if strain_mask is not None else full
    # eligibility is a property of the bnAb (its full assay), not of the mask
    eligible = [i for i in range(len(panel.bnabs))
                if full[i].sum() >= min_strains and brp.coarse_class(panel.classes[i])]
    classes = {i: brp.coarse_class(panel.classes[i]) for i in eligible}
    rows = []
    for a, b in itertools.combinations(eligible, 2):
        raw = brp.pair_excess(panel.ic50, measured, a, b, thresh, min_common)
        if raw is None:
            continue
        strat, cover = stratified_cover(panel.ic50, measured, a, b, strata, thresh)
        known = measured[a] & measured[b] & (strata >= 0)
        raw.update(a=a, b=b, a_name=panel.bnabs[a], b_name=panel.bnabs[b],
                   a_class=classes[a], b_class=classes[b],
                   same=classes[a] == classes[b], excess_strat=strat,
                   cover=cover, known_frac=known.sum() / max(raw["n"], 1))
        rows.append(raw)
    return rows


def swap_excess(rows: list[dict], key: str = "excess_strat") -> list[dict]:
    """Copies of the rows with `excess` replaced by another measure."""
    return [dict(r, excess=r[key]) for r in rows if np.isfinite(r[key])]


def contrast_report(rows: list[dict], labels: dict[int, str],
                    permutations: int = N_PERM, seed: int = SEED) -> dict:
    """Matched contrast with permutation null and jackknife interval."""
    observed = brp.matched_contrast(rows)
    null = brp.permutation_null(rows, labels, permutations, seed)
    finite = null[np.isfinite(null)]
    # two-sided, as in bnab_real_panel.py
    p = (1.0 + float(np.sum(np.abs(finite) >= abs(observed)))) / (1.0 + len(finite))
    _, se = brp.jackknife_contrast(rows, sorted(labels))
    return {"contrast": observed, "perm_p": p,
            "null_mean": float(finite.mean()), "null_sd": float(finite.std()),
            "jackknife_se": se,
            "ci95_lo": observed - 1.96 * se, "ci95_hi": observed + 1.96 * se}


def half_excess(panel, row: dict, strata, rng) -> tuple[float, float]:
    """Stratified excess of one pair on two random halves of its strains."""
    measured = panel.measured()
    common = np.flatnonzero(measured[row["a"]] & measured[row["b"]])
    order = rng.permutation(len(common))
    out = []
    for strains in (common[order[: len(order) // 2]],
                    common[order[len(order) // 2:]]):
        mask = np.zeros(len(panel.strains), bool)
        mask[strains] = True
        out.append(stratified_excess(panel.ic50, measured & mask,
                                     row["a"], row["b"], strata))
    return out[0], out[1]


def class_repeats(rows: list[dict], first: list[float],
                  second: list[float]) -> tuple[float, int]:
    """Spearman of the two halves' class-pair means, and the number of pairs."""
    by_class: dict[tuple[str, str], tuple[list, list]] = {}
    for r, x1, x2 in zip(rows, first, second):
        if not (np.isfinite(x1) and np.isfinite(x2)):
            continue
        key = tuple(sorted((r["a_class"], r["b_class"])))
        by_class.setdefault(key, ([], []))
        by_class[key][0].append(x1)
        by_class[key][1].append(x2)
    groups = [k for k, (v1, _) in by_class.items() if len(v1) >= brp.MIN_GROUP]
    if not groups:
        return float("nan"), 0
    return stats.spearman([np.mean(by_class[k][0]) for k in groups],
                          [np.mean(by_class[k][1]) for k in groups]), len(groups)


def split_half_stratified(panel, rows: list[dict], strata, seed: int = SEED) -> dict:
    """Repeat every pair's stratified excess on two random strain halves."""
    rng = np.random.default_rng(seed)
    repeats = [half_excess(panel, r, strata, rng) for r in rows]
    first, second = [x for x, _ in repeats], [y for _, y in repeats]
    ok = [(x, y) for x, y in zip(first, second) if np.isfinite(x) and np.isfinite(y)]
    class_rho, n_classes = class_repeats(rows, first, second)
    return {"pair_spearman": stats.spearman([x for x, _ in ok], [y for _, y in ok]),
            "class_spearman": class_rho,
            "n_pairs": len(ok), "n_classes": n_classes}


def heavy_sequences(known: set[str], path: str = HEAVY_PATH) -> dict[str, str]:
    """bnAb name -> heavy-chain sequence, matched by longest name prefix."""
    if not os.path.exists(path):
        return {}
    seqs = {}
    for rec in SeqIO.parse(path, "fasta"):
        body = rec.id.split("_heavy_chain")[0]
        hits = [n for n in known if body == n or body.startswith(n + "_")]
        if hits:
            seqs[max(hits, key=len)] = str(rec.seq)
    return seqs


def kmer_set(seq: str, k: int = KMER) -> set[str]:
    return {seq[i:i + k] for i in range(len(seq) - k + 1)}


def near_clonal(name_a: str, name_b: str, seqs: dict[str, str],
                k: int = KMER, cut: float = CLONAL_CUT) -> bool:
    """True when two heavy chains are within the clonal k-mer cutoff."""
    if name_a not in seqs or name_b not in seqs:
        return False
    ka, kb = kmer_set(seqs[name_a], k), kmer_set(seqs[name_b], k)
    return bool(ka and kb and len(ka & kb) / len(ka | kb) >= cut)


def class_table(rows: list[dict], key: str = "excess_strat") -> list[dict]:
    groups: dict[tuple[str, str], list[float]] = {}
    for r in rows:
        groups.setdefault(tuple(sorted((r["a_class"], r["b_class"]))), []).append(r[key])
    return [{"class_a": c1, "class_b": c2, "n_pairs": len(v),
             "mean_excess": float(np.mean(v))}
            for (c1, c2), v in sorted(groups.items())]


def _write_csv(path: str, rows: list[dict]) -> None:
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def strain_sequences(panel) -> dict[str, str]:
    """Panel strain -> aligned Env aa sequence, when the archive is cached."""
    path = os.path.join(paths.DATA, "catnap", "2025", "raw", "2025_virseqs_aa.txt")
    if not os.path.exists(path):
        return {}
    import strain_features as sf
    return sf.read_sequences(path, set(panel.strains))


def perm_p(rows: list[dict], labels: dict[int, str],
           permutations: int = N_PERM, seed: int = SEED) -> tuple[float, float]:
    """(matched contrast, two-sided class-label permutation p)."""
    observed = brp.matched_contrast(rows)
    null = brp.permutation_null(rows, labels, permutations, seed)
    finite = null[np.isfinite(null)]
    p = (1.0 + float(np.sum(np.abs(finite) >= abs(observed)))) / (1.0 + len(finite))
    return observed, p


def family_challenges(panel, strata, rows: list[dict], labels: dict[int, str],
                      permutations: int = N_PERM, seed: int = SEED) -> dict:
    """Strain-family null: family-weighted excess and relatedness balance."""
    seqs = strain_sequences(panel)
    if not seqs:
        return {}
    families = family_ids(seqs, list(panel.strains))
    measured = panel.measured()
    fam_rows, related = [], []
    for r in rows:
        common = measured[r["a"]] & measured[r["b"]]
        fam = families[common]
        weights = np.zeros(len(families))
        weights[common] = 1.0 / np.bincount(fam)[fam]
        excess = stratified_cover(panel.ic50, measured, r["a"], r["b"], strata,
                                  min_stratum=1, weights=weights)[0]
        fam_rows.append(dict(r, excess=excess))
        related.append(dict(r, excess=len(common) / len(np.unique(fam))))
    fam_contrast, fam_p = perm_p(fam_rows, labels, permutations, seed)
    rel_contrast, rel_p = perm_p(related, labels, permutations, seed)
    return {"strat_contrast_family_weighted": fam_contrast,
            "strat_family_perm_p": fam_p,
            "relatedness_contrast": rel_contrast,
            "relatedness_perm_p": rel_p,
            "relatedness_mean": float(np.mean([r["excess"] for r in related])),
            "n_families": int(len(np.unique(families)))}


def alignment_codes(seqs: dict[str, str],
                    strains: list[str]) -> tuple[np.ndarray, list[str]]:
    """(strain x position allele codes, strain names); gaps and X are -1."""
    names = [s for s in strains if s in seqs]
    aln = np.stack([np.frombuffer(seqs[s].upper().encode(), dtype="S1")
                    for s in names])
    codes = np.full(aln.shape, -1, dtype=np.int32)
    for p in range(aln.shape[1]):
        col = aln[:, p]
        ok = (col != b"-") & (col != b".") & (col != b"#") & (col != b"X") & (col != b"*")
        _, inv = np.unique(col[ok], return_inverse=True)
        codes[ok, p] = inv
    return codes, names


def association_profile(resist: np.ndarray, measured: np.ndarray,
                        codes: np.ndarray, min_n: int = MIN_N_PROFILE,
                        min_allele: int = MIN_ALLELE) -> np.ndarray:
    """Per-position adjusted R^2 of resistance explained by allele."""
    out = np.full(codes.shape[1], np.nan)
    for p in range(codes.shape[1]):
        c_all = codes[:, p]
        ok = measured & (c_all >= 0)
        n = int(ok.sum())
        if n < min_n:
            continue
        c, r = c_all[ok], resist[ok].astype(float)
        counts = np.bincount(c)
        if (counts >= min_allele).sum() < 2:
            continue
        mean = r.mean()
        sst = ((r - mean) ** 2).sum()
        if sst == 0:
            continue
        sums = np.bincount(c, weights=r)
        means = np.divide(sums, counts, out=np.zeros_like(sums), where=counts > 0)
        ssb = (counts * (means - mean) ** 2).sum()
        k = int((counts > 0).sum())
        out[p] = 1 - (1 - ssb / sst) * (n - 1) / max(n - k, 1)
    return out


def profile_corr(x: np.ndarray, y: np.ndarray, min_positions: int = 50) -> float:
    """Pearson correlation of two positional profiles over shared positions."""
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < min_positions:
        return float("nan")
    xa, ya = x[ok] - x[ok].mean(), y[ok] - y[ok].mean()
    den = np.sqrt((xa * xa).sum() * (ya * ya).sum())
    return float((xa * ya).sum() / den) if den else float("nan")


def positional_rows(panel, codes: np.ndarray, subm: np.ndarray,
                    strain_cols: np.ndarray,
                    permutations: int = N_PROFILE_PERM,
                    seed: int = SEED) -> tuple[list[dict], list[dict], dict]:
    """Per pair profile correlation and z, plus mean profiles per class."""
    rng = np.random.default_rng(seed)
    measured = panel.measured()
    eligible = [i for i in range(len(panel.bnabs))
                if measured[i].sum() >= brp.MIN_STRAINS
                and brp.coarse_class(panel.classes[i])]
    profiles, permuted = {}, {}
    for i in eligible:
        resist = (panel.ic50[i, strain_cols] < THRESHOLD) & subm[i]
        profiles[i] = association_profile(resist, subm[i], codes)
        permuted[i] = [association_profile(rng.permutation(resist), subm[i], codes)
                       for _ in range(permutations)]
    corr_rows, z_rows = [], []
    for r in brp.pair_rows(panel):
        a, b = r["a"], r["b"]
        if (subm[a] & subm[b]).sum() < MIN_SHARED_SEQ:
            continue
        observed = profile_corr(profiles[a], profiles[b])
        null = [profile_corr(profiles[a], p) for p in permuted[b]]
        null = [x for x in null if np.isfinite(x)]
        if not np.isfinite(observed) or len(null) < 3:
            continue
        corr_rows.append(dict(r, excess=observed))
        z_rows.append(dict(r, excess=(observed - np.mean(null))
                           / max(np.std(null), 1e-3)))
    class_profiles = {}
    names = sorted(set(brp.coarse_class(panel.classes[i]) for i in eligible))
    means = {}
    for name in names:
        members = [i for i in eligible if brp.coarse_class(panel.classes[i]) == name]
        if len(members) < MIN_CLASS_MEMBERS:
            continue
        stack = np.array([profiles[i] for i in members])
        valid = np.isfinite(stack).sum(axis=0) >= MIN_CLASS_MEMBERS
        mean = np.full(codes.shape[1], np.nan)
        mean[valid] = np.nanmean(stack[:, valid], axis=0)
        means[name] = mean
    # class-specific profile: this class minus the mean of the other classes,
    # so strain-wide effects shared by every bnAb cancel
    for name, mean in means.items():
        others = [m for other, m in means.items() if other != name]
        if not others:
            continue
        with np.errstate(invalid="ignore"):
            class_profiles[name] = mean - np.nanmean(np.array(others), axis=0)
    return corr_rows, z_rows, class_profiles


def make_aligner():
    a = PairwiseAligner()
    a.substitution_matrix = substitution_matrices.load("BLOSUM62")
    a.mode = "global"
    a.open_gap_score, a.extend_gap_score = -10.0, -0.5
    a.open_end_gap_score, a.extend_end_gap_score = -5.0, -0.5
    return a


def hxb2_column_map(seqs: dict[str, str], strains: list[str],
                    path: str = HXB2_ENV) -> np.ndarray:
    """Alignment column -> 1-based HxB2 Env position (NaN where unmapped).

    The alignment consensus is aligned to the HxB2 Env protein, so every
    column inherits the HxB2 position of its consensus residue.
    """
    names = [s for s in strains if s in seqs]
    aln = np.stack([np.frombuffer(seqs[s].upper().encode(), dtype="S1")
                    for s in names])
    consensus = []
    for p in range(aln.shape[1]):
        col = aln[:, p]
        ok = (col != b"-") & (col != b".") & (col != b"#") & (col != b"X") & (col != b"*")
        values, counts = np.unique(col[ok], return_counts=True)
        consensus.append(values[counts.argmax()].decode() if len(values) else "-")
    hxb2 = str(next(SeqIO.parse(path, "fasta")).seq)
    # align against the ungapped consensus, then map back to columns
    columns = [(p, r) for p, r in enumerate(consensus) if r != "-"]
    alignment = make_aligner().align(
        hxb2, "".join(r for _, r in columns))[0]
    mapping = np.full(aln.shape[1], np.nan)
    hpos = cpos = -1
    for a, c in zip(alignment[0], alignment[1]):
        if a != "-":
            hpos += 1
        if c != "-":
            cpos += 1
        if a != "-" and c != "-":
            mapping[columns[cpos][0]] = hpos + 1
    return mapping


def region_mask(col_hxb2: np.ndarray, regions: tuple[str, ...]) -> np.ndarray:
    """Columns whose HxB2 position falls in any of the named regions."""
    mask = np.zeros(len(col_hxb2), bool)
    for name in regions:
        lo, hi = envlib.EPITOPE_REGIONS[name]
        mask |= (col_hxb2 >= lo) & (col_hxb2 <= hi)
    return mask


def epitope_control(class_profiles: dict[str, np.ndarray],
                    col_hxb2: np.ndarray,
                    top: int = TOP_POSITIONS) -> dict:
    """Positive control: each class's top positions in its own epitope region.

    Reports the hit count against the region's base rate (exact binomial),
    the mean hit count of the other classes in the same region (empirical
    off-diagonal null), and the top HxB2 positions.
    """
    from scipy.stats import binom

    classes = [c for c in CLASS_REGIONS if c in class_profiles]
    matrix, tops = {}, {}
    for c in classes:
        profile = class_profiles[c]
        valid = np.flatnonzero(np.isfinite(profile))
        tops[c] = valid[np.argsort(profile[valid])[::-1][:top]]
        for region_class in classes:
            mask = region_mask(col_hxb2, CLASS_REGIONS[region_class])
            matrix[(c, region_class)] = float(mask[tops[c]].mean())
    out = {}
    for c in classes:
        mask = region_mask(col_hxb2, CLASS_REGIONS[c])
        base = float(mask[np.isfinite(class_profiles[c])].mean())
        hits = matrix[(c, c)] * top
        others = [matrix[(o, c)] for o in classes if o != c]
        out[f"epitope_control_{c}_hits"] = hits
        out[f"epitope_control_{c}_expected"] = top * base
        out[f"epitope_control_{c}_binom_p"] = float(binom.sf(hits - 1, top, base))
        out[f"epitope_control_{c}_offdiag"] = float(np.mean(others))
        out[f"epitope_control_{c}_top_hxb2"] = ",".join(
            str(int(col_hxb2[i])) if np.isfinite(col_hxb2[i]) else "?"
            for i in tops[c])
    return out


def positional_link(panel, labels: dict[int, str],
                    permutations: int = N_PERM, seed: int = SEED) -> dict:
    """Does the class excess concentrate on shared Env positions?

    First on all sequenced strains, then on one representative per strain
    family as the phylogenetic control.
    """
    seqs = strain_sequences(panel)
    if not seqs:
        return {}
    codes, names = alignment_codes(seqs, list(panel.strains))
    index = {s: i for i, s in enumerate(panel.strains)}
    cols = np.array([index[s] for s in names])
    measured = panel.measured()
    families = family_ids(seqs, list(panel.strains))[cols]
    _, first = np.unique(families, return_index=True)
    out = {}
    class_profiles = {}
    for tag, keep in (("", np.arange(len(names))),
                      ("family_reps", first)):
        label = f"_{tag}" if tag else ""
        corr_rows, z_rows, profiles = positional_rows(
            panel, codes[keep], measured[:, cols[keep]], cols[keep], seed=seed)
        if not tag:
            class_profiles = profiles
        out[f"positional_corr_contrast{label}"] = brp.matched_contrast(corr_rows)
        z_contrast, z_p = perm_p(z_rows, labels, permutations, seed)
        out[f"positional_z_contrast{label}"] = z_contrast
        out[f"positional_z_perm_p{label}"] = z_p
        out[f"positional_pairs{label}"] = len(z_rows)
        if not tag:
            _, se = brp.jackknife_contrast(z_rows, sorted(labels))
            out["positional_z_jackknife_se"] = se
    out.update(epitope_control(class_profiles, hxb2_column_map(seqs, list(panel.strains))))
    return out


def p_distance_matrix(codes: np.ndarray) -> np.ndarray:
    """Pairwise p-distance over shared non-gap positions."""
    n = len(codes)
    dist = np.zeros((n, n), np.float32)
    mask = codes >= 0
    for start in range(0, n, 64):
        block = codes[start:start + 64]
        bmask = mask[start:start + 64]
        for j in range(n):
            shared = (bmask & mask[j]).sum(axis=1)
            match = ((block == codes[j]) & bmask & mask[j]).sum(axis=1)
            dist[start:start + len(block), j] = 1 - match / np.maximum(shared, 1)
    return dist


def tree_clusters(dist: np.ndarray,
                  cuts: tuple[float, ...] = TREE_CUTS) -> dict[float, np.ndarray]:
    """Clade id per strain at each cut of an average-linkage (UPGMA) tree."""
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform

    z = linkage(squareform(dist, checks=False), method="average")
    return {cut: fcluster(z, t=cut, criterion="distance") for cut in cuts}


def group_weights(groups: np.ndarray, common: np.ndarray) -> np.ndarray:
    """Per-strain weights making each group represented in ``common`` count once."""
    weights = np.zeros(len(groups))
    _, inv, counts = np.unique(groups[common], return_inverse=True,
                               return_counts=True)
    weights[common] = 1.0 / counts[inv]
    return weights


def tree_challenges(panel, strata, rows: list[dict]) -> dict:
    """Tree-based null: weighted excess with each UPGMA clade counting once."""
    seqs = strain_sequences(panel)
    if not seqs:
        return {}
    codes, names = alignment_codes(seqs, list(panel.strains))
    index = {s: -1 for s in panel.strains}
    index.update({s: i for i, s in enumerate(names)})
    dist = p_distance_matrix(codes)
    clusters = tree_clusters(dist)
    strain_clade = {cut: np.array([groups[index[s]] if index[s] >= 0 else -i - 1
                                  for i, s in enumerate(panel.strains)])
                    for cut, groups in clusters.items()}
    measured = panel.measured()
    out = {}
    for cut, groups in strain_clade.items():
        weighted = []
        for r in rows:
            common = measured[r["a"]] & measured[r["b"]]
            excess = stratified_cover(panel.ic50, measured, r["a"], r["b"],
                                      strata, min_stratum=1,
                                      weights=group_weights(groups, common))[0]
            weighted.append(dict(r, excess=excess))
        out[f"tree_weighted_contrast_{cut:g}"] = brp.matched_contrast(
            [r for r in weighted if np.isfinite(r["excess"])])
    return out


def subtype_blocks(panel, strata, meta: str) -> dict:
    """Matched stratified contrast inside each subtype with enough pairs."""
    names = subtype_names(panel, meta)
    out = {}
    for name in sorted(set(names)):
        mask = np.array([n == name for n in names])
        rows = pair_rows_stratified(panel, strata, strain_mask=mask,
                                    min_common=SUBTYPE_MIN_COMMON)
        if len(rows) < MIN_BLOCK_PAIRS:
            continue
        out[f"strat_contrast_subtype_{name}"] = brp.matched_contrast(
            swap_excess(rows, "excess_strat"))
        out[f"n_pairs_subtype_{name}"] = len(rows)
    return out


def challenges(panel, difficulty, strata, rows: list[dict], strat: list[dict],
               labels: dict[int, str], args) -> dict:
    """Contrast under analysis-choice changes, clonal removal and split-half."""
    out = {}
    for bins in (5, 20):
        alt = swap_excess(pair_rows_stratified(
            panel, difficulty_strata(difficulty, bins)), "excess_strat")
        out[f"strat_contrast_bins{bins}"] = brp.matched_contrast(alt)
    for thresh in (1.0, 50.0):
        alt = swap_excess(pair_rows_stratified(panel, strata, thresh),
                          "excess_strat")
        out[f"strat_contrast_ic50_{thresh:g}"] = brp.matched_contrast(alt)
    # the unadjusted unknown-difficulty stratum could carry the residual
    defined = swap_excess(pair_rows_stratified(
        panel, strata, strain_mask=np.isfinite(difficulty)), "excess_strat")
    out["strat_contrast_defined_only"] = brp.matched_contrast(defined)
    # subtype is a separate strain-level confound from difficulty
    subtype = swap_excess(pair_rows_stratified(
        panel, subtype_codes(panel, args.meta)), "excess_strat")
    out["subtype_contrast"] = brp.matched_contrast(subtype)
    seqs = heavy_sequences({r["a_name"] for r in rows} | {r["b_name"] for r in rows})
    non_clonal = [r for r in strat
                  if not near_clonal(r["a_name"], r["b_name"], seqs)]
    out.update(n_heavy_sequences=len(seqs), n_nonclonal_pairs=len(non_clonal),
               strat_contrast_nonclonal=brp.matched_contrast(non_clonal))
    out.update({f"split_half_{k}": v
                for k, v in split_half_stratified(panel, rows, strata,
                                                  args.seed).items()})
    out.update(family_challenges(panel, strata, rows, labels,
                                 args.permutations, args.seed))
    out.update(subtype_blocks(panel, strata, args.meta))
    out.update(tree_challenges(panel, strata, rows))
    out.update(positional_link(panel, labels, args.permutations, args.seed))
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--panel", default=PANEL_PATH)
    ap.add_argument("--meta", default=VIRUS_META,
                    help="strain metadata table for the subtype challenge")
    ap.add_argument("--out-dir", default=paths.OUT)
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    panel = load_matrix(args.panel)
    os.makedirs(args.out_dir, exist_ok=True)
    difficulty = strain_difficulty(panel)
    strata = difficulty_strata(difficulty)
    measured = panel.measured()
    eligible = [i for i in range(len(panel.bnabs))
                if measured[i].sum() >= brp.MIN_STRAINS and brp.coarse_class(panel.classes[i])]
    labels = {i: brp.coarse_class(panel.classes[i]) for i in eligible}
    rows = pair_rows_stratified(panel, strata)
    raw = swap_excess(rows, "excess")
    strat = swap_excess(rows, "excess_strat")

    summary = [{"metric": "n_bnabs", "value": len(labels)},
               {"metric": "n_pairs", "value": len(rows)},
               {"metric": "strains_with_difficulty",
                "value": int(np.isfinite(difficulty).sum())},
               {"metric": "strains", "value": len(panel.strains)},
               {"metric": "mean_known_frac",
                "value": float(np.mean([r["known_frac"] for r in rows]))},
               {"metric": "mean_cover", "value": float(np.mean([r["cover"] for r in rows]))}]
    for name, subset in (("raw", raw), ("strat", strat)):
        report = contrast_report(subset, labels, args.permutations, args.seed)
        summary += [{"metric": f"{name}_{k}", "value": v}
                    for k, v in report.items()]
    summary += [{"metric": k, "value": v}
                for k, v in challenges(panel, difficulty, strata,
                                       rows, strat, labels, args).items()]
    _write_csv(os.path.join(args.out_dir, "bnab_redundancy_summary.csv"), summary)
    _write_csv(os.path.join(args.out_dir, "bnab_redundancy_classes.csv"),
               class_table(rows))
    for row in summary:
        print(row)


if __name__ == "__main__":
    main()
