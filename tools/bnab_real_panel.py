#!/usr/bin/env python3
"""Track 3b - epitope redundancy in the real CATNAP neutralisation panel.

Question: Track 3 ranks bnAb combinations on a synthetic panel where an
antibody neutralises exactly when its epitope class is present. On real
viruses, does pairing bnAbs from different epitope classes actually buy
coverage, and how redundant is each class pair?

Model: for every bnAb pair assayed against at least MIN_COMMON common
strains, restrict to those strains and call a strain hit when IC50 <
THRESHOLD (ug/mL). If the two bnAbs were independent given their measured
breadths b_i and b_j, union coverage would be 1-(1-b_i)(1-b_j). The excess
e = observed union - independent union is negative when the pair is
redundant (overlapping epitopes or shared resistance) and positive when
complementary. Pairs are labelled by CATNAP's coarse binding class.

Statistics: same-class and different-class pairs differ in breadth, so the
contrast is a nearest-neighbour match on both breadths (caliper CALIPER).
Significance comes from permuting class labels across bnAbs (the pair
structure is kept), uncertainty from a leave-one-bnAb-out jackknife, and
stability from a split-half repeat of every pair measurement.

Usage:
    python tools/bnab_real_panel.py [--permutations 10000] [--seed 0]
        [--panel data/catnap/panel_matrix.csv] [--out-prefix bnab_real]
        [--fit-panel data/catnap/panel_matrix.csv]
        [--class-table data/catnap/valance.txt]

Outputs:
    outputs/<prefix>_pairs.csv, outputs/<prefix>_classes.csv,
    outputs/<prefix>_summary.csv
"""
import argparse
import itertools
import os
import re
import sys

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.bnab_coverage import THRESHOLD, Panel, load_matrix  # noqa: E402
from src.lib import paths, stats  # noqa: E402

PANEL_PATH = os.path.join(paths.DATA, "catnap", "panel_matrix.csv")
MIN_STRAINS = 200      # a bnAb needs this many measured strains to enter
MIN_COMMON = 100       # a pair needs this many common strains to be compared
MIN_GROUP = 20         # class pairs with fewer pairs are left out of reliability
CALIPER = 0.05         # breadth tolerance for a matched pair
N_PERM = 10_000
SEED = 0
# CATNAP binding type -> coarse class. A binding type matching more than one
# class (e.g. "V2-CD4bs") or marked multi-specific is dropped, not forced.
CLASS_PATTERNS = (
    (r"cd4bs", "CD4bs"),
    (r"\bv3\b", "V3 glycan"),
    (r"\bv2\b", "V2 apex"),
    (r"mper", "MPER"),
    (r"fusion|gp41-gp120 interface", "fusion/interface"),
    (r"cd4i|corbs", "CD4i"),
    (r"silent face", "silent face"),
    (r"gp41-gp41", "gp41 interface"),
)


# VALANCE (Zenodo 21781830) curates an epitope label per antibody-virus row.
# It is an independent annotation of the same bnAbs, so it can re-test the
# class structure without the regex mapping above.
VALANCE_EPITOPE_MAP = {
    "GP120_CD4BS": "CD4bs",
    "GP120_V2": "V2 apex",
    "GP120_V3": "V3 glycan",
    "GP41_MPER": "MPER",
    "FUSION_PEPTIDE": "fusion/interface",
    "GP41_FUSION": "fusion/interface",
    "GP41-GP120_INTERFACE": "fusion/interface",
    "GP41-GP41_INTERFACE": "gp41 interface",
    "GP120_CD4I": "CD4i",
    "GP120_SILENT": "silent face",
}


def valance_classes(path: str) -> dict[str, str]:
    """bnAb -> coarse class from VALANCE's curated epitope column.

    A class is kept only when it has a strict majority across the antibody's
    rows; ties and labels outside the map are dropped, matching the regex rule.
    """
    import collections

    import pandas as pd

    table = pd.read_csv(path, sep="\t", usecols=["Antibody", "epitope"], dtype=str)
    counts: dict[str, collections.Counter] = {}
    for ab, label in zip(table["Antibody"], table["epitope"].fillna("")):
        for part in label.split(";"):
            mapped = VALANCE_EPITOPE_MAP.get(part.strip())
            if mapped:
                counts.setdefault(ab, collections.Counter())[mapped] += 1
    out = {}
    for ab, counter in counts.items():
        (first, n_first), *rest = counter.most_common()
        if not rest or n_first > rest[0][1]:
            out[ab] = first
    return out


def coarse_class(binding_type: str) -> str | None:
    """Coarse epitope class from a CATNAP binding type; None if ambiguous."""
    text = binding_type.lower()
    if ";" in text or "non-hiv" in text:
        return None
    hits = {name for pattern, name in CLASS_PATTERNS if re.search(pattern, text)}
    return hits.pop() if len(hits) == 1 else None


def load_panel(path: str = PANEL_PATH) -> Panel:
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path} not found - run tools/fetch_catnap.py first")
    return load_matrix(path)


def pair_excess(ic50: np.ndarray, measured: np.ndarray, a: int, b: int,
                thresh: float = THRESHOLD, min_common: int = MIN_COMMON,
                strain_mask: np.ndarray | None = None) -> dict | None:
    """Union-coverage excess over independence for one bnAb pair, or None."""
    common = measured[a] & measured[b]
    if strain_mask is not None:
        common = common & strain_mask
    n = int(common.sum())
    if n < min_common:
        return None
    hit = ic50[:, common] < thresh
    ha, hb = hit[a], hit[b]
    ba, bb = float(ha.mean()), float(hb.mean())
    union = float((ha | hb).mean())
    lo, hi = sorted((ba, bb))
    return {"n": n, "breadth_a": ba, "breadth_b": bb, "lo": lo, "hi": hi,
            "union": union, "excess": union - (1.0 - (1.0 - ba) * (1.0 - bb))}


def pair_rows(panel: Panel, thresh: float = THRESHOLD,
              min_strains: int = MIN_STRAINS,
              min_common: int = MIN_COMMON) -> list[dict]:
    """One row per comparable bnAb pair, with classes and breadth order."""
    measured = panel.measured()
    eligible = [i for i in range(len(panel.bnabs))
                if measured[i].sum() >= min_strains and coarse_class(panel.classes[i])]
    classes = {i: coarse_class(panel.classes[i]) for i in eligible}
    rows = []
    for a, b in itertools.combinations(eligible, 2):
        r = pair_excess(panel.ic50, measured, a, b, thresh, min_common)
        if r is None:
            continue
        r.update(a=a, b=b, a_name=panel.bnabs[a], b_name=panel.bnabs[b],
                 a_class=classes[a], b_class=classes[b],
                 same=classes[a] == classes[b])
        rows.append(r)
    return rows


def _matched_contrast(lo, hi, excess, same, caliper: float = CALIPER) -> float:
    """Mean excess(same) - excess(nearest matched different), caliper on both breadths."""
    same_idx = np.flatnonzero(same)
    diff_idx = np.flatnonzero(~same)
    if len(same_idx) == 0 or len(diff_idx) == 0:
        return float("nan")
    tree = cKDTree(np.column_stack([lo[diff_idx], hi[diff_idx]]))
    dist, j = tree.query(np.column_stack([lo[same_idx], hi[same_idx]]), k=1, p=1)
    keep = dist <= 2 * caliper
    if not keep.any():
        return float("nan")
    return float(np.mean(excess[same_idx][keep] - excess[diff_idx][j[keep]]))


def matched_contrast(rows: list[dict], caliper: float = CALIPER) -> float:
    return _matched_contrast(
        np.array([r["lo"] for r in rows]), np.array([r["hi"] for r in rows]),
        np.array([r["excess"] for r in rows]),
        np.array([r["same"] for r in rows]), caliper)


def permutation_null(rows: list[dict], labels: dict[int, str], n_perm: int = N_PERM,
                     seed: int = SEED, caliper: float = CALIPER) -> np.ndarray:
    """Null contrasts after shuffling class labels across the bnAbs in ``rows``."""
    if not rows:
        return np.full(n_perm, np.nan)
    keys = sorted(labels)
    index = {k: i for i, k in enumerate(keys)}
    values = np.array([labels[k] for k in keys])
    pair_ab = np.array([[index[r["a"]], index[r["b"]]] for r in rows])
    lo = np.array([r["lo"] for r in rows])
    hi = np.array([r["hi"] for r in rows])
    excess = np.array([r["excess"] for r in rows])
    rng = np.random.default_rng(seed)
    out = np.empty(n_perm)
    for i in range(n_perm):
        perm = rng.permutation(values)
        out[i] = _matched_contrast(lo, hi, excess,
                                  perm[pair_ab[:, 0]] == perm[pair_ab[:, 1]], caliper)
    return out


def jackknife_contrast(rows: list[dict], bnabs: list[int]) -> tuple[float, float]:
    """Leave-one-bnAb-out SE of the matched contrast."""
    values = np.array([matched_contrast([r for r in rows if b not in (r["a"], r["b"])])
                       for b in bnabs])
    n = len(values)
    return float(values.mean()), float(np.sqrt((n - 1) / n * np.sum((values - values.mean()) ** 2)))


def split_half(panel: Panel, rows: list[dict], seed: int = SEED) -> dict:
    """Repeat every pair on two random strain halves; Spearman of the repeats."""
    rng = np.random.default_rng(seed)
    measured = panel.measured()
    first, second = [], []
    for r in rows:
        common = np.flatnonzero(measured[r["a"]] & measured[r["b"]])
        order = rng.permutation(len(common))
        halves = (common[order[: len(common) // 2]], common[order[len(common) // 2:]])
        for out, strains in zip((first, second), halves):
            hit = panel.ic50[:, strains] < THRESHOLD
            ha, hb = hit[r["a"]], hit[r["b"]]
            ba, bb = ha.mean(), hb.mean()
            out.append((ha | hb).mean() - (1 - (1 - ba) * (1 - bb)))
    by_class: dict[tuple[str, str], tuple[list, list]] = {}
    for r, x1, x2 in zip(rows, first, second):
        key = tuple(sorted((r["a_class"], r["b_class"])))
        by_class.setdefault(key, ([], []))
        by_class[key][0].append(x1)
        by_class[key][1].append(x2)
    groups = [k for k, (v1, _) in by_class.items() if len(v1) >= MIN_GROUP]
    class_rho = (float(stats.spearman(
        [np.mean(by_class[k][0]) for k in groups],
        [np.mean(by_class[k][1]) for k in groups])) if groups else float("nan"))
    return {
        "pair_spearman": float(stats.spearman(first, second)),
        "class_spearman": class_rho,
        "n_pairs": len(rows), "n_classes": len(groups),
    }


def class_table(rows: list[dict]) -> list[dict]:
    groups: dict[tuple[str, str], list[dict]] = {}
    for r in rows:
        groups.setdefault(tuple(sorted((r["a_class"], r["b_class"]))), []).append(r)
    out = []
    for (c1, c2), group in sorted(groups.items()):
        values = np.array([r["excess"] for r in group])
        out.append({"class_a": c1, "class_b": c2, "n_pairs": len(group),
                    "mean_excess": float(values.mean()),
                    "median_excess": float(np.median(values)),
                    "frac_redundant": float((values < 0).mean())})
    return sorted(out, key=lambda r: r["mean_excess"])


# ------------------------------------------------ out-of-sample prediction
# The class-pair table is descriptive until it predicts strains it never saw.
# One global strain split keeps fitting and testing disjoint: class means from
# the train side predict each pair's excess on the test side, and a scale
# fitted on train triples turns the same class sums into a coverage correction.
HALF_MIN_COMMON = 30      # common strains needed in each half for a pair e
TRIPLE_MIN_STRAINS = 300  # measured strains for a bnAb to enter the triple test
TRIPLE_MIN_COMMON = 120   # common strains needed for a triple
MIN_CLASS_GROUP = 6       # pairs per class pair for a leave-one-out mean


def split_strains(n_strains: int, seed: int, test_fraction: float = 0.5):
    """Disjoint (train, test) boolean masks over the strain axis."""
    order = np.random.default_rng(seed).permutation(n_strains)
    n_test = int(round(n_strains * test_fraction))
    test = np.zeros(n_strains, bool)
    test[order[:n_test]] = True
    return ~test, test


def _excess(ic50, measured, a, b, mask, min_common=HALF_MIN_COMMON):
    r = pair_excess(ic50, measured, a, b, min_common=min_common, strain_mask=mask)
    return float("nan") if r is None else r["excess"]


def pair_halves(panel: Panel, rows: list[dict], train, test) -> list[dict]:
    """Each pair's excess on the train and test strains (NaN when too sparse)."""
    measured = panel.measured()
    return [{"a": r["a"], "b": r["b"], "a_name": r["a_name"], "b_name": r["b_name"],
             "e_train": _excess(panel.ic50, measured, r["a"], r["b"], train),
             "e_test": _excess(panel.ic50, measured, r["a"], r["b"], test)}
            for r in rows]


def class_loo_prediction(pairs: list[dict], class_of: dict[int, str],
                         min_group: int = MIN_CLASS_GROUP) -> np.ndarray:
    """Leave-one-pair-out class-pair mean of e_train for each pair (NaN if thin)."""
    e_train = np.array([p["e_train"] for p in pairs])
    groups: dict[str, list[int]] = {}
    for i, p in enumerate(pairs):
        key = "|".join(sorted((class_of[p["a"]], class_of[p["b"]])))
        groups.setdefault(key, []).append(i)
    pred = np.full(len(pairs), np.nan)
    for idx in groups.values():
        idx = np.array(idx)
        vals = e_train[idx]
        ok = np.isfinite(vals)
        if ok.sum() < min_group:
            continue
        total = vals[ok].sum()
        for i in idx[ok]:
            pred[i] = (total - e_train[i]) / (ok.sum() - 1)
    return pred


def class_means(pairs: list[dict], class_of: dict[int, str],
                min_group: int = MIN_CLASS_GROUP) -> dict[str, float]:
    """Mean e_train per class pair, for class pairs with enough pairs."""
    groups: dict[str, list[float]] = {}
    for p in pairs:
        key = "|".join(sorted((class_of[p["a"]], class_of[p["b"]])))
        groups.setdefault(key, []).append(p["e_train"])
    return {key: float(np.mean([v for v in values if np.isfinite(v)]))
            for key, values in groups.items()
            if np.isfinite(values).sum() >= min_group}


def class_sum(members, class_of: dict[int, str],
              means: dict[str, float]) -> float:
    """Summed class-pair redundancy over the pairs of one triple."""
    return sum(means.get("|".join(sorted((class_of[a], class_of[b]))), 0.0)
               for a, b in itertools.combinations(members, 2))


def triple_rows(panel: Panel, train, test, min_strains: int = TRIPLE_MIN_STRAINS,
                min_common: int = TRIPLE_MIN_COMMON) -> list[dict]:
    """Excess over independence for triples measured on both strain sides."""
    measured = panel.measured()
    eligible = [i for i in range(len(panel.bnabs))
                if measured[i].sum() >= min_strains and coarse_class(panel.classes[i])]
    rows = []
    for t in itertools.combinations(eligible, 3):
        if (measured[t[0]] & measured[t[1]] & measured[t[2]]).sum() < min_common:
            continue
        row = {"members": t}
        for side, mask in (("train", train), ("test", test)):
            hit = panel.ic50[:, measured[t[0]] & measured[t[1]] & measured[t[2]] & mask] < THRESHOLD
            independent = 1.0 - np.prod(1.0 - hit[list(t)].mean(axis=1))
            row[f"excess_{side}"] = float(hit[list(t)].any(axis=0).mean() - independent)
        rows.append(row)
    return rows


def fit_scale(class_sum_values: np.ndarray, excess: np.ndarray) -> float:
    """Least-squares scale of the class sums predicting the triple excess."""
    return float(class_sum_values @ excess / (class_sum_values @ class_sum_values))


def _finite_sum(values) -> float:
    """Sum of the finite values, NaN when none is finite."""
    vals = [v for v in values if np.isfinite(v)]
    return float(np.sum(vals)) if vals else float("nan")


def hybrid_sums(pair_sums, class_sums) -> np.ndarray:
    """Pair-specific overlap where it is finite, class mean as fallback."""
    pair_sums, class_sums = np.asarray(pair_sums), np.asarray(class_sums)
    return np.where(np.isfinite(pair_sums), pair_sums, class_sums)


def fallback_pairs(members, pair_e: dict) -> int:
    """How many pairs of a triple have no pair-specific measurement."""
    return sum(1 for a, b in itertools.combinations(members, 2) if (a, b) not in pair_e)


def score(pred: np.ndarray, observed: np.ndarray) -> dict:
    """MAE, RMSE and Spearman over the finite entries."""
    ok = np.isfinite(pred) & np.isfinite(observed)
    if not ok.any():
        return {"n": 0, "mae": float("nan"), "rmse": float("nan"),
                "spearman": float("nan")}
    err = pred[ok] - observed[ok]
    return {"n": int(ok.sum()), "mae": float(np.abs(err).mean()),
            "rmse": float(np.sqrt((err ** 2).mean())),
            "spearman": float(stats.spearman(pred[ok], observed[ok]))}


def triple_set(panel: Panel, bnabs, min_common: int = TRIPLE_MIN_COMMON) -> list[dict]:
    """Triples of ``bnabs`` with enough common strains and their coverage excess."""
    measured = panel.measured()
    out = []
    for t in itertools.combinations(sorted(bnabs), 3):
        common = measured[t[0]] & measured[t[1]] & measured[t[2]]
        if common.sum() < min_common:
            continue
        hit = panel.ic50[:, common] < THRESHOLD
        independent = 1.0 - np.prod(1.0 - hit[list(t)].mean(axis=1))
        out.append({"members": t,
                    "excess": float(hit[list(t)].any(axis=0).mean() - independent)})
    return out


def external_pair_scores(rows: list[dict], fit_panel: Panel,
                         min_strains: int = MIN_STRAINS,
                         min_common: int = MIN_COMMON) -> dict:
    """Score this panel's pairs that are absent from ``fit_panel``.

    The class means come entirely from the fit panel, so the scored pairs are
    measurements the model never saw; a bnAb new in this release takes its
    class from the current annotation.
    """
    fit_rows = pair_rows(fit_panel, min_strains=min_strains, min_common=min_common)
    fit_labels = {i: coarse_class(fit_panel.classes[i])
                  for i in {r["a"] for r in fit_rows} | {r["b"] for r in fit_rows}}
    means = class_means([{"a": r["a"], "b": r["b"], "e_train": r["excess"]}
                         for r in fit_rows], fit_labels)
    seen = {tuple(sorted((r["a_name"], r["b_name"]))) for r in fit_rows}
    new_rows = [r for r in rows
                if tuple(sorted((r["a_name"], r["b_name"]))) not in seen]
    observed = np.array([r["excess"] for r in new_rows])
    predicted = np.array([means.get("|".join(sorted((r["a_class"], r["b_class"]))),
                                   np.nan) for r in new_rows])
    return {"n": len(new_rows), "n_fit_bnabs": len(fit_labels),
            "breadth": score(np.zeros_like(observed), observed),
            "class": score(predicted, observed)}


def bnabs_out_scores(panel: Panel, rows: list[dict], labels: dict[int, str],
                     seed: int) -> dict:
    """Fit the class structure on half the bnAbs, score pairs and triples on the rest.

    Unlike the strain split, the test bnAbs never enter the class means or the
    fitted scale. Class means are still estimated from other bnAbs of the same
    class, which is the intended generalisation (clonal families can leak).
    """
    names = sorted(labels)
    order = np.random.default_rng(seed).permutation(len(names))
    train = set(np.array(names)[order[: len(names) // 2]])
    test = set(names) - train
    train_rows = [r for r in rows if r["a"] in train and r["b"] in train]
    test_rows = [r for r in rows if r["a"] in test and r["b"] in test]
    means = class_means([{"a": r["a"], "b": r["b"], "e_train": r["excess"]}
                         for r in train_rows], labels)
    shuffled = shuffled_labels(labels, seed + 1)
    means_shuffled = class_means([{"a": r["a"], "b": r["b"], "e_train": r["excess"]}
                                  for r in train_rows], shuffled)
    observed = np.array([r["excess"] for r in test_rows])
    pair = {"breadth": score(np.zeros_like(observed), observed),
            "class": score(np.array([means.get("|".join(sorted((labels[r["a"]], labels[r["b"]]))),
                                                  np.nan) for r in test_rows]), observed),
            "shuffled": score(np.array([
                means_shuffled.get("|".join(sorted((shuffled[r["a"]], shuffled[r["b"]]))),
                                   np.nan) for r in test_rows]), observed)}

    train_triples = triple_set(panel, train)
    test_triples = triple_set(panel, test)
    x_train = np.array([r["excess"] for r in train_triples])
    x_test = np.array([r["excess"] for r in test_triples])
    s_train = np.array([class_sum(r["members"], labels, means) for r in train_triples])
    s_test = np.array([class_sum(r["members"], labels, means) for r in test_triples])
    s_train_shuffled = np.array([class_sum(r["members"], shuffled, means_shuffled)
                                 for r in train_triples])
    s_test_shuffled = np.array([class_sum(r["members"], shuffled, means_shuffled)
                                for r in test_triples])
    lam = fit_scale(s_train, x_train) if len(train_triples) else float("nan")
    lam_shuffled = (fit_scale(s_train_shuffled, x_train)
                    if len(train_triples) else float("nan"))
    # the hybrid predictor can only fall back here: a pair of test bnAbs was
    # never measured in train, so every pair entry is a class mean
    pair_e_train = {(r["a"], r["b"]): r["excess"] for r in train_rows}
    fallback = (float(np.mean([fallback_pairs(t["members"], pair_e_train)
                               for t in test_triples]))
                if test_triples else float("nan"))
    triple = {"n": len(test_triples), "lambda": lam, "fallback_pairs_mean": fallback,
              "breadth": score(np.zeros_like(x_test), x_test),
              "class": score(lam * s_test, x_test),
              "shuffled": score(lam_shuffled * s_test_shuffled, x_test)}
    return {"n_train": len(train), "n_test": len(test),
            "n_train_triples": len(train_triples), "pair": pair, "triple": triple}


def shuffled_labels(labels: dict[int, str], seed: int) -> dict[int, str]:
    """Class labels permuted across bnAbs (the null for class structure)."""
    keys = sorted(labels)
    values = [labels[k] for k in keys]
    perm = np.random.default_rng(seed).permutation(len(values))
    return dict(zip(keys, (values[j] for j in perm)))


def _write_csv(name: str, rows: list[dict]) -> None:
    keys = list(rows[0])
    with open(os.path.join(paths.OUT, name), "w") as fh:
        fh.write(",".join(keys) + "\n")
        for r in rows:
            fh.write(",".join(
                r[k] if isinstance(r[k], str) else f"{r[k]:.6g}" for k in keys) + "\n")


def run(permutations: int = N_PERM, seed: int = SEED, panel_path: str = PANEL_PATH,
        out_prefix: str = "bnab_real", fit_panel_path: str | None = None,
        class_tsv: str | None = None) -> None:
    paths.ensure_dir(paths.OUT)
    panel = load_panel(panel_path)
    if class_tsv:
        # replace the regex classes by an independent curated annotation
        curated = valance_classes(class_tsv)
        panel = Panel(panel.bnabs, [curated.get(ab, "") for ab in panel.bnabs],
                      panel.strains, panel.ic50, panel.strain_epitopes)
    rows = pair_rows(panel)
    if not rows:
        raise RuntimeError("no comparable pairs - is the CATNAP matrix complete?")
    labels = {i: coarse_class(panel.classes[i])
              for i in {r["a"] for r in rows} | {r["b"] for r in rows}}
    observed = matched_contrast(rows)
    null = permutation_null(rows, labels, permutations, seed)
    p_value = (1 + np.sum(np.abs(null) >= abs(observed))) / (1 + len(null))
    _, jack_se = jackknife_contrast(rows, sorted(labels))
    half = split_half(panel, rows, seed)
    by_thresh = {t: matched_contrast(pair_rows(panel, thresh=t))
                 for t in (1.0, THRESHOLD, 50.0)}
    classes = sorted(set(labels.values()))
    loo = {c: matched_contrast([r for r in rows
                               if r["a_class"] != c and r["b_class"] != c])
           for c in classes}
    same = np.array([r["excess"] for r in rows if r["same"]])
    diff = np.array([r["excess"] for r in rows if not r["same"]])
    # pairs sharing one common strain set are measured on exactly the same
    # viruses; the largest such set is a confound-free repeat of the contrast
    measured = panel.measured()
    groups: dict[bytes, list[dict]] = {}
    for r in rows:
        groups.setdefault((measured[r["a"]] & measured[r["b"]]).tobytes(), []).append(r)
    shared_key, largest = max(groups.items(), key=lambda kv: len(kv[1]))
    shared = np.frombuffer(shared_key, dtype=bool)
    # two disjoint strain halves of that set: the contrast must hold in each
    order = np.random.default_rng(seed).permutation(int(shared.sum()))
    positions = np.flatnonzero(shared)
    half_contrasts = []
    for part in (order[: len(order) // 2], order[len(order) // 2:]):
        mask = np.zeros(len(shared), bool)
        mask[positions[part]] = True
        sub = []
        for r in largest:
            rr = pair_excess(panel.ic50, measured, r["a"], r["b"],
                             min_common=1, strain_mask=mask)
            if rr is not None:
                rr.update(a=r["a"], b=r["b"], a_class=r["a_class"],
                          b_class=r["b_class"], same=r["same"])
                sub.append(rr)
        half_contrasts.append(matched_contrast(sub))

    # out-of-sample: one global strain split, fit on train, score on test
    train, test = split_strains(len(panel.strains), seed)
    halves = pair_halves(panel, rows, train, test)
    e_test = np.array([h["e_test"] for h in halves])
    prediction = class_loo_prediction(halves, labels)
    shuffled = shuffled_labels(labels, seed + 1)
    pair_scores = {
        "independence": score(np.zeros_like(e_test), e_test),
        "class": score(prediction, e_test),
        "shuffled": score(class_loo_prediction(halves, shuffled), e_test),
    }
    triples = triple_rows(panel, train, test)
    means = class_means(halves, labels)
    means_shuffled = class_means(halves, shuffled)
    s = np.array([class_sum(r["members"], labels, means) for r in triples])
    s_shuffled = np.array([class_sum(r["members"], shuffled, means_shuffled)
                           for r in triples])
    x_train = np.array([r["excess_train"] for r in triples])
    x_test = np.array([r["excess_test"] for r in triples])
    # diagnosis: the same model on pair-specific overlap instead of class means
    pair_e = {(h["a"], h["b"]): h["e_train"] for h in halves}
    s_pair = np.array([_finite_sum(pair_e.get((a, b)) for a, b in
                                  itertools.combinations(r["members"], 2))
                       for r in triples])
    ok = np.isfinite(s_pair)
    lam_pair = fit_scale(s_pair[ok], x_train[ok])
    pair_sum_score = score(lam_pair * s_pair, x_test)
    # hybrid: pair-specific overlap when measured, class mean only as fallback
    s_hybrid = hybrid_sums(s_pair, s)
    lam_hybrid = fit_scale(s_hybrid, x_train)
    hybrid_score = score(lam_hybrid * s_hybrid, x_test)
    lam = fit_scale(s, x_train)
    lam_shuffled = fit_scale(s_shuffled, x_train)
    train_corr = float(np.corrcoef(s, x_train)[0, 1])
    triple_scores = {
        "breadth": score(np.zeros_like(x_test), x_test),
        "class_scaled": score(lam * s, x_test),
        "inclusion_exclusion": score(-s, x_test),
        "shuffled": score(lam_shuffled * s_shuffled, x_test),
    }
    held = bnabs_out_scores(panel, rows, labels, seed + 2)
    external = (external_pair_scores(rows, load_panel(fit_panel_path))
                if fit_panel_path else None)
    oos_rows = [{**h, "class_pair": "|".join(sorted((labels[h["a"]], labels[h["b"]]))),
                 "pred_class": float(pr)}
                for h, pr in zip(halves, prediction)]

    _write_csv(f"{out_prefix}_pairs.csv", rows)
    _write_csv(f"{out_prefix}_oos_pairs.csv", oos_rows)
    _write_csv(f"{out_prefix}_classes.csv", class_table(rows))
    summary = [
        {"metric": "n_bnabs", "value": len(labels)},
        {"metric": "n_pairs", "value": len(rows)},
        {"metric": "n_same_class_pairs", "value": int(len(same))},
        {"metric": "mean_excess_same", "value": float(same.mean())},
        {"metric": "mean_excess_diff", "value": float(diff.mean())},
        {"metric": "matched_contrast", "value": observed},
        {"metric": "permutation_p", "value": float(p_value)},
        {"metric": "null_mean", "value": float(null.mean())},
        {"metric": "null_sd", "value": float(null.std())},
        {"metric": "null_min", "value": float(null.min())},
        {"metric": "null_max", "value": float(null.max())},
        {"metric": "jackknife_se", "value": jack_se},
        {"metric": "ci95_lo", "value": observed - 1.96 * jack_se},
        {"metric": "ci95_hi", "value": observed + 1.96 * jack_se},
        {"metric": "split_half_pair_spearman", "value": half["pair_spearman"]},
        {"metric": "split_half_class_spearman", "value": half["class_spearman"]},
        {"metric": "split_half_classes", "value": half["n_classes"]},
        {"metric": "largest_shared_strain_set_pairs", "value": len(largest)},
        {"metric": "largest_shared_strain_set_contrast", "value": matched_contrast(largest)},
        {"metric": "largest_set_half1_contrast", "value": half_contrasts[0]},
        {"metric": "largest_set_half2_contrast", "value": half_contrasts[1]},
    ]
    for t, value in by_thresh.items():
        summary.append({"metric": f"matched_contrast_at_ic50_{t:g}", "value": value})
    for c, value in loo.items():
        summary.append({"metric": f"matched_contrast_without_{c.replace(' ', '_')}",
                        "value": value})
    for name, sc in pair_scores.items():
        summary.extend({"metric": f"oos_pair_{name}_{m}", "value": sc[m]}
                       for m in ("mae", "rmse", "spearman"))
    summary.extend([
        {"metric": "oos_triple_n", "value": triple_scores["breadth"]["n"]},
        {"metric": "oos_triple_lambda", "value": lam},
        {"metric": "oos_triple_train_corr", "value": train_corr},
    ])
    for name, sc in triple_scores.items():
        summary.extend({"metric": f"oos_triple_{name}_{m}", "value": sc[m]}
                       for m in ("mae", "rmse"))
    summary.extend([
        {"metric": "oos_triple_pair_sum_mae", "value": pair_sum_score["mae"]},
        {"metric": "oos_triple_pair_sum_rmse", "value": pair_sum_score["rmse"]},
        {"metric": "oos_triple_hybrid_mae", "value": hybrid_score["mae"]},
        {"metric": "heldout_triple_fallback_pairs_mean",
         "value": held["triple"]["fallback_pairs_mean"]},
    ])
    summary.extend([
        {"metric": "heldout_bnabs_train", "value": held["n_train"]},
        {"metric": "heldout_bnabs_test", "value": held["n_test"]},
        {"metric": "heldout_triples_train", "value": held["n_train_triples"]},
        {"metric": "heldout_triples_test", "value": held["triple"]["n"]},
        {"metric": "heldout_triple_lambda", "value": held["triple"]["lambda"]},
    ])
    for name in ("breadth", "class", "shuffled"):
        summary.extend([
            {"metric": f"heldout_pair_{name}_mae", "value": held["pair"][name]["mae"]},
            {"metric": f"heldout_pair_{name}_rmse", "value": held["pair"][name]["rmse"]},
            {"metric": f"heldout_pair_{name}_spearman",
             "value": held["pair"][name]["spearman"]},
            {"metric": f"heldout_triple_{name}_mae", "value": held["triple"][name]["mae"]},
        ])
    if external:
        summary.extend([
            {"metric": "external_pair_n", "value": external["n"]},
            {"metric": "external_fit_bnabs", "value": external["n_fit_bnabs"]},
        ])
        summary.extend(
            {"metric": f"external_pair_{name}_{m}", "value": external[name][m]}
            for name in ("breadth", "class") for m in ("mae", "rmse", "spearman"))
    _write_csv(f"{out_prefix}_summary.csv", summary)

    print(f"{len(labels)} bnAbs, {len(rows)} pairs ({len(same)} same-class)")
    print(f"matched same-minus-different contrast {observed:+.4f} "
          f"(jackknife SE {jack_se:.4f}, 95% CI "
          f"[{observed - 1.96 * jack_se:+.4f}, {observed + 1.96 * jack_se:+.4f}])")
    print(f"permutation null {null.mean():+.4f} +/- {null.std():.4f}, "
          f"p = {p_value:.4f} ({permutations} permutations)")
    print(f"split-half Spearman: pairs {half['pair_spearman']:.3f}, "
          f"class pairs {half['class_spearman']:.3f} ({half['n_classes']} groups)")
    print(f"largest shared strain set: {len(largest)} pairs, "
          f"contrast {matched_contrast(largest):+.4f}; "
          f"disjoint halves {half_contrasts[0]:+.4f} / {half_contrasts[1]:+.4f}")
    print(f"threshold sensitivity (IC50 1/10/50): "
          + " / ".join(f"{v:+.4f}" for v in by_thresh.values()))
    print(f"out-of-sample strain split: pair excess MAE "
          f"{pair_scores['independence']['mae']:.4f} (breadth) -> "
          f"{pair_scores['class']['mae']:.4f} (class), shuffled "
          f"{pair_scores['shuffled']['mae']:.4f}; class Spearman "
          f"{pair_scores['class']['spearman']:.3f}")
    print(f"triples: lambda {lam:.3f} (train corr {train_corr:.3f}); excess MAE "
          f"{triple_scores['breadth']['mae']:.4f} (breadth) -> "
          f"{triple_scores['class_scaled']['mae']:.4f} (class), "
          f"inclusion-exclusion {triple_scores['inclusion_exclusion']['mae']:.4f}, "
          f"shuffled {triple_scores['shuffled']['mae']:.4f}")
    print(f"triple diagnosis: pair-specific sum MAE {pair_sum_score['mae']:.4f} "
          f"vs class sum {triple_scores['class_scaled']['mae']:.4f}; hybrid "
          f"(pair, class fallback) {hybrid_score['mae']:.4f}")
    print(f"held-out bnAbs ({held['n_train']}/{held['n_test']}): pair MAE "
          f"{held['pair']['breadth']['mae']:.4f} -> {held['pair']['class']['mae']:.4f}, "
          f"shuffled {held['pair']['shuffled']['mae']:.4f}, rho "
          f"{held['pair']['class']['spearman']:.3f}; triples lambda "
          f"{held['triple']['lambda']:.3f}, MAE {held['triple']['breadth']['mae']:.4f} -> "
          f"{held['triple']['class']['mae']:.4f}, shuffled "
          f"{held['triple']['shuffled']['mae']:.4f}, hybrid fallback pairs "
          f"{held['triple']['fallback_pairs_mean']:.1f}/3")
    if external:
        print(f"external fit ({external['n_fit_bnabs']} bnAbs on the fit panel): "
              f"{external['n']} unseen pairs, MAE "
              f"{external['breadth']['mae']:.4f} -> {external['class']['mae']:.4f}, "
              f"RMSE {external['breadth']['rmse']:.4f} -> "
              f"{external['class']['rmse']:.4f}, rho "
              f"{external['class']['spearman']:.3f}")
    print(f"{'class pair':32s} {'n':>5s} {'mean e':>8s} {'frac<0':>7s}")
    for r in class_table(rows):
        print(f"{r['class_a'] + ' + ' + r['class_b']:32s} {r['n_pairs']:5d} "
              f"{r['mean_excess']:+8.4f} {r['frac_redundant']:7.2f}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--panel", default=PANEL_PATH, help="panel_matrix.csv to analyse")
    ap.add_argument("--out-prefix", default="bnab_real",
                    help="prefix for outputs/bnab_real_*.csv")
    ap.add_argument("--fit-panel", default=None,
                    help="panel whose class means score this panel's unseen pairs")
    ap.add_argument("--class-table", default=None,
                    help="VALANCE-style TSV with Antibody and epitope columns")
    args = ap.parse_args()
    run(permutations=args.permutations, seed=args.seed, panel_path=args.panel,
        out_prefix=args.out_prefix, fit_panel_path=args.fit_panel,
        class_tsv=args.class_table)


if __name__ == "__main__":
    main()
