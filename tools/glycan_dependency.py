#!/usr/bin/env python3
"""Track 3e - are the class-specific subtype coverage gaps glycan-anchor gaps?

Question: Track 3d finds V3-glycan bnAbs lose ~0.48 hit rate on 01_AE while
V2-apex bnAbs gain ~0.37, robust to strain difficulty and replicated across
CATNAP releases. Are the gaps explained by the N-glycans those classes depend
on? N332 anchors most V3-glycan bnAbs and N160 anchors V2-apex bnAbs; a
subtype whose strains lack the sequon cannot present the epitope.

Model: the CATNAP Env alignment is mapped to HXB2 positions through its HXB2
row and a sequon (N-X-S/T, X != P, all three residues known) is read at the
anchor positions. Three tests: (1) anchor prevalence per subtype; (2) within
each bnAb, hit rate on anchor-positive minus anchor-negative strains, with a
strain-label permutation null; (3) attenuation of the 01_AE-vs-B gap when
strains are stratified by anchor status (Mantel-Haenszel), and across bnAbs
whether a bnAb's anchor dependence predicts its own 01_AE deficit (Spearman,
permutation p). N301 is the control anchor: it is common in 01_AE, so its
dependence should not predict the same loss.

Usage:
    python tools/glycan_dependency.py [--permutations 2000] [--seed 0]

Outputs:
    outputs/glycan_dependency.csv (per bnAb), outputs/glycan_summary.csv,
    outputs/glycan_prediction.csv (N332 model vs the panel, per cell)
"""
import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.bnab_coverage import THRESHOLD  # noqa: E402
from src.lib import io, paths, stats  # noqa: E402

import bnab_subtype_coverage as bsc  # noqa: E402
import strain_features as sf  # noqa: E402

SEQ_PATH = sf.SEQS
SITES = {"N332": 332, "N301": 301, "N160": 160}
CLASS_SITE = {"V3 glycan": "N332", "V2 apex": "N160"}
FAMILIES = ("B", "C", "01_AE", "A", "02_AG", "D", "G", "07_BC")
FOCUS = "01_AE"
MIN_ABS = bsc.MIN_ABS
N_PERM = 2000
SEED = 0


def column_map(hxb2_row: str) -> dict[int, int]:
    """Alignment column -> HXB2 gp160 position for a gapped HXB2 row."""
    out, k = {}, 0
    for col, aa in enumerate(hxb2_row, 1):
        if aa in "-.":
            continue
        k += 1
        out[col] = k
    return out


def profile(seq: str, col_to_gp: dict[int, int]) -> dict[int, str]:
    """HXB2 position -> residue, dropping gaps and unknown residues."""
    return {col_to_gp[col]: aa for col, aa in enumerate(seq, 1)
            if col in col_to_gp and aa not in "-.X"}


def has_sequon(prof: dict[int, str], n: int) -> bool:
    """True when position n starts a fully known N-X-S/T sequon with X != P."""
    x = prof.get(n + 1)
    return (prof.get(n) == "N" and x is not None and x != "P"
            and prof.get(n + 2) in ("S", "T"))


def status_matrix(profiles: dict, strains: list[str],
                  sites: list[int]) -> np.ndarray:
    """(n_strains, n_sites) boolean sequon presence at each HXB2 position."""
    if not strains:
        return np.zeros((0, len(sites)), dtype=bool)
    return np.array([[has_sequon(profiles.get(s, {}), n) for n in sites]
                     for s in strains], dtype=bool)


def dependence(hit_row, measured_row, status) -> float:
    """Hit rate on status+ minus status- strains (NaN unless both exist)."""
    pos, neg = measured_row & status, measured_row & ~status
    if pos.sum() == 0 or neg.sum() == 0:
        return float("nan")
    return float(hit_row[pos].mean() - hit_row[neg].mean())


def per_bnab_diff(hit, measured, bnabs: list[str], cols_f, cols_b,
                  min_abs: int = MIN_ABS) -> dict[str, float]:
    """bnAb -> (rate on cols_f - rate on cols_b), kept when both are measured."""
    out = {}
    for i, name in enumerate(bnabs):
        mf, mb = measured[i, cols_f], measured[i, cols_b]
        if mf.sum() < min_abs or mb.sum() < min_abs:
            continue
        out[name] = float(hit[i, cols_f][mf].mean() - hit[i, cols_b][mb].mean())
    return out


def corr_perm_p(x, y, n_perm: int = N_PERM, seed: int = SEED) -> tuple[float, float]:
    """(Spearman rho, two-sided permutation p)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    rho = stats.spearman(x, y)
    rng = np.random.default_rng(seed)
    hits = sum(abs(stats.spearman(x, rng.permutation(y))) >= abs(rho)
               for _ in range(n_perm))
    return float(rho), (1 + hits) / (1 + n_perm)


MIN_SIDE = 5      # measured B strains per N332 side to fit one bnAb
MIN_FAMILY = 20   # measured strains in a family before it is scored
N_BOOT = 2000


def bootstrap_ci(values, n_boot: int = N_BOOT, seed: int = SEED,
                 level: float = 0.95) -> tuple[float, float]:
    """Percentile CI of the mean, resampling with ONE seeded RNG stream.

    A fresh default_rng(seed) inside the loop would draw the same resample
    every time and return a zero-width interval (the regression test pins it).
    """
    values = np.asarray(values, float)
    rng = np.random.default_rng(seed)
    means = np.array([values[rng.integers(0, len(values), len(values))].mean()
                      for _ in range(n_boot)])
    tail = (1 - level) / 2
    lo, hi = np.quantile(means, [tail, 1 - tail])
    return float(lo), float(hi)


def anchor_rates(hit_row, measured_row, cols_b,
                 status) -> tuple[float, float] | None:
    """(hit rate on N332+ B, hit rate on N332- B), or None if a side is thin."""
    mb = measured_row[cols_b]
    pos, neg = mb & status[cols_b], mb & ~status[cols_b]
    if pos.sum() < MIN_SIDE or neg.sum() < MIN_SIDE:
        return None
    return float(hit_row[cols_b][pos].mean()), float(hit_row[cols_b][neg].mean())


def predict_coverage(rate_pos: float, rate_neg: float,
                     prevalence: float) -> float:
    """Anchor mixture: P(N332+) * rate+ + P(N332-) * rate-."""
    return prevalence * rate_pos + (1 - prevalence) * rate_neg


def prediction_rows(hit, measured, bnabs: list[str], idx, cols_by_family: dict,
                    status, prevalence: dict[str, float],
                    min_family: int = MIN_FAMILY) -> list[dict]:
    """Per bnAb x family: observed coverage vs the N332 prediction and B baseline.

    The model is fitted on subtype B only and predicts every other family
    through its N332 prevalence: an out-of-subtype test, not a refit.
    """
    rows = []
    for i in idx:
        rates = anchor_rates(hit[i], measured[i], cols_by_family[bsc.BASELINE],
                             status)
        if rates is None:
            continue
        mb = measured[i, cols_by_family[bsc.BASELINE]]
        baseline = float(hit[i, cols_by_family[bsc.BASELINE]][mb].mean())
        for fam, cols in cols_by_family.items():
            if fam == bsc.BASELINE:
                continue
            mf = measured[i, cols]
            if mf.sum() < min_family:
                continue
            rows.append({"bnab": bnabs[i], "family": fam,
                         "observed": float(hit[i, cols][mf].mean()),
                         "predicted": predict_coverage(*rates,
                                                       prevalence[fam]),
                         "baseline": baseline})
    return rows


def prediction_scores(rows: list[dict]) -> dict:
    """Agreement of the N332 model and the constant-B baseline with the panel."""
    if not rows:
        nan = float("nan")
        return {"n_cells": 0, "pearson": nan, "spearman": nan,
                "mae_model": nan, "mae_baseline": nan}
    obs = np.array([r["observed"] for r in rows])
    pred = np.array([r["predicted"] for r in rows])
    base = np.array([r["baseline"] for r in rows])
    return {"n_cells": len(rows),
            "pearson": float(np.corrcoef(pred, obs)[0, 1]),
            "spearman": stats.spearman(pred, obs),
            "mae_model": float(np.abs(pred - obs).mean()),
            "mae_baseline": float(np.abs(base - obs).mean())}


def residual_rows(hit, measured, idx, cols_f, cols_b, status,
                  min_abs: int = MIN_ABS) -> list[dict]:
    """01_AE-B paired difference restricted to N332+ and to N332- strains."""
    out = []
    for label, wanted in (("N332+", True), ("N332-", False)):
        cf = cols_f[status[cols_f] == wanted]
        cb = cols_b[status[cols_b] == wanted]
        s = bsc.summarize(bsc.paired_diff(hit, measured, idx, cf, cb, min_abs))
        out.append({"stratum": label, "n_abs": s["n_abs"], "mean": s["mean"],
                    "ci_low": s["ci_low"], "ci_high": s["ci_high"]})
    return out


def load_profiles(panel, seq_path: str = SEQ_PATH) -> dict[str, dict[int, str]]:
    """Panel strain -> HXB2-positioned residues, from the CATNAP Env alignment."""
    known = set(panel.strains) | {"HXB2"}
    recs = io.read_fasta(seq_path)
    hxb2_row = next((seq for rid, seq in recs if "HXB2" in rid), None)
    if hxb2_row is None:
        raise SystemExit(f"no HXB2 row in {seq_path}")
    col_to_gp = column_map(hxb2_row)
    profiles = {}
    for rid, seq in recs:
        strain = sf.match_strain(">" + rid, known)
        if strain in panel.strains:
            profiles[strain] = profile(seq, col_to_gp)
    return profiles


def anchor_prevalence(profiles: dict, strains: list[str],
                      subtypes: np.ndarray) -> list[dict]:
    """Per subtype family: strain count and sequon prevalence at each site."""
    status = status_matrix(profiles, strains, [SITES[s] for s in SITES])
    rows = []
    for fam in FAMILIES:
        cols = np.flatnonzero(subtypes == fam)
        if len(cols) == 0:
            continue
        row = {"family": fam, "n_strains": len(cols)}
        for k, site in enumerate(SITES):
            row[site] = float(status[cols, k].mean())
        rows.append(row)
    return rows


def class_rows(panel, subtypes, classes, anchor: dict[str, np.ndarray],
               n_perm: int, seed: int) -> list[dict]:
    """Per class: anchor dependence and its 01_AE contrast, raw vs stratified."""
    hit, measured = panel.ic50 < THRESHOLD, panel.measured()
    cols_f = np.flatnonzero(subtypes == FOCUS)
    cols_b = np.flatnonzero(subtypes == bsc.BASELINE)
    rows = []
    for cname, site in CLASS_SITE.items():
        idx = [i for i, b in enumerate(panel.bnabs) if classes[b] == cname]
        status = anchor[site]
        deps = [d for d in (dependence(hit[i], measured[i], status) for i in idx)
                if not np.isnan(d)]
        observed = float(np.mean(deps)) if deps else float("nan")
        labels = np.where(status, "yes", "no")
        p_dep = bsc.permutation_p(hit, measured, labels, idx, "yes", observed,
                                  n_perm, seed, baseline="no") if deps else float("nan")
        raw = bsc.paired_diff(hit, measured, idx, cols_f, cols_b)
        row = {"class": cname, "anchor": site,
               "anchor_dependence": observed,
               "anchor_dependence_p": p_dep,
               "n_abs_dependence": len(deps),
               "subtype_diff_raw": float(raw.mean()) if raw.size else float("nan"),
               "subtype_diff_stratified": bsc.mh_paired_diff(
                   hit, measured, idx, cols_f, cols_b, status.astype(int))}
        rows.append(row)
    return rows


def bnab_rows(panel, subtypes, classes, anchor: dict[str, np.ndarray],
              n_perm: int, seed: int) -> list[dict]:
    """Per bnAb: anchor dependence vs its own 01_AE deficit."""
    hit, measured = panel.ic50 < THRESHOLD, panel.measured()
    cols_f = np.flatnonzero(subtypes == FOCUS)
    cols_b = np.flatnonzero(subtypes == bsc.BASELINE)
    diffs = per_bnab_diff(hit, measured, panel.bnabs, cols_f, cols_b)
    rows = []
    for i, name in enumerate(panel.bnabs):
        cname = classes[name]
        site = CLASS_SITE.get(cname)
        if site is None:
            continue
        dep = dependence(hit[i], measured[i], anchor[site])
        if name not in diffs or np.isnan(dep):
            continue
        rows.append({"bnab": name, "class": cname, "anchor": site,
                     "anchor_dependence": dep,
                     "subtype_diff_01_AE": diffs[name]})
    return rows


def link_tests(rows: list[dict], n_perm: int, seed: int) -> list[dict]:
    """Anchor dependence vs 01_AE deficit, per class and pooled."""
    out = []
    groups = [(c, [r for r in rows if r["class"] == c])
              for c in CLASS_SITE] + [("pooled", rows)]
    for cname, subset in groups:
        if len(subset) < 5:
            continue
        rho, p = corr_perm_p([r["anchor_dependence"] for r in subset],
                             [r["subtype_diff_01_AE"] for r in subset],
                             n_perm, seed)
        out.append({"class": cname, "n_abs": len(subset), "spearman": rho,
                    "perm_p": p})
    return out


def write_csv(rows: list[dict], path: str) -> None:
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        for row in rows:
            writer.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v)
                             for k, v in row.items()})


def run(panel_path: str = bsc.PANEL, viruses_path: str = bsc.VIRUSES,
        seq_path: str = SEQ_PATH, n_perm: int = N_PERM, seed: int = SEED) -> None:
    paths.ensure_dir(paths.OUT)
    panel, subtypes, classes = bsc.load_inputs(panel_path, viruses_path)
    profiles = load_profiles(panel, seq_path)
    anchor = {site: status_matrix(profiles, panel.strains, [SITES[site]])[:, 0]
              for site in SITES}
    print(f"panel {len(panel.bnabs)} bnAbs x {len(panel.strains)} strains; "
          f"{len(profiles)} Env sequences mapped to HXB2")

    prev = anchor_prevalence(profiles, panel.strains, subtypes)
    print("\nsequon prevalence by subtype:")
    for row in prev:
        print(f"  {row['family']:6s} n={row['n_strains']:4d}  "
              + "  ".join(f"{s} {row[s]:.2f}" for s in SITES))

    cls = class_rows(panel, subtypes, classes, anchor, n_perm, seed)
    print("\nclass anchor dependence and the 01_AE contrast:")
    for r in cls:
        print(f"  {r['class']:18s} {r['anchor']} dependence "
              f"{r['anchor_dependence']:+.3f} (p {r['anchor_dependence_p']:.4f}, "
              f"n {r['n_abs_dependence']}) | 01_AE-B raw "
              f"{r['subtype_diff_raw']:+.3f} -> stratified "
              f"{r['subtype_diff_stratified']:+.3f}")

    per = bnab_rows(panel, subtypes, classes, anchor, n_perm, seed)
    links = link_tests(per, n_perm, seed)
    print("\nper-bnAb link (anchor dependence vs 01_AE deficit):")
    for r in links:
        print(f"  {r['class']:12s} n={r['n_abs']:3d} Spearman {r['spearman']:+.3f} "
              f"p {r['perm_p']:.4f}")

    hit, measured = panel.ic50 < THRESHOLD, panel.measured()
    cols_f = np.flatnonzero(subtypes == FOCUS)
    cols_b = np.flatnonzero(subtypes == bsc.BASELINE)
    cols_by_family = {fam: np.flatnonzero(subtypes == fam)
                      for fam in FAMILIES + (bsc.BASELINE,)}
    v3 = [i for i, b in enumerate(panel.bnabs) if classes[b] == "V3 glycan"]
    predicted = prediction_rows(hit, measured, panel.bnabs, v3, cols_by_family,
                                anchor["N332"],
                                {row["family"]: row["N332"] for row in prev})
    scores = prediction_scores(predicted)
    print("\nN332 model fitted on B, predicting the other subtypes:")
    print(f"  cells {scores['n_cells']}  Pearson {scores['pearson']:.3f}  "
          f"Spearman {scores['spearman']:.3f}  MAE model "
          f"{scores['mae_model']:.3f} vs constant-B baseline "
          f"{scores['mae_baseline']:.3f}")
    for r in residual_rows(hit, measured, v3, cols_f, cols_b, anchor["N332"]):
        print(f"  residual 01_AE-B among {r['stratum']} strains: "
              f"{r['mean']:+.3f} [{r['ci_low']:+.3f}, {r['ci_high']:+.3f}] "
              f"(n_abs {r['n_abs']})")
    if predicted:
        obs = np.array([r["observed"] for r in predicted])
        err_model = np.abs(np.array([r["predicted"] for r in predicted]) - obs)
        err_base = np.abs(np.array([r["baseline"] for r in predicted]) - obs)
        lo, hi = bootstrap_ci(err_base - err_model, seed=seed)
        print(f"  MAE reduction {err_base.mean() - err_model.mean():+.3f} "
              f"[{lo:+.3f}, {hi:+.3f}] (bootstrap over cells)")
        write_csv(predicted, os.path.join(paths.OUT, "glycan_prediction.csv"))

    write_csv(prev, os.path.join(paths.OUT, "glycan_summary.csv"))
    write_csv(per, os.path.join(paths.OUT, "glycan_dependency.csv"))
    print(f"\nwrote glycan_summary.csv, glycan_dependency.csv and "
          f"glycan_prediction.csv to {paths.OUT}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--panel", default=bsc.PANEL)
    ap.add_argument("--viruses", default=bsc.VIRUSES)
    ap.add_argument("--seqs", default=SEQ_PATH)
    ap.add_argument("--permutations", type=int, default=N_PERM)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    run(args.panel, args.viruses, args.seqs, args.permutations, args.seed)


if __name__ == "__main__":
    main()
