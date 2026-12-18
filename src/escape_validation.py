"""Track 1d - Validate the vulnerability map against FUNCTIONAL epitope data.

All crystal contacts were the wrong ground truth (Track 1c was negative).
Here the positive set is functional: positions where sequence variation is
statistically associated with loss of neutralization.

Two sources, from the bNAb-ReP repository (RedaRawi et al., github.com/RedaRawi/bNAb-ReP):
  1. EXPERIMENTAL (strong): for the two bnAbs with published IC50 labels
     (VRC01, VRC34.01), we parse the aligned Env sequences + binary
     neutralisation labels, run a per-column Fisher exact test of
     residue-vs-resistance, correct with Benjamini-Hochberg, and call
     significant columns escape positions. The min p over the residue variants
     of a column is itself a selection, so the same tests are also corrected
     over the whole residue-level family (`*_global`) and a column is called
     when any variant survives. The strains are not independent: headers carry
     the HIV-1 subtype, so the same columns are also tested with a
     Cochran-Mantel-Haenszel statistic stratified by subtype, which removes
     columns whose association is only clade discrimination. Columns are
     mapped to HxB2 through the repository's alignment->HXB2 table.
  2. MODEL-DERIVED (secondary, all 33 bnAbs): the repository's per-bnAb feature
     importance table gives HxB2 positions ranked by their contribution to a
     trained resistance classifier. Top-N positions are treated as functional
     sites. This is a proxy, not raw data, and is labelled as such.

For each positive set we ask: does our conserved+exposed score rank these
positions above the rest? (AUC on the fair universe of positions with both
exposure and conservation.) The VRC01 sets are also scored against VRC01's own
3NGB Fab contacts, with a hypergeometric null and an exposure-matched
permutation null.

Usage:
    python -m src.main escape_validation --top-n 20
Outputs:
    outputs/escape_validation.csv, outputs/escape_structure.csv,
    outputs/escape_report.md, outputs/escape_auc_distribution.png
"""
from __future__ import annotations

import os
import re
from collections import Counter

import numpy as np
import pandas as pd

from .lib import env, io, paths, plotting, stats

REPO_URL = "https://github.com/RedaRawi/bNAb-ReP"
REPO_DIR = os.path.join(paths.DATA, "bNAb-ReP")

EXPERIMENTAL = ["VRC01", "VRC34.01"]

ALPHA = 0.01        # BH family-wise level for a column to count as escape
MIN_VARIANT = 8     # a residue must occur at least this often (and this rarely)
MIN_MARGIN = 3     # minimum margin in the pooled 2x2 table
MIN_EFFECT = 0.25  # signed risk difference (variant marks resistance) to count
RESISTANT_LABEL = 0  # bNAb-ReP IC50_50 labels: 1 = sensitive, 0 = resistant


def ensure_repo() -> str:
    return io.ensure_git_repo(REPO_URL, REPO_DIR)


def resistant_mask(labels: np.ndarray) -> np.ndarray:
    """True where the strain resists neutralization (bNAb-ReP label 0).

    The IC50_50 label files encode 1 = neutralized (IC50 <= 50 ug/ml) and
    0 = resistant. Checked against CATNAP VRC01 IC50s: 589/591 strains agree
    when 1 is read as sensitive, 2/591 when 1 is read as resistant.
    """
    return np.asarray(labels) == RESISTANT_LABEL


def subtype_of(header: str) -> str:
    """HIV-1 subtype from the bNAb-ReP/LANL header: 'C.IN...' -> 'C'."""
    return header.split(".")[0]


def load_labelled(bnab: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(alignment matrix, subtypes, bNAb-ReP labels) for a labelled bnAb panel."""
    from Bio import SeqIO

    aln_path = os.path.join(REPO_DIR, "training", "example",
                            f"{bnab}_IC50_50_alignment.fasta")
    lab_path = os.path.join(REPO_DIR, "training", "example",
                            f"{bnab}_IC50_50_neutralization.txt")
    records = list(SeqIO.parse(aln_path, "fasta"))
    subtypes = np.array([subtype_of(r.id) for r in records])
    A = np.array([list(str(r.seq)) for r in records])  # (n, L)
    labels = np.array([int(x) for x in open(lab_path).read().split()])
    assert len(A) == len(labels), (len(A), len(labels))
    return A, subtypes, labels


def permute_within(labels: np.ndarray, groups: np.ndarray, rng) -> np.ndarray:
    """Shuffle labels among members of each group (the phylogenetic null)."""
    out = np.asarray(labels).copy()
    for g in np.unique(groups):
        idx = np.where(groups == g)[0]
        out[idx] = labels[rng.permutation(idx)]
    return out


def parse_hxb2(no: str) -> int | None:
    m = re.match(r"(\d+)", str(no))
    return int(m.group(1)) if m else None


def load_feature_importance(bnab: str) -> pd.DataFrame:
    path = os.path.join(REPO_DIR, "feature_importance", f"{bnab}_finalFeatureImportance.csv")
    df = pd.read_csv(path)
    df["hxb2_pos"] = df["HXB2no"].map(parse_hxb2)
    df["aln_idx"] = df["aln"].astype(str).str.split("_").str[0].astype(int)
    return df.dropna(subset=["hxb2_pos"])


def variant_tests(col: np.ndarray, resistant: np.ndarray,
                  codes: np.ndarray, groups: int) -> list[tuple[float, float, float, int]]:
    """Per testable residue variant: (pooled p, CMH p, risk difference, sign).

    ``resistant`` marks strains that resist neutralization (bNAb-ReP label 0).
    The risk difference is signed: > 0 means the variant marks resistance. The
    CMH sign has the same meaning (cases = resistant).
    """
    from scipy.stats import fisher_exact

    n = len(col)
    if resistant.sum() in (0, n):
        return []  # no contrast: every strain has the same label
    out = []
    vals, counts = np.unique(col, return_counts=True)
    for v, cnt in zip(vals, counts):
        if v == "-" or cnt < MIN_VARIANT or cnt > n - MIN_VARIANT:
            continue
        present = col == v
        k = int(present.sum())
        a = int((present & resistant).sum())
        b, cc = k - a, int(resistant.sum()) - a
        d = n - k - cc
        if min(k, n - k) < MIN_MARGIN:
            continue
        p = fisher_exact([[a, b], [cc, d]])[1]
        rd = a / k - cc / (n - k)
        ak = np.bincount(codes[present & resistant], minlength=groups)
        bk = np.bincount(codes[present & ~resistant], minlength=groups)
        ck = np.bincount(codes[~present & resistant], minlength=groups)
        dk = np.bincount(codes[~present & ~resistant], minlength=groups)
        _, p_mh, sign = stats.cmh_test(ak, bk, ck, dk)
        out.append((p, p_mh, rd, int(sign)))
    return out


def significant_columns(A: np.ndarray, resistant: np.ndarray, subtypes: np.ndarray,
                        alpha: float = ALPHA) -> dict[str, np.ndarray]:
    """Per-column significance masks for the four Track 1d methods.

    A is (n_strains, n_columns) of alignment characters, ``resistant`` marks
    strains that resist neutralization, ``subtypes`` gives each strain's HIV-1
    subtype. The four methods are described in ``experimental_escape``.
    """
    n, L = A.shape
    codes = np.unique(subtypes, return_inverse=True)[1]
    groups = int(codes.max()) + 1
    p_pool = np.ones(L)
    p_cmh = np.ones(L)
    effect = np.zeros(L)
    # every testable residue variant is one test in the global family
    var_col, var_p_pool, var_p_cmh, var_eff = [], [], [], []
    var_sign: list[int] = []

    for c in range(L):
        for p, p_mh, rd, sign in variant_tests(A[:, c], resistant, codes, groups):
            # pooled: keep the strongest resistance-directed variant
            if p < p_pool[c] and rd > 0:
                p_pool[c] = p
                effect[c] = rd
            # CMH: only the resistance direction counts as escape
            if sign > 0:
                p_cmh[c] = min(p_cmh[c], p_mh)
            var_col.append(c)
            var_p_pool.append(p)
            var_p_cmh.append(p_mh)
            var_eff.append(rd)
            var_sign.append(sign)

    var_col = np.array(var_col, dtype=int)
    q_pool = stats.bh_qvalues(p_pool)
    q_cmh = stats.bh_qvalues(p_cmh)
    # global family: BH over all residue variants, then project onto columns
    q_var_pool = stats.bh_qvalues(np.array(var_p_pool))
    q_var_cmh = stats.bh_qvalues(np.array(var_p_cmh))
    var_eff = np.array(var_eff)
    var_sign = np.array(var_sign)
    hit_global_pool = np.zeros(L, bool)
    hit_global_cmh = np.zeros(L, bool)
    hit_global_pool[var_col[(q_var_pool < alpha) & (var_eff >= MIN_EFFECT)]] = True
    hit_global_cmh[var_col[(q_var_cmh < alpha) & (var_sign > 0)]] = True
    return {
        "pooled_fisher": (q_pool < alpha) & (effect >= MIN_EFFECT),
        "pooled_fisher_global": hit_global_pool,
        "cmh_subtype": q_cmh < alpha,
        "cmh_subtype_global": hit_global_cmh,
    }


def permutation_control(bnab: str, n_perm: int = 100, seed: int = 0) -> list[dict]:
    """Within-subtype label permutation for the corrected Track 1d procedure.

    The null keeps every alignment column and each subtype's label composition
    and only randomises the strain-to-label pairing - the phylogenetic null of
    HYPOTHESES row 36. Returns one row per method: observed count, null
    mean/sd/max and an empirical p-value.
    """
    A, subtypes, labels = load_labelled(bnab)
    resistant = resistant_mask(labels)
    observed = significant_columns(A, resistant, subtypes)
    counts = {m: [] for m in observed}

    rng = np.random.default_rng(seed)
    for _ in range(n_perm):
        perm = permute_within(resistant, subtypes, rng)
        res = significant_columns(A, perm, subtypes)
        for m in observed:
            counts[m].append(int(res[m].sum()))

    rows = []
    for m, mask in observed.items():
        null = np.array(counts[m])
        obs = int(mask.sum())
        rows.append({"bnab": bnab, "method": m, "observed": obs,
                     "null_mean": float(null.mean()),
                     "null_sd": float(null.std(ddof=1)),
                     "null_max": int(null.max()),
                     "p_perm": (1 + int((null >= obs).sum())) / (1 + n_perm)})
    return rows


def experimental_escape(bnab: str, alpha: float = ALPHA) -> dict[str, tuple[set[int], int]]:
    """Escape positions (HxB2) per method from the labelled alignment.

    Returns {method: (positions, n_columns)}. Four methods:
      - pooled_fisher / cmh_subtype: the min p over residue variants of a
        column, then BH across columns. Kept for comparison, but the min is a
        selection step that BH across columns does not account for.
      - *_global: the same tests, corrected over the whole residue-level
        family (every variant x column test), and a column is called when any
        of its variants survives. This is the selection-aware family.
    Pooled Fisher treats strains as independent; CMH conditions each column
    on subtype and keeps only associations that survive within clades. A
    variant counts only when it is enriched in resistant strains (bNAb-ReP
    label 0; 1 is sensitivity), so a sensitivity-associated variant is not
    called escape.
    """
    A, subtypes, labels = load_labelled(bnab)

    # bNAb-ReP labels: 1 = neutralization SENSITIVE (its README: higher
    # classifier output = sensitivity), 0 = resistant. Escape variants are the
    # ones enriched in RESISTANT strains, so direction matters: an association
    # with sensitivity is a protection signal, not escape.
    resistant = resistant_mask(labels)
    significant = significant_columns(A, resistant, subtypes, alpha)

    fi = load_feature_importance(bnab)
    col2hxb2 = dict(zip(fi["aln_idx"] - 1, fi["hxb2_pos"].astype(int)))
    out = {}
    for method, cols in significant.items():
        idx = np.where(cols)[0]
        out[method] = ({col2hxb2[c] for c in idx if c in col2hxb2}, len(idx))
    return out


def evaluate(uni: pd.DataFrame, positives: set[int], signal: str) -> float:
    labels = uni["hxb2_pos"].isin(positives).to_numpy().astype(int)
    return stats.rank_auc(uni[signal].to_numpy(), labels)


def matched_hits(cand: dict[int, np.ndarray], contacts: set[int],
                 n_perm: int, rng) -> np.ndarray:
    """Contact count of n_perm exposure-matched control sets.

    One control is drawn per positive position and every draw is counted, so
    two positives that draw the same control contribute two hits (a set of
    controls would count one and bias the null low).
    """
    hits = np.empty(n_perm, dtype=int)
    for i in range(n_perm):
        hits[i] = sum(int(rng.choice(cand[q])) in contacts for q in cand)
    return hits


def contact_enrichment(uni: pd.DataFrame, pos: set[int], contacts: set[int],
                       n_perm: int = 10000, seed: int = 0) -> dict:
    """3NGB-contact overlap of one positive set, with two nulls.

    - hypergeometric: random HxB2 positions of the same size.
    - exposure-matched permutation: each positive is replaced by a universe
      position within +/- 0.05 rel_sasa, so an overlap explained by exposure
      alone is not credited to the positive set.
    """
    from scipy.stats import hypergeom

    fair = set(uni["hxb2_pos"].astype(int))
    # structure contacts are 0-based indices into HxB2; hxb2_pos is 1-based
    C = {c + 1 for c in contacts} & fair
    S = pos & fair
    k = len(S & C)
    M = len(fair)
    expected = len(S) * len(C) / M
    p_hyper = float(hypergeom.sf(k - 1, M, len(C), len(S))) if S else float("nan")

    # candidate controls per positive position, precomputed once
    sasa = uni["rel_sasa"].to_numpy()
    positions = uni["hxb2_pos"].to_numpy()
    cand = {q: positions[np.abs(sasa - sasa[positions == q][0]) <= 0.05]
            for q in S}
    hits = matched_hits(cand, C, n_perm, np.random.default_rng(seed))
    p_perm = (1 + int((hits >= k).sum())) / (1 + n_perm)
    return {"n_fair": len(S), "n_contacts_fair": len(C), "hits": k,
            "expected": expected, "fold": k / expected if expected else float("nan"),
            "p_hyper": p_hyper, "p_matched": p_perm,
            "matched_mean": float(hits.mean()), "matched_sd": float(hits.std())}


def structural_check(uni: pd.DataFrame, pos_sets: dict, n_perm: int = 10000) -> list[dict]:
    """Score each VRC01 positive set against VRC01's own 3NGB Fab contacts."""
    from .lib import structure

    _, ref = env.load_or_fetch_hxb2()
    pdb_dir = os.path.join(paths.DATA, "complexes")
    paths.ensure_dir(pdb_dir)
    path = structure.fetch_pdb("3NGB", pdb_dir)
    if path is None:
        return []
    _, contacts, partners = structure.contacts_for_structure(path, ref)
    rows = []
    for method in ("pooled_fisher", "pooled_fisher_global",
                   "cmh_subtype", "cmh_subtype_global"):
        pos = pos_sets.get(("VRC01", method), set())
        row = {"bnab": "VRC01", "method": method, "n_partner_chains": len(partners),
               **contact_enrichment(uni, pos, contacts, n_perm=n_perm)}
        rows.append(row)
        print(f"  3NGB {method:20s} {row['hits']:2d}/{row['n_fair']:2d} "
              f"expected {row['expected']:4.2f} fold {row['fold']:4.2f} "
              f"p_hyper {row['p_hyper']:.1e} p_matched {row['p_matched']:.1e}")
    return rows


def _experimental_rows(uni: pd.DataFrame, signals: list[str]) -> tuple[list[dict], dict]:
    """AUC rows for both escape-calling methods on the two labelled bnAbs.

    Returns the rows plus the positive sets keyed by (bnab, method).
    """
    rows, pos_sets = [], {}
    print("\nExperimental escape (pooled Fisher vs CMH within subtype):")
    for bnab in EXPERIMENTAL:
        for method, (pos, n_sig) in experimental_escape(bnab).items():
            pos_sets[(bnab, method)] = pos
            aucs = {s: evaluate(uni, pos, s) for s in signals}
            rows.append({"source": "experimental", "bnab": bnab, "method": method,
                         "n_pos": len(pos), "n_sig_cols": n_sig,
                         **{f"auc_{s}": aucs[s] for s in signals}})
            print(f"  {bnab:8s} {method:13s} {len(pos):3d} HxB2 positions ({n_sig} sig columns) "
                  f"| AUC score={aucs['score']:.3f} robust={aucs['cluster_robustness']:.3f} "
                  f"sasa={aucs['rel_sasa']:.3f} ident={aucs['frac_identical']:.3f}")
    return rows, pos_sets


def _write_report(rows: list[dict], signals: list[str], proxy_aucs: dict,
                  pos_sets: dict, struct_rows: list[dict], n_fair: int) -> None:
    """Markdown report: experimental sets per method, proxy means, 3NGB table."""
    lines = ["# Functional-epitope validation of the vulnerability map", "",
             f"Fair universe: {n_fair} HxB2 positions with exposure + conservation.", "",
             "## Experimental escape positions (two labelled bnAbs)", ""]
    for r in rows:
        if r["source"] != "experimental":
            continue
        lines.append(f"### {r['bnab']} - {r['method']} ({r['n_pos']} positions, "
                     f"{r['n_sig_cols']} significant alignment columns)")
        for s in signals:
            lines.append(f"- AUC {s}: {r['auc_'+s]:.3f}")
        regions = Counter(env.region_of(int(p))
                          for p in pos_sets[(r["bnab"], r["method"])])
        lines.append("- top regions: "
                     + ", ".join(f"{k} {v}" for k, v in regions.most_common(5)))
        lines.append("")
    lines += ["## Feature-importance proxy (33 bnAbs, top-N functional sites)", ""]
    for s in signals:
        arr = np.array(proxy_aucs[s])
        lines.append(f"- {s}: mean AUC {np.nanmean(arr):.3f} "
                     f"(median {np.nanmedian(arr):.3f}, sd {np.nanstd(arr):.3f})")
    if struct_rows:
        lines += ["", "## 3NGB Fab-contact overlap (VRC01)", "",
                  "| method | hits/fair | expected | fold | hypergeometric p | exposure-matched p |",
                  "|---|---|---|---|---|---|"]
        for r in struct_rows:
            lines.append(f"| {r['method']} | {r['hits']}/{r['n_fair']} | "
                         f"{r['expected']:.2f} | {r['fold']:.2f} | "
                         f"{r['p_hyper']:.1e} | {r['p_matched']:.1e} |")
    lines += ["", "AUC 0.5 = no better than chance. The proxy is model-derived, "
              "not raw experimental data.", ""]
    with open(os.path.join(paths.OUT, "escape_report.md"), "w") as fh:
        fh.write("\n".join(lines))


def run(top_n: int = 20, permutations: int = 0) -> None:
    paths.ensure_dir(paths.OUT)
    ensure_repo()

    uni = env.load_fair_universe()
    print(f"Fair universe: {len(uni)} HxB2 positions")

    signals = ["frac_identical", "cluster_robustness", "rel_sasa", "score"]
    rows = []

    # ---- 1. experimental escape (2 bnAbs) ----
    rows, pos_sets = _experimental_rows(uni, signals)

    # ---- 1b. structural cross-check: do the VRC01 sets hit its own 3NGB Fab? ----
    print("\n3NGB Fab-contact overlap (VRC01):")
    struct_rows = structural_check(uni, pos_sets)
    if struct_rows:
        pd.DataFrame(struct_rows).to_csv(
            os.path.join(paths.OUT, "escape_structure.csv"), index=False)

    # ---- 1c. within-subtype permutation control (optional: --permutations) ----
    if permutations:
        print(f"\nWithin-subtype label permutation ({permutations} permutations):")
        perm_rows = []
        for bnab in EXPERIMENTAL:
            for r in permutation_control(bnab, permutations):
                perm_rows.append(r)
                print(f"  {r['bnab']:8s} {r['method']:20s} observed {r['observed']:3d} "
                      f"| null {r['null_mean']:.1f} +/- {r['null_sd']:.1f} "
                      f"(max {r['null_max']}) p {r['p_perm']:.3f}")
        pd.DataFrame(perm_rows).to_csv(
            os.path.join(paths.OUT, "escape_permutation.csv"), index=False)

    # ---- 2. feature-importance proxy (33 bnAbs) ----
    print(f"\nFeature-importance proxy (top {top_n} positions per bnAb):")
    fi_files = sorted(f[:-len("_finalFeatureImportance.csv")]
                      for f in os.listdir(os.path.join(REPO_DIR, "feature_importance"))
                      if f.endswith("_finalFeatureImportance.csv"))
    proxy_aucs = {s: [] for s in signals}
    for bnab in fi_files:
        fi = load_feature_importance(bnab)
        top = (fi.drop_duplicates("hxb2_pos")
                 .nlargest(top_n, "importance")["hxb2_pos"].astype(int))
        pos = set(top)
        aucs = {s: evaluate(uni, pos, s) for s in signals}
        for s in signals:
            proxy_aucs[s].append(aucs[s])
        rows.append({"source": "feature_importance_proxy", "bnab": bnab,
                     "method": "top_n_proxy",
                     "n_pos": len(pos), "n_sig_cols": len(fi),
                     **{f"auc_{s}": aucs[s] for s in signals}})
    for s in signals:
        arr = np.array(proxy_aucs[s])
        print(f"  {s:18s} mean AUC={np.nanmean(arr):.3f} median={np.nanmedian(arr):.3f} "
              f"sd={np.nanstd(arr):.3f} (n={len(arr)})")

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(paths.OUT, "escape_validation.csv"), index=False)

    # ---- report ----
    _write_report(rows, signals, proxy_aucs, pos_sets, struct_rows, len(uni))

    # ---- plot ----
    plt = plotting.pyplot()

    fig, ax = plt.subplots(figsize=(8, 4.5))
    arr = np.array(proxy_aucs["score"])
    ax.hist(arr, bins=14, color="#1f4e79", alpha=0.8)
    ax.axvline(0.5, c="k", ls="--", lw=1, label="chance")
    ax.axvline(np.nanmean(arr), c="crimson", lw=1.5,
               label=f"mean {np.nanmean(arr):.3f}")
    ax.set_xlabel("AUC of vulnerability score for top-N functional sites")
    ax.set_ylabel("number of bnAbs")
    ax.set_title("Does conservation predict functional epitopes? (33 bnAbs)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(paths.OUT, "escape_auc_distribution.png"), dpi=140)
    plt.close(fig)
    print("\nWrote outputs/escape_validation.csv, escape_report.md, escape_auc_distribution.png")
