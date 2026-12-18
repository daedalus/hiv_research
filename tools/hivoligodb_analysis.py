#!/usr/bin/env python3
"""Cross-check HIVoligoDB against this project's conservation estimates.

Question: are HIVoligoDB's published conservation numbers internally
consistent, and do they agree with independent estimates at the same HXB2
coordinates?

Model: HIVoligoDB (Carneiro et al., Database 2017) scores curated HIV-1/HIV-2
primers and probes on multiple sequence alignments (170 HIV-1, 95 HIV-2
genomes) with PIS (% identical sites), 3'PIS (PIS over the last 5 nt at the
3' end) and PPI (% pairwise identity), plus their mean, the HIV score. It also
stores a 30 nt sliding-window PIS/PPI profile. Three checks:
1. Score = mean(PIS, 3'PIS, PPI), as the Readme documents.
2. Primer PIS vs the window PIS at the same reference coordinates.
3. Env oligos matched onto the HXB2 env CDS (NC_001802.1, 5771..8341, whose
   translation equals NP_057856.1 exactly) vs Track 1's per-position
   conservation of the cached Env protein set.

Caveat: the database stores alignment statistics, not the alignments, so the
window values cannot be recomputed from raw sequences; these checks validate
internal consistency and cross-dataset agreement, not the underlying MSA.

Usage:
    python tools/hivoligodb_analysis.py [--db data/hivoligodb/HIVoligoID.sqlite]
                                        [--permutations 10000]

Outputs:
    outputs/hivoligodb_quality.csv     table sizes, duplicate/non-IUPAC
                                       sequences, score-formula deviations
    outputs/hivoligodb_regions.csv     per genomic region target conservation
    outputs/hivoligodb_env_primers.csv Env oligos matched to HXB2 with Track 1
                                       conservation
"""
import argparse
import csv
import math
import os
import re
import sqlite3
import sys
import urllib.parse

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.lib import env, io, paths, stats  # noqa: E402

DB_NAME = "HIVoligoID.sqlite"
TABLES = (
    "HIVoligoDB_Articles",
    "HIVoligoDB_GenomeRegionMax",
    "HIVoligoDB_PrimersProbesHIV1",
    "HIVoligoDB_PrimersProbesHIV2",
    "HIVoligoDB_RefGenomes",
    "HIVoligoDB_SelectTargets2HIV1",
    "HIVoligoDB_SelectTargets2HIV2",
    "HIVoligoDB_SelectTargetsHIV1",
    "HIVoligoDB_SelectTargetsHIV2",
    "HIVoligoDB_SeqAlignments",
)
TARGET_TABLES = {"HIV-1": "HIVoligoDB_SelectTargetsHIV1",
                 "HIV-2": "HIVoligoDB_SelectTargetsHIV2"}
PRIMER_TABLES = ("HIVoligoDB_PrimersProbesHIV1", "HIVoligoDB_PrimersProbesHIV2")
WINDOW_TABLE = "HIVoligoDB_GenomeRegionMax"

PIS_COL = "Alig01 % of identical sites"
PIS3_COL = "Alig01 3' end % of identical sites"
PPI_COL = "Alig01 % Pairwise Identity"
SCORE_COL = "Score"
SPAN_COL = "Position in reference genome"
ALIGN_SPAN_COL = "Position in reference alignment"
SEQ_COL = "Sequence (5'-3')"
REGION_COL = "Genomic region"

# GenomeRegionMax positions are alignment columns, not reference positions:
# their range (1189-9910) exceeds the 9719 nt HXB2 reference and the primer
# joins correlate only in alignment coordinates (rho 0.909 vs 0.013).
ALIGNMENTS = {"HIV-1": "HIV1", "HIV-2": "HIV2"}
METRIC_PATTERNS = {
    "pis": r"^Alig\d+ % of identical sites$",
    "pis3": r"^Alig\d+ 3' end % of identical sites$",
    "ppi": r"^Alig\d+ % Pairwise Identity$",
}

# 1-based inclusive HXB2 env CDS on NC_001802.1 (GenBank CDS header); its
# translation is NP_057856.1, checked by env_cds().
ENV_CDS = (5771, 8341)
ENV_ACCESSION = "NP_057856.1"
MAX_MISMATCH_FRAC = 0.2
SEED = 0
BOOTSTRAP = 2000
LOCUS_GAP = 5  # oligos within this many codons are one locus, not independent

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
         "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
         "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A", "U": "A",
              "R": "Y", "Y": "R", "S": "S", "W": "W", "K": "M", "M": "K",
              "B": "V", "D": "H", "H": "D", "V": "B", "N": "N"}

_BASE_ORDER = "TCAG"
_AA_BY_CODON = ("FFLLSSSSYY**CC*W" "LLLLPPPPHHQQRRRR"
                "IIIMTTTTNNKKSSRR" "VVVVAAAADDEEGGGG")
CODON_TABLE = {a + b + c: _AA_BY_CODON[16 * i + 4 * j + k]
               for i, a in enumerate(_BASE_ORDER)
               for j, b in enumerate(_BASE_ORDER)
               for k, c in enumerate(_BASE_ORDER)}


# --- database access -------------------------------------------------------

def connect_ro(path):
    """Read-only connection: the published database is never modified."""
    uri = "file:%s?mode=ro" % urllib.parse.quote(os.path.abspath(path))
    return sqlite3.connect(uri, uri=True)


def read_rows(conn, table):
    """All rows of a table as dicts keyed by column name."""
    cursor = conn.execute('SELECT * FROM "%s"' % table)
    columns = [d[0] for d in cursor.description]
    return [dict(zip(columns, row)) for row in cursor.fetchall()]


# --- normalisation ---------------------------------------------------------

def metric_columns(columns):
    """PIS/3'PIS/PPI column names for whichever alignment prefix a table uses.

    HIV-1 tables score on Alig01 and HIV-2 tables on Alig02, so the names are
    resolved from the actual columns instead of being hard-coded.
    """
    return {key: next((c for c in columns if re.match(rx, c)), None)
            for key, rx in METRIC_PATTERNS.items()}


def as_float(value):
    """SQLite stores numeric columns as TEXT; empty cells become NaN."""
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return float("nan")


def parse_span(text):
    """'506-528' -> (506, 528); reversed or malformed spans -> None."""
    parts = [p for p in str(text or "").replace(" ", "").split("-") if p]
    if len(parts) != 2 or not all(p.isdigit() for p in parts):
        return None
    lo, hi = int(parts[0]), int(parts[1])
    return (lo, hi) if lo <= hi else None


def clean_sequence(text):
    """Upper-case IUPAC DNA: all whitespace stripped, U -> T."""
    return "".join(str(text or "").upper().split()).replace("U", "T")


# --- sequence matching -----------------------------------------------------

def _matches(pattern, base):
    if base.upper() == "N":
        return True
    return base.upper() in IUPAC.get(pattern.upper(), "")


def mismatches(pattern, target):
    """Incompatible positions between an IUPAC pattern and a target."""
    return sum(0 if _matches(p, t) else 1 for p, t in zip(pattern, target))


def revcomp(seq):
    """Reverse complement of an IUPAC sequence."""
    return "".join(COMPLEMENT.get(c, "N") for c in reversed(clean_sequence(seq)))


def translate(nt):
    """Standard-table translation; unknown codons become X."""
    nt = clean_sequence(nt)
    return "".join(CODON_TABLE.get(nt[i:i + 3], "X")
                   for i in range(0, len(nt) - 2, 3))


def verify_cds(cds, protein):
    """Check that a CDS translates to the expected protein; returns it."""
    translated = translate(cds)
    if translated[:len(protein)] != protein.upper():
        raise SystemExit("CDS does not translate to %s; coordinates changed?"
                         % protein[:8])
    return translated


def env_cds(hxb2_fasta, protein_fasta):
    """HXB2 env CDS from the genome FASTA, verified against the gp160 protein."""
    genome = io.read_fasta(hxb2_fasta)[0][1]
    cds = genome[ENV_CDS[0] - 1:ENV_CDS[1]]
    proteins = io.read_fasta(protein_fasta)
    gp160 = next(seq for rid, seq in proteins if ENV_ACCESSION in rid)
    verify_cds(cds, gp160)
    return cds


def find_binding(primer, cds, max_frac=MAX_MISMATCH_FRAC):
    """Best exact-length match of primer on either strand of cds, or None.

    Ties keep the earliest position on the forward strand, so the result is
    deterministic for degenerate primers that match everywhere.
    """
    primer, cds = clean_sequence(primer), clean_sequence(cds)
    if not primer or len(primer) > len(cds):
        return None
    best = None
    for strand, pattern in (("fwd", primer), ("rev", revcomp(primer))):
        for start in range(len(cds) - len(pattern) + 1):
            mm = mismatches(pattern, cds[start:start + len(pattern)])
            if best is None or mm < best["mismatches"]:
                best = {"start": start, "end": start + len(pattern),
                        "strand": strand, "mismatches": mm}
    if best is None or best["mismatches"] > max_frac * len(primer):
        return None
    return best


# --- scoring and joining ---------------------------------------------------

def span_mean(values, lo, hi):
    """Mean of values[lo-1:hi] (1-based, inclusive), NaN ignored; NaN if none."""
    window = np.asarray(values, dtype=float)[max(0, lo - 1):hi]
    window = window[~np.isnan(window)]
    return float(window.mean()) if window.size else float("nan")


def score_formula_errors(rows, columns):
    """|Score - mean(PIS, 3'PIS, PPI)| per row with all four fields present."""
    errors = []
    for row in rows:
        metrics = [as_float(row.get(c))
                   for c in (columns["pis"], columns["pis3"], columns["ppi"])]
        score = as_float(row.get(SCORE_COL))
        if any(math.isnan(m) for m in metrics) or math.isnan(score):
            continue
        errors.append(abs(score - float(np.mean(metrics))))
    return errors


def window_overlap_pairs(target_rows, window_rows, columns,
                         span_col=ALIGN_SPAN_COL, alignment="HIV1",
                         measure="PIS"):
    """(primer value, mean window value) for spans covering window midpoints."""
    windows = []
    for row in window_rows:
        if row.get("Alignment") != alignment or row.get("Measure") != measure:
            continue
        lo = as_float(row.get("Position start"))
        hi = as_float(row.get("Position end"))
        value = as_float(row.get("Value"))
        if not (math.isnan(lo) or math.isnan(hi) or math.isnan(value)):
            windows.append(((lo + hi) / 2.0, value))
    pairs = []
    for row in target_rows:
        span = parse_span(row.get(span_col))
        value = as_float(row.get(columns[measure.lower()]))
        if span is None or math.isnan(value):
            continue
        values = [v for mid, v in windows if span[0] <= mid <= span[1]]
        if values:
            pairs.append((value, float(np.mean(values))))
    return pairs


def spearman_permutation(a, b, n_perm=10000, seed=SEED):
    """Spearman rho and a two-sided permutation p-value over |rho|."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.size < 3:
        return float("nan"), float("nan")
    rho = stats.spearman(a, b)
    if math.isnan(rho):
        return rho, float("nan")
    rng = np.random.default_rng(seed)
    null = np.array([abs(stats.spearman(a, rng.permutation(b)))
                     for _ in range(n_perm)])
    p = (float((null >= abs(rho) - 1e-12).sum()) + 1.0) / (n_perm + 1.0)
    return rho, p


def circular_shift_p(x, spans, values):
    """Spearman(x, span mean) and a two-sided circular-shift p-value.

    Shifting the conservation landscape preserves its autocorrelation, so the
    null is not the unrealistic independent-position shuffle.
    """
    values = np.asarray(values, float)
    rho = stats.spearman(x, [span_mean(values, lo, hi) for lo, hi in spans])
    if math.isnan(rho):
        return rho, float("nan")
    null = [abs(stats.spearman(x, [span_mean(np.roll(values, k), lo, hi)
                                  for lo, hi in spans]))
            for k in range(1, values.size)]
    null = [v for v in null if not math.isnan(v)]
    p = float(np.mean(np.array(null) >= abs(rho))) if null else float("nan")
    return rho, p


def merge_loci(spans, gap=LOCUS_GAP):
    """Merge (lo, hi) spans into loci when the next starts within `gap`."""
    loci: list[list[tuple[int, int]]] = []
    for lo, hi in sorted(spans):
        if loci and lo <= loci[-1][-1][1] + gap:
            loci[-1].append((lo, hi))
        else:
            loci.append([(lo, hi)])
    return loci


def locus_bootstrap(groups, n_boot=BOOTSTRAP, seed=SEED):
    """Percentile 95% CI of Spearman rho, resampling whole loci."""
    rng = np.random.default_rng(seed)
    rhos = []
    for _ in range(n_boot):
        draws = rng.integers(0, len(groups), len(groups))
        x, y = zip(*[pair for k in draws for pair in groups[k]])
        if len(set(x)) > 1 and len(set(y)) > 1:
            rhos.append(stats.spearman(x, y))
    if not rhos:
        return float("nan"), float("nan")
    return tuple(float(v) for v in np.percentile(rhos, [2.5, 97.5]))


# --- catalogue quality -----------------------------------------------------

def duplicate_sequences(rows):
    """Sequence values occurring more than once, as (sequence, count)."""
    counts = {}
    for row in rows:
        seq = clean_sequence(row.get(SEQ_COL))
        if seq:
            counts[seq] = counts.get(seq, 0) + 1
    return sorted((s, n) for s, n in counts.items() if n > 1)


def invalid_sequences(rows):
    """Raw sequences containing characters outside the IUPAC DNA alphabet."""
    valid = set(IUPAC)
    return [row.get(SEQ_COL) for row in rows
            if any(c not in valid for c in str(row.get(SEQ_COL) or "").upper())]


def quality_rows(conn):
    """One row per check, kept flat for a CSV."""
    out = []
    for table in TABLES:
        out.append({"check": "rows", "table": table,
                    "value": len(read_rows(conn, table)), "detail": ""})
    for table in PRIMER_TABLES:
        rows = read_rows(conn, table)
        out.append({"check": "duplicate_sequences", "table": table,
                    "value": len(duplicate_sequences(rows)),
                    "detail": "; ".join("%s x%d" % d
                                        for d in duplicate_sequences(rows))})
        odd = invalid_sequences(rows)
        out.append({"check": "non_iupac_sequences", "table": table,
                    "value": len(odd), "detail": "; ".join(odd)})
    for virus, table in TARGET_TABLES.items():
        rows = read_rows(conn, table)
        columns = metric_columns(list(rows[0])) if rows else {}
        errors = score_formula_errors(rows, columns)
        out.append({"check": "score_formula_max_abs_error", "table": table,
                    "value": round(max(errors), 6) if errors else "",
                    "detail": "n=%d" % len(errors)})
        text = sum(isinstance(r.get(c), str)
                   for r in rows for c in (columns["pis"], columns["pis3"],
                                          columns["ppi"], SCORE_COL))
        out.append({"check": "numeric_fields_stored_as_text", "table": table,
                    "value": text,
                    "detail": "SQLite TEXT: cast before ordering"})
    windows = read_rows(conn, WINDOW_TABLE)
    out.append({"check": "numeric_fields_stored_as_text", "table": WINDOW_TABLE,
                "value": sum(isinstance(r.get("Value"), str) for r in windows),
                "detail": "SQLite TEXT: cast before ordering"})
    return out


def region_rows(conn):
    """Per virus/region target summary (labels stripped of stray spaces)."""
    grouped = {}
    for virus, table in TARGET_TABLES.items():
        for row in read_rows(conn, table):
            region = str(row.get(REGION_COL) or "").strip() or "unlabelled"
            pis, score = as_float(row.get(PIS_COL)), as_float(row.get(SCORE_COL))
            g = grouped.setdefault((virus, region),
                                   {"n": 0, "pis": [], "best": ("", -math.inf)})
            g["n"] += 1
            if not math.isnan(pis):
                g["pis"].append(pis)
            if not math.isnan(score) and score > g["best"][1]:
                g["best"] = (str(row.get("Original name") or "").strip(), score)
    out = []
    for (virus, region), g in sorted(grouped.items()):
        out.append({
            "virus": virus,
            "region": region,
            "n_targets": g["n"],
            "mean_pis": round(float(np.mean(g["pis"])), 2) if g["pis"] else "",
            "best_score": (round(g["best"][1], 2)
                           if g["best"][1] > -math.inf else ""),
            "best_target": g["best"][0],
        })
    return out


def env_primer_rows(target_rows, cds, track1_stats, pis_col=PIS_COL,
                    ppi_col=PPI_COL):
    """Env-labelled HIV-1 oligos matched to HXB2, with Track 1 conservation."""
    fi = [s.frac_identical for s in track1_stats]
    out = []
    for row in target_rows:
        if str(row.get(REGION_COL) or "").strip() != "env":
            continue
        primer = clean_sequence(row.get(SEQ_COL))
        hit = find_binding(primer, cds)
        record = {"original_name": str(row.get("Original name") or "").strip(),
                  "type": str(row.get("Type of target") or "").strip(),
                  "sequence": primer,
                  "primer_pis": as_float(row.get(pis_col)),
                  "primer_ppi": as_float(row.get(ppi_col)),
                  "matched": int(hit is not None)}
        if hit is not None:
            aa_lo = hit["start"] // 3 + 1
            aa_hi = (hit["end"] - 1) // 3 + 1
            record.update({
                "strand": hit["strand"],
                "mismatches": hit["mismatches"],
                "aa_start": aa_lo,
                "aa_end": aa_hi,
                "track1_frac_identical": round(span_mean(fi, aa_lo, aa_hi), 4),
            })
        out.append(record)
    return out


# --- reporting -------------------------------------------------------------

def correlation_summary(pairs, n_perm):
    """n, Spearman rho and permutation p for (x, y) pairs; NaN below n=3."""
    if len(pairs) < 3:
        return len(pairs), float("nan"), float("nan")
    x, y = zip(*pairs)
    rho, p = spearman_permutation(x, y, n_perm=n_perm)
    return len(pairs), rho, p


def write_csv(rows, path):
    if not rows:
        return
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]),
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def read_database(db):
    """Quality checks, region table, window profile and both target tables."""
    conn = connect_ro(db)
    try:
        return (quality_rows(conn), region_rows(conn),
                read_rows(conn, WINDOW_TABLE),
                {virus: read_rows(conn, table)
                 for virus, table in TARGET_TABLES.items()})
    finally:
        conn.close()


def env_metrics(matched, track1_values):
    """Cross-dataset statistics for both conservation metrics.

    Rho vs Track 1, a locus-clustered bootstrap CI (oligos from one assay are
    not independent) and a circular-shift permutation p (the Env landscape is
    autocorrelated, so an independent shuffle is not the right null).
    """
    loci = merge_loci([(r["aa_start"], r["aa_end"]) for r in matched])
    locus_of = {span: li for li, locus in enumerate(loci) for span in locus}
    out = {}
    for metric in ("primer_pis", "primer_ppi"):
        rows = [(r[metric], r["track1_frac_identical"],
                 (r["aa_start"], r["aa_end"]),
                 locus_of[(r["aa_start"], r["aa_end"])])
                for r in matched if not math.isnan(as_float(r[metric]))]
        groups = [[(row[0], row[1]) for row in rows if row[3] == li]
                  for li in range(len(loci))]
        groups = [g for g in groups if g]
        rho, p_shift = circular_shift_p([row[0] for row in rows],
                                        [row[2] for row in rows],
                                        track1_values)
        out[metric] = {"rho": rho, "p_shift": p_shift,
                       "ci": locus_bootstrap(groups), "n_loci": len(groups)}
    return out


def env_checks(args, targets, columns):
    """Check 3: Env oligos vs Track 1; returns (metrics, rows, n sequences)."""
    cds = env_cds(args.hxb2_fasta, args.hxb2_proteins)
    gp160 = next(seq for rid, seq in io.read_fasta(args.hxb2_proteins)
                 if ENV_ACCESSION in rid)
    env_seqs = [seq for _, seq in io.read_fasta(args.env_fasta)]
    track1 = env.compute_conservation(gp160, env_seqs)
    primers = env_primer_rows(targets["HIV-1"], cds, track1,
                              pis_col=columns["HIV-1"]["pis"])
    matched = [r for r in primers if "track1_frac_identical" in r
               and not math.isnan(as_float(r["track1_frac_identical"]))]
    return (env_metrics(matched, [s.frac_identical for s in track1]),
            primers, len(env_seqs))


def run_checks(args):
    """All three checks over the database; returns everything to report."""
    quality, regions, windows, targets = read_database(args.db)
    columns = {virus: metric_columns(list(rows[0])) if rows else {}
               for virus, rows in targets.items()}
    # Check 1: the documented Score formula, on both catalogues.
    errors = [e for virus in targets
              for e in score_formula_errors(targets[virus], columns[virus])]
    # Check 2: primer value vs the window profile at the same coordinates.
    window_checks = {virus: correlation_summary(window_overlap_pairs(
        rows, windows, columns[virus], alignment=ALIGNMENTS[virus]),
        args.permutations) for virus, rows in targets.items()}
    metrics, primers, n_env_seqs = env_checks(args, targets, columns)
    return {"quality": quality, "regions": regions, "primers": primers,
            "errors": errors, "window_checks": window_checks,
            "env_metrics": metrics, "n_env_seqs": n_env_seqs}


def report(result, db):
    print("HIVoligoDB at %s (%d Env sequences for Track 1)"
          % (db, result["n_env_seqs"]))
    if result["errors"]:
        print("score formula: n=%d, max |Score - mean(PIS, 3'PIS, PPI)| = %.4f"
              % (len(result["errors"]), max(result["errors"])))
    for virus, (n, rho, p) in result["window_checks"].items():
        print("primer vs window PIS %s: n=%d rho=%.3f p=%.4g"
              % (virus, n, rho, p))
    primers = result["primers"]
    print("Env oligos: %d/%d matched to the HXB2 CDS"
          % (sum(r["matched"] for r in primers), len(primers)))
    for metric, name in (("primer_pis", "PIS"), ("primer_ppi", "PPI")):
        s = result["env_metrics"][metric]
        print("  vs Track 1 (%s): rho=%.3f, %d loci, bootstrap 95%% CI "
              "[%.3f, %.3f], circular-shift p=%.4g"
              % (name, s["rho"], s["n_loci"], s["ci"][0], s["ci"][1],
                 s["p_shift"]))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--db", default=os.path.join(paths.DATA, "hivoligodb", DB_NAME))
    ap.add_argument("--env-fasta",
                    default=os.path.join(paths.DATA, "env_sequences.fasta"))
    ap.add_argument("--hxb2-fasta",
                    default=os.path.join(paths.DATA, "hxb2", "hxb2.fa"))
    ap.add_argument("--hxb2-proteins",
                    default=os.path.join(paths.DATA, "hxb2", "hxb2_cds_aa.fasta"))
    ap.add_argument("--permutations", type=int, default=10000)
    args = ap.parse_args()
    if not os.path.exists(args.db):
        raise SystemExit("no database at %s; run tools/fetch_hivoligodb.py first"
                         % args.db)
    paths.ensure_dir(paths.OUT)

    result = run_checks(args)
    write_csv(result["quality"], os.path.join(paths.OUT, "hivoligodb_quality.csv"))
    write_csv(result["regions"], os.path.join(paths.OUT, "hivoligodb_regions.csv"))
    write_csv(result["primers"], os.path.join(paths.OUT, "hivoligodb_env_primers.csv"))
    report(result, args.db)


if __name__ == "__main__":
    main()
