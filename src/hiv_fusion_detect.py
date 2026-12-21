"""Track 5: HIV-host fusion detection with JAFFA.

Question: when HIV-1 transcripts are added to the JAFFA reference, are
chimeric HIV-host transcripts recovered as fusion calls?

Model: JAFFA 2.5 (Oshlack lab) detects fusions in RNA-seq by aligning
transcripts against a reference transcriptome and filtering candidates
against the genome. The heavy install (binaries, hg38/gencode49 reference,
JDK) lives outside the repo and must not be committed; this module only
parses JAFFA outputs and validates calls against a known truth table, so
the comparison logic is testable without the pipeline.

Usage:
    python -m src.hiv_fusion_detect --summary <sample.summary> \
        --truth <truth.csv> --tab <hg38_gencode49.tab>

Outputs:
    outputs/hiv_fusion_validation.csv
"""
from __future__ import annotations

import argparse
import csv
import os
import re

# Genes that come from the added viral contig (chrHIV), not the human genome.
VIRAL_GENES = frozenset({"HIV1"})

OUTPUT_PATH = "outputs/hiv_fusion_validation.csv"


def parse_summary(path: str) -> list[dict[str, str]]:
    """Parse a JAFFA per-sample summary table.

    Rows with a different column count than the header are dropped: JAFFA
    can emit trailing fragments on failure and a mis-parsed row would
    silently corrupt the call set.
    """
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(header):
                continue
            rows.append(dict(zip(header, fields)))
    return rows


def parse_truth(path: str) -> list[dict[str, str]]:
    """Parse the truth table written by the read simulator.

    Columns: host_transcript,hiv_transcript,fragments.
    """
    with open(path) as fh:
        return list(csv.DictReader(fh))


def transcript_genes(tab_path: str) -> dict[str, str]:
    """Map transcript ID -> gene symbol from a UCSC-style annotation table."""
    with open(tab_path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        col = {name: i for i, name in enumerate(header)}
        mapping = {}
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= col["name2"]:
                continue
            mapping[fields[col["name"]]] = fields[col["name2"]]
    return mapping


def normalize_pair(left: str, right: str) -> tuple[str, str]:
    """Order-independent fusion key: JAFFA may report either partner first."""
    return tuple(sorted((left, right)))


def called_pairs(rows: list[dict[str, str]]) -> set[tuple[str, str]]:
    """Gene pairs from summary rows (column 'fusion_genes', e.g. CCR5::HIV1)."""
    pairs = set()
    for row in rows:
        genes = row.get("fusion_genes", "")
        if "::" not in genes:
            continue
        left, right = genes.split("::", 1)
        pairs.add(normalize_pair(left, right))
    return pairs


def truth_pairs(truth: list[dict[str, str]], tx_to_gene: dict[str, str]) -> set[tuple[str, str]]:
    """Gene pairs implied by the simulated fusion events.

    An unmapped host transcript is an annotation error, not a fusion to skip:
    silently dropping it would shrink the truth set and inflate sensitivity.
    """
    unknown = sorted({row["host_transcript"] for row in truth
                      if row["host_transcript"] not in tx_to_gene})
    if unknown:
        raise ValueError(
            f"truth transcripts missing from the annotation: {unknown}")
    return {normalize_pair(tx_to_gene[row["host_transcript"]],
                           row["hiv_transcript"].split("_")[0])
            for row in truth}


def gene_loci(tab_path: str) -> dict[str, tuple[str, int, int]]:
    """Map gene symbol -> merged genomic interval (chrom, min start, max end)."""
    loci: dict[str, tuple[str, int, int]] = {}
    with open(tab_path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        col = {name: i for i, name in enumerate(header)}
        need = max(col["name2"], col["chrom"], col["txStart"], col["txEnd"])
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= need:
                continue
            gene = fields[col["name2"]]
            chrom = fields[col["chrom"]]
            start, end = int(fields[col["txStart"]]), int(fields[col["txEnd"]])
            if gene in loci:
                _, s0, e0 = loci[gene]
                start, end = min(s0, start), max(e0, end)
            loci[gene] = (chrom, start, end)
    return loci


def same_locus(gene1: str, gene2: str, loci: dict[str, tuple[str, int, int]]) -> bool:
    """True when the two symbols name overlapping loci (e.g. CCR5 / CCR5AS).

    Unknown genes only match themselves: absence of annotation must not be
    read as evidence of a shared locus.
    """
    if gene1 == gene2:
        return True
    a, b = loci.get(gene1), loci.get(gene2)
    if a is None or b is None:
        return False
    return a[0] == b[0] and a[1] <= b[2] and b[1] <= a[2]


def _pair_matches(expected: tuple[str, str], call: tuple[str, str],
                  loci: dict[str, tuple[str, int, int]]) -> bool:
    e1, e2 = expected
    c1, c2 = call
    return ((same_locus(e1, c1, loci) and same_locus(e2, c2, loci)) or
            (same_locus(e1, c2, loci) and same_locus(e2, c1, loci)))


def match_pairs(called: set[tuple[str, str]], expected: set[tuple[str, str]],
                loci: dict[str, tuple[str, int, int]]) -> tuple[int, int, int]:
    """Locus-level (tp, fp, fn) under a maximum bipartite matching.

    Greedy assignment can be suboptimal when two expected pairs overlap the
    same call: taking it for the first expected pair may strand the second
    with no alternative, under-counting true positives and sensitivity.
    Kuhn's augmenting-path algorithm finds the maximum matching instead.
    """
    calls = sorted(called)
    exp_rows = sorted(expected)
    adj = [[j for j, call in enumerate(calls) if _pair_matches(exp, call, loci)]
           for exp in exp_rows]
    call_to_exp = [-1] * len(calls)

    def augment(e: int, seen: list[bool]) -> bool:
        for j in adj[e]:
            if seen[j]:
                continue
            seen[j] = True
            if call_to_exp[j] == -1 or augment(call_to_exp[j], seen):
                call_to_exp[j] = e
                return True
        return False

    tp = sum(1 for e in range(len(exp_rows)) if augment(e, [False] * len(calls)))
    return tp, len(calls) - tp, len(exp_rows) - tp


_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def aligned_query_length(cigar: str) -> int:
    """Query bases aligned by a CIGAR (M/I/=/X consume query, D/N do not)."""
    return sum(int(n) for n, op in _CIGAR_RE.findall(cigar) if op in "MI=X")


def parse_sam_segments(path: str, min_seg_len: int = 0,
                       min_mapq: int = 0) -> dict[str, set[str]]:
    """Read name -> set of reference names (primary + SA supplementary hits).

    Split alignments are how an independent aligner (minimap2) reports a
    chimeric read, so this is the orthogonal view of a fusion.

    min_seg_len / min_mapq drop weak segments (defaults keep everything).
    Without them, a 27bp MAPQ-0 hit inside a repeat counts as evidence and
    inflates HIV-host pair counts by orders of magnitude.
    """
    segments: dict[str, set[str]] = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("@"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 11 or fields[2] == "*":
                continue
            refs: set[str] = set()
            if (aligned_query_length(fields[5]) >= min_seg_len
                    and int(fields[4]) >= min_mapq):
                refs.add(fields[2])
            for field in fields[11:]:
                if field.startswith("SA:Z:"):
                    for entry in field[5:].split(";"):
                        if not entry:
                            continue
                        parts = entry.split(",")
                        if (aligned_query_length(parts[3]) >= min_seg_len
                                and int(parts[4]) >= min_mapq):
                            refs.add(parts[0])
            if refs:
                segments.setdefault(fields[0], set()).update(refs)
    return segments


def reference_genes(ref_names: set[str], tx_to_gene: dict[str, str]) -> set[str]:
    """Gene symbols behind reference names; HIV contig transcripts count as HIV1."""
    genes = set()
    for ref in ref_names:
        gene = tx_to_gene.get(ref.split("|")[0])
        if gene is None and ref.startswith("HIV1_"):
            gene = "HIV1"
        if gene is not None:
            genes.add(gene)
    return genes


def chimera_gene_pair_counts(segments: dict[str, set[str]],
                             tx_to_gene: dict[str, str]) -> dict[tuple[str, str], int]:
    """Reads per gene pair for reads whose segments hit two or more genes."""
    counts: dict[tuple[str, str], int] = {}
    for refs in segments.values():
        genes = sorted(reference_genes(refs, tx_to_gene))
        for i, g1 in enumerate(genes):
            for g2 in genes[i + 1:]:
                key = normalize_pair(g1, g2)
                counts[key] = counts.get(key, 0) + 1
    return counts


def validate(called: set[tuple[str, str]], expected: set[tuple[str, str]]) -> dict[str, float | int | None]:
    """Sensitivity/precision of calls against the truth set.

    Sensitivity is None when nothing was expected (a control run): a
    denominator of zero is undefined, not 100%.
    """
    tp = len(called & expected)
    fp = len(called - expected)
    fn = len(expected - called)
    return {
        "true_positives": tp,
        "false_positives": fp,
        "false_negatives": fn,
        "sensitivity": tp / (tp + fn) if (tp + fn) else None,
        "precision": tp / (tp + fp) if (tp + fp) else None,
    }


def load_pair_counts(path: str) -> dict[tuple[str, str], int]:
    """Read a junction_scan pairs CSV (gene1,gene2,reads) into a count dict."""
    counts: dict[tuple[str, str], int] = {}
    with open(path) as fh:
        for row in csv.DictReader(fh):
            counts[normalize_pair(row["gene1"], row["gene2"])] = int(row["reads"])
    return counts


def recurrent_pairs(runs: list[dict[tuple[str, str], int]],
                    min_runs: int = 2) -> dict[tuple[str, str], list[int]]:
    """Pairs present in at least min_runs runs, with per-run read counts.

    Independent libraries are the discriminator between a real junction
    (recurs at the same host locus) and template switching (random loci).
    """
    seen: dict[tuple[str, str], list[int]] = {}
    for i, run_counts in enumerate(runs):
        for pair, n in run_counts.items():
            seen.setdefault(pair, [0] * len(runs))[i] = n
    return {pair: counts for pair, counts in seen.items()
            if sum(1 for n in counts if n) >= min_runs}


def upper_bound_zero_events(n: int, confidence: float = 0.95) -> float:
    """One-sided upper bound on a rate given 0 events in n trials.

    The Clopper-Pearson upper limit for 0 successes is 1 - alpha^(1/n)
    with alpha = 1 - confidence. It bounds what the negative result rules out.
    """
    if n <= 0:
        raise ValueError("n must be positive")
    return 1 - (1 - confidence) ** (1 / n)


def run(summary: str, truth: str, tab: str, out: str = OUTPUT_PATH) -> None:
    """Validate JAFFA calls against simulated truth and write the report."""
    for path in (summary, truth, tab):
        if not os.path.exists(path):
            raise FileNotFoundError(
                f"{path} not found - run the JAFFA pipeline first (see TODO.md)")
    called = called_pairs(parse_summary(summary))
    expected = truth_pairs(parse_truth(truth), transcript_genes(tab))
    stats = validate(called, expected)

    # symbol-level matching punishes antisense assignments (CCR5 vs CCR5AS)
    tp, fp, fn = match_pairs(called, expected, gene_loci(tab))
    stats.update({
        "locus_true_positives": tp,
        "locus_false_positives": fp,
        "locus_false_negatives": fn,
        "locus_sensitivity": tp / (tp + fn) if (tp + fn) else None,
        "locus_precision": tp / (tp + fp) if (tp + fp) else None,
    })

    viral_calls = {p for p in called if p[0] in VIRAL_GENES or p[1] in VIRAL_GENES}
    if os.path.dirname(out):
        os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["metric", "value"])
        for key, value in stats.items():
            writer.writerow([key, "" if value is None else value])
        writer.writerow(["viral_calls", len(viral_calls)])
        writer.writerow(["expected_pairs", len(expected)])
        writer.writerow(["called_pairs", len(called)])
    print(f"wrote {out}: {stats}, viral calls {len(viral_calls)}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--summary", default="data/jaffa/chimeras.summary",
                        help="JAFFA sample summary table")
    parser.add_argument("--truth", default="data/jaffa/truth.csv",
                        help="simulated fusion truth CSV")
    parser.add_argument("--tab", default="data/jaffa/hg38_gencode49.tab",
                        help="annotation .tab used by JAFFA")
    parser.add_argument("--out", default=OUTPUT_PATH,
                        help="report CSV path")
    args = parser.parse_args()
    run(summary=args.summary, truth=args.truth, tab=args.tab, out=args.out)


if __name__ == "__main__":
    main()
