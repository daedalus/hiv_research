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
    """Gene pairs implied by the simulated fusion events."""
    pairs = set()
    for row in truth:
        host = tx_to_gene.get(row["host_transcript"])
        if host is None:
            continue
        pairs.add(normalize_pair(host, row["hiv_transcript"].split("_")[0]))
    return pairs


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


def run(summary: str, truth: str, tab: str) -> None:
    """Validate JAFFA calls against simulated truth and write the report."""
    for path in (summary, truth, tab):
        if not os.path.exists(path):
            raise FileNotFoundError(
                f"{path} not found - run the JAFFA pipeline first (see TODO.md)")
    called = called_pairs(parse_summary(summary))
    expected = truth_pairs(parse_truth(truth), transcript_genes(tab))
    stats = validate(called, expected)

    viral_calls = {p for p in called if p[0] in VIRAL_GENES or p[1] in VIRAL_GENES}
    os.makedirs(os.path.dirname(OUTPUT_PATH), exist_ok=True)
    with open(OUTPUT_PATH, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["metric", "value"])
        for key, value in stats.items():
            writer.writerow([key, "" if value is None else value])
        writer.writerow(["viral_calls", len(viral_calls)])
        writer.writerow(["expected_pairs", len(expected)])
        writer.writerow(["called_pairs", len(called)])
    print(f"wrote {OUTPUT_PATH}: {stats}, viral calls {len(viral_calls)}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--summary", default="data/jaffa/chimeras.summary",
                        help="JAFFA sample summary table")
    parser.add_argument("--truth", default="data/jaffa/truth.csv",
                        help="simulated fusion truth CSV")
    parser.add_argument("--tab", default="data/jaffa/hg38_gencode49.tab",
                        help="annotation .tab used by JAFFA")
    args = parser.parse_args()
    run(summary=args.summary, truth=args.truth, tab=args.tab)


if __name__ == "__main__":
    main()
