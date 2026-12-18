"""HYPOTHESES.csv stays well formed (README: the kind column separates
experiments from literature lookups; the ledger is the claims record)."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LEDGER = ROOT / "HYPOTHESES.csv"

COLUMNS = {"hypothesis", "test", "conclusion", "notes", "kind", "stage"}
KINDS = {"experiment", "literature"}
CONCLUSIONS = {"proved", "disproved", "need more info"}
# evidence stage: exploratory (test chosen after earlier results),
# confirmatory (test fixed before the data), replicated (reproduced on
# independent data); literature lookups are not tests run here.
STAGES = {"exploratory", "confirmatory", "replicated", "na"}


def check(path: Path = LEDGER) -> list[str]:
    """Return one error string per violation; an empty ledger is valid."""
    errors = []
    with path.open(newline="") as fh:
        reader = csv.DictReader(fh)
        header = set(reader.fieldnames or [])
        if header != COLUMNS:
            errors.append(f"header {sorted(header)} != {sorted(COLUMNS)}")
            return errors
        for i, row in enumerate(reader, 1):
            tag = f"row {i}"
            for col in sorted(COLUMNS):
                value = (row.get(col) or "").strip()
                if not value:
                    errors.append(f"{tag}: empty {col}")
            kind = (row.get("kind") or "").strip()
            if kind and kind not in KINDS:
                errors.append(f"{tag}: kind {kind!r} not in {sorted(KINDS)}")
            conclusion = (row.get("conclusion") or "").strip()
            if conclusion and conclusion not in CONCLUSIONS:
                errors.append(
                    f"{tag}: conclusion {conclusion!r} not in {sorted(CONCLUSIONS)}"
                )
            stage = (row.get("stage") or "").strip()
            if stage and stage not in STAGES:
                errors.append(f"{tag}: stage {stage!r} not in {sorted(STAGES)}")
            # a lookup is not a tested hypothesis, and a test is not "na"
            if kind == "literature" and stage != "na":
                errors.append(f"{tag}: literature row must have stage na")
            if kind == "experiment" and stage == "na":
                errors.append(f"{tag}: experiment row cannot have stage na")
    return errors


def test_ledger_well_formed() -> None:
    errors = check()
    assert not errors, "\n".join(errors)


# The prose counts once drifted (36 vs ~45) because each doc was edited alone.
DOCS = ("README.md", "docs/RESULTS.md", "docs/UNCERTAINTY.md")


def test_documented_counts_match_ledger() -> None:
    with LEDGER.open(newline="") as fh:
        rows = list(csv.DictReader(fh))
    n_exp = sum(1 for r in rows if r["kind"] == "experiment")
    # prefix without the closing paren: each doc continues the sentence differently
    sentence = f"{n_exp} experimental hypotheses ({len(rows)} ledger rows"
    for name in DOCS:
        # collapse markdown wrapping so line breaks do not matter
        text = " ".join((ROOT / name).read_text().split())
        assert sentence in text, f"{name}: missing {sentence!r}"
