"""HYPOTHESES.csv stays well formed (README: the kind column separates
experiments from literature lookups; the ledger is the claims record)."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LEDGER = ROOT / "HYPOTHESES.csv"

COLUMNS = {"hypothesis", "test", "conclusion", "notes", "kind"}
KINDS = {"experiment", "literature"}
CONCLUSIONS = {"proved", "disproved", "need more info"}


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
    return errors


def test_ledger_well_formed() -> None:
    errors = check()
    assert not errors, "\n".join(errors)
