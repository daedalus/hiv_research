#!/usr/bin/env python3
"""Sharp mean resistance bounds for the documented cocktails (LP in the library).

Question: `resistance_bounds` reports the per-strain Frechet values using the
per-bnAb resistance f as the conditional failure probability at *every* strain
a bnAb neutralises. When f is one global marginal per bnAb, the conditional
probabilities q(i, s) must average back to f over strains, and only a bnAb
that neutralises a strain can fail there. The sharp bracket on the
strain-weighted mean coverage over every joint distribution consistent with
those constraints is a linear program (`bnab_coverage.sharp_mean_coverage`):
the per-strain optimistic value is not jointly attainable in general.

This tool prints both the per-strain values and the sharp LP bracket for the
documented Track 3 cocktails.

Usage:
    python tools/bnab_resistance_lp.py [--matrix FILE] [--tag SUFFIX]
Outputs:
    outputs/bnab_resistance_lp[_tag].csv  per documented cocktail:
        per-strain pessimistic/optimistic, LP sharp pessimistic/optimistic,
        feasible
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src.bnab_coverage import THRESHOLD, load_matrix, resistance_bounds  # noqa: E402
from src.lib import paths  # noqa: E402

# the cocktails the Track 3 ranking documents
COCKTAILS = ("10E8+VRC07", "10E8+VRC01+PGDM1400")


def main() -> None:
    import pandas as pd

    from bnab_real_cocktails import MATRIX, working_panel

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--matrix", default=MATRIX,
                    help="CATNAP panel matrix (default: the 2025 release)")
    ap.add_argument("--tag", default="", help="suffix for the output file name")
    args = ap.parse_args()

    paths.ensure_dir(paths.OUT)
    panel = working_panel(load_matrix(args.matrix))
    breadth = np.array([panel.breadth(i) for i in range(len(panel.bnabs))])
    resistance = 1.0 - np.nan_to_num(breadth)
    names = {b: i for i, b in enumerate(panel.bnabs)}

    rows = []
    for label in COCKTAILS:
        members = [a for a in label.split("+") if a in names]
        if len(members) != len(label.split("+")):
            print(f"{label}: not in the working panel")
            continue
        combo = tuple(names[a] for a in members)
        b = resistance_bounds(panel, combo, resistance)
        rows.append({"combo": label,
                     "per_strain_pessimistic": round(b["coverage_pessimistic"], 6),
                     "per_strain_optimistic": round(b["coverage_optimistic"], 6),
                     "lp_sharp_pessimistic": round(b["coverage_sharp_pessimistic"], 6),
                     "lp_sharp_optimistic": round(b["coverage_sharp_optimistic"], 6),
                     "feasible": b["sharp_feasible"]})
        print(f"{label}: per-strain [{b['coverage_pessimistic']:.6f}, "
              f"{b['coverage_optimistic']:.6f}]  LP sharp "
              f"[{b['coverage_sharp_pessimistic']:.6f}, "
              f"{b['coverage_sharp_optimistic']:.6f}]  "
              f"feasible {b['sharp_feasible']}")

    out = os.path.join(paths.OUT, f"bnab_resistance_lp{args.tag}.csv")
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
