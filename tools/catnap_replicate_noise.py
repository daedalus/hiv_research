#!/usr/bin/env python3
"""Track 3g - how reproducible is CATNAP's hit call at the neutralisation cutoff?

Question: every Track 3 coverage number turns a continuous IC50 into a hit at
THRESHOLD. The raw assay table has replicate measurements for many bnAb-strain
pairs. How often do independent measurements of the same pair disagree about
the call, and how large is the within-pair spread?

Model: group raw IC50 values by (antibody, virus), keep pairs with at least two
measurements, and count those that straddle the cutoff (some below, some at or
above). The straddle fraction is the misclassification rate of a single call;
the within-pair log standard deviation summarises the spread. Censored values
(">50", "<.05") keep their bound, as everywhere else in the pipeline.

Usage:
    python tools/catnap_replicate_noise.py

Outputs:
    outputs/catnap_replicate_noise.csv
"""
import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.bnab_coverage import THRESHOLD  # noqa: E402
from src.lib import paths  # noqa: E402

from fetch_catnap import MIN_POSITIVE, parse_ic50  # noqa: E402

ASSAY = os.path.join(paths.DATA, "catnap", "raw", "assay.txt")


def pair_measurements(rows: list[dict]) -> dict[tuple[str, str], list[float]]:
    """All IC50 values per (antibody, virus); missing cells are skipped."""
    out: dict[tuple[str, str], list[float]] = {}
    for r in rows:
        value, censoring = parse_ic50(r.get("IC50", ""))
        if censoring:
            out.setdefault((r["Antibody"], r["Virus"]), []).append(value)
    return out


def replicate_stats(pairs: dict[tuple[str, str], list[float]],
                    thresh: float = THRESHOLD) -> dict:
    """Straddle fraction and within-pair spread over multiply measured pairs."""
    multi = [v for v in pairs.values() if len(v) >= 2]
    straddle = sum(1 for v in multi if min(v) < thresh <= max(v))
    log_sd = np.array([np.std(np.log(np.maximum(v, MIN_POSITIVE))) for v in multi])
    return {"n_pairs": len(pairs), "n_multi": len(multi),
            "n_straddle": straddle,
            "straddle_fraction": straddle / len(multi) if multi else float("nan"),
            "log_sd_median": float(np.median(log_sd)) if multi else float("nan"),
            "log_sd_p90": float(np.percentile(log_sd, 90)) if multi else float("nan")}


def run() -> None:
    paths.ensure_dir(paths.OUT)
    if not os.path.exists(ASSAY):
        raise FileNotFoundError(f"{ASSAY} not found - run tools/fetch_catnap.py first")
    with open(ASSAY) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    stats = replicate_stats(pair_measurements(rows))
    with open(os.path.join(paths.OUT, "catnap_replicate_noise.csv"), "w") as fh:
        fh.write("metric,value\n")
        for key, value in stats.items():
            fh.write(f"{key},{value:.6g}\n")
    print(f"{stats['n_pairs']} pairs, {stats['n_multi']} measured at least twice; "
          f"{stats['n_straddle']} straddle the {THRESHOLD:g} cutoff "
          f"({stats['straddle_fraction']:.1%})")
    print(f"within-pair log SD: median {stats['log_sd_median']:.3f}, "
          f"90th pct {stats['log_sd_p90']:.3f}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.parse_args()
    run()


if __name__ == "__main__":
    main()
