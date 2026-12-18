"""Network-free tests for the CATNAP replicate-noise summary in tools/."""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import catnap_replicate_noise as crn  # noqa: E402


def test_pair_measurements_parses_censored_and_skips_missing():
    rows = [{"Antibody": "A", "Virus": "v1", "IC50": "0.5"},
            {"Antibody": "A", "Virus": "v1", "IC50": ">50"},
            {"Antibody": "A", "Virus": "v2", "IC50": ""},
            {"Antibody": "B", "Virus": "v1", "IC50": "<.05"}]
    out = crn.pair_measurements(rows)
    assert out[("A", "v1")] == [0.5, 50.0]
    assert out[("B", "v1")] == [0.05]
    assert ("A", "v2") not in out


def test_replicate_stats_counts_straddles_and_spread():
    pairs = {("A", "v1"): [1.0, 100.0],   # straddles 10
             ("A", "v2"): [1.0, 2.0],     # consistent
             ("A", "v3"): [5.0]}          # single measurement
    out = crn.replicate_stats(pairs, thresh=10.0)
    assert out["n_pairs"] == 3 and out["n_multi"] == 2
    assert out["n_straddle"] == 1
    assert out["straddle_fraction"] == pytest.approx(0.5)
    # log SDs: log(100)/2 for the straddler, log(2)/2 for the consistent pair
    assert out["log_sd_median"] == pytest.approx(np.median([math.log(100) / 2,
                                                           math.log(2) / 2]))


def test_replicate_stats_without_replicates_is_nan():
    out = crn.replicate_stats({("A", "v1"): [1.0]})
    assert out["n_multi"] == 0 and math.isnan(out["straddle_fraction"])
