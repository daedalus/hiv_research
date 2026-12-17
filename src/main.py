"""Single command-line entry point for every research track.

The subcommand names are the track module names, so dispatch is
``python -m src.main <track> [options]`` -> ``src.<track>.run(**options)``.

Usage:
    python -m src.main <track> [options]

Examples:
    python -m src.main env_conservation --n 120
    python -m src.main bnab_coverage
"""
from __future__ import annotations

import argparse
import importlib

# track name -> one-line help. Order defines the order in --help.
HELP = {
    "env_conservation": "Track 1: conserved-site analysis of HIV-1 Env",
    "env_vulnerability": "Track 1b: cross-cluster robustness + surface exposure",
    "validate_epitopes": "Track 1c: shortlist vs PDB Env-antibody contacts",
    "escape_validation": "Track 1d: shortlist vs functional escape positions (bNAb-ReP)",
    "dms_validation": "Track 1e: DMS mutation tolerance + antibody escape",
    "stratified_model": "Track 1f: can any conservation/exposure combination predict escape?",
    "vulnerability_model": "Track 1g: exposure+tolerance score, nested CV, cross-strain",
    "reservoir_model": "Track 2: latent-reservoir ODE model of cure strategies",
    "bnab_coverage": "Track 3: bnAb combination coverage & escape resilience",
    "trial_pipeline": "Track 4: 2026 trial-pipeline dashboard",
    "hiv_fusion_detect": "Track 5: HIV-host fusion calls vs simulated truth",
}


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="python -m src.main",
        description="Run one HIV vaccine/cure research track.")
    sub = ap.add_subparsers(dest="track", required=True, metavar="<track>")
    parsers = {name: sub.add_parser(name, help=text) for name, text in HELP.items()}

    p = parsers["env_conservation"]
    p.add_argument("--n", type=int, default=150, help="number of Env sequences")
    p.add_argument("--offline", action="store_true", help="use cached data only")

    parsers["env_vulnerability"].add_argument(
        "--n", type=int, default=150, help="number of Env sequences")

    p = parsers["validate_epitopes"]
    p.add_argument("--n-structures", type=int, default=16,
                   help="number of PDB entries to pull")
    p.add_argument("--query", default="broadly neutralizing HIV-1 envelope antibody Fab",
                   help="RCSB full-text search query")

    parsers["escape_validation"].add_argument(
        "--top-n", type=int, default=20,
        help="top feature-importance positions per bnAb")
    parsers["escape_validation"].add_argument(
        "--permutations", type=int, default=0,
        help="within-subtype label permutations for the null control (0 = off)")

    p = parsers["reservoir_model"]
    p.add_argument("--reps", type=int, default=200,
                   help="stochastic replicates per scenario")
    p.add_argument("--seed", type=int, default=0,
                   help="RNG seed for the stochastic layer")

    p = parsers["hiv_fusion_detect"]
    p.add_argument("--summary", default="data/jaffa/chimeras.summary",
                   help="JAFFA sample summary table")
    p.add_argument("--truth", default="data/jaffa/truth.csv",
                   help="simulated fusion truth CSV")
    p.add_argument("--tab", default="data/jaffa/hg38_gencode49.tab",
                   help="annotation .tab used by JAFFA")
    p.add_argument("--out", default="outputs/hiv_fusion_validation.csv",
                   help="report CSV path")
    return ap


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    kwargs = {k: v for k, v in vars(args).items() if k != "track"}
    module = importlib.import_module(f".{args.track}", package=__package__)
    module.run(**kwargs)


if __name__ == "__main__":
    main()
