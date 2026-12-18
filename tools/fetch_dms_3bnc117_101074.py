#!/usr/bin/env python3
"""Fetch the 3BNC117/10-1074 DMS escape tables (BF520 and TRO.11).

The 2025 J Virol panel maps escape from two bnAbs of different epitope
classes on two divergent Env strains. Only the small filtered CSVs and the
functional-effect averages are fetched; the full repositories (hundreds of
MB) are not cloned.

Usage:
    python tools/fetch_dms_3bnc117_101074.py
        [--out-dir data/dms/3bnc117_101074] [--force]

Outputs (gitignored under data/dms/):
    <strain>_Env_<ab>_mut_effects_filtered.csv   four escape tables
    <strain>_func.csv                            entry-effect averages
"""
import argparse
import os
import urllib.error
import urllib.request

TRO11 = ("https://raw.githubusercontent.com/dms-vep/"
         "HIV_Envelope_TRO11_DMS_3BNC117_10-1074/main")
BF520 = ("https://raw.githubusercontent.com/dms-vep/"
         "HIV_Envelope_BF520_DMS_3BNC117_10-1074/main")
FILES = {
    "TRO11_Env_10-1074_mut_effects_filtered.csv":
        f"{TRO11}/results/filtered_csvs/TRO11_Env_10-1074_mut_effects_filtered.csv",
    "TRO11_Env_3BNC117_mut_effects_filtered.csv":
        f"{TRO11}/results/filtered_csvs/TRO11_Env_3BNC117_mut_effects_filtered.csv",
    "BF520_Env_10-1074_mut_effects_filtered.csv":
        f"{TRO11}/results/filtered_csvs/BF520_Env_10-1074_mut_effects_filtered.csv",
    "BF520_Env_3BNC117_mut_effects_filtered.csv":
        f"{TRO11}/results/filtered_csvs/BF520_Env_3BNC117_mut_effects_filtered.csv",
    "TRO11_func.csv":
        f"{TRO11}/results/func_effects/averages/TZM-bl_entry_func_effects.csv",
    "BF520_func.csv":
        f"{BF520}/results/func_effects/averages/TZM-bl_entry_func_effects.csv",
}
USER_AGENT = "hiv_research-fetch/1.0"


def fetch(url: str, dest: str) -> str:
    """Download url to dest atomically; a failure writes nothing."""
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    part = dest + ".part"
    try:
        with urllib.request.urlopen(request, timeout=120) as response, \
                open(part, "wb") as out:
            while True:
                chunk = response.read(1 << 16)
                if not chunk:
                    break
                out.write(chunk)
    except urllib.error.URLError as exc:
        if os.path.exists(part):
            os.remove(part)
        raise SystemExit("cannot fetch %s (%s). Offline? Nothing written."
                         % (url, getattr(exc, "reason", exc)))
    os.replace(part, dest)
    return dest


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", default=os.path.join("data", "dms",
                                                     "3bnc117_101074"))
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    for name, url in FILES.items():
        dest = os.path.join(args.out_dir, name)
        if os.path.exists(dest) and not args.force:
            print("cached: %s" % dest)
            continue
        fetch(url, dest)
        print("wrote %s (%d bytes)" % (dest, os.path.getsize(dest)))


if __name__ == "__main__":
    main()
