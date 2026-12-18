#!/usr/bin/env python3
"""Fetch the Stanford HIVdb genotype-phenotype datasets.

Question: resistance analyses (Track 1d/1e) need in vitro susceptibility
labels, and HIVdb publishes them per drug class.

Model: each drug class is one TSV from the HIVdb API: one row per isolate,
one column per drug (fold resistance) plus the mutation list. Files are kept
verbatim - parsing belongs to the consumer.

Usage:
    python tools/fetch_hivdb.py [--classes PI NRTI NNRTI INI CAI]
        [--unfiltered] [--out-dir data/hivdb] [--force]

Outputs (data/hivdb/, gitignored):
    hivdb_genopheno_<class>_filtered.tsv   high-quality filtered sets
    hivdb_genopheno_<class>_all.tsv        complete unfiltered sets
"""
import argparse
import os
import urllib.error
import urllib.parse
import urllib.request

API = "https://hivdb.stanford.edu/HIVDB3/api/v1/genopheno-dataset/download"
CLASSES = ("PI", "NRTI", "NNRTI", "INI", "CAI")
USER_AGENT = "hiv_research-fetch/1.0"


def dataset_url(drug_class: str, filtered: bool = True) -> str:
    """API URL for one drug class; filtered selects the high-quality subset."""
    query = urllib.parse.urlencode(
        {"drug_class": drug_class, "filtered": str(filtered).lower()})
    return API + "?" + query


def dataset_name(drug_class: str, filtered: bool = True) -> str:
    """Cache filename; the filter flag is in the name so both sets coexist."""
    return "hivdb_genopheno_%s_%s.tsv" % (
        drug_class.lower(), "filtered" if filtered else "all")


def looks_like_dataset(payload: bytes) -> bool:
    """True when the payload is the TSV table (its header starts with SeqID)."""
    return payload[:200].decode("utf-8", "replace").startswith("SeqID\t")


def fetch(url: str, dest: str, opener=urllib.request.urlopen) -> str:
    """Download and validate url into dest atomically; a failure writes nothing."""
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with opener(request, timeout=120) as response:
            payload = response.read()
    except urllib.error.URLError as exc:
        raise SystemExit("cannot fetch %s (%s). Offline? Nothing written."
                         % (url, getattr(exc, "reason", exc)))
    # an error page must never be cached as if it were the dataset
    if not looks_like_dataset(payload):
        raise SystemExit("unexpected payload from %s: %.80r" % (url, payload))
    part = dest + ".part"
    try:
        with open(part, "wb") as out:
            out.write(payload)
        os.replace(part, dest)
    finally:
        if os.path.exists(part):
            os.remove(part)
    return dest


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--classes", nargs="+", choices=CLASSES, default=list(CLASSES))
    ap.add_argument("--unfiltered", action="store_true",
                    help="fetch the complete unfiltered sets instead")
    ap.add_argument("--out-dir", default=os.path.join("data", "hivdb"))
    ap.add_argument("--force", action="store_true", help="re-download cached files")
    args = ap.parse_args()

    filtered = not args.unfiltered
    for drug_class in args.classes:
        dest = os.path.join(args.out_dir, dataset_name(drug_class, filtered))
        if os.path.exists(dest) and not args.force:
            print("cached: %s (use --force to refetch)" % dest)
            continue
        os.makedirs(args.out_dir, exist_ok=True)
        fetch(dataset_url(drug_class, filtered), dest)
        print("wrote %s (%d bytes)" % (dest, os.path.getsize(dest)))


if __name__ == "__main__":
    main()
