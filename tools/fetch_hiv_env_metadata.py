#!/usr/bin/env python3
"""Fetch subtype/country/date metadata for the cached HIV-1 Env records.

Reads the accessions from data/hiv_env_nt/hiv1_env_accessions.tsv (written by
tools/fetch_hiv_env_sequences.py), downloads the GenBank records once,
parses the source-feature qualifiers and the definition line, and writes the
metadata table used for subtype-stratified Env conservation. This is the
GenBank alternative to LANL-curated downloads, which need an account.

Usage:
    fetch_hiv_env_metadata.py [--out-dir data/hiv_env_nt] [--force]

Outputs:
    data/hiv_env_nt/hiv1_env_metadata.tsv
        accession<TAB>length<TAB>subtype<TAB>country<TAB>collection_date<TAB>isolate
"""
import argparse
import io
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request

from Bio import SeqIO

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOOL = "hiv_research_vmv_fetch"
BATCH = 100
RATE_SLEEP = 0.4
SUBTYPE_RE = re.compile(r"subtype[:\s]+([A-Z0-9_]+)", re.IGNORECASE)


def _request(endpoint, params):
    url = "%s/%s?%s" % (EUTILS, endpoint, urllib.parse.urlencode(params))
    try:
        with urllib.request.urlopen(url, timeout=120) as fh:
            return fh.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as exc:
        raise SystemExit("NCBI %s failed: HTTP %d" % (endpoint, exc.code))
    except urllib.error.URLError as exc:
        raise SystemExit("NCBI %s unreachable (%s). Offline? Nothing written."
                         % (endpoint, exc.reason))


def metadata_for(accession, record):
    """(subtype, country, collection_date, isolate) for one GenBank record."""
    country = date = isolate = ""
    note = ""
    for feature in record.features:
        if feature.type != "source":
            continue
        q = feature.qualifiers
        country = (q.get("country", [""])[0]
                   or q.get("geo_loc_name", [""])[0])
        date = q.get("collection_date", [""])[0]
        isolate = q.get("isolate", [""])[0]
        note = " ".join(q.get("note", []))
    match = SUBTYPE_RE.search(note + " " + record.description)
    subtype = match.group(1) if match else ""
    return subtype, country, date, isolate


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", default="data/hiv_env_nt")
    ap.add_argument("--email", default=os.environ.get("NCBI_EMAIL",
                                                      "unknown@example.org"))
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    out = os.path.join(args.out_dir, "hiv1_env_metadata.tsv")
    if os.path.exists(out) and not args.force:
        print("cached: %s (use --force to refetch)" % out)
        return
    accessions = [line.split("\t")[0] for line in
                  open(os.path.join(args.out_dir,
                                    "hiv1_env_accessions.tsv")).read().splitlines()[1:]]
    fasta = os.path.join(args.out_dir, "hiv1_env_nuccore.fasta")
    if os.path.exists(fasta):
        # the FASTA is the authoritative cached set; the TSV can lag a refetch
        accessions = [r.id for r in SeqIO.parse(fasta, "fasta")]
    rows = []
    for start in range(0, len(accessions), BATCH):
        chunk = accessions[start:start + BATCH]
        text = _request("efetch.fcgi", {
            "db": "nuccore", "id": ",".join(chunk), "rettype": "gb",
            "retmode": "text", "tool": TOOL, "email": args.email})
        for record in SeqIO.parse(io.StringIO(text), "genbank"):
            rows.append((record.id, len(record), *metadata_for(record.id, record)))
        time.sleep(RATE_SLEEP)
    with open(out, "w") as fh:
        fh.write("accession\tlength\tsubtype\tcountry\tcollection_date\tisolate\n")
        for row in rows:
            fh.write("\t".join(str(x) for x in row) + "\n")
    have = sum(1 for r in rows if r[2])
    print("wrote %s (%d records, %d with a subtype)" % (out, len(rows), have))


if __name__ == "__main__":
    main()
