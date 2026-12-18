#!/usr/bin/env python3
"""Fetch HIV Env nucleotide sequences and reference records from NCBI.

Downloads up to --retmax nuccore records for the selected HIV type(s)
carrying the env gene with a substantial length, plus each type's RefSeq
reference record used to extract reference codons (HXB2 for HIV-1, the
HIV-2 reference for HIV-2). HIV has two types - there is no HIV-3.
Results are cached per type: rerun with --force to refresh.

Usage:
  fetch_hiv_env_sequences.py [--hiv {1,2,both}] [--out-dir data/hiv_env_nt]
                             [--retmax 300] [--force]

Outputs (per fetched type):
  data/hiv_env_nt/<prefix>_env_nuccore.fasta   Env nucleotide records, FASTA
  data/hiv_env_nt/<prefix>_env_accessions.tsv  accession<TAB>length<TAB>title
  data/hiv_env_nt/<ref_name>                   reference record, GenBank
                                              (hxb2.gb for HIV-1, hiv2.gb for HIV-2)
"""
import argparse
import json
import os
import sys
import time
import urllib.parse
import urllib.request


EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOOL = "hiv_research_vmv_fetch"
BATCH = 100
RATE_SLEEP = 0.4
TERM = "txid%d[Organism] AND env[Gene] AND 800:3000[SLEN]"
HIV_TYPES = {
    "1": {"taxid": 11676, "ref": "NC_001802.1", "prefix": "hiv1",
          "ref_name": "hxb2.gb"},
    "2": {"taxid": 11709, "ref": "NC_001722.1", "prefix": "hiv2",
          "ref_name": "hiv2.gb"},
}


def selected_types(choice):
    """Type keys to fetch: every type for 'both', else the single choice."""
    return list(HIV_TYPES) if choice == "both" else [choice]


def _request(endpoint, params):
    query = urllib.parse.urlencode(params)
    url = "%s/%s?%s" % (EUTILS, endpoint, query)
    try:
        with urllib.request.urlopen(url, timeout=60) as fh:
            return fh.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as exc:
        raise SystemExit("NCBI %s failed: HTTP %d" % (endpoint, exc.code))
    except urllib.error.URLError as exc:
        raise SystemExit("NCBI %s unreachable (%s). Offline? Nothing written."
                         % (endpoint, exc.reason))


def spread_ids(params, term, total, chunks):
    """Ids sampled evenly across the whole esearch result set.

    Taking the first N hits returns one recent submission block (e.g. a
    single outbreak's near-identical clones); spreading the draws across
    retstart gives a diverse sample.
    """
    text = _request("esearch.fcgi", dict(
        db="nuccore", term=term, retmode="json", retmax=0, **params))
    count = int(json.loads(text)["esearchresult"]["count"])
    per = max(1, total // chunks)
    ids = []
    for i in range(chunks):
        retstart = max(0, min(int(count * (i + 0.5) / chunks) - per // 2,
                             count - per))
        text = _request("esearch.fcgi", dict(
            db="nuccore", term=term, retmode="json", retmax=per,
            retstart=retstart, **params))
        ids.extend(json.loads(text)["esearchresult"]["idlist"])
        time.sleep(RATE_SLEEP)
    return list(dict.fromkeys(ids))


def fetch_type(key, args, params):
    """Fetch one HIV type's Env records and reference, unless cached."""
    cfg = HIV_TYPES[key]
    term = TERM % cfg["taxid"]
    fasta = os.path.join(args.out_dir, cfg["prefix"] + "_env_nuccore.fasta")
    if os.path.exists(fasta) and not args.force:
        print("cached: %s (use --force to refetch)" % fasta)
        return

    ids = spread_ids(params, term, args.retmax, args.chunks)
    if not ids:
        sys.exit("no nuccore records for %r" % term)
    print("%s: fetching %d records" % (term, len(ids)))

    rows = {}
    for start in range(0, len(ids), BATCH):
        chunk = ids[start:start + BATCH]
        text = _request("esummary.fcgi", dict(
            db="nuccore", id=",".join(chunk), retmode="json", **params))
        for uid, rec in json.loads(text)["result"].items():
            if uid == "uids":
                continue
            rows[uid] = (rec.get("caption", ""), int(rec.get("slen", 0)),
                         rec.get("title", ""))
        time.sleep(RATE_SLEEP)

    with open(fasta, "w") as fh:
        for start in range(0, len(ids), BATCH):
            chunk = ids[start:start + BATCH]
            fh.write(_request("efetch.fcgi", dict(
                db="nuccore", id=",".join(chunk), rettype="fasta",
                retmode="text", **params)))
            time.sleep(RATE_SLEEP)
    accessions = os.path.join(args.out_dir,
                              cfg["prefix"] + "_env_accessions.tsv")
    with open(accessions, "w") as fh:
        fh.write("accession\tlength\ttitle\n")
        for uid in ids:
            accession, length, title = rows[uid]
            fh.write("%s\t%d\t%s\n" % (accession, length, title))

    ref = os.path.join(args.out_dir, cfg["ref_name"])
    with open(ref, "w") as fh:
        fh.write(_request("efetch.fcgi", dict(
            db="nuccore", id=cfg["ref"], rettype="gb", retmode="text",
            **params)))
    total = sum(rows[uid][1] for uid in ids)
    print("wrote %s (%d records, %d nt), %s" % (fasta, len(ids), total, ref))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--hiv", choices=("1", "2", "both"), default="1",
                    help="HIV type(s) to fetch (default: 1)")
    ap.add_argument("--out-dir", default="data/hiv_env_nt")
    ap.add_argument("--retmax", type=int, default=300)
    ap.add_argument("--chunks", type=int, default=10,
                    help="number of evenly spaced draws across the result set")
    ap.add_argument("--email", default=os.environ.get("NCBI_EMAIL",
                                                      "unknown@example.org"))
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    params = {"tool": TOOL, "email": args.email}
    os.makedirs(args.out_dir, exist_ok=True)
    for key in selected_types(args.hiv):
        fetch_type(key, args, params)


if __name__ == "__main__":
    main()
