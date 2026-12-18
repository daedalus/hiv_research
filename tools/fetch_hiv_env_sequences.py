#!/usr/bin/env python3
"""Fetch HIV-1 Env nucleotide sequences and the HXB2 record from NCBI.

Downloads up to --retmax nuccore records for HIV-1 (txid 11676) carrying the
env gene with a substantial length, plus the HXB2 (NC_001802.1) GenBank
record used to extract reference codons. Results are cached: rerun with
--force to refresh.

Usage:
  fetch_hiv_env_sequences.py [--out-dir data/hiv_env_nt] [--retmax 300] [--force]

Outputs:
  data/hiv_env_nt/hiv1_env_nuccore.fasta   Env nucleotide records, FASTA
  data/hiv_env_nt/hiv1_env_accessions.tsv  accession<TAB>length<TAB>title
  data/hiv_env_nt/hxb2.gb                 HXB2 (NC_001802.1), GenBank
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
TERM = "txid11676[Organism] AND env[Gene] AND 800:3000[SLEN]"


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


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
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
    fasta = os.path.join(args.out_dir, "hiv1_env_nuccore.fasta")
    if os.path.exists(fasta) and not args.force:
        print("cached: %s (use --force to refetch)" % fasta)
        return

    text = _request("esearch.fcgi", dict(
        db="nuccore", term=TERM, retmode="json", retmax=args.retmax, **params))
    ids = spread_ids(params, TERM, args.retmax, args.chunks)
    if not ids:
        sys.exit("no nuccore records for %r" % TERM)
    print("%s: fetching %d records" % (TERM, len(ids)))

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
    with open(os.path.join(args.out_dir, "hiv1_env_accessions.tsv"), "w") as fh:
        fh.write("accession\tlength\ttitle\n")
        for uid in ids:
            accession, length, title = rows[uid]
            fh.write("%s\t%d\t%s\n" % (accession, length, title))

    hxb2 = os.path.join(args.out_dir, "hxb2.gb")
    with open(hxb2, "w") as fh:
        fh.write(_request("efetch.fcgi", dict(
            db="nuccore", id="NC_001802.1", rettype="gb", retmode="text",
            **params)))
    total = sum(rows[uid][1] for uid in ids)
    print("wrote %s (%d records, %d nt), %s" % (fasta, len(ids), total, hxb2))


if __name__ == "__main__":
    main()
