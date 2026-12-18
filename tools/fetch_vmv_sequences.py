#!/usr/bin/env python3
"""Fetch Visna-maedi virus nucleotide sequences from NCBI into data/vmv/.

Downloads every nuccore record for the Visna-maedi virus taxon (txid 11741)
as FASTA, a per-record summary table (accession, length, title) and the
GenBank flat files of the RefSeq records (the annotated reference genomes).
Results are cached: rerun with --force to refresh.

Usage:
  fetch_vmv_sequences.py [--out-dir data/vmv] [--taxid 11741] [--force]

Outputs:
  data/vmv/vmv_nuccore.fasta    all records, FASTA
  data/vmv/vmv_accessions.tsv   accession<TAB>length<TAB>title
  data/vmv/vmv_refseq.gb       RefSeq records, GenBank flat file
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
BATCH = 100          # ids per efetch request
RATE_SLEEP = 0.4     # stay under the 3 requests/s limit without an API key


def _request(endpoint, params):
    """GET one E-utilities endpoint and return the body as text."""
    query = urllib.parse.urlencode(params)
    url = "%s/%s?%s" % (EUTILS, endpoint, query)
    try:
        with urllib.request.urlopen(url, timeout=60) as fh:
            return fh.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as exc:
        raise SystemExit("NCBI %s failed: HTTP %d for %s" % (endpoint, exc.code, url))
    except urllib.error.URLError as exc:
        raise SystemExit(
            "NCBI %s unreachable (%s). Offline? Nothing was written."
            % (endpoint, exc.reason))


def common_params(args):
    return {"tool": TOOL, "email": args.email}


def search_ids(args, term):
    """Return every nuccore id matching term."""
    ids, retstart = [], 0
    while True:
        text = _request("esearch.fcgi", dict(
            db="nuccore", term=term, retmode="json", retmax=500,
            retstart=retstart, **common_params(args)))
        result = json.loads(text)["esearchresult"]
        ids.extend(result["idlist"])
        retstart += len(result["idlist"])
        if retstart >= int(result["count"]) or not result["idlist"]:
            return ids
        time.sleep(RATE_SLEEP)


def summaries(args, ids):
    """id -> (accession, length, title) from esummary."""
    rows = {}
    for start in range(0, len(ids), BATCH):
        chunk = ids[start:start + BATCH]
        text = _request("esummary.fcgi", dict(
            db="nuccore", id=",".join(chunk), retmode="json", **common_params(args)))
        for uid, rec in json.loads(text)["result"].items():
            if uid == "uids":
                continue
            accession = rec.get("caption") or rec.get("accessionversion", "")
            if rec.get("version"):
                accession = "%s.%s" % (accession, rec["version"])
            rows[uid] = (accession, int(rec.get("slen", 0)), rec.get("title", ""))
        time.sleep(RATE_SLEEP)
    return rows


def efetch_text(args, ids, rettype, retmode="text"):
    """Concatenated efetch output for ids, request by request."""
    parts = []
    for start in range(0, len(ids), BATCH):
        chunk = ids[start:start + BATCH]
        parts.append(_request("efetch.fcgi", dict(
            db="nuccore", id=",".join(chunk), rettype=rettype,
            retmode=retmode, **common_params(args))))
        time.sleep(RATE_SLEEP)
    return "".join(parts)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", default="data/vmv")
    ap.add_argument("--taxid", default="11741",
                    help="NCBI taxonomy id (default: 11741, Visna-maedi virus)")
    ap.add_argument("--email", default=os.environ.get("NCBI_EMAIL", "unknown@example.org"),
                    help="contact email for NCBI (or set NCBI_EMAIL)")
    ap.add_argument("--force", action="store_true", help="refetch even if cached")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    fasta_path = os.path.join(args.out_dir, "vmv_nuccore.fasta")
    table_path = os.path.join(args.out_dir, "vmv_accessions.tsv")
    refseq_path = os.path.join(args.out_dir, "vmv_refseq.gb")
    if os.path.exists(fasta_path) and not args.force:
        print("cached: %s (use --force to refetch)" % fasta_path)
        return

    term = "txid%s[Organism]" % args.taxid
    ids = search_ids(args, term)
    if not ids:
        sys.exit("no nuccore records for %s" % term)
    print("%s: %d nucleotide records" % (term, len(ids)))

    rows = summaries(args, ids)
    with open(table_path, "w") as fh:
        fh.write("accession\tlength\ttitle\n")
        for uid in ids:
            accession, length, title = rows[uid]
            fh.write("%s\t%d\t%s\n" % (accession, length, title))

    with open(fasta_path, "w") as fh:
        fh.write(efetch_text(args, ids, "fasta"))

    refseq_ids = search_ids(args, term + " AND refseq[filter]")
    with open(refseq_path, "w") as fh:
        if refseq_ids:
            fh.write(efetch_text(args, refseq_ids, "gb"))

    total = sum(r[1] for r in rows.values())
    print("wrote %s (%d records, %d nt), %s, %s (%d RefSeq)"
          % (fasta_path, len(ids), total, table_path, refseq_path, len(refseq_ids)))


if __name__ == "__main__":
    main()
