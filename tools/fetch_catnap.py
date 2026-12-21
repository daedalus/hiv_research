#!/usr/bin/env python3
"""Fetch the CATNAP neutralisation database and build a Track 3 matrix.

Question: Track 3 currently ranks bnAb combinations on a synthetic panel.
CATNAP (LANL) publishes every IC50/IC80/ID50 measurement, so the ranking can
run on real data instead.

Model: the raw assay table is long format (antibody, virus, study, IC50). We
keep it verbatim, then write a normalised IC50 table and a wide bnAb x strain
matrix that `src.bnab_coverage.load_matrix` accepts. Replicate measurements of
the same pair are collapsed with the geometric mean, as CATNAP itself does.
Censored values keep their bound ("<.05" -> 0.05, ">50" -> 50) and the
censoring flag is kept in the long table. An unmeasured pair stays NA - it is
never filled with a resistance value.

Source: the live LANL site first; when it is under maintenance (as on
2026-12-18) the pinned Wayback snapshots of the same download.cgi files are
used. The snapshot date is written to PROVENANCE.txt, so a real matrix is
never mistaken for the current release.

Usage:
    python tools/fetch_catnap.py [--source auto|live|archive]
        [--snapshot 2024|2020] [--outdir DIR] [--force]

Outputs (data/catnap/, gitignored):
    raw/{assay,abs,viruses}.txt     the downloaded tables, verbatim
    ic50_long.csv                  one row per measurement, metadata joined
    panel_matrix.csv               bnAb x strain IC50 matrix (NA = unmeasured)
    PROVENANCE.txt                 URL and fetch time per file
"""
import argparse
import csv
import datetime as dt
import math
import os
import re
import sys
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.bnab_coverage import Panel, save_matrix  # noqa: E402

import numpy as np  # noqa: E402

OUTDIR = os.path.join("data", "catnap")
KINDS = ("assay", "abs", "viruses", "virseqs_aa")
LIVE_PAGE = "https://hiv.lanl.gov/components/sequence/HIV/neutralization/download_db.comp"
MAINTENANCE_MARKER = "under maintenance"
LINK_RE = re.compile(r'href="([^"]*(?:assay|abs|viruses)_(\d{4}-\d{2}-\d{2})\.txt[^"]*)"')
USER_AGENT = "hiv_research-fetch/1.0 (+https://github.com/daedalus/hiv_research)"
# Pinned Wayback snapshots (raw `id_` content) of the LANL download.cgi files,
# used only when the live site serves its maintenance page. The 2020 snapshot
# predates the 2024 one and lets the Track 3b analysis be replicated on an
# earlier release of the same database.
_WAYBACK = ("https://web.archive.org/web/{stamp}id_/"
            "https://www.hiv.lanl.gov/cgi-bin/common_code/download.cgi"
            "?/scratch/NEUTRALIZATION/{file}")
ARCHIVE = {
    "2024": {
        "assay": ("2024-09-29", _WAYBACK.format(stamp="20240929223559", file="assay.txt")),
        "abs": ("2024-05-27", _WAYBACK.format(stamp="20240527180514", file="abs.txt")),
        "viruses": ("2024-09-29", _WAYBACK.format(stamp="20240929161831", file="viruses.txt")),
        # nearest capture of the sequence file; Wayback redirects if the stamp drifts
        "virseqs_aa": ("2024-05-27", _WAYBACK.format(stamp="20240527", file="virseqs_aa.fasta")),
    },
    "2020": {
        "assay": ("2020-10-25", _WAYBACK.format(stamp="20201025014355", file="assay.txt")),
        "abs": ("2020-10-28", _WAYBACK.format(stamp="20201028140940", file="abs.txt")),
        "viruses": ("2020-10-22", _WAYBACK.format(stamp="20201022004657", file="viruses.txt")),
        "virseqs_aa": ("2020-10-22", _WAYBACK.format(stamp="20201022", file="virseqs_aa.fasta")),
    },
    # the latest archived release: newer than 2024 and still cumulative
    "2025": {
        "assay": ("2025-04-15", _WAYBACK.format(stamp="20250415130530", file="assay.txt")),
        "abs": ("2025-04-15", _WAYBACK.format(stamp="20250415130548", file="abs.txt")),
        "viruses": ("2025-04-15", _WAYBACK.format(stamp="20250415130542", file="viruses.txt")),
        "virseqs_aa": ("2025-04-15", _WAYBACK.format(stamp="20250415", file="virseqs_aa.fasta")),
    },
}
# CATNAP's smallest allowed value (its docs): the floor for a log mean.
MIN_POSITIVE = 1e-5


def fetch(url: str, timeout: int = 120) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def is_maintenance(payload: bytes) -> bool:
    return MAINTENANCE_MARKER in payload[:4096].decode("utf-8", "replace").lower()


def live_urls() -> dict[str, str]:
    """Latest dated file per kind from the live download page."""
    html = fetch(LIVE_PAGE).decode("utf-8", "replace")
    if MAINTENANCE_MARKER in html.lower():
        raise RuntimeError("LANL download page is under maintenance")
    latest: dict[str, tuple[str, str]] = {}
    for href, kind, day in LINK_RE.findall(html):
        if kind not in latest or day > latest[kind][0]:
            latest[kind] = (day, href)
    missing = [k for k in KINDS if k not in latest]
    if missing:
        raise RuntimeError(f"no live download link for {missing}")
    return {k: _absolute(v[1]) for k, v in latest.items()}


def _absolute(href: str) -> str:
    if href.startswith("//"):
        return "https:" + href
    if href.startswith("/"):
        return "https://hiv.lanl.gov" + href
    if href.startswith("http://"):
        return "https://" + href[len("http://"):]
    return href


DEFAULT_SNAPSHOT = "2024"


def fetch_raw(kind: str, source: str, outdir: str, force: bool,
              snapshot: str = DEFAULT_SNAPSHOT) -> tuple[str, str, str]:
    """Download one table; returns (path, url, source label). Cached unless forced."""
    # the default snapshot keeps the plain name; others get their own cache
    name = f"{kind}.txt" if snapshot == DEFAULT_SNAPSHOT else f"{snapshot}_{kind}.txt"
    path = os.path.join(outdir, "raw", name)
    if os.path.exists(path) and not force:
        return path, "cached", "cache"
    urls = {}
    if source in ("auto", "live"):
        try:
            urls = live_urls()
        except (OSError, RuntimeError) as exc:
            if source == "live":
                raise
            print(f"live CATNAP unavailable ({exc}); using pinned snapshots")
    if kind in urls:
        url, label = urls[kind], "live"
    elif source in ("auto", "archive"):
        day, url = ARCHIVE[snapshot][kind]
        label = f"archive {snapshot} ({day})"
    else:
        raise RuntimeError(f"no source for {kind}")
    payload = fetch(url)
    if is_maintenance(payload):
        raise RuntimeError(f"{url} served the maintenance page")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as fh:
        fh.write(payload)
    return path, url, label


def read_tsv(path: str) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def parse_ic50(token: str) -> tuple[float, str]:
    """'<.05' -> (0.05, 'lt'), '>50' -> (50.0, 'gt'), '2.3' -> (2.3, 'eq')."""
    token = token.strip()
    if not token:
        return math.nan, ""
    if token[0] == "<":
        return float(token[1:]), "lt"
    if token[0] == ">":
        return float(token[1:]), "gt"
    return float(token), "eq"


def geomean(values: list[float]) -> float:
    logs = [math.log(max(v, MIN_POSITIVE)) for v in values]
    return math.exp(sum(logs) / len(logs))


def binding_type(meta: dict) -> str:
    """Binding type under either CATNAP column name (the 2020 file uses 'Type')."""
    return meta.get("Binding Type") or meta.get("Type") or "unknown"


def long_rows(assay: list[dict], abs_meta: dict[str, dict],
              virus_meta: dict[str, dict], field: str = "IC50") -> list[dict]:
    """One row per assay measurement, with the relevant metadata joined in."""
    out = []
    for r in assay:
        ic50, censoring = parse_ic50(r.get(field, ""))
        if not censoring:
            continue
        ab, virus = r["Antibody"], r["Virus"]
        out.append({
            "antibody": ab, "virus": virus,
            field.lower(): ic50, "censoring": censoring,
            "binding_class": binding_type(abs_meta.get(ab, {})),
            "virus_subtype": virus_meta.get(virus, {}).get("Subtype", ""),
            "virus_tier": virus_meta.get(virus, {}).get("Tier", ""),
            "reference": r.get("Reference", ""),
            "pubmed_id": r.get("Pubmed ID", ""),
        })
    return sorted(out, key=lambda r: (r["antibody"], r["virus"]))


def virus_name(row: dict) -> str:
    return row.get("---Virus name") or row.get("Virus name") or ""


def write_long(rows: list[dict], path: str, field: str = "ic50") -> None:
    fields = ["antibody", "virus", field, "censoring", "binding_class",
              "virus_subtype", "virus_tier", "reference", "pubmed_id"]
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_matrix(rows: list[dict], path: str, field: str = "ic50") -> Panel:
    """Wide bnAb x strain matrix, replicate pairs collapsed to a geomean."""
    pairs: dict[tuple[str, str], list[float]] = {}
    for r in rows:
        pairs.setdefault((r["antibody"], r["virus"]), []).append(r[field])
    bnabs = sorted({ab for ab, _ in pairs})
    strains = sorted({strain for _, strain in pairs})
    classes = {r["antibody"]: r["binding_class"] for r in rows}
    col = {s: j for j, s in enumerate(strains)}
    ic50 = np.full((len(bnabs), len(strains)), np.nan)
    for i, ab in enumerate(bnabs):
        for (ab2, strain), values in pairs.items():
            if ab2 == ab:
                ic50[i, col[strain]] = geomean(values)
    n_classes = len({classes[ab] for ab in bnabs})
    panel = Panel(bnabs, [classes[ab] for ab in bnabs], strains, ic50,
                  np.zeros((len(strains), n_classes), bool))
    save_matrix(panel, path)
    return panel


def write_provenance(sources: dict[str, tuple[str, str]], outdir: str) -> None:
    path = os.path.join(outdir, "PROVENANCE.txt")
    now = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
    with open(path, "a") as fh:
        fh.write(f"# fetch {now}\n")
        for kind, (url, label) in sources.items():
            fh.write(f"{kind}\t{label}\t{url}\n")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--source", choices=("auto", "live", "archive"), default="auto")
    ap.add_argument("--snapshot", choices=tuple(ARCHIVE), default=DEFAULT_SNAPSHOT,
                    help="Wayback release to use when the live site is down")
    ap.add_argument("--outdir", default=OUTDIR)
    ap.add_argument("--assay-field", choices=("IC50", "IC80", "ID50"),
                    default="IC50", help="assay column to turn into the matrix")
    ap.add_argument("--force", action="store_true", help="re-download cached files")
    args = ap.parse_args()
    os.makedirs(os.path.join(args.outdir, "raw"), exist_ok=True)

    paths, sources = {}, {}
    for kind in KINDS:
        path, url, label = fetch_raw(kind, args.source, args.outdir, args.force,
                                    args.snapshot)
        paths[kind] = path
        sources[kind] = (url, label)
        print(f"{kind}: {label}")
    write_provenance(sources, args.outdir)

    assay = read_tsv(paths["assay"])
    abs_meta = {r["Name"]: r for r in read_tsv(paths["abs"])}
    virus_meta = {virus_name(r): r for r in read_tsv(paths["viruses"])}
    rows = long_rows(assay, abs_meta, virus_meta, field=args.assay_field)
    suffix = "" if args.assay_field == "IC50" else f"_{args.assay_field.lower()}"
    long_path = os.path.join(args.outdir, f"ic50{suffix}_long.csv")
    matrix_path = os.path.join(args.outdir, f"panel_matrix{suffix}.csv")
    write_long(rows, long_path, field=args.assay_field.lower())
    panel = write_matrix(rows, matrix_path, field=args.assay_field.lower())

    measured = np.isfinite(panel.ic50)
    print(f"{len(panel.bnabs)} bnAbs x {len(panel.strains)} strains, "
          f"{int(measured.sum())} measured cells "
          f"({measured.mean():.1%} of the matrix), rest NA")
    print(f"wrote {long_path}, {matrix_path}")


if __name__ == "__main__":
    main()
