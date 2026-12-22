#!/usr/bin/env python3
"""Fetch the LANL HIV-DB Nextstrain trees and extract a per-strain panel.

The Nextstrain group LANL-HIV-DB serves Auspice JSON trees for HIV env, gag,
pol and genome (built from LANL HIV database sequences, last updated 2023-12).
Each tip carries node attributes: subtype, country, region, sampling year,
num_date and the accession. The payload is 68-260 MB of nested tree JSON, so
it is parsed with an object_hook that collapses interior nodes as soon as
their children are read: memory stays at the raw text plus one small record
per tip, instead of the whole tree as Python dicts.

Usage:
    fetch_nextstrain_lanl.py [--dataset {env,gag,pol,genome}]
                             [--out-dir data/nextstrain_lanl] [--force]

Outputs:
    data/nextstrain_lanl/<dataset>.json       raw Auspice JSON (cache)
    data/nextstrain_lanl/<dataset>_panel.tsv  strain, subtype, country,
                                             region, year, num_date
"""
import argparse
import json
import os
import urllib.error
import urllib.request

BASE = "https://nextstrain.org/charon/getDataset?prefix=/groups/LANL-HIV-DB/HIV/"
DATASETS = ("env", "gag", "pol", "genome")
PANEL_COLUMNS = ("strain", "subtype", "country", "region", "year", "num_date")
TIMEOUT = 300  # seconds; the genome payload is ~260 MB


def dataset_url(dataset: str) -> str:
    return BASE + dataset


def _value(attrs: dict, key: str):
    """Plain value of an Auspice attribute ({"value": ...}), or None."""
    attr = attrs.get(key) or {}
    return attr.get("value")


def _collapse(d: dict):
    """object_hook: keep tip metadata, collapse interior nodes to children.

    Every other object (meta, node_attrs, confidence dicts, mutations) is
    returned unchanged; only tree nodes carry both "name" and "node_attrs".
    """
    if "node_attrs" not in d or "name" not in d:
        return d
    children = d.get("children")
    if children:
        return {"children": children}
    return {"name": d["name"], "attrs": d["node_attrs"]}


def extract_tips(text: str) -> list[dict]:
    """Tip records ({"name", "attrs"}) from Auspice JSON text.

    json.loads still scans the whole payload, but each subtree is replaced by
    a summary as soon as it completes, so the tree never exists in memory.
    """
    parsed = json.loads(text, object_hook=_collapse)
    if not isinstance(parsed, dict) or "tree" not in parsed:
        raise ValueError("not an Auspice dataset: no tree in the JSON")
    tips, stack = [], [parsed["tree"]]
    while stack:
        node = stack.pop()
        children = node.get("children")
        if children:
            stack.extend(reversed(children))
        else:
            tips.append(node)
    return tips


def panel_rows(tips: list[dict]) -> list[dict]:
    """One flat row per tip, missing fields as empty strings.

    `year` is the explicit "Sampling year" attribute when Nextstrain has it,
    else the integer part of the decimal `num_date` estimate.
    """
    rows = []
    for tip in tips:
        attrs = tip["attrs"]
        date = _value(attrs, "num_date")
        year = _value(attrs, "Sampling year")
        rows.append({
            "strain": tip["name"],
            "subtype": _value(attrs, "subtype") or "",
            "country": _value(attrs, "country") or "",
            "region": _value(attrs, "region") or "",
            "year": int(year if year is not None else date) if (year is not None
                                                               or date is not None) else "",
            "num_date": date if date is not None else "",
        })
    return rows


def write_panel(rows: list[dict], path: str) -> None:
    with open(path, "w") as fh:
        fh.write("\t".join(PANEL_COLUMNS) + "\n")
        for row in rows:
            fh.write("\t".join(
                f"{row[c]:.6f}" if c == "num_date" and isinstance(row[c], float)
                else str(row[c]) for c in PANEL_COLUMNS) + "\n")


def _download(dataset: str, path: str, opener) -> bytes:
    """Fetch the dataset bytes, write the raw cache, fail clearly offline."""
    try:
        with opener(dataset_url(dataset), timeout=TIMEOUT) as resp:
            payload = resp.read()
    except urllib.error.HTTPError as exc:
        raise SystemExit("Nextstrain %s failed: HTTP %d" % (dataset, exc.code))
    except urllib.error.URLError as exc:
        raise SystemExit("Nextstrain unreachable (%s). Offline? Nothing written."
                         % exc.reason)
    with open(path, "wb") as fh:
        fh.write(payload)
    return payload


def fetch_dataset(dataset: str, out_dir: str, force: bool = False,
                  opener=None) -> None:
    """Download (or reuse the cached JSON of) one dataset and write its panel."""
    opener = opener or urllib.request.urlopen
    raw = os.path.join(out_dir, dataset + ".json")
    panel = os.path.join(out_dir, dataset + "_panel.tsv")
    if os.path.exists(panel) and not force:
        print("cached: %s (use --force to refetch)" % panel)
        return
    if os.path.exists(raw) and not force:
        text = open(raw, encoding="utf-8").read()
    else:
        text = _download(dataset, raw, opener).decode("utf-8")
    rows = panel_rows(extract_tips(text))
    write_panel(rows, panel)
    print("wrote %s (%d strains, %d with a subtype)"
          % (panel, len(rows), sum(1 for r in rows if r["subtype"])))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dataset", choices=DATASETS, default="env")
    ap.add_argument("--out-dir", default=os.path.join("data", "nextstrain_lanl"))
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    fetch_dataset(args.dataset, args.out_dir, args.force)


if __name__ == "__main__":
    main()
