"""Audit deposited data for duplicated series and keep a provenance manifest.

Question: published analyses rest on deposited spreadsheets, and the same
numbers can reappear across files and figures disguised by affine
transformations (Pachter 2026, "The unreasonable effectiveness of affine
transformations"). Which of our fetched datasets are internally duplicated,
and which upstream release does each file actually come from?

Model: a column is a series of numbers with gaps. Two series are affine
duplicates when y = a*x + b at every position where both have a value; the map
is fitted on the widest-spread common pair and verified on all the others.
Other detectors are the post's: values repeated across columns, products of
paired columns that are constant (a mean x SE artifact), and values shared
between files. The manifest records sha256, size, source URL and note per file,
so a result can be tied to one upstream release.

Usage:
    python tools/data_integrity_check.py check FILE [FILE ...] [--tol T] [--null N]
    python tools/data_integrity_check.py product FILE A B [--tol T]
    python tools/data_integrity_check.py shift PATH:COLUMN PATH:COLUMN [--min-run K]
    python tools/data_integrity_check.py segments PATH:COLUMN PATH:COLUMN
    python tools/data_integrity_check.py record PATH [--url U] [--note N]
    python tools/data_integrity_check.py verify
Outputs:
    stdout only; the manifest is data/MANIFEST.json (tracked, unlike the data).
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import itertools
import json
import math
import os
import random
import statistics
from typing import NamedTuple

DEFAULT_TOL = 1e-8       # 8-decimal agreement: the precision of deposited tables
DEFAULT_DECIMALS = 8
MANIFEST = os.path.join("data", "MANIFEST.json")
MISSING_MARKERS = {"", "na", "nan", "none", "null", "-"}
MAX_REPORTED = 20       # printed examples per finding; the rest is summarized
# Two points always determine an affine map, so a 2-point agreement proves
# nothing (the post makes the same point); grouping needs a third one.
MIN_COMMON = 3


# --- table loading ----------------------------------------------------------

def as_float(cell):
    """One cell as a finite float, or None for missing/non-numeric/text."""
    if cell is None:
        return None
    text = str(cell).strip()
    if text.lower() in MISSING_MARKERS:
        return None
    try:
        value = float(text)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def _clean(values):
    """Series with every non-finite or missing entry replaced by None."""
    return [v if v is not None and math.isfinite(v) else None for v in values]


def load_table(path):
    """Numeric columns of a CSV/TSV file as name -> list of float or None.

    The header row names the columns; the delimiter is whichever of tab or
    comma is more frequent in the head of the file. Unparseable cells stay
    None so the detectors compare only positions present in both series.
    """
    with open(path, newline="") as handle:
        sample = handle.read(4096)
        handle.seek(0)
        delimiter = "\t" if sample.count("\t") > sample.count(",") else ","
        rows = list(csv.reader(handle, delimiter=delimiter))
    if not rows:
        return {}
    names = rows[0]
    columns = {name: [] for name in names}
    for row in rows[1:]:
        for i, name in enumerate(names):
            columns[name].append(as_float(row[i]) if i < len(row) else None)
    return columns


def all_values(table):
    """Every present number in a loaded table, column order kept."""
    return [v for values in table.values() for v in _clean(values) if v is not None]


# --- detectors --------------------------------------------------------------

class _Series:
    """A column prepared for many comparisons: values, present indices in
    index order, and the same indices ordered by value (for widest-pair fits)."""

    __slots__ = ("values", "present", "by_index", "by_value")

    def __init__(self, values):
        self.values = _clean(values)
        self.present = {i for i, v in enumerate(self.values) if v is not None}
        self.by_index = sorted(self.present)
        self.by_value = sorted(self.by_index, key=lambda i: (self.values[i], i))

    def widest_common(self, other):
        """The common pair with the widest value spread, or None if < 2."""
        lo = next((i for i in self.by_value if i in other.present), None)
        hi = next((i for i in reversed(self.by_value) if i in other.present), None)
        return None if lo is None or hi is None or lo == hi else (lo, hi)

    def relation(self, other, tol, min_common=2):
        """(a, b) with other = a*self + b on every common position, or None.

        min_common rejects vacuous fits: two points always determine a map.
        """
        pair = self.widest_common(other)
        if pair is None:
            return None
        lo, hi = pair
        x_lo, x_hi = self.values[lo], self.values[hi]
        y_lo, y_hi = other.values[lo], other.values[hi]
        dx = x_hi - x_lo
        if dx == 0:
            # constant x can only map to constant y; the slope is undetermined
            common = [other.values[i] for i in self.by_index if i in other.present]
            if max(common) - min(common) > tol:
                return None
            return (0.0, sum(common) / len(common))
        slope = (y_hi - y_lo) / dx
        intercept = y_lo - slope * x_lo
        count = 0
        for i in self.by_index:          # early exit on the first mismatch
            if i not in other.present:
                continue
            if abs(slope * self.values[i] + intercept - other.values[i]) > tol:
                return None
            count += 1
        return (slope, intercept) if count >= min_common else None


def affine_relation(x, y, tol=DEFAULT_TOL):
    """(a, b) with y = a*x + b at every common position, or None.

    The map is fitted on the common pair with the widest x spread (two points
    always determine a unique affine map, so the widest pair is the stable
    choice) and then verified at all the others. A constant x can only map to
    a constant y; its slope is undetermined and 0 is returned.
    """
    return _Series(x).relation(_Series(y), tol)


def affine_groups(columns, tol=DEFAULT_TOL, min_common=MIN_COMMON):
    """Groups of column names that are affine images of one another.

    Affine equivalence is an equivalence relation, so each series is compared
    only with one representative per existing group: O(groups * n)
    comparisons, each with an early exit, instead of O(n^2) pairwise ones.
    Within tolerance the relation is only approximately transitive; grouping
    is greedy to the first representative, which is exact for clean duplicates.
    """
    prepared = {name: _Series(values) for name, values in columns.items()}
    flat = {name: constant_series(series.values, tol) is not None
            for name, series in prepared.items()}
    groups = []
    for name, series in prepared.items():
        for group in groups:
            if flat[name] != flat[group[0]]:
                continue        # a constant maps to anything with slope 0
            if prepared[group[0]].relation(series, tol, min_common) is not None:
                group.append(name)
                break
        else:
            groups.append([name])
    return groups


def repeated_values(columns, decimals=DEFAULT_DECIMALS):
    """Rounded values occurring in at least two different columns.

    Returns value -> [(column, index), ...]. Repetition inside one column is
    not reported: it is not evidence that two series share their numbers.
    """
    where = {}
    for name, values in columns.items():
        for index, value in enumerate(_clean(values)):
            if value is not None:
                where.setdefault(round(value, decimals), []).append((name, index))
    return {value: locations for value, locations in where.items()
            if len({name for name, _ in locations}) >= 2}


def constant_series(values, tol=DEFAULT_TOL):
    """The common value if every present entry agrees within tol, else None."""
    present = [v for v in _clean(values) if v is not None]
    if not present:
        return None
    lo, hi = min(present), max(present)
    return (lo + hi) / 2 if hi - lo <= tol else None


def multiset_intersection(a, b, decimals=DEFAULT_DECIMALS):
    """Rounded value -> min count in a and b (measurements shared by both)."""
    counts = []
    for series in (a, b):
        seen = {}
        for value in _clean(series):
            if value is not None:
                key = round(value, decimals)
                seen[key] = seen.get(key, 0) + 1
        counts.append(seen)
    first, second = counts
    return {value: min(n, second[value]) for value, n in first.items()
            if value in second}


# --- shifted and piecewise matches ------------------------------------------

class ShiftMatch(NamedTuple):
    shift: int          # y[i + shift] corresponds to x[i]
    start: int          # x index of the first matched point
    length: int
    slope: float
    intercept: float


def _runs(x, y, shift):
    """Maximal runs of consecutive indices where both series have a value."""
    lo, hi = max(0, -shift), min(len(x), len(y) - shift)
    run = []
    for i in range(lo, hi):
        if x[i] is not None and y[i + shift] is not None:
            run.append((i, x[i], y[i + shift]))
        elif run:
            yield run
            run = []
    if run:
        yield run


def affine_shift_relation(x, y, tol=DEFAULT_TOL, min_run=MIN_COMMON):
    """Best shifted affine match: y[i + shift] = slope*x[i] + intercept.

    Exhaustive over shifts, O(len(x) * len(y)), and over the maximal runs of
    consecutive positions where both series have a value. Returns the
    verified run with the most points (then the smallest |shift|) as a
    ShiftMatch, or None. Gaps break runs: a match must be consecutive.
    """
    x, y = _clean(x), _clean(y)
    best = None
    for shift in range(-(len(y) - 1), len(x)):
        for run in _runs(x, y, shift):
            if len(run) < min_run:
                continue
            if best is not None and len(run) <= best.length:
                continue
            fitted = affine_relation([p[1] for p in run], [p[2] for p in run], tol)
            if fitted is None:
                continue
            match = ShiftMatch(shift, run[0][0], len(run), fitted[0], fitted[1])
            if best is None or match.length > best.length or (
                    match.length == best.length and abs(match.shift) < abs(best.shift)):
                best = match
    return best


def _extend_affine(points, start, tol):
    """Last index (inclusive) of the maximal affine segment from start."""
    end = start
    while end + 1 < len(points):
        candidate = points[start:end + 2]
        if affine_relation([p[1] for p in candidate],
                           [p[2] for p in candidate], tol) is None:
            break
        end += 1
    return end


def piecewise_affine(x, y, tol=DEFAULT_TOL, min_segment=MIN_COMMON):
    """Maximum-coverage piecewise affine fit of y against x.

    Returns [(first_index, last_index, slope, intercept, n_points)] for a
    segmentation of the common positions that maximizes the points covered by
    segments of at least min_segment points (dynamic programming over the
    maximal segment starting at each point). Segments do not overlap.
    """
    points = [(i, xi, yi) for i, (xi, yi) in enumerate(zip(_clean(x), _clean(y)))
              if xi is not None and yi is not None]
    n = len(points)
    reach = [_extend_affine(points, i, tol) for i in range(n)]
    best = [0] * (n + 1)         # max covered points from i onward
    take = [False] * n
    for i in range(n - 1, -1, -1):
        length = reach[i] - i + 1
        segment = length + best[reach[i] + 1] if length >= min_segment else -1
        if segment > best[i + 1]:
            best[i], take[i] = segment, True
        else:
            best[i] = best[i + 1]
    segments = []
    i = 0
    while i < n:
        if not take[i]:
            i += 1
            continue
        end = reach[i]
        slope, intercept = affine_relation(
            [p[1] for p in points[i:end + 1]],
            [p[2] for p in points[i:end + 1]], tol)
        segments.append((points[i][0], points[end][0], slope, intercept, end - i + 1))
        i = end + 1
    return segments


# --- null calibration -------------------------------------------------------

def affine_pair_count(columns, tol=DEFAULT_TOL, min_common=MIN_COMMON):
    """Number of column pairs linked by a nonzero-slope affine map."""
    total = 0
    for group in affine_groups(columns, tol, min_common):
        if len(group) < 2 or constant_series(columns[group[0]], tol) is not None:
            continue        # constants: slope 0, no evidence
        total += len(group) * (len(group) - 1) // 2
    return total


def null_affine_matches(columns, n_perm=100, seed=0, tol=DEFAULT_TOL,
                        min_common=MIN_COMMON):
    """Permutation null for affine_pair_count: shuffle each column's values.

    Each column keeps its gaps and its multiset of values; only the
    cross-column correspondence is destroyed. Seeded, hence reproducible.
    """
    rng = random.Random(seed)
    counts = []
    for _ in range(n_perm):
        shuffled = {}
        for name, values in columns.items():
            clean = _clean(values)
            present = [i for i, v in enumerate(clean) if v is not None]
            pool = [clean[i] for i in present]
            rng.shuffle(pool)
            row = [None] * len(clean)
            for i, v in zip(present, pool):
                row[i] = v
            shuffled[name] = row
        counts.append(affine_pair_count(shuffled, tol, min_common))
    return counts


def empirical_p(observed, null):
    """One-sided empirical p with the +1 correction (never 0)."""
    return (1 + sum(c >= observed for c in null)) / (len(null) + 1)


# --- provenance manifest ----------------------------------------------------

def file_digest(path, chunk=1 << 20):
    """sha256 hex digest of a file, in bounded memory."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(chunk), b""):
            digest.update(block)
    return digest.hexdigest()


def load_manifest(path):
    """The manifest as path -> entry; an absent file is an empty manifest."""
    if not os.path.exists(path):
        return {}
    with open(path) as handle:
        return json.load(handle)


def save_manifest(manifest, path):
    """Write the manifest sorted by path, so diffs stay stable."""
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(path, "w") as handle:
        json.dump(dict(sorted(manifest.items())), handle, indent=2, sort_keys=True)
        handle.write("\n")


def record(manifest, path, url=None, note=None, root="."):
    """Add or refresh the entry for path, stored relative to root."""
    rel = os.path.relpath(os.path.abspath(path), os.path.abspath(root))
    entry = {
        "sha256": file_digest(path),
        "bytes": os.path.getsize(path),
        "recorded_at": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }
    if url:
        entry["url"] = url
    if note:
        entry["note"] = note
    manifest[rel] = entry
    return entry


def verify(manifest, root="."):
    """Per entry: 'ok', 'missing' (not fetched here) or 'mismatch' (changed)."""
    status = {}
    for rel, entry in manifest.items():
        path = os.path.join(root, rel)
        if not os.path.exists(path):
            status[rel] = "missing"
        elif file_digest(path) != entry["sha256"]:
            status[rel] = "mismatch"
        else:
            status[rel] = "ok"
    return status


# --- command line -----------------------------------------------------------

def _report_constants(table, tol):
    constants = []
    for name, values in table.items():
        value = constant_series(values, tol)
        count = sum(v is not None for v in values)
        if value is not None and count >= 2:
            constants.append((name, value, count))
    print(f"  constant columns: {len(constants)}")
    for name, value, count in constants[:MAX_REPORTED]:
        print(f"    {name}: {value:.8g} at {count} positions")


def _report_affine(table, tol):
    pairs = []
    for group in affine_groups(table, tol):
        rep = table[group[0]]
        for name in group[1:]:
            slope, intercept = affine_relation(rep, table[name], tol)
            if slope == 0:
                continue        # a constant target: already reported as such
            overlap = sum(1 for x, y in zip(rep, table[name])
                          if x is not None and y is not None)
            pairs.append(f"  affine: {name} = {slope:.9g} * {group[0]} +"
                         f" {intercept:.9g} (n={overlap})")
    print(f"  affine duplicates: {len(pairs)}")
    for line in pairs[:MAX_REPORTED]:
        print(line)
    if len(pairs) > MAX_REPORTED:
        print(f"    ... {len(pairs) - MAX_REPORTED} more")


def _report_repeats(table, decimals):
    repeats = repeated_values(table, decimals)
    total = sum(len(locations) - 1 for locations in repeats.values())
    print(f"  repeated across columns: {len(repeats)} values, {total} extra occurrences")
    for value, locations in itertools.islice(sorted(repeats.items()), MAX_REPORTED):
        shown = ", ".join(f"{name}[{index}]" for name, index in locations[:4])
        print(f"    {value:.8g}: {shown}")


def _report_cross_file(tables, decimals):
    for (name_a, table_a), (name_b, table_b) in itertools.combinations(tables.items(), 2):
        shared = multiset_intersection(all_values(table_a), all_values(table_b), decimals)
        total = sum(shared.values())
        if not total:
            continue
        print(f"  shared {name_a} <-> {name_b}: {total} values")
        for value in itertools.islice(sorted(shared), MAX_REPORTED):
            print(f"    {value:.8g} x{shared[value]}")


def check(files, tol=DEFAULT_TOL, decimals=DEFAULT_DECIMALS, null=0, seed=0):
    """Scan tabular files; optionally calibrate the pair count against a null."""
    tables = {}
    for path in files:
        table = load_table(path)
        tables[path] = table
        print(f"== {path}: {len(table)} columns, {len(all_values(table))} values")
        _report_constants(table, tol)
        _report_affine(table, tol)
        _report_repeats(table, decimals)
        if null:
            observed = affine_pair_count(table, tol)
            counts = null_affine_matches(table, null, seed, tol)
            mean = statistics.fmean(counts)
            spread = statistics.pstdev(counts)
            print(f"  null: observed {observed} affine pairs vs "
                  f"{mean:.2f} +/- {spread:.2f} "
                  f"(p {empirical_p(observed, counts):.3f}, {null} permutations)")
    if len(tables) > 1:
        print("== cross-file")
        _report_cross_file(tables, decimals)


def product(path, name_a, name_b, tol=DEFAULT_TOL):
    """Report whether column A x column B is a constant series (mean x SE)."""
    table = load_table(path)
    pairs = [(a, b) for a, b in zip(table[name_a], table[name_b])
             if a is not None and b is not None]
    values = [a * b for a, b in pairs]
    common = constant_series(values, tol)
    if common is None:
        print(f"{name_a} x {name_b}: not constant ({len(values)} products)")
    else:
        print(f"{name_a} x {name_b}: constant {common:.12g} over {len(values)} products")


def parse_spec(text):
    """'PATH:COLUMN' -> (PATH, COLUMN); the column is required."""
    path, sep, column = text.rpartition(":")
    if not sep or not column:
        raise SystemExit(f"expected PATH:COLUMN, got {text!r}")
    return path, column


def _column(spec):
    """The named column of a table, as a list with gaps."""
    path, name = parse_spec(spec)
    table = load_table(path)
    if name not in table:
        raise SystemExit(f"column {name!r} not in {path}")
    return table[name]


def main(argv=None):
    parser = argparse.ArgumentParser(description="Data integrity checks and provenance manifest.")
    sub = parser.add_subparsers(dest="command", required=True)

    scan = sub.add_parser("check", help="scan tabular files for duplicated series")
    scan.add_argument("files", nargs="+")
    scan.add_argument("--tol", type=float, default=DEFAULT_TOL)
    scan.add_argument("--decimals", type=int, default=DEFAULT_DECIMALS)
    scan.add_argument("--null", type=int, default=0,
                      help="permutations for the affine-pair null (0 = off)")
    scan.add_argument("--seed", type=int, default=0)

    prod = sub.add_parser("product", help="check whether two columns multiply to a constant")
    prod.add_argument("path")
    prod.add_argument("a")
    prod.add_argument("b")
    prod.add_argument("--tol", type=float, default=DEFAULT_TOL)

    shift = sub.add_parser("shift", help="best shifted affine match between two columns")
    shift.add_argument("a", help="PATH:COLUMN")
    shift.add_argument("b", help="PATH:COLUMN")
    shift.add_argument("--tol", type=float, default=DEFAULT_TOL)
    shift.add_argument("--min-run", type=int, default=MIN_COMMON)

    seg = sub.add_parser("segments", help="piecewise affine fit between two columns")
    seg.add_argument("a", help="PATH:COLUMN")
    seg.add_argument("b", help="PATH:COLUMN")
    seg.add_argument("--tol", type=float, default=DEFAULT_TOL)
    seg.add_argument("--min-segment", type=int, default=MIN_COMMON)

    rec = sub.add_parser("record", help="add a dataset to the provenance manifest")
    rec.add_argument("path")
    rec.add_argument("--url")
    rec.add_argument("--note")
    rec.add_argument("--manifest", default=MANIFEST)

    ver = sub.add_parser("verify", help="check recorded datasets against the manifest")
    ver.add_argument("--manifest", default=MANIFEST)

    args = parser.parse_args(argv)
    if args.command == "check":
        check(args.files, args.tol, args.decimals, args.null, args.seed)
    elif args.command == "product":
        product(args.path, args.a, args.b, args.tol)
    elif args.command == "shift":
        match = affine_shift_relation(_column(args.a), _column(args.b),
                                      args.tol, args.min_run)
        if match is None:
            print("no shifted affine match")
        else:
            print(f"shift {match.shift:+d}: y[i{match.shift:+d}] = "
                  f"{match.slope:.9g} * x[i] + {match.intercept:.9g} "
                  f"over {match.length} points from x[{match.start}]")
    elif args.command == "segments":
        segments = piecewise_affine(_column(args.a), _column(args.b),
                                    args.tol, args.min_segment)
        if not segments:
            print("no affine segment")
        for first, last, slope, intercept, n in segments:
            print(f"[{first}..{last}] n={n}: y = {slope:.9g} * x + {intercept:.9g}")
    elif args.command == "record":
        manifest = load_manifest(args.manifest)
        entry = record(manifest, args.path, args.url, args.note)
        save_manifest(manifest, args.manifest)
        print(f"recorded {args.path}: {entry['sha256']} ({entry['bytes']} bytes)")
    else:
        status = verify(load_manifest(args.manifest))
        for rel, state in sorted(status.items()):
            print(f"{state:8s} {rel}")
        if not status:
            print("manifest empty")
        if any(state == "mismatch" for state in status.values()):
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
