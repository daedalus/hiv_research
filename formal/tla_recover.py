#!/usr/bin/env python3
"""Recoverability check over a TLC state graph: AG EF goal.

A bounded TLC run can prove a safety invariant and still say nothing about
whether a wedged state can ever get back to a useful one. This tool reads the
state graph TLC dumps (``-dump dot,actionlabels``) and answers exactly one
question: from every reachable state, is *some* path able to reach a goal
state? A state with no such path is a wedge.

Usage:
    java -cp tla2tools.jar tlc2.TLC -deadlock -continue -dump dot,actionlabels \
        g.dot -config Coverage.cfg Coverage
    python formal/tla_recover.py g.dot --start 'covered' --goal 'covered' \
        --skip-action Call_stop --max-calls 4

Options:
    --start REGEX      initial state must match (a failed __init__ is discarded).
    --goal REGEX       a recovered state matches.
    --skip-action A    edge label never taken by the production caller.
    --max-calls N      only judge states with >= --slack calls of budget left.
    --slack N          budget margin for a bounded run (default 2).
    --unjudged REGEX   states the bound makes undecidable; never reported.

Exit codes: 0 no wedge, 1 wedge found (shortest trace printed), 2 no start
state matched (no verdict).

Ported from fuzzer-new's tools/tla_recover.py; the machine registry and TLC
driver are gone, so the dot graph is the input.
"""
from __future__ import annotations

import argparse
import re
import sys
from collections import deque
from pathlib import Path

_NODE = re.compile(r'^(-?\d+) \[label="(.*)"(,style = filled)?\];?$')
_EDGE = re.compile(r'^(-?\d+) -> (-?\d+) \[label="([^"]*)"')


def parse_dot(text: str) -> tuple[dict[str, str], set[str], set[tuple[str, str, str]]]:
    """(labels, initial, edges) from a TLC ``-dump dot,actionlabels`` file."""
    labels: dict[str, str] = {}
    initial: set[str] = set()
    edges: set[tuple[str, str, str]] = set()
    for line in text.splitlines():
        node = _NODE.match(line)
        if node:
            labels[node.group(1)] = node.group(2).replace("\\n", " ").replace('\\"', '"')
            if node.group(3):
                initial.add(node.group(1))
            continue
        edge = _EDGE.match(line)
        if edge:
            edges.add((edge.group(1), edge.group(2), edge.group(3)))
    return labels, initial, edges


def _calls(label: str) -> int:
    match = re.search(r"\bcalls \|-> (-?\d+)", label)
    return int(match.group(1)) if match else 0


def find_wedges(labels, initial, edges, *, start, goal, skip=(), max_calls=None,
                slack=2, unjudged=None):
    """(wedge_states, parent, reachable_to_goal); parent maps state -> (prev, action)."""
    forward: dict[str, list[tuple[str, str]]] = {}
    reverse: dict[str, list[str]] = {}
    for a, b, action in edges:
        if action in skip:
            continue
        forward.setdefault(a, []).append((b, action))
        reverse.setdefault(b, []).append(a)

    start_re, goal_re = re.compile(start), re.compile(goal)
    starts = [s for s in initial if start_re.search(labels[s])]
    parent: dict[str, tuple[str | None, str]] = {s: (None, "Init") for s in starts}
    queue = deque(starts)
    while queue:
        a = queue.popleft()
        for b, action in forward.get(a, ()):
            if b not in parent:
                parent[b] = (a, action)
                queue.append(b)

    # Backward from every reachable goal state, inside the reachable set.
    ok = {s for s in parent if goal_re.search(labels[s])}
    queue = deque(ok)
    while queue:
        b = queue.popleft()
        for a in reverse.get(b, ()):
            if a in parent and a not in ok:
                ok.add(a)
                queue.append(a)

    skip_re = re.compile(unjudged) if unjudged else None
    wedges = [
        s for s in parent
        if s not in ok
        and (max_calls is None or _calls(labels[s]) <= max_calls - slack)
        and not (skip_re and skip_re.search(labels[s]))
    ]
    return wedges, parent, ok


def trace(state, parent, labels) -> list[tuple[str, str]]:
    steps = []
    while state is not None:
        prev, action = parent[state]
        steps.append((action, labels[state]))
        state = prev
    return list(reversed(steps))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("dot", type=Path)
    ap.add_argument("--start", required=True)
    ap.add_argument("--goal", required=True)
    ap.add_argument("--skip-action", action="append", default=[])
    ap.add_argument("--max-calls", type=int)
    ap.add_argument("--slack", type=int, default=2)
    ap.add_argument("--unjudged", help="regex: states the bound makes undecidable")
    args = ap.parse_args(argv)

    labels, initial, edges = parse_dot(args.dot.read_text())
    wedges, parent, ok = find_wedges(
        labels, initial, edges, start=args.start, goal=args.goal,
        skip=set(args.skip_action), max_calls=args.max_calls,
        slack=args.slack, unjudged=args.unjudged)
    if not parent:
        print("[!] no initial state matches --start: nothing judged", file=sys.stderr)
        return 2

    print(f"[*] {len(parent)} reachable, {len(ok)} can reach the goal, {len(wedges)} wedged")
    if not wedges:
        return 0
    worst = min(wedges, key=lambda s: len(trace(s, parent, labels)))
    print("shortest trace to a wedge:")
    for i, (action, label) in enumerate(trace(worst, parent, labels)):
        print("  ", i, action, label)
    return 1


if __name__ == "__main__":
    sys.exit(main())
