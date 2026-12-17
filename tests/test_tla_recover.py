"""Tests for the TLC state-graph recoverability checker (formal/tla_recover.py)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

_PATH = Path(__file__).resolve().parents[1] / "formal" / "tla_recover.py"
_SPEC = importlib.util.spec_from_file_location("tla_recover", _PATH)
tla_recover = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(tla_recover)

_GRAPH = """digraph DiskGraph {
0 [label="ready |-> TRUE calls |-> 0",style = filled];
1 [label="ready |-> FALSE calls |-> 1"];
2 [label="ready |-> TRUE calls |-> 2"];
3 [label="stuck |-> TRUE calls |-> 3"];
0 -> 1 [label="Call_x"];
1 -> 2 [label="Call_y"];
1 -> 3 [label="Call_z"];
}
"""


def test_parse_dot_reads_labels_initial_and_edges():
    labels, initial, edges = tla_recover.parse_dot(_GRAPH)
    assert len(labels) == 4
    assert initial == {"0"}
    assert ("1", "2", "Call_y") in edges


def test_find_wedges_flags_the_dead_end():
    labels, initial, edges = tla_recover.parse_dot(_GRAPH)
    wedges, parent, ok = tla_recover.find_wedges(
        labels, initial, edges, start=r"ready \|-> TRUE", goal=r"ready \|-> TRUE")
    assert set(parent) == {"0", "1", "2", "3"}
    assert wedges == ["3"]  # only the stuck state cannot get back
    assert ok == {"0", "1", "2"}


def test_find_wedges_control_goal_everywhere():
    # control against itself: if every state is a goal, nothing can be wedged
    labels, initial, edges = tla_recover.parse_dot(_GRAPH)
    wedges, _, _ = tla_recover.find_wedges(labels, initial, edges, start=".", goal=".")
    assert wedges == []


def test_find_wedges_respects_the_call_budget():
    # calls=3 with max_calls=3 and slack=2 leaves the state unjudged
    labels, initial, edges = tla_recover.parse_dot(_GRAPH)
    wedges, _, _ = tla_recover.find_wedges(
        labels, initial, edges, start=r"ready \|-> TRUE", goal=r"ready \|-> TRUE",
        max_calls=3, slack=2)
    assert wedges == []


def test_find_wedges_skips_unjudged_and_skipped_actions():
    labels, initial, edges = tla_recover.parse_dot(_GRAPH)
    wedges, _, _ = tla_recover.find_wedges(
        labels, initial, edges, start=r"ready \|-> TRUE", goal=r"ready \|-> TRUE",
        unjudged="stuck")
    assert wedges == []
    wedges, parent, _ = tla_recover.find_wedges(
        labels, initial, edges, start=r"ready \|-> TRUE", goal=r"ready \|-> TRUE",
        skip={"Call_z"})
    assert wedges == []
    assert "3" not in parent  # the only edge into it was skipped


def test_main_exit_codes(tmp_path):
    dot = tmp_path / "graph.dot"
    dot.write_text(_GRAPH)
    base = [str(dot), "--start", r"ready \|-> TRUE", "--goal", r"ready \|-> TRUE"]
    assert tla_recover.main(base) == 1  # wedge present
    assert tla_recover.main(base + ["--unjudged", "stuck"]) == 0
    # no start state matches: no verdict, not a pass
    assert tla_recover.main([str(dot), "--start", "nonexistent", "--goal", "."]) == 2
