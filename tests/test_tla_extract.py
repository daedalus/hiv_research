"""Tests for the TLA+ extractor in tools/ (network-free; TLC runs only when available)."""
from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import tla  # noqa: E402
import tla_extract  # noqa: E402


@tla.machine(state={"_ready": tla.Kind.BOOL, "_count": tla.Kind.INT})
class Tiny:
    def __init__(self):
        self._ready = True
        self._count = 0

    @tla.entry(tla.Phase.SETUP)
    def start(self):
        return True

    @tla.entry(requires="self._ready")
    def poke(self):
        self._ready = False
        self._count = 1


# ---------------------------------------------------------------- extraction
@tla.machine(state={"_ready": tla.Kind.BOOL, "_count": tla.Kind.INT},
             replies={"PING": "PONG"})
class Rich:
    def __init__(self):
        self._ready = False
        self._count = 0

    @tla.entry(tla.Phase.SETUP)
    def start(self):
        self._ready = True
        return True

    @tla.entry(requires="self._ready", raises=("OSError",))
    def bump(self):
        self._count += 1
        return self._count


def test_extract_reads_full_decorator_vocabulary():
    # replies=, requires=, raises= and a positional phase all reach the model;
    # SETUP entries run from Init, so only CALL entries become Call_ actions
    model = tla_extract.extract(Rich)
    assert "Call_bump" in model.tla


def test_extract_emits_a_module():
    model = tla_extract.extract(Tiny)
    assert model.name == "Tiny"
    assert "---- MODULE Tiny ----" in model.tla
    assert "EXTENDS Naturals, TLC, Syscalls" in model.tla
    assert "Call_poke" in model.tla
    assert "NoOrphan" in model.invariants
    assert "IntBound" in model.invariants


def test_cfg_checks_every_invariant():
    model = tla_extract.extract(Tiny)
    cfg = model.cfg(tla_extract.Bounds(max_procs=2, max_calls=2))
    for inv in model.invariants:
        assert inv in cfg


# ---------------------------------------------------------------- adversarial
def test_undecorated_class_is_rejected():
    class Plain:
        pass

    with pytest.raises(tla_extract.ExtractError, match="not decorated"):
        tla_extract.extract(Plain)


def test_unmodeled_call_is_rejected():
    @tla.machine(state={})
    class Bad:
        @tla.entry()
        def go(self):
            os.getcwd()

    with pytest.raises(tla_extract.ExtractError, match="unmodeled call"):
        tla_extract.extract(Bad)


# ---------------------------------------------------------------- resolution
def test_resolve_imports_module_class(tmp_path, monkeypatch):
    (tmp_path / "resolved_demo.py").write_text("class Thing: pass\n")
    monkeypatch.syspath_prepend(str(tmp_path))
    assert tla_extract._resolve("resolved_demo:Thing").__name__ == "Thing"

    with pytest.raises(tla_extract.ExtractError, match="module:Class"):
        tla_extract._resolve("no_colon")


# ---------------------------------------------------------------- coverage
def test_coverage_maps_bnab_coverage():
    hits = tla_extract.modeled()
    assert "bnab_coverage" in hits
    assert "Coverage" in hits["bnab_coverage"]


def test_coverage_models_are_real_files():
    models = {m for ms in tla_extract.modeled().values() for m in ms}
    assert models
    assert all((tla_extract.TLA_DIR / f"{m}.tla").is_file() for m in models)


def test_coverage_falsification_empty_dir(tmp_path, monkeypatch):
    # control against itself: with no .tla files nothing is modeled
    monkeypatch.setattr(tla_extract, "TLA_DIR", tmp_path)
    assert tla_extract.modeled() == {}
    out = tla_extract.coverage_report()
    assert "NOT MODELED" in out
    assert "  bnab_coverage" in out
    assert f"0/{len(tla_extract.problems())} tracks modeled" in out


def test_coverage_reads_headers_not_body_comments(tmp_path, monkeypatch):
    # a track named only in a body comment is not modeled by that spec
    (tmp_path / "BodyMention.tla").write_text(
        "---- MODULE BodyMention ----\n"
        "\\* a spec that models nothing in particular\n"
        "EXTENDS Naturals\n"
        "\\* related work: src/reservoir_model.py\n"
        "VARIABLE x\n"
        "====\n")
    monkeypatch.setattr(tla_extract, "TLA_DIR", tmp_path)
    assert tla_extract.modeled() == {}
    # positive control: the same mention in the header does count
    (tmp_path / "HeaderMention.tla").write_text(
        "---- MODULE HeaderMention ----\n"
        "\\* Formal specification of the core of src/reservoir_model.py.\n"
        "EXTENDS Naturals\n")
    assert "reservoir_model" in tla_extract.modeled()


def test_coverage_filter_and_cli(capsys):
    assert tla_extract.main(["--coverage", "bnab"]) == 0
    out = capsys.readouterr().out
    assert "bnab_coverage: Coverage" in out
    assert "reservoir_model" not in out


# ---------------------------------------------------------------- TLC
JAR = tla_extract.find_jar()


@pytest.mark.skipif(JAR is None, reason="tla2tools.jar or java missing")
def test_tlc_checks_every_invariant(tmp_path):
    model = tla_extract.extract(Tiny)
    res = tla_extract.check(model, tmp_path / "out", JAR, tla_extract.Bounds(max_calls=2))
    assert res.completed
    assert res.violations == {}
    assert res.states > 0
