from __future__ import annotations

import json

import pytest
from ase.calculators.calculator import all_changes
from ase.calculators.emt import EMT

from traincraft import label_frames, read_frames, run_pipeline
from traincraft.config.models import (
    CrystalBuilder,
    DatasetConfig,
    EmtCalc,
    GeometryConfig,
    LabelingConfig,
    MdSampling,
    RunConfig,
    SelectionConfig,
    TrainCraftConfig,
)
from traincraft.geometry import build_geometry

# EMT stands in for a DFT calculator here: it produces energy/forces/stress with
# zero deps, so the labeling *mechanics* are exercised without a DFT binary.


def _cu_frames(n=2):
    base = build_geometry(
        GeometryConfig(builder=CrystalBuilder(name="Cu", crystalstructure="fcc", a=3.6, cubic=True))
    )
    frames = []
    for i in range(n):
        s = base.copy()
        s.atoms.rattle(0.01, seed=i)
        frames.append(s)
    return frames


def test_label_frames_sets_properties_and_origin():
    labeled = label_frames(_cu_frames(2), EmtCalc())
    assert len(labeled) == 2
    for s in labeled:
        assert s.provenance.origin == "dft_labeled"
        assert s.provenance.calculator == "emt"
        assert s.provenance.level_of_theory["calculator"] == "emt"
        assert "energy" in s.properties
        assert "forces" in s.properties
        assert "stress" in s.properties  # Cu bulk is periodic


def test_label_frames_writes_manifest_receipts_and_journal(tmp_path):
    label_frames(_cu_frames(2), EmtCalc(), out_dir=tmp_path)
    manifest = json.loads((tmp_path / "manifest.json").read_text())
    assert manifest["origin"] == "dft_labeled"
    assert manifest["calculator"] == "emt"
    assert manifest["n_frames"] == 2
    assert "energy" in manifest["properties"]

    # Bookkeeping is a fixed set of append-only files — never a dir per frame
    # (a 10^6-frame run must not create 10^6 directories on Lustre).
    receipts = [json.loads(x) for x in (tmp_path / "receipts.jsonl").read_text().splitlines()]
    assert len(receipts) == 2
    assert all(r["status"] == "ok" for r in receipts)
    assert len(read_frames(tmp_path / "done.extxyz")) == 2
    assert not list(tmp_path.glob("frame_*"))


class _FlakyEMT(EMT):
    """EMT that raises on chosen compute attempts — a stand-in for SCF failures."""

    def __init__(self, fail_on=(), **kwargs):
        super().__init__(**kwargs)
        self.n_compute = 0
        self._fail_on = set(fail_on)

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        attempt = self.n_compute
        self.n_compute += 1
        if attempt in self._fail_on:
            raise RuntimeError("SCF did not converge (simulated)")
        super().calculate(atoms, properties, system_changes)


def _patch_calc(monkeypatch, calc):
    monkeypatch.setattr("traincraft.labeling.make_calculator", lambda cfg: calc)
    return calc


def test_label_frames_skips_and_quarantines_failed_frames(tmp_path, monkeypatch):
    _patch_calc(monkeypatch, _FlakyEMT(fail_on={1}))
    labeled = label_frames(_cu_frames(3), EmtCalc(), out_dir=tmp_path)
    assert len(labeled) == 2

    manifest = json.loads((tmp_path / "manifest.json").read_text())
    assert manifest["n_attempted"] == 3
    assert manifest["n_frames"] == 2
    assert manifest["n_failed"] == 1
    assert manifest["failures"][0]["frame"] == 1
    assert "SCF did not converge" in manifest["failures"][0]["error"]

    quarantined = read_frames(tmp_path / "failed.extxyz")  # input kept for inspection
    assert len(quarantined) == 1
    receipts = [json.loads(x) for x in (tmp_path / "receipts.jsonl").read_text().splitlines()]
    failed = [r for r in receipts if r["status"] == "failed"]
    assert len(failed) == 1
    assert failed[0]["i"] == 1
    assert "SCF did not converge" in failed[0]["error"]
    assert len(read_frames(tmp_path / "done.extxyz")) == 2  # only successes journaled


def test_label_frames_on_error_raise_propagates(monkeypatch):
    _patch_calc(monkeypatch, _FlakyEMT(fail_on={1}))
    with pytest.raises(RuntimeError, match="SCF did not converge"):
        label_frames(_cu_frames(3), EmtCalc(), on_error="raise")


def test_label_frames_all_failed_raises_even_with_skip(monkeypatch):
    _patch_calc(monkeypatch, _FlakyEMT(fail_on={0, 1, 2}))
    with pytest.raises(RuntimeError, match="all 3 frames"):
        label_frames(_cu_frames(3), EmtCalc(), on_error="skip")


def test_label_frames_rerun_reuses_completed_frames(tmp_path, monkeypatch):
    frames = _cu_frames(2)
    label_frames(frames, EmtCalc(), out_dir=tmp_path)

    # Rerun with a calculator that would fail everything: reuse means no compute.
    flaky = _patch_calc(monkeypatch, _FlakyEMT(fail_on={0, 1, 2, 3}))
    labeled = label_frames(frames, EmtCalc(), out_dir=tmp_path)
    assert flaky.n_compute == 0
    assert len(labeled) == 2
    manifest = json.loads((tmp_path / "manifest.json").read_text())
    assert manifest["n_reused"] == 2
    assert all("energy" in s.properties for s in labeled)
    assert all(s.provenance.origin == "dft_labeled" for s in labeled)


def test_label_frames_rerun_retries_failed_frames(tmp_path, monkeypatch):
    frames = _cu_frames(3)
    _patch_calc(monkeypatch, _FlakyEMT(fail_on={1}))
    assert len(label_frames(frames, EmtCalc(), out_dir=tmp_path)) == 2

    good = _FlakyEMT()  # counts computes, never fails
    _patch_calc(monkeypatch, good)
    labeled = label_frames(frames, EmtCalc(), out_dir=tmp_path)
    assert len(labeled) == 3
    assert good.n_compute == 1  # only the previously failed frame was recomputed
    manifest = json.loads((tmp_path / "manifest.json").read_text())
    assert manifest["n_reused"] == 2
    assert manifest["n_failed"] == 0


def test_label_frames_changed_geometry_recomputes(tmp_path, monkeypatch):
    frames = _cu_frames(2)
    label_frames(frames, EmtCalc(), out_dir=tmp_path)

    # A journaled result keys on geometry + level of theory: change one frame's
    # geometry and only that frame is recomputed.
    frames[0].atoms.rattle(0.05, seed=99)
    counting = _patch_calc(monkeypatch, _FlakyEMT())
    labeled = label_frames(frames, EmtCalc(), out_dir=tmp_path)
    assert len(labeled) == 2
    assert counting.n_compute == 1
    manifest = json.loads((tmp_path / "manifest.json").read_text())
    assert manifest["n_reused"] == 1


def test_label_frames_reused_frames_carry_no_bookkeeping_keys(tmp_path):
    frames = _cu_frames(2)
    label_frames(frames, EmtCalc(), out_dir=tmp_path)
    labeled = label_frames(frames, EmtCalc(), out_dir=tmp_path)  # all reused
    for s in labeled:
        assert "label_fp" not in s.properties
        assert s.provenance.origin == "dft_labeled"


def test_pipeline_labels_selected_frames(tmp_path):
    cfg = TrainCraftConfig(
        run=RunConfig(name="lbl", outdir=str(tmp_path), seed=1),
        geometry=GeometryConfig(
            builder=CrystalBuilder(
                name="Cu", crystalstructure="fcc", a=3.6, cubic=True, supercell=(2, 2, 2)
            )
        ),
        calculator=EmtCalc(),
        sampling=MdSampling(temperature=300.0, steps=50, interval=10),
        selection=SelectionConfig(budget=3),
        labeling=LabelingConfig(calculator=EmtCalc()),
        dataset=DatasetConfig(),
    )
    summary = run_pipeline(cfg)
    assert summary["n_labeled"] > 0
    frames = read_frames(summary["dataset"])
    assert len(frames) > 0
    assert all(f.provenance.origin == "dft_labeled" for f in frames)
    assert all("energy" in f.properties for f in frames)


def test_requested_polarizability_missing_is_warned_not_silent(caplog):
    from traincraft.labeling import _compute

    atoms = _cu_frames(1)[0].atoms.copy()
    with caplog.at_level("WARNING", logger="traincraft.labeling"):
        props = _compute(atoms, EMT(), EmtCalc(), ["polarizability"])
    assert "polarizability" not in props
    assert "polarizability was requested" in caplog.text
