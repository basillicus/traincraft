from __future__ import annotations

import json

import numpy as np
import pytest

from traincraft import label_frames, run_pipeline, run_validation, write_frames
from traincraft.config.models import (
    CrystalBuilder,
    EmtCalc,
    GeometryConfig,
    LabelingConfig,
    MaceCalc,
    MdSampling,
    RunConfig,
    SelectionConfig,
    TrainCraftConfig,
    ValidationConfig,
)
from traincraft.datasets import read_frames
from traincraft.geometry import build_geometry
from traincraft.training.base import write_training_xyz
from traincraft.validation import load_reference_frames, resolve_calculator
from traincraft.validation.metrics import array_metrics, energy_metrics, force_metrics

# EMT plays both roles here: it labels the references and acts as the "model
# under test", so a self-consistent validation must score ~zero error.


def _labeled_cu_frames(n=3):
    base = build_geometry(
        GeometryConfig(builder=CrystalBuilder(name="Cu", crystalstructure="fcc", a=3.6, cubic=True))
    )
    frames = []
    for i in range(n):
        s = base.copy()
        s.atoms.rattle(0.02, seed=i)
        frames.append(s)
    return label_frames(frames, EmtCalc())


# --- metrics -----------------------------------------------------------------

def test_energy_metrics_known_values():
    m = energy_metrics(ref=[0.0, 0.0], pred=[1.0, -1.0], n_atoms=[2, 2])
    assert m["energy_rmse"] == pytest.approx(1.0)
    assert m["energy_mae"] == pytest.approx(1.0)
    assert m["energy_rmse_per_atom"] == pytest.approx(0.5)
    assert m["energy_mae_per_atom"] == pytest.approx(0.5)


def test_force_metrics_by_element():
    ref = [np.zeros((2, 3))]
    pred = [np.array([[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]])]  # only the O atom is off
    m = force_metrics(ref, pred, symbols=[["Cu", "O"]])
    assert m["forces_rmse_by_element"]["Cu"] == pytest.approx(0.0)
    assert m["forces_rmse_by_element"]["O"] == pytest.approx(np.sqrt(3.0))
    assert m["forces_mae"] == pytest.approx(0.5)


def test_array_metrics_flattens_tensors():
    m = array_metrics("stress", [np.zeros((3, 3))], [np.full((3, 3), 2.0)])
    assert m["stress_rmse"] == pytest.approx(2.0)
    assert m["stress_mae"] == pytest.approx(2.0)


# --- run_validation ----------------------------------------------------------

def test_self_consistent_model_scores_zero_and_passes(tmp_path):
    frames = _labeled_cu_frames(3)
    cfg = ValidationConfig(
        calculator=EmtCalc(),
        thresholds={"energy_mae": 1e-8, "forces_rmse": 1e-8},
    )
    result = run_validation(frames, EmtCalc(), cfg, out_dir=tmp_path)
    assert result.passed is True
    assert result.n_frames == 3
    assert result.n_failed == 0
    assert result.metrics["energy_rmse"] == pytest.approx(0.0, abs=1e-10)
    assert "Cu" in result.metrics["forces_rmse_by_element"]
    assert "stress_rmse" in result.metrics  # periodic Cu: EMT produces stress

    report = json.loads((tmp_path / "quality_report.json").read_text())
    assert report["passed"] is True
    assert report["metrics"]["forces_rmse"] == pytest.approx(0.0, abs=1e-10)
    assert len(report["parity"]["energy"]) == 3
    assert len(report["checks"]) == 2


def test_bad_reference_fails_threshold():
    frames = _labeled_cu_frames(2)
    for s in frames:
        s.properties["energy"] = float(s.properties["energy"]) + 1.0
    cfg = ValidationConfig(calculator=EmtCalc(), thresholds={"energy_mae": 0.5})
    result = run_validation(frames, EmtCalc(), cfg)
    assert result.metrics["energy_mae"] == pytest.approx(1.0, abs=1e-6)
    assert result.passed is False
    assert result.checks[0]["passed"] is False


def test_no_thresholds_means_passed_is_none():
    cfg = ValidationConfig(calculator=EmtCalc())
    result = run_validation(_labeled_cu_frames(2), EmtCalc(), cfg)
    assert result.passed is None
    assert result.checks == []


def test_unknown_threshold_metric_raises():
    cfg = ValidationConfig(calculator=EmtCalc(), thresholds={"engery_mae": 0.1})  # typo
    with pytest.raises(ValueError, match="unknown threshold metric"):
        run_validation(_labeled_cu_frames(2), EmtCalc(), cfg)


def test_max_frames_caps_the_comparison():
    cfg = ValidationConfig(calculator=EmtCalc(), max_frames=1)
    result = run_validation(_labeled_cu_frames(3), EmtCalc(), cfg)
    assert result.n_frames == 1


# --- reference loading -------------------------------------------------------

def test_load_reference_frames_reads_training_ref_keys(tmp_path):
    frames = _labeled_cu_frames(2)
    path = write_training_xyz(tmp_path / "valid.xyz", frames)
    loaded = load_reference_frames(path)
    assert len(loaded) == 2
    for orig, back in zip(frames, loaded, strict=True):
        assert back.properties["energy"] == pytest.approx(orig.properties["energy"], abs=1e-8)
        np.testing.assert_allclose(
            back.properties["forces"], orig.properties["forces"], atol=1e-7
        )


def test_load_reference_frames_reads_tc_keys(tmp_path):
    frames = _labeled_cu_frames(2)
    path = write_frames(tmp_path / "labeled.extxyz", frames)
    loaded = load_reference_frames(path)
    assert loaded[0].properties["energy"] == pytest.approx(frames[0].properties["energy"])


def test_read_frames_roundtrips_arrays_not_strings(tmp_path):
    frames = _labeled_cu_frames(1)
    path = write_frames(tmp_path / "f.extxyz", frames)
    back = read_frames(path)[0]
    assert isinstance(back.properties["stress"], np.ndarray)  # was a JSON string before
    np.testing.assert_allclose(
        np.asarray(back.properties["stress"]).ravel(),
        np.asarray(frames[0].properties["stress"]).ravel(),
        atol=1e-6,
    )


# --- calculator resolution ---------------------------------------------------

def test_resolve_calculator_prefers_explicit(tmp_path):
    cfg = ValidationConfig(calculator=EmtCalc())
    assert resolve_calculator(cfg, tmp_path / "manifest.json").type == "emt"


def test_resolve_calculator_defaults_to_trained_model(tmp_path):
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps({"model_path": "/models/finetuned.model"}))
    calc = resolve_calculator(ValidationConfig(), manifest)
    assert isinstance(calc, MaceCalc)
    assert calc.model_path == "/models/finetuned.model"


def test_resolve_calculator_without_model_raises(tmp_path):
    with pytest.raises(ValueError, match="validation needs a model"):
        resolve_calculator(ValidationConfig(), tmp_path / "manifest.json")


# --- pipeline integration ----------------------------------------------------

def test_pipeline_runs_validation_stage(tmp_path):
    cfg = TrainCraftConfig(
        run=RunConfig(name="val", outdir=str(tmp_path), seed=1),
        geometry=GeometryConfig(
            builder=CrystalBuilder(
                name="Cu", crystalstructure="fcc", a=3.6, cubic=True, supercell=(2, 2, 2)
            )
        ),
        calculator=EmtCalc(),
        sampling=MdSampling(temperature=300.0, steps=50, interval=10),
        selection=SelectionConfig(budget=3),
        labeling=LabelingConfig(calculator=EmtCalc()),
        validation=ValidationConfig(
            calculator=EmtCalc(),
            thresholds={"energy_mae_per_atom": 1e-6, "forces_rmse": 1e-6},
        ),
    )
    summary = run_pipeline(cfg)
    assert summary["validation_passed"] is True
    report = json.loads((tmp_path / "val" / "validation" / "quality_report.json").read_text())
    assert report["n_frames"] > 0
    assert report["metrics"]["forces_rmse"] == pytest.approx(0.0, abs=1e-8)

    # Rerun: the validate stage must be cached (same key), not recomputed.
    summary2 = run_pipeline(cfg)
    assert summary2["validation_passed"] is True
