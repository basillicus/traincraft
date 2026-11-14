"""Spectra pipeline: [validation.spectra] config -> MD -> .dat artifacts + metrics."""

from __future__ import annotations

import json

import numpy as np
import pytest

from test_dynamics import PointChargeDielectric
from traincraft import label_frames
from traincraft.config import loads_config
from traincraft.config.loader import load_config
from traincraft.config.models import (
    CrystalBuilder,
    EmtCalc,
    GeometryConfig,
    MaceCalc,
    SpectraConfig,
    ValidationConfig,
)
from traincraft.geometry import build_geometry
from traincraft.validation import run_validation_science
from traincraft.validation import validate as validate_mod


def _frames(n=1):
    frames = []
    for i in range(n):
        s = build_geometry(
            GeometryConfig(
                builder=CrystalBuilder(name="Cu", crystalstructure="fcc", a=3.6, cubic=True)
            )
        )
        s.atoms.rattle(0.02, seed=i)
        frames.append(s)
    return label_frames(frames, EmtCalc())


def _fast_spectra(**overrides) -> SpectraConfig:
    kwargs = dict(
        which=["vdos"], steps=64, equilibration_steps=5, timestep=1.0,
        freq_range=(0.0, 4000.0),
    )
    kwargs.update(overrides)
    return SpectraConfig(**kwargs)


@pytest.fixture
def dielectric_stub(monkeypatch):
    """Route the spectra 'dielectric model' config to the analytic test calc.

    The CalculatorConfig union is closed, so tests mark the dielectric model
    with a MaceCalc placeholder and intercept its construction here — nothing
    ever tries to import mace.
    """
    real = validate_mod.make_calculator

    def fake(cfg):
        if isinstance(cfg, MaceCalc):
            return PointChargeDielectric()
        return real(cfg)

    monkeypatch.setattr(validate_mod, "make_calculator", fake)
    return MaceCalc(model_path="/nonexistent/dielectric.model", model_type="DipoleMACE")


def test_vdos_only_needs_no_dielectric_model(tmp_path):
    cfg = ValidationConfig(calculator=EmtCalc(), spectra=_fast_spectra())
    result = run_validation_science(_frames(), EmtCalc(), cfg, out_dir=tmp_path)

    assert result.metrics["spectra_md_aborted"] == 0.0
    spectra_dir = tmp_path / "spectra"
    assert (spectra_dir / "vdos.dat").is_file()
    assert (spectra_dir / "vdos_Cu.dat").is_file()
    data = np.loadtxt(spectra_dir / "vdos.dat")
    assert data.ndim == 2 and data.shape[1] == 2
    assert data[:, 0].max() <= 4000.0  # freq_range applied

    meta = json.loads((spectra_dir / "spectra.json").read_text())
    assert meta["n_samples"] == 65
    assert "vdos" in meta["peaks"]
    assert meta["files"] == sorted(meta["files"])
    assert result.report["spectra"]["metrics"] == {"spectra_md_aborted": 0.0}


def test_full_spectra_set_with_dielectric_model(tmp_path, dielectric_stub):
    cfg = ValidationConfig(
        calculator=EmtCalc(),
        spectra=_fast_spectra(
            which=["ir", "raman", "sfg"], calculator=dielectric_stub, save_series=True
        ),
    )
    result = run_validation_science(_frames(), EmtCalc(), cfg, out_dir=tmp_path)
    assert result.metrics["spectra_md_aborted"] == 0.0

    spectra_dir = tmp_path / "spectra"
    for stem in ("ir", "raman_vv", "raman_vh", "raman_unpolarized",
                 "raman_depolarization", "raman_iso", "raman_aniso",
                 "sfg_re", "sfg_im", "sfg_abs2"):
        assert (spectra_dir / f"{stem}.dat").is_file(), stem

    series = np.load(spectra_dir / "series.npz")
    assert series["dipole"].shape == (65, 3)
    assert series["polarizability"].shape == (65, 3, 3)


def test_reference_similarity_becomes_a_thresholdable_metric(tmp_path, dielectric_stub):
    # first pass: compute an IR spectrum, then feed it back as its own reference
    cfg = ValidationConfig(
        calculator=EmtCalc(),
        spectra=_fast_spectra(which=["ir"], calculator=dielectric_stub),
    )
    run_validation_science(_frames(), EmtCalc(), cfg, out_dir=tmp_path)
    self_ref = tmp_path / "spectra" / "ir.dat"

    cfg = ValidationConfig(
        calculator=EmtCalc(),
        spectra=_fast_spectra(
            which=["ir"], calculator=dielectric_stub, reference={"ir": str(self_ref)}
        ),
        thresholds={"ir_spectral_error": 0.05},
    )
    result = run_validation_science(_frames(), EmtCalc(), cfg, out_dir=tmp_path / "second")
    assert result.metrics["ir_spectral_error"] == pytest.approx(0.0, abs=1e-6)
    assert result.passed is True

    # a reference peaked far away fails the same threshold
    wrong = tmp_path / "wrong_ref.dat"
    grid = np.linspace(0, 4000, 500)
    np.savetxt(wrong, np.column_stack([grid, np.exp(-((grid - 3500) / 10) ** 2)]))
    cfg = ValidationConfig(
        calculator=EmtCalc(),
        spectra=_fast_spectra(
            which=["ir"], calculator=dielectric_stub, reference={"ir": str(wrong)}
        ),
        thresholds={"ir_spectral_error": 0.05},
    )
    result = run_validation_science(_frames(), EmtCalc(), cfg, out_dir=tmp_path / "third")
    assert result.metrics["ir_spectral_error"] > 0.5
    assert result.passed is False


def test_enhancement_profile_applies_to_raman(tmp_path, dielectric_stub):
    profile = tmp_path / "enh.dat"
    np.savetxt(profile, np.column_stack([[0.0, 4000.0], [0.0, 0.0]]))  # kill everything
    cfg = ValidationConfig(
        calculator=EmtCalc(),
        spectra=_fast_spectra(
            which=["raman"], calculator=dielectric_stub, enhancement_file=str(profile)
        ),
    )
    run_validation_science(_frames(), EmtCalc(), cfg, out_dir=tmp_path)
    enhanced = np.loadtxt(tmp_path / "spectra" / "raman_vv_enhanced.dat")
    plain = np.loadtxt(tmp_path / "spectra" / "raman_vv.dat")
    assert np.allclose(enhanced[:, 1], 0.0)
    assert plain[:, 1].max() > 0.0
    # the surface-normal (SERS) component is written and enhanced too
    assert np.loadtxt(tmp_path / "spectra" / "raman_zz.dat")[:, 1].max() > 0.0
    assert np.allclose(np.loadtxt(tmp_path / "spectra" / "raman_zz_enhanced.dat")[:, 1], 0.0)


def test_aborted_md_is_a_metric_not_a_crash(tmp_path, monkeypatch):
    from traincraft.validation import dynamics as dyn_mod

    monkeypatch.setattr(dyn_mod, "MAX_FORCE_EV_A", 1e-9)
    cfg = ValidationConfig(calculator=EmtCalc(), spectra=_fast_spectra())
    result = run_validation_science(_frames(), EmtCalc(), cfg, out_dir=tmp_path)
    assert result.metrics["spectra_md_aborted"] == 1.0
    assert not (tmp_path / "spectra" / "vdos.dat").exists()
    assert (tmp_path / "spectra" / "spectra.json").is_file()


def test_spectra_config_validators():
    with pytest.raises(ValueError, match="must not be empty"):
        SpectraConfig(which=[])
    with pytest.raises(ValueError, match="three of x/y/z"):
        SpectraConfig(sfg_component="qq")
    with pytest.raises(ValueError, match="reference for"):
        SpectraConfig(which=["vdos"], reference={"ir": "ref.dat"})
    with pytest.raises(ValueError, match="enhancement_file"):
        SpectraConfig(which=["ir"], enhancement_file="enh.dat")
    with pytest.raises(ValueError, match="freq_range"):
        SpectraConfig(freq_range=(500.0, 100.0))
    with pytest.raises(ValueError, match="model_type"):
        MaceCalc(model_type="DipoleMACE")  # no model_path


def test_loader_resolves_validation_paths(tmp_path):
    for name in ("test.extxyz", "ref_ir.dat", "enh.dat"):
        (tmp_path / name).touch()
    cfg_file = tmp_path / "config.toml"
    cfg_file.write_text(
        '[run]\nname = "r"\n\n[geometry.builder]\ntype = "molecule"\nname = "H2O"\n\n'
        '[validation]\ntest_file = "test.extxyz"\n\n'
        '[validation.spectra]\nwhich = ["ir", "raman"]\n'
        'reference = { ir = "ref_ir.dat" }\nenhancement_file = "enh.dat"\n'
    )
    cfg = load_config(cfg_file)
    assert cfg.validation.test_file == str(tmp_path / "test.extxyz")
    assert cfg.validation.spectra.reference["ir"] == str(tmp_path / "ref_ir.dat")
    assert cfg.validation.spectra.enhancement_file == str(tmp_path / "enh.dat")
    # loads_config (string form) is documented not to resolve paths
    plain = loads_config(cfg_file.read_text())
    assert plain.validation.test_file == "test.extxyz"
