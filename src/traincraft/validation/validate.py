"""Validation stage: measure a trained model against reference-labeled frames.

This is the trust anchor of the pipeline. It produces a **data-first**
``quality_report.json``: per-property parity metrics (RMSE/MAE, per-element
force errors), optional pass/fail thresholds, and per-frame energy parity data.
The same file serves three consumers — the researcher reading the report, the
active-learning loop deciding convergence, and any dashboard rendering plots —
so quality is a recorded artifact, not an impression.

The model under test is just a calculator: by default the one the ``train``
stage produced (``model/manifest.json`` → a ``mace`` calculator on its
``model_path``), overridable with an explicit ``[validation.calculator]``.
Reference frames come from, in order: ``test_file`` if set, the training
holdout ``model/valid.xyz`` (frames the model never trained on), else the
latest labeled/dataset artifact.
"""

from __future__ import annotations

import json
import logging
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from ase.io import read as ase_read

from ..calculators import make_calculator
from ..core import Structure
from ..datasets.io import read_frames
from .metrics import array_metrics, energy_metrics, force_metrics

logger = logging.getLogger(__name__)

REPORT_NAME = "quality_report.json"


@dataclass
class ValidationResult:
    """Outcome of a validation run (mirrors ``quality_report.json``)."""

    metrics: dict
    checks: list[dict]
    passed: bool | None  # None when no thresholds were configured
    n_frames: int
    n_failed: int
    report: dict = field(default_factory=dict)
    report_path: Path | None = None


def _as_array(value) -> np.ndarray | None:
    if value is None:
        return None
    if isinstance(value, str):
        try:
            value = json.loads(value)
        except json.JSONDecodeError:
            return None
    return np.asarray(value, dtype=float)


def _full_stress(value) -> np.ndarray:
    """Normalize a stress (Voigt-6, 3×3, or flat-9) to a flat 3×3 tensor."""
    a = np.asarray(value, dtype=float).ravel()
    if a.size == 9:
        return a.reshape(3, 3)
    if a.size == 6:  # Voigt order: xx, yy, zz, yz, xz, xy
        xx, yy, zz, yz, xz, xy = a
        return np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])
    raise ValueError(f"stress with {a.size} components (expected 6 or 9)")


# --- reference frames --------------------------------------------------------

def _ref_properties(atoms) -> dict:
    """Properties from training-format ``REF_*`` keys (see training/base.py)."""
    props: dict = {}
    if "REF_forces" in atoms.arrays:
        props["forces"] = np.asarray(atoms.arrays["REF_forces"], dtype=float)
    if "REF_energy" in atoms.info:
        props["energy"] = float(atoms.info["REF_energy"])
    for key in ("stress", "dipole", "polarizability"):
        value = _as_array(atoms.info.get(f"REF_{key}"))
        if value is not None:
            props[key] = value
    return props


def load_reference_frames(path: str | Path) -> list[Structure]:
    """Read labeled frames from either TrainCraft (``tc_*``) or training
    (``REF_*``) extended-XYZ files."""
    images = ase_read(str(path), index=":", format="extxyz")
    if not isinstance(images, list):
        images = [images]
    if images and any(
        k.startswith("REF_") for k in (*images[0].info, *images[0].arrays)
    ):
        return [Structure(atoms=a, properties=_ref_properties(a)) for a in images]
    return read_frames(path)


# --- model under test --------------------------------------------------------

def resolve_calculator(cfg, model_manifest: Path):
    """The model to validate: explicit ``[validation.calculator]``, else the
    model the ``train`` stage recorded in ``model/manifest.json``."""
    if cfg.calculator is not None:
        return cfg.calculator
    if model_manifest.exists():
        manifest = json.loads(model_manifest.read_text())
        model_path = manifest.get("model_path")
        if model_path:
            from ..config.models import MaceCalc

            return MaceCalc(model_path=model_path)
    raise ValueError(
        "validation needs a model to test: set [validation.calculator] explicitly, "
        "or run a [training] stage first so the trained model is picked up from "
        f"{model_manifest}"
    )


# --- the run ------------------------------------------------------------------

def _apply_thresholds(metrics: dict, thresholds: dict) -> tuple[list[dict], bool | None]:
    flat = {k: v for k, v in metrics.items() if isinstance(v, (int, float))}
    checks = []
    for name, limit in sorted(thresholds.items()):
        if name not in flat:
            raise ValueError(
                f"unknown threshold metric {name!r}; available: {sorted(flat)}"
            )
        value = flat[name]
        checks.append(
            {"metric": name, "value": value, "threshold": limit, "passed": value <= limit}
        )
    passed = all(c["passed"] for c in checks) if checks else None
    return checks, passed


def run_validation(frames: list[Structure], calc_cfg, cfg, *, out_dir=None) -> ValidationResult:
    """Predict every reference property on ``frames`` with ``calc_cfg`` and
    compare; write ``quality_report.json`` under ``out_dir`` when given.

    A frame whose core (energy/forces) prediction fails is skipped and recorded,
    consistent with the labeling stage; optional properties (stress, dipole,
    polarizability) that the calculator cannot produce are dropped per property.
    """
    if cfg.max_frames is not None:
        frames = frames[: cfg.max_frames]
    if not frames:
        raise ValueError("validation has no reference frames to compare against")

    calc = make_calculator(calc_cfg)
    requested = set(cfg.properties) if cfg.properties else None

    def want(prop: str) -> bool:
        return requested is None or prop in requested

    e_ref: list[float] = []
    e_pred: list[float] = []
    n_atoms: list[int] = []
    f_ref: list[np.ndarray] = []
    f_pred: list[np.ndarray] = []
    f_rmse_per_frame: list[float] = []
    symbols: list[list[str]] = []
    tensor_pairs: dict[str, list[tuple[np.ndarray, np.ndarray]]] = {}
    failures: list[dict] = []

    for i, s in enumerate(frames):
        ref = s.properties
        atoms = s.to_ase(with_properties=False)
        atoms.calc = calc
        try:
            ref_e = ref.get("energy")
            if want("energy") and ref_e is not None:
                e_pred.append(float(atoms.get_potential_energy()))
                e_ref.append(float(ref_e))
                n_atoms.append(len(atoms))
            ref_f = _as_array(ref.get("forces"))
            if want("forces") and ref_f is not None:
                pred_f = np.asarray(atoms.get_forces())
                f_pred.append(pred_f)
                f_ref.append(ref_f)
                symbols.append(atoms.get_chemical_symbols())
                f_rmse_per_frame.append(float(np.sqrt(np.mean((pred_f - ref_f) ** 2))))
        except Exception as exc:
            failures.append({"frame": i, "error": f"{type(exc).__name__}: {exc}"})
            logger.warning("validation frame %d failed, skipping: %s", i, exc)
            continue

        # Optional tensor properties: drop per property if the calculator
        # cannot produce them, without voiding the frame's E/F comparison.
        for prop in ("stress", "dipole", "polarizability"):
            ref_value = _as_array(ref.get(prop))
            if not want(prop) or ref_value is None:
                continue
            try:
                if prop == "stress":
                    if not atoms.get_pbc().any():
                        continue
                    pair = (_full_stress(ref_value), _full_stress(atoms.get_stress()))
                elif prop == "dipole":
                    pair = (ref_value.ravel(), np.asarray(atoms.get_dipole_moment()).ravel())
                else:
                    pol = getattr(calc, "results", {}).get("polarizability")
                    if pol is None:
                        continue
                    pair = (ref_value.ravel(), np.asarray(pol).ravel())
            except Exception as exc:
                logger.debug("frame %d: no %s from calculator (%s)", i, prop, exc)
                continue
            tensor_pairs.setdefault(prop, []).append(pair)

    metrics: dict = {}
    if e_ref:
        metrics.update(energy_metrics(e_ref, e_pred, n_atoms))
    if f_ref:
        metrics.update(force_metrics(f_ref, f_pred, symbols))
    for prop, pairs in tensor_pairs.items():
        metrics.update(array_metrics(prop, [r for r, _ in pairs], [p for _, p in pairs]))

    if not metrics:
        first = failures[0]["error"] if failures else "no reference properties found"
        raise RuntimeError(
            f"validation produced no comparable predictions over {len(frames)} frames "
            f"({first})"
        )

    checks, passed = _apply_thresholds(metrics, cfg.thresholds)

    report = {
        "calculator": calc_cfg.model_dump(),
        "n_frames": len(frames),
        "n_compared": len(frames) - len(failures),
        "n_failed": len(failures),
        "failures": failures,
        "properties": sorted(
            {m.split("_")[0] for m in metrics if isinstance(metrics[m], (int, float))}
        ),
        "metrics": metrics,
        "thresholds": dict(cfg.thresholds),
        "checks": checks,
        "passed": passed,
        "parity": {
            "energy": [[r, p] for r, p in zip(e_ref, e_pred, strict=True)],
            "n_atoms": n_atoms,
            "forces_rmse_per_frame": f_rmse_per_frame,
        },
    }

    report_path = None
    if out_dir is not None:
        report_path = _write_report(report, out_dir)

    return ValidationResult(
        metrics=metrics,
        checks=checks,
        passed=passed,
        n_frames=len(frames),
        n_failed=len(failures),
        report=report,
        report_path=report_path,
    )


def _write_report(report: dict, out_dir) -> Path:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    report_path = out_dir / REPORT_NAME
    report_path.write_text(json.dumps(report, indent=2))
    return report_path


# --- validation science: NVE stability probe + MD spectra ----------------------

def _stability_probes(frames, calc_cfg, scfg) -> dict:
    """NVE-probe the first ``n_structures`` frames; fold to worst-case metrics."""
    from .dynamics import run_probe_md, stability_metrics

    calc = make_calculator(calc_cfg)
    probes = []
    for i, s in enumerate(frames[: scfg.n_structures]):
        series = run_probe_md(
            s.to_ase(with_properties=False), calc,
            temperature=scfg.temperature, timestep=scfg.timestep,
            equilibration_steps=scfg.equilibration_steps, steps=scfg.steps,
            seed=i,
        )
        probes.append(
            {"frame": i, "aborted_at": series.aborted_at, **stability_metrics(series)}
        )
    metrics: dict = {"nve_aborted": max(p["nve_aborted"] for p in probes)}
    for name in ("nve_drift_mev_per_atom_ps", "nve_energy_std_mev_per_atom"):
        values = [p[name] for p in probes if name in p]
        if values:  # absent only when a probe died before its second sample
            metrics[name] = max(values)
    metrics["nve_temp_mean"] = float(
        np.mean([p["nve_temp_mean"] for p in probes])
    )
    return {"config": scfg.model_dump(), "probes": probes, "metrics": metrics}


def _load_two_column(path, what: str) -> np.ndarray:
    """A ``freq_cm1 intensity`` file (reference spectrum, enhancement profile)."""
    try:
        data = np.loadtxt(path, ndmin=2)
    except Exception as exc:
        raise ValueError(f"could not read {what} {path}: {exc}") from exc
    if data.shape[1] < 2:
        raise ValueError(f"{what} {path} needs two columns (freq_cm1, intensity)")
    return data[:, :2]


def _spectra_probe(frames, calc_cfg, cfg, out_dir) -> dict:
    """Production MD from the first reference frame -> reconstructed spectra.

    Writes each spectrum as a two-column ``.dat`` under ``out_dir`` plus one
    ``spectra.json`` (parameters, peak tables, metrics) — O(1) files. Returns
    ``{"detail", "metrics"}``; a reference-compared spectrum contributes a
    ``<name>_spectral_error`` metric.
    """
    from . import spectra as sp
    from .dynamics import run_probe_md

    which = set(cfg.which)
    capture = tuple(
        prop for prop, needed_by in
        (("dipole", {"ir", "sfg"}), ("polarizability", {"raman", "sfg"}))
        if needed_by & which
    )
    driver = make_calculator(calc_cfg)
    prop_calc = make_calculator(cfg.calculator) if cfg.calculator is not None else driver

    series = run_probe_md(
        frames[0].to_ase(with_properties=False), driver,
        temperature=cfg.temperature, timestep=cfg.timestep,
        equilibration_steps=cfg.equilibration_steps, steps=cfg.steps,
        sample_every=cfg.sample_every,
        prop_calc=prop_calc if capture else None, capture=capture, seed=0,
    )
    metrics: dict = {"spectra_md_aborted": 0.0 if series.completed else 1.0}
    detail: dict = {
        "config": cfg.model_dump(mode="json"),
        "n_samples": len(series.energy),
        "dt_fs": series.dt_fs,
        "aborted_at": series.aborted_at,
    }
    lo, hi = cfg.freq_range
    curves: dict[str, tuple] = {}  # file stem -> (freq, intensity)
    primary: dict[str, tuple] = {}  # spectrum name -> curve compared to a reference

    if series.completed:
        if "vdos" in which:
            nu, per = sp.vdos(
                series.velocities, series.masses, series.dt_fs, symbols=series.symbols
            )
            primary["vdos"] = curves["vdos"] = (nu, per.pop("total"))
            curves.update({f"vdos_{el}": (nu, y) for el, y in per.items()})
        if "ir" in which:
            nu, y = sp.ir_spectrum(series.dipole, series.dt_fs, cfg.temperature, qcf=cfg.qcf)
            primary["ir"] = curves["ir"] = (nu, y)
        if "raman" in which:
            raman = sp.raman_spectra(
                series.polarizability, series.dt_fs, cfg.temperature,
                laser_wavelength=cfg.laser_wavelength, qcf=cfg.qcf,
            )
            nu = raman.pop("freq")
            curves.update({f"raman_{name}": (nu, y) for name, y in raman.items()})
            primary["raman"] = curves["raman_unpolarized"]
            if cfg.enhancement_file:
                profile = _load_two_column(cfg.enhancement_file, "enhancement_file")
                gain = np.interp(nu, profile[:, 0], profile[:, 1])
                curves.update({
                    f"raman_{name}_enhanced": (nu, raman[name] * gain)
                    for name in ("vv", "vh", "unpolarized", "zz")
                })
        if "sfg" in which:
            sfg = sp.sfg_spectrum(
                series.polarizability, series.dipole, series.dt_fs, cfg.temperature,
                component=cfg.sfg_component, qcf=cfg.qcf,
            )
            nu = sfg.pop("freq")
            curves.update({f"sfg_{name}": (nu, y) for name, y in sfg.items()})
            primary["sfg"] = curves["sfg_im"]

        for name, ref_path in cfg.reference.items():
            ref = _load_two_column(ref_path, f"reference[{name}]")
            nu, y = primary[name]
            similarity = sp.spectral_similarity(
                nu, y, ref[:, 0], ref[:, 1], lo=lo, hi=hi, sigma=cfg.broadening,
                sticks_b=name in cfg.reference_sticks,
            )
            metrics[f"{name}_spectral_error"] = 1.0 - similarity

    detail["peaks"] = {
        name: sp.find_peaks(nu[(nu >= lo) & (nu <= hi)], y[(nu >= lo) & (nu <= hi)])[:10]
        for name, (nu, y) in primary.items()
    }
    detail["metrics"] = metrics

    if out_dir is not None:
        out_dir = Path(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        for stem, (nu, y) in curves.items():
            mask = (nu >= lo) & (nu <= hi)
            np.savetxt(
                out_dir / f"{stem}.dat",
                np.column_stack([nu[mask], y[mask]]),
                header="freq_cm1 intensity",
            )
        detail["files"] = sorted(f"{stem}.dat" for stem in curves)
        if cfg.save_series:
            arrays = {
                "time_fs": series.time_fs, "energy": series.energy,
                "temperature": series.temperature, "velocities": series.velocities,
                "masses": series.masses,
            }
            for key in ("dipole", "polarizability"):
                if (value := getattr(series, key)) is not None:
                    arrays[key] = value
            np.savez_compressed(out_dir / "series.npz", **arrays)
        (out_dir / "spectra.json").write_text(json.dumps(detail, indent=2))

    return {"detail": detail, "metrics": metrics}


def run_validation_science(frames, calc_cfg, cfg, *, out_dir=None) -> ValidationResult:
    """Parity plus the configured physics probes, folded into one report.

    Runs ``run_validation`` (parity), then the NVE stability probe
    (``cfg.stability``) and the MD spectra reconstruction (``cfg.spectra``,
    artifacts under ``<out_dir>/spectra/``); probe metrics join the flat
    ``metrics`` dict and thresholds are applied once over the union, so
    ``nve_*`` / ``*_spectral_error`` names threshold exactly like parity
    metrics. A probe whose MD aborts is a *result* (``nve_aborted = 1``,
    ``spectra_md_aborted = 1``), not an exception.
    """
    parity_cfg = cfg.model_copy(update={"thresholds": {}}) if cfg.thresholds else cfg
    result = run_validation(frames, calc_cfg, parity_cfg, out_dir=None)
    report = result.report

    if cfg.stability is not None:
        stability = _stability_probes(frames, calc_cfg, cfg.stability)
        report["stability"] = stability
        result.metrics.update(stability["metrics"])
        report["metrics"] = result.metrics

    if cfg.spectra is not None:
        spectra = _spectra_probe(
            frames, calc_cfg, cfg.spectra,
            Path(out_dir) / "spectra" if out_dir is not None else None,
        )
        report["spectra"] = spectra["detail"]
        result.metrics.update(spectra["metrics"])
        report["metrics"] = result.metrics

    checks, passed = _apply_thresholds(result.metrics, cfg.thresholds)
    report.update(thresholds=dict(cfg.thresholds), checks=checks, passed=passed)
    result.checks, result.passed = checks, passed

    if out_dir is not None:
        result.report_path = _write_report(report, out_dir)
    return result
