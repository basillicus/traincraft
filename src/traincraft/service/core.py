"""Shared service operations — plain functions over the library API.

Both the HTTP app (``service/app.py``) and the MCP server
(``service/mcp_server.py``) are thin wrappers around these functions, so the
two surfaces expose exactly the same capabilities and cannot drift. Everything
here is dependency-free (no fastapi/mcp imports) and returns JSON-able dicts.

The service is **local-first**: it reads the same on-disk state the CLI reads
(``events.jsonl`` per run + stage manifests), so it needs no daemon or database
beside the runs directory itself.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

from ..config import load_config, loads_config
from ..orchestration import submit_slurm
from ..orchestration.stages import enabled_stages, workspace_for
from ..state import RunIndex, run_status
from ..validation import REPORT_NAME

_MANIFESTS = {
    "label": ("labeled_dft", "manifest.json"),
    "train": ("model", "manifest.json"),
}

# Frame artifacts by *data stage* (the workbench vocabulary), each a point in the
# funnel: the seeds geometry builds, everything the sampler produced, the subset
# selection kept, and the DFT-labeled set. Values mirror stages.py's _ARTIFACT.
_FRAME_STAGES = {
    "seeds": ("structures", "initial.extxyz"),
    "candidates": ("candidates", "candidates.extxyz"),
    "selected": ("selected", "selected.extxyz"),
    "labeled": ("labeled_dft", "labeled.extxyz"),
}


def _run_dir(outdir: str | Path, name: str) -> Path:
    """Resolve a run name below ``outdir``, refusing path escapes."""
    if not name or "/" in name or "\\" in name or name in (".", ".."):
        raise FileNotFoundError(f"not a run name: {name!r}")
    run_dir = Path(outdir) / name
    if not run_dir.is_dir():
        raise FileNotFoundError(f"no run named {name!r} under {outdir}")
    return run_dir


def list_runs(outdir: str | Path) -> list[dict]:
    """Every run under ``outdir`` (index refreshed first), newest first."""
    index = RunIndex(outdir)
    index.refresh()
    return [
        {k: st.get(k) for k in ("name", "status", "last_stage", "engine", "started", "updated")}
        for st in index.runs()
    ]


def get_run(outdir: str | Path, name: str) -> dict:
    """Full per-stage status of one run, straight from its event log."""
    return run_status(_run_dir(outdir, name))


def get_events(outdir: str | Path, name: str) -> list[dict]:
    """The raw event log of one run (oldest first)."""
    from ..state import read_events

    return read_events(_run_dir(outdir, name))


def get_report(outdir: str | Path, name: str) -> dict:
    """The run's validation ``quality_report.json`` (metrics, checks, passed)."""
    path = _run_dir(outdir, name) / "validation" / REPORT_NAME
    if not path.exists():
        raise FileNotFoundError(f"run {name!r} has no quality report (no validate stage yet)")
    return json.loads(path.read_text())


def get_manifest(outdir: str | Path, name: str, stage: str) -> dict:
    """A stage's ``manifest.json`` (stages that write one: label, train)."""
    if stage not in _MANIFESTS:
        raise FileNotFoundError(
            f"stage {stage!r} writes no manifest; choose from {sorted(_MANIFESTS)}"
        )
    sub, fname = _MANIFESTS[stage]
    path = _run_dir(outdir, name) / sub / fname
    if not path.exists():
        raise FileNotFoundError(f"run {name!r} has no {stage} manifest yet")
    return json.loads(path.read_text())


def frame_stages(outdir: str | Path, name: str) -> list[str]:
    """Which data stages of a run actually have frames on disk, funnel order.

    Lets the workbench light up only the stages the run reached, instead of
    probing each with a request that 404s.
    """
    run_dir = _run_dir(outdir, name)
    return [s for s, (sub, fname) in _FRAME_STAGES.items() if (run_dir / sub / fname).exists()]


def get_frames(outdir: str | Path, name: str, stage: str) -> dict:
    """One data stage's structures + properties as a chemiscope dataset.

    Returns chemiscope's own JSON (``meta``/``structures``/``properties``) so the
    workbench viewer, a downloaded file, and chemiscope.org all read the same
    thing. ``stage`` is one of ``seeds|candidates|selected|labeled``.
    """
    if stage not in _FRAME_STAGES:
        raise FileNotFoundError(
            f"unknown data stage {stage!r}; choose from {sorted(_FRAME_STAGES)}"
        )
    sub, fname = _FRAME_STAGES[stage]
    path = _run_dir(outdir, name) / sub / fname
    if not path.exists():
        raise FileNotFoundError(f"run {name!r} has no {stage} frames yet")

    from ..datasets import read_frames

    frames = read_frames(path)
    return _to_chemiscope(frames, name=f"{name} · {stage}")


def _to_chemiscope(frames: list, name: str) -> dict:
    """Build a chemiscope dataset dict from a list of ``Structure``.

    Structure-level properties only (chemiscope's ``target: "structure"``): the
    map plots one point per frame. We always emit ``index`` and ``n_atoms`` so
    the map has axes even for unlabeled stages, add ``origin``/``source`` as
    categorical strings, and surface every scalar property shared by *all*
    frames (plus derived ``energy_per_atom`` and ``fmax``) so labeled data gets
    energies and force magnitudes without hard-coding a property list.
    """
    import numpy as np

    structures = [_structure_entry(s) for s in frames]
    n = len(frames)

    props: dict[str, dict] = {
        "index": {"target": "structure", "values": list(range(n))},
        "n_atoms": {"target": "structure", "values": [len(s.atoms) for s in frames]},
        "origin": {"target": "structure", "values": [s.provenance.origin for s in frames]},
    }
    if n and all(s.provenance.source for s in frames):
        props["source"] = {"target": "structure", "values": [s.provenance.source for s in frames]}

    # Scalar properties present (and numeric) on every frame, so value arrays are
    # always full-length — chemiscope rejects ragged ones.
    shared = set.intersection(*[_scalar_keys(s) for s in frames]) if frames else set()
    for key in sorted(shared):
        props[key] = {
            "target": "structure",
            "values": [float(s.properties[key]) for s in frames],
        }

    if "energy" in shared:
        props["energy_per_atom"] = {
            "target": "structure",
            "values": [float(s.properties["energy"]) / max(len(s.atoms), 1) for s in frames],
            "units": "eV/atom",
        }
    if frames and all(s.properties.get("forces") is not None for s in frames):
        props["fmax"] = {
            "target": "structure",
            "values": [float(np.linalg.norm(np.asarray(s.properties["forces"]), axis=1).max())
                       if len(s.atoms) else 0.0 for s in frames],
            "units": "eV/Å",
        }

    return {"meta": {"name": name}, "structures": structures, "properties": props}


def _scalar_keys(structure) -> set[str]:
    """Property keys whose value is a plain number (skip forces/arrays/None)."""
    return {
        k for k, v in structure.properties.items()
        if isinstance(v, (int, float)) and not isinstance(v, bool)
    }


def _structure_entry(structure) -> dict:
    """One chemiscope structure: symbols, xyz, and the cell when periodic."""
    atoms = structure.atoms
    pos = atoms.get_positions()
    entry = {
        "size": len(atoms),
        "names": [str(sym) for sym in atoms.get_chemical_symbols()],
        "x": pos[:, 0].tolist(),
        "y": pos[:, 1].tolist(),
        "z": pos[:, 2].tolist(),
    }
    cell = atoms.get_cell()
    if atoms.get_pbc().any() and cell.any():
        # chemiscope wants the cell row-major: [ax,ay,az, bx,by,bz, cx,cy,cz]
        entry["cell"] = [float(v) for v in cell.array.reshape(-1)]
    return entry


def validate_config_text(text: str) -> dict:
    """Validate a TOML config string; never raises.

    Returns ``{"valid": bool, "name", "stages", "errors"}`` — the same check as
    ``traincraft validate``, but on config *text* so callers need no file.
    """
    try:
        cfg = loads_config(text)
    except Exception as exc:
        return {"valid": False, "name": None, "stages": [], "errors": str(exc)}
    return {
        "valid": True,
        "name": cfg.run.name,
        "stages": enabled_stages(cfg),
        "errors": None,
    }


def read_config(config_path: str | Path) -> dict:
    """The workspace config file's current text. Returns ``{"path", "toml"}``."""
    path = Path(config_path)
    if not path.is_file():
        raise FileNotFoundError(f"no config file at {path}")
    return {"path": str(path), "toml": path.read_text()}


def write_config(config_path: str | Path, text: str) -> dict:
    """Replace the config file with ``text`` — but only if it validates.

    Returns the validation result plus ``saved``. An invalid config is never
    written (the caller keeps its draft), so the file on disk always loads.
    """
    result = validate_config_text(text)
    if result["valid"]:
        _write_atomic(Path(config_path), text)
    return {"saved": result["valid"], **result}


def patch_config(config_path: str | Path, updates: dict) -> dict:
    """Apply dotted-key ``updates`` to the config file, preserving everything else.

    ``{"sampling.temperature": 400.0}`` rewrites just that key through tomlkit,
    so comments and formatting survive — this is how widget edits become config
    edits. Missing intermediate tables are created. The patched text is
    validated and only written when valid; it is returned either way so the
    caller can show what the edit produced.
    """
    import tomlkit

    path = Path(config_path)
    if not path.is_file():
        raise FileNotFoundError(f"no config file at {path}")
    doc = tomlkit.parse(path.read_text())
    for dotted, value in updates.items():
        node = doc
        *parents, leaf = dotted.split(".")
        for part in parents:
            if part not in node:
                node[part] = tomlkit.table()
            node = node[part]
        node[leaf] = value
    text = tomlkit.dumps(doc)
    result = validate_config_text(text)
    if result["valid"]:
        _write_atomic(path, text)
    return {"saved": result["valid"], "toml": text, **result}


def set_constraints(
    config_path: str | Path,
    *,
    indices: list[int] | None = None,
    elements: list[str] | None = None,
    fragments: list[int] | None = None,
    below_z: float | None = None,
) -> dict:
    """Upsert (or clear) the geometry ``constraints`` transform in the config.

    This is how the workbench's atom picker freezes atoms: pass the selected
    ``indices`` (and/or ``elements``/``fragments``/``below_z``) and they land in a
    ``[[geometry.transforms]]`` block with ``type = "constraints"`` on the seed
    geometry. An existing constraints block is rewritten in place — comments and
    every *other* transform survive (tomlkit) — otherwise one is appended. Passing
    no selector removes the block (the picker's "clear"). Validated and only
    written when valid; returns ``{saved, toml, ...}`` like the other editors.
    """
    import tomlkit

    path = Path(config_path)
    if not path.is_file():
        raise FileNotFoundError(f"no config file at {path}")

    selectors: dict = {}
    if indices:
        selectors["indices"] = [int(i) for i in indices]
    if elements:
        selectors["elements"] = [str(e) for e in elements]
    if fragments:
        selectors["fragments"] = [int(f) for f in fragments]
    if below_z is not None:
        selectors["below_z"] = float(below_z)

    doc = tomlkit.parse(path.read_text())
    geom = doc.get("geometry")
    if geom is None:
        raise FileNotFoundError("config has no [geometry] section to constrain")
    transforms = geom.get("transforms")

    existing = next(
        (i for i, t in enumerate(transforms or []) if t.get("type") == "constraints"),
        None,
    )

    if not selectors:
        if existing is not None:
            del transforms[existing]
    elif existing is not None:
        block = transforms[existing]
        for key in ("indices", "elements", "fragments", "below_z"):
            if key in block:
                del block[key]
        for key, value in selectors.items():
            block[key] = value
    else:
        if transforms is None:
            geom["transforms"] = tomlkit.aot()
            transforms = geom["transforms"]
        block = tomlkit.table()
        block["type"] = "constraints"
        for key, value in selectors.items():
            block[key] = value
        transforms.append(block)

    text = tomlkit.dumps(doc)
    result = validate_config_text(text)
    if result["valid"]:
        _write_atomic(path, text)
    return {"saved": result["valid"], "toml": text, **result}


def _write_atomic(path: Path, text: str) -> None:
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text)
    tmp.replace(path)


def submit_config(config_path: str | Path, *, force: bool = False) -> dict:
    """Start the pipeline for a config file; return immediately.

    Slurm configs are submitted as dependency-chained jobs; anything else runs
    as a **detached local process** (output to ``<run>/local.log``). Either way
    progress is observable through the run's event log (``get_run``).
    """
    config_path = Path(config_path).resolve()
    cfg = load_config(config_path)
    ws = workspace_for(cfg)

    if cfg.orchestration is not None and cfg.orchestration.engine == "slurm":
        jobs = submit_slurm(cfg, str(config_path))
        return {
            "run": cfg.run.name,
            "dir": str(ws.root),
            "engine": "slurm",
            "jobs": {j.stage: j.job_id for j in jobs},
        }

    cmd = [sys.executable, "-m", "traincraft.cli", "run", str(config_path)]
    if force:
        cmd.append("--force")
    log = ws.root / "local.log"
    with log.open("ab") as fh:
        proc = subprocess.Popen(
            cmd, stdout=fh, stderr=subprocess.STDOUT, start_new_session=True
        )
    return {
        "run": cfg.run.name,
        "dir": str(ws.root),
        "engine": "local",
        "pid": proc.pid,
        "log": str(log),
    }
