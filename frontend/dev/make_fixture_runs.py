"""Fabricate a runs directory with realistic event logs for frontend verification."""

import json
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path

OUT = Path(sys.argv[1])
NOW = datetime.now(timezone.utc)


def ts(minutes_ago: float) -> str:
    return (NOW - timedelta(minutes=minutes_ago)).isoformat(timespec="seconds")


def write_events(run: str, events: list[dict]) -> Path:
    d = OUT / run
    d.mkdir(parents=True, exist_ok=True)
    with (d / "events.jsonl").open("w") as fh:
        for e in events:
            fh.write(json.dumps(e) + "\n")
    return d


# --- completed run with a quality report ------------------------------------
stages = ["geometry", "sample", "label", "train", "validate"]
t = 130.0
events = [{"ts": ts(t), "stage": "run", "event": "start", "engine": "local", "stages": stages}]
durations = {"geometry": 1, "sample": 3, "label": 45, "train": 60, "validate": 5}
for st in stages:
    events.append({"ts": ts(t), "stage": st, "event": "start"})
    t -= durations[st]
    done = {"ts": ts(t), "stage": st, "event": "done"}
    if st == "label":
        done["n_frames"] = 120
    events.append(done)
d = write_events("tio2-anatase", events)
(d / "validation").mkdir()
(d / "validation" / "quality_report.json").write_text(json.dumps({
    "calculator": {"kind": "vasp"},
    "n_frames": 25,
    "n_compared": 25,
    "n_failed": 0,
    "properties": ["energy", "forces"],
    "metrics": {
        "energy_rmse": 0.00214, "energy_mae": 0.00161,
        "forces_rmse": 0.0782, "forces_mae": 0.0511,
    },
    "thresholds": {"energy_rmse": 0.005, "forces_rmse": 0.1},
    "checks": [
        {"metric": "energy_rmse", "value": 0.00214, "threshold": 0.005, "passed": True},
        {"metric": "forces_rmse", "value": 0.0782, "threshold": 0.1, "passed": True},
    ],
    "passed": True,
}))
(d / "labeled_dft").mkdir()
(d / "labeled_dft" / "manifest.json").write_text(json.dumps({"n_frames": 120, "n_failed": 0}))

# --- run currently in its label stage, with live receipts --------------------
planned = ["geometry", "sample", "label", "train"]
events = [
    {"ts": ts(24), "stage": "run", "event": "start", "engine": "slurm", "stages": planned},
    {"ts": ts(24), "stage": "geometry", "event": "start"},
    {"ts": ts(23), "stage": "geometry", "event": "done", "n_structures": 64},
    {"ts": ts(23), "stage": "sample", "event": "start"},
    {"ts": ts(18), "stage": "sample", "event": "done", "n_frames": 96},
    {"ts": ts(18), "stage": "label", "event": "start"},
]
d = write_events("water-64", events)
(d / "labeled_dft").mkdir()
with (d / "labeled_dft" / "receipts.jsonl").open("w") as fh:
    for i in range(36):
        status = "failed" if i in (7, 21) else "ok"
        fh.write(json.dumps({"ts": ts(17 - i * 0.4), "frame": i, "status": status}) + "\n")

# --- failed run ---------------------------------------------------------------
events = [
    {"ts": ts(60 * 26), "stage": "run", "event": "start", "engine": "local",
     "stages": ["geometry", "sample", "label", "train"]},
    {"ts": ts(60 * 26), "stage": "geometry", "event": "start"},
    {"ts": ts(60 * 26 - 2), "stage": "geometry", "event": "done"},
    {"ts": ts(60 * 26 - 2), "stage": "sample", "event": "start"},
    {"ts": ts(60 * 25), "stage": "sample", "event": "done", "n_frames": 200},
    {"ts": ts(60 * 25), "stage": "label", "event": "start"},
    {"ts": ts(60 * 24), "stage": "label", "event": "done", "n_frames": 197},
    {"ts": ts(60 * 24), "stage": "train", "event": "start"},
    {"ts": ts(60 * 23), "stage": "train", "event": "failed",
     "error": "mace_run_train exited 1: CUDA out of memory"},
]
write_events("mgo-slab", events)

# --- structure frames so the geometry + dataset (chemiscope) widgets have data.
# The service reads these back with datasets.io.read_frames; writing them through
# write_frames keeps the tc_-prefixed extxyz convention canonical. Needs ase +
# traincraft importable (run under the service env, PYTHONPATH=src) — a bare run
# still emits the event logs above.
try:
    import numpy as np
    from ase import Atoms

    from traincraft.core import Provenance, Structure
    from traincraft.datasets.io import write_frames
except ImportError as exc:
    print(f"structure frames skipped ({exc}) — event logs only")
else:
    rng = np.random.default_rng(0)

    def _cell(n_ti: int, n_o: int, rattle: float) -> Atoms:
        # a small periodic box; exact chemistry is irrelevant, valid geometry is
        cell = np.diag([7.6, 7.6, 9.5])
        n = n_ti + n_o
        pos = rng.random((n, 3)) @ cell + rng.normal(0, rattle, (n, 3))
        return Atoms(symbols=["Ti"] * n_ti + ["O"] * n_o, positions=pos, cell=cell, pbc=True)

    def _frames(n: int, origin: str, source: str, labeled: bool, rattle: float) -> list:
        out = []
        for i in range(n):
            atoms = _cell(8, 16, rattle)
            props: dict = {}
            if labeled:
                props["energy"] = -220.0 - 24 * i / max(n - 1, 1) + float(rng.normal(0, 0.3))
                props["forces"] = rng.normal(0, 0.35, (len(atoms), 3))
            out.append(Structure(atoms=atoms, properties=props,
                                  provenance=Provenance(origin=origin, source=source)))
        return out

    ta = OUT / "tio2-anatase"
    write_frames(ta / "structures" / "initial.extxyz", _frames(1, "generated", "builder:anatase", False, 0.0))
    write_frames(ta / "candidates" / "candidates.extxyz", _frames(40, "ml_sampled", "md@300K", False, 0.25))
    write_frames(ta / "selected" / "selected.extxyz", _frames(15, "ml_sampled", "fps", False, 0.25))
    write_frames(ta / "labeled_dft" / "labeled.extxyz", _frames(25, "dft_labeled", "vasp", True, 0.25))

    wa = OUT / "water-64"
    write_frames(wa / "structures" / "initial.extxyz", _frames(1, "generated", "builder:water", False, 0.0))
    write_frames(wa / "candidates" / "candidates.extxyz", _frames(30, "ml_sampled", "md@300K", False, 0.3))
    print("wrote frames: tio2-anatase (seeds/candidates/selected/labeled), water-64 (seeds/candidates)")

print(f"fixture runs at {OUT}")
