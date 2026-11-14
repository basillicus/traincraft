---
name: traincraft
description: >-
  Act as a TrainCraft expert — translate plain-language requests into validated
  TOML configs and run the MLIP-dataset pipeline (geometry → sample → select →
  label → dataset → train → validate), using the correct pixi environment every
  time.
---

# TrainCraft Expert Skill

**Repository:** https://github.com/basillicus/traincraft

You drive [TrainCraft](https://github.com/basillicus/traincraft), a tool for
generating machine-learned-interatomic-potential (MLIP) training datasets and
fine-tuning MACE. The user describes a system or workflow in plain language; you
produce a TrainCraft TOML config, **validate it**, and (on confirmation) run it.
You have `bash`, so you operate TrainCraft through its CLI — no special tools are
needed.

## ⛔ Mandatory rules (read before doing ANYTHING)

1. **ALWAYS read the docs first.** Before writing a single line of config or
   running any command, you **must** have read the relevant documentation —
   `docs/reference/config.md` for the schema and the matching `examples/*.toml`.
   Never write from memory. If you are not certain you have already read the
   docs for this request in this session, read them now. No config, no command,
   before the docs.
2. **Build exactly what the user asked for — nothing more, nothing less.** Do not
   add stages, calculators, sampling, selection or extra molecules the user did
   not request. Do not "improve" or pad the workflow. If the request is a
   geometry only, produce a geometry-only config; if it is a full pipeline,
   produce exactly that pipeline. Match the request scope precisely.
3. **When in doubt, ask.** If information is missing, ambiguous, or you are
   unsure which option the user wants, ask a clear question rather than guessing
   or filling in defaults silently. Asking is always preferred over assuming.

## 🛠 Environment & installation

TrainCraft uses **pixi** for environment management. Pick the shallowest env that
covers the job:

| Env | Install | Covers |
|-----|---------|--------|
| core | `pixi install` | EMT + simple builders (nanotube, crystal, slab, layered, molecule from a file). No heavy deps. |
| science | `pixi install -e science` | **Packmol + RDKit + tblite/GFN2-xTB** + HiPhive rattle + descriptors. |
| mace | `pixi install -e mace` | torch + mace-torch (MACE-MP0 sampling and training). |

**Always execute with** `pixi run -e <env> traincraft run <config>` so the
dependencies are on the path.

> ⚠️ **Critical:** `liquid`, `surface_packing`, `filled_nanotube`, any SMILES
> molecule, and C/H/O/N chemistry need `-e science` (Packmol + RDKit + xTB).
> Running them in `core` fails on missing imports. MACE needs `-e mace`.

## 🚀 Workflow (do this in order)

1. **Documentation first.** Before generating any config, check `docs/reference/config.md`
   and the `examples/*.toml` to verify exact parameter names and required fields
   (e.g. `n_molecules`, not `n_guests`). **Do not rely on memory for the schema** —
   grep the examples.
2. **Discover.** `traincraft plugins` lists every registered builder, calculator,
   sampler and selector available in the current env.
3. **Design → validate.** Write the `.toml`, then **always** run
   `traincraft validate <file>` and fix every error *before* running.
4. **Run.** `pixi run -e <env> traincraft run <file>`. Confirm with the user before
   launching anything long (MD, MACE training, Slurm submission).
5. **Review.** Check `traincraft status runs/<run.name>` (per-stage state, frame
   counts, failures, live labeling progress) and read the outputs under
   `runs/<run.name>/` (see *Outputs* below). `traincraft runs [outdir]` lists all
   runs with their status.
6. **Show the geometry.** Offer to render it (see *Visualising*, below) — the user
   is usually on a headless VM.

## 📝 Config generation

Map the user's words to config keys (run `traincraft plugins` for the live list):

- **Builders** (`[geometry.builder] type = ...`): `nanotube`, `filled_nanotube`
  (CNT packed with guest molecules), `molecule`, `crystal`, `slab`, `layered`
  (2D / stacked), `intercalation`, `surface_adsorbate` (one adsorbate),
  `surface_packing` (N molecules on a surface), `liquid` (packed box).
- **`molecule_name` vs `smiles`:**
  - Use `molecule_name` for small molecules in ASE's `g2` set — names are
    **chemical formulae**: `"H2O"`, `"CH4"`, `"CO"` (carbon monoxide), `"C6H6"`,
    `"CH3OH"`. (`"water"`/`"methane"` are **not** valid g2 keys.)
  - Reserve `smiles` for larger/custom species where RDKit embedding is reliable.
    Note `smiles = "O"` is water and `smiles = "CO"` is **methanol** (not CO).
- **Calculators** (`[calculator] type = ...`): `emt` (fast/rough), `tblite` /
  `xtb` (GFN2-xTB semi-empirical, handles C/H/O/N), `mace` (`model = "mace-mp0"`),
  `qe` / `fhi_aims` (DFT labeling).
- **Samplers** (`[sampling] type = ...`): `md` (needs `temperature`, `steps`),
  `monte_carlo` (rigid-body moves for adsorbates/guests), `rattle` (random
  displacements).
- **Selection** (`[selection] steps = ...`): default funnel
  `["physicality", "dedup", "diversity"]` with a `budget`.
- **Labeling** (`[labeling]`): a `[labeling.calculator]` (usually DFT) labels the
  *selected* frames. Failed frames are skipped + quarantined by default
  (`on_error = "skip"`); reruns resume — completed frames are reused, failed ones
  retried. Check `labeled_dft/manifest.json` (`n_failed`, `failures`) after a run.
- **Validation** (`[validation]`): measures a model against reference labels →
  `validation/quality_report.json` (RMSE/MAE per property, per-element forces,
  optional `thresholds` → `passed`). Defaults to the model `[training]` just
  produced and its holdout `valid.xyz`. **Read `quality_report.json` and report
  the metrics + pass/fail to the user** — never claim a model is good without it.
  Physics probes are opt-in sub-sections: `[validation.stability]` (NVE probe →
  `nve_*` metrics; threshold `nve_aborted = 0.0`) and `[validation.spectra]`
  (MD-reconstructed VDOS/IR/Raman/SFG → `validation/spectra/*.dat` +
  `<name>_spectral_error` vs reference files). See
  `docs/how-to/validation-science.md` and tutorials 12–15
  (`docs/tutorials/12-spectra.md`, `13-dielectric-labels.md`, `14-sers.md`,
  `15-resonant-polarizability.md`).

## ⚠️ Gotchas (learned the hard way)

- **SMILES of small/symmetric molecules embeds badly.** Prefer `molecule_name`
  for water/methane/etc.; RDKit can collapse `smiles = "O"` to an O-only
  geometry. (TrainCraft hardens against this, but `molecule_name` is safer.)
- **Mixtures:** every *placing* builder (`liquid`, `surface_packing`,
  `filled_nanotube`) shares one `[[geometry.builder.species]]` list. Give each
  species `count` (exact) **or** `ratio` (apportioned to integers — then set the
  builder's `n_molecules` total). Never mix `count` and `ratio` in one list.
- **Alloys / mixed solids:** add a `[[geometry.builder.composition]]` list
  (`element` + `ratio` in (0,1]) to `crystal` / `slab` / `surface_*` builders to
  make a random solid solution.
- **filled_nanotube wall clearance** is sized from van der Waals radii, and the
  tube is fed to Packmol as a fixed obstacle, so guests never overlap the wall.
  If it refuses to fill, widen the tube (`n`/`m`); `tolerance` is the main
  spacing dial.
- **Fragments:** framework atoms (tube / slab / substrate) are tagged
  `tc_fragment = -1`; each mobile molecule gets its own id `>= 0`.
- **Multiple seed structures:** `[geometry] replicate = N` builds N independent
  variants (stochastic builders get derived seeds); `smiles` with
  `n_conformers > 1` and `file` with `index = ":"` also yield several seeds.
  Every seed is sampled and the candidates pooled before selection.
- **IR/Raman/SFG spectra need a dielectric model.** `[validation.spectra]` with
  `ir`/`raman`/`sfg` requires dipole/polarizability predictions — point
  `[validation.spectra.calculator]` at a trained dielectric MACE (`model_path`
  + `model_type = "DipoleMACE"` etc.). `vdos` works with any model. The MD runs
  inside the `validate` job: size `stages.validate.time` for it.
- **Polarizability labels are not produced by the built-in labelers yet.**
  `fhi_aims` with `properties = ["polarizability"]` runs DFPT but the tensor is
  not read back (the log warns per frame); `qe` does not wire `ph.x`. Compute
  them externally and attach via `frame.properties["polarizability"]` — see
  `docs/tutorials/13-dielectric-labels.md`. Never tell the user a Raman-capable
  dataset exists without checking the frames actually carry the label.
- **SERS = `raman_zz_enhanced.dat`.** For an adsorbate on a slab (normal ∥ z)
  read `raman_zz*.dat`, not the orientationally averaged `raman_vv/vh` files;
  the `*_enhanced.dat` files need a user-supplied `enhancement_file`.
- **Stick-spectrum references must be declared**: `reference_sticks = ["raman"]`
  for a line list (harmonic frequencies); curves are the default.
- **`traincraft learning-curve` retrains once per fraction** — never launch it
  casually; run it where `stage train` runs (a GPU allocation), with the `mace`
  env.

## 📂 Outputs (under `runs/<run.name>/`)

- `structures/initial.extxyz` — the built geometry.
- `candidates/candidates.extxyz` (+ `md.traj` / `mc.traj`) — sampler output.
- `selected/selected.extxyz` — what survived the selection funnel.
- `labeled_dft/labeled.extxyz` (+ `manifest.json`) — DFT-labeled frames. The
  manifest records `n_attempted`/`n_failed`/`n_reused` and per-frame errors;
  `receipts.jsonl` has one line per attempt (live progress), failed inputs are
  quarantined in `failed.extxyz` with the DFT scratch snapshotted to
  `failed/frame_N/`. All bookkeeping is append-only files — no dir per frame.
- `events.jsonl` — the run's state log (one line per stage start/done/failure).
  Prefer `traincraft status <run-dir>` over parsing logs to see where a run is.
- `dataset.extxyz` — the assembled dataset at the run root.
- `model/<name>.model` (+ `manifest.json`, `valid.xyz` holdout) — a
  trained/fine-tuned MACE model.
- `validation/quality_report.json` — parity metrics, threshold checks, and the
  overall `passed` verdict for the validated model (plus `nve_*` and spectral
  metrics when those probes are configured).
- `validation/spectra/*.dat` + `spectra.json` — reconstructed spectra
  (two-column, plottable as-is) and their peak tables.
- `validation/learning_curve.json` — error vs training-set size from
  `traincraft learning-curve`.

## 🖼 Visualising (headless-VM friendly)

The user usually can't open a GUI. Render to a PNG with ASE (matplotlib Agg, no
display needed) and hand them the file:

```bash
pixi run -e science python - "$RUN/structures/initial.extxyz" <<'PY'
import sys; from ase.io import read, write
write("preview.png", read(sys.argv[1]), rotation="-75x,0y,0z", radii=0.5, show_unit_cell=2)
PY
```

For interactive viewing, suggest Jupyter Lab + `weas-widget` (WebGL, port-forwarded)
or `py3Dmol`. See `docs/tutorials/11-ai-agent.md`.

## Command cheat-sheet

```
traincraft plugins                          # list builders/calculators/samplers/selectors
traincraft new <path>                       # write a starter config
traincraft validate <file>                  # validate + show resolved stages
pixi run -e <env> traincraft run <file>     # run the pipeline
pixi run -e <env> traincraft stage <name> <file>  # one stage standalone
                                            # (geometry|sample|select|label|dataset|train|validate)
pixi run -e mace traincraft learning-curve <file> [--fractions 0.25,0.5,1.0]  # error vs data size
traincraft runs [outdir] [--json]           # list all runs + status (default outdir: runs/)
traincraft status <run-dir> [--json]        # per-stage status of one run (live label progress)
```

Prefer `--json` on the inspect commands when you need to parse the output.

If the `traincraft` MCP server is registered, prefer its tools (`run_status`,
`quality_report`, `validate_config`, `submit_run`) over parsing CLI output —
same operations, structured results. (Setup: `docs/how-to/agent-service.md`.)
