# Python API

TrainCraft exposes a curated public API via `import traincraft`. Every stage
that the CLI runs is available as a standalone Python function.

---

## Top-level functions

```python
import traincraft as tc

# Config
cfg  = tc.load_config("my_run.toml")   # → TrainCraftConfig
cfg2 = tc.loads_config(toml_string)    # → TrainCraftConfig

# Pipeline stages (pure functions — same ones the CLI calls)
seeds      = tc.build_geometries(cfg.geometry)  # N seed structures
structure  = tc.build_geometry(cfg.geometry)    # exactly-one convenience
calc       = tc.make_calculator(cfg.calculator)
frames     = tc.run_sampling(structure, calc, job, cfg.sampling)
selected   = tc.run_funnel(frames, cfg.selection)
labeled    = tc.label_frames(selected, cfg.labeling.calculator, out_dir=out)
result     = tc.run_training(labeled, cfg.training, job)
quality    = tc.run_validation(labeled, calc_cfg, cfg.validation, out_dir=out)
summary    = tc.run_pipeline(cfg)      # the whole pipeline

# Dataset IO
tc.write_frames("out.extxyz", frames)
frames = tc.read_frames("dataset.extxyz")
```

---

## `Structure`

::: traincraft.core.structure.Structure
    options:
      members:
        - hash
        - from_ase
        - to_ase
        - copy
        - fragments
        - n_fragments
        - set_fragments
        - to_pymatgen
        - from_pymatgen
        - to_rdkit
        - from_rdkit

---

## `Provenance`

::: traincraft.core.provenance.Provenance
    options:
      members:
        - to_dict
        - from_dict

---

## `Workspace` and `Job`

::: traincraft.core.workspace.Workspace
    options:
      members:
        - subdir
        - job

::: traincraft.core.workspace.Job
    options:
      members:
        - path

---

## Geometry

::: traincraft.geometry.build_geometries

::: traincraft.geometry.build_geometry

---

## Converter

::: traincraft.core.converter.ase_to_pymatgen

::: traincraft.core.converter.pymatgen_to_ase

::: traincraft.core.converter.ase_to_rdkit

::: traincraft.core.converter.rdkit_to_ase

---

## Fragment helpers

::: traincraft.core.fragments.get_fragments

::: traincraft.core.fragments.set_fragments

::: traincraft.core.fragments.infer_fragments

::: traincraft.core.fragments.fragment_ids

::: traincraft.core.fragments.fragment_mask

---

## Registry

::: traincraft.core.registry.register

::: traincraft.core.registry.get

::: traincraft.core.registry.available

---

## Dataset

::: traincraft.datasets.dataset.Dataset
    options:
      members:
        - append
        - filter
        - write

::: traincraft.datasets.io.write_frames

::: traincraft.datasets.io.read_frames

---

## Validation

::: traincraft.validation.validate.run_validation

::: traincraft.validation.validate.ValidationResult

::: traincraft.validation.validate.load_reference_frames

::: traincraft.validation.validate.resolve_calculator

---

## Run state

Event logs + run index (see the [CLI's `runs`/`status`](cli.md#traincraft-runs)
for the command-line view). One `events.jsonl` per run is the source of truth;
the SQLite index is a disposable cache.

::: traincraft.state.run_status

::: traincraft.state.RunIndex

::: traincraft.state.log_event

::: traincraft.state.read_events

---

## Service layer

The HTTP app and MCP server are thin wrappers over `traincraft.service.core`
(see [Serve Runs to Agents & UIs](../how-to/agent-service.md)).

::: traincraft.service.create_app

::: traincraft.service.create_mcp

::: traincraft.service.core.list_runs

::: traincraft.service.core.get_run

::: traincraft.service.core.get_report

::: traincraft.service.core.get_manifest

::: traincraft.service.core.validate_config_text

::: traincraft.service.core.submit_config
