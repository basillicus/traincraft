# TrainCraft frontend

React + Vite SPA over the TrainCraft HTTP service (`traincraft serve`).

- **`/` — the workbench shell**: a customizable widget board (workflow,
  geometry, dataset, training, jobs) between a left rail (project / agent /
  context) and the config panel. The **config TOML is the app's central
  state**: widgets are views/editors of it, selections highlight the matching
  section, widget edits rewrite the file through the service.
- **`/runs`, `/runs/:name`** — classic run browser + run monitor (per-stage
  status with live label progress, event log, quality report).

## Stack

- **bun** as package manager / script runner (`mise` manages the install)
- **Vite + React 19 + TypeScript**, TanStack Query for polling fetches,
  React Router for pages
- **react-grid-layout** (widget board drag/resize), **react-resizable-panels**
  (side panels); layouts persist to localStorage per project
- Components stay thin; data shapes live in `src/api/types.ts` (hand-mirrored
  from `traincraft.state` / `traincraft.service.core`) and logic in `src/lib/`;
  the workspace store (`src/state/workspace.tsx`) owns config text + selection

## Develop

```sh
# backend — pass --config to enable config editing from the shell
pixi run -e service traincraft serve <runsdir> --config <config.toml>

# frontend
cd frontend
bun install
bun run dev        # http://localhost:5173, proxies /api -> :8137
```

Fake runs directory for development/verification:

```sh
python frontend/dev/make_fixture_runs.py /tmp/fixture-runs
traincraft serve /tmp/fixture-runs --config /tmp/fixture-config.toml
```

`bun run build` typechecks (`tsc -b`) and emits `dist/`.

## Shell design decisions (from the /prototype rounds, 2026-07)

The shell shape was chosen from three prototyped variants; the verdict and its
follow-ups, so we don't relitigate them:

- **Widget board** with in-place maximize (no floating modals); widgets are
  add/remove/drag/resize, layout persisted per project, Esc restores.
- **Config panel** summonable from a dedicated always-visible button; the TOML
  is the single source of truth. View mode highlights the section linked to
  the current selection (toggleable); edits go the other way too — widget
  controls PATCH `/config/patch` (tomlkit server-side, comment-preserving),
  Save PUTs the whole text, invalid configs are never written.
- **Left rail**: project switcher (single until the service grows a projects
  API), the agent chat (placeholder), a context block describing the current
  selection.
- **No tabs inside widgets** — segmented one-level toggles only (dataset
  map|table, geometry seeds|candidates|selected|labeled).
- **One 3D stack**: chemiscope's structure viewer everywhere; chemiscope *is*
  the dataset widget (property map ↔ structures), the geometry widget reuses
  the same viewer plus generation controls.

### Widget roadmap (each evolves independently)

- workflow: live per-node stage state from run events; submission-target
  selector bound to cluster profiles (`[orchestration]`)
- geometry: chemiscope viewer; atom selection published as agent context →
  agent-mediated edits (constraints, substitutions) as reviewable diffs;
  later sketch annotations (circles/arrows resolved against projected atom
  positions + natural-language commands)
- dataset: chemiscope map ↔ table over a real frames endpoint
- training: MACE log telemetry (epochs, loss, RMSE) via the service
- shell: command palette (Ctrl+K), review inbox for agent-proposed changes
