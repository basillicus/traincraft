# TrainCraft frontend

React + Vite SPA over the TrainCraft HTTP service (`traincraft serve`).
First slice: run browser + run monitor (list, per-stage status with live
label progress, event log, quality report).

## Stack

- **bun** as package manager / script runner (`mise` manages the install)
- **Vite + React 19 + TypeScript**, TanStack Query for polling fetches,
  React Router for pages
- Components stay thin; data shapes live in `src/api/types.ts` (hand-mirrored
  from `traincraft.state` / `traincraft.service.core`) and logic in `src/lib/`

## Develop

```sh
# backend (any runs dir works; fixture below if you have no real runs)
pixi run -e service traincraft serve <runsdir>   # binds 127.0.0.1:8137

# frontend
cd frontend
bun install
bun run dev        # http://localhost:5173, proxies /api -> :8137
```

Fake runs directory for development/verification:

```sh
python frontend/dev/make_fixture_runs.py /tmp/fixture-runs
traincraft serve /tmp/fixture-runs
```

`bun run build` typechecks (`tsc -b`) and emits `dist/`.
