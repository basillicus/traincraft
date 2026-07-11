# Shell prototype — the question

**What shape should the modular TrainCraft workbench be?**
Three variants at `/prototype/shell?variant=A|B|C` (`&empty=1` simulates a brand-new
workspace; `←`/`→` keys cycle variants).

- **A — Mission Control**: icon rail + split panels (main / pinnable side dock /
  bottom jobs strip). Everything at once, IDE-dense. Config lives docked beside the
  canvas.
- **B — Tabbed Workbench**: one module per top-level tab, full-bleed workspace;
  config.toml is a slide-over drawer reachable from every tab.
- **C — Widget Dashboard**: one overview grid; every module is an
  add/remove/resizable widget that expands to full screen.

All variants share module content (`ModuleContent.tsx`): mock node canvas, geometry
viewer, dataset table, loss sparklines; the Jobs table hits the real `/api/runs` and
the Config editor really validates against `/api/config/validate`.

## Verdict (David, 2026-07-11) — a mix, assembled as variant D

- **Base: C's widget grid**, but maximize expands the widget *in place* to fill the
  whole grid area — no floating modal.
- **From B: the dedicated config.toml button** — always accessible, hide/show at
  will, with Validate; the user can edit the TOML directly in the frontend.
- **From A: the left panel**, repurposed to hold (top→bottom) the **project
  switcher** (switch projects inside the frontend), the **agent chat**, and — maybe —
  an optional **context block** describing whatever widget/object is selected.
- **Config ↔ widgets are bidirectionally linked**: selecting an object in a widget
  (e.g. the sampling node on the canvas) highlights the matching TOML section
  (toggleable); editing in a widget rewrites that TOML section; editing the TOML
  updates the widgets. The config file is the single source of truth and can drive
  the entire app, and vice versa.

Real-build note: format/comment-preserving TOML round-trip should go through
`tomlkit` server-side, not a JS TOML library.

## Round 2 (David, 2026-07-11)

- Widgets fully customizable: add / remove / resize / **drag to position**. The
  prototype fakes add (top-bar `+ widget` menu), remove and wide/narrow; the real
  build uses **react-grid-layout** (drag + resize + persisted layout).
- Side panels **collapsible and resizable** — prototype has collapse buttons and
  native CSS resize grips; real build uses **react-resizable-panels** drag handles.
- Contrast fix: `--accent-contrast` token — white on deep teal (light mode),
  near-black on bright teal (dark mode). No more white-on-green.
- **3D geometry viewer**: one 3D stack for the whole app — chemiscope's structure
  viewer (3Dmol.js under the hood), which we ship anyway.
- **Chemiscope is not a separate widget**: it *is* the Dataset widget (property map ↔
  structure viewer). Geometry widget = structure viewer + generation controls.
- **No tab bars inside widgets** — too convoluted. Where a widget genuinely has two
  faces (dataset: map | table), use a small segmented view-mode toggle, one level
  deep, state remembered per widget.

## Round 3 (David, 2026-07-11)

- Grid now uses **react-grid-layout v2** for real: drag widgets by their header to
  any position, resize from the corner handle, add via `+ widget`. Works with
  React 19. This is the library the production shell keeps.
- Geometry widget gained a **data-stage selector** (seeds | candidates | selected |
  labeled) — same viewer, different slice of the pipeline; the agreed alternative
  to in-widget tabs.
- Widget roadmap (each widget evolves independently once the shell is real):
  workflow nodes show live stage state + submission target; geometry gets atom
  selection → agent-mediated edits (constraints, substitutions), later sketch
  annotations (circles/arrows + natural language) resolved against projected atom
  positions.
