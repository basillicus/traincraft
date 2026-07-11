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

## Verdict

_(pending — fill in the winning variant, or the mix, then fold it into the real app
and delete this directory)_
