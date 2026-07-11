// PROTOTYPE variant C — "Widget Dashboard": Grafana-style. One customizable
// grid of widgets; every module is a card that can expand to full screen.

import { useState } from 'react'
import { MODULES, moduleDef, type ModuleId } from './mock'
import { ModuleContent } from './ModuleContent'

export const NAME_C = 'Widget Dashboard (custom grid)'

interface Widget {
  id: ModuleId
  wide: boolean
}

const DEFAULT: Widget[] = [
  { id: 'workflow', wide: true },
  { id: 'jobs', wide: true },
  { id: 'training', wide: false },
  { id: 'geometry', wide: false },
  { id: 'dataset', wide: false },
  { id: 'config', wide: false },
]

export function VariantC({ empty }: { empty: boolean }) {
  const [widgets, setWidgets] = useState<Widget[]>(DEFAULT)
  const [editing, setEditing] = useState(false)
  const [expanded, setExpanded] = useState<ModuleId | null>(null)

  const remove = (id: ModuleId) => setWidgets(widgets.filter((w) => w.id !== id))
  const add = (id: ModuleId) => setWidgets([...widgets, { id, wide: false }])
  const resize = (id: ModuleId) =>
    setWidgets(widgets.map((w) => (w.id === id ? { ...w, wide: !w.wide } : w)))
  const missing = MODULES.filter((m) => !widgets.some((w) => w.id === m.id))

  return (
    <div className="pc-shell">
      <header className="pc-bar">
        <span className="pb-brand">TrainCraft</span>
        <span className="hint">workbench overview</span>
        <span style={{ flex: 1 }} />
        <button className={`pc-edit ${editing ? 'active' : ''}`} onClick={() => setEditing(!editing)}>
          {editing ? '✓ done' : '✎ edit layout'}
        </button>
      </header>

      {editing && missing.length > 0 && (
        <div className="pc-palette">
          add widget:
          {missing.map((m) => (
            <button key={m.id} className="pt-chip" onClick={() => add(m.id)}>
              {m.glyph} {m.label}
            </button>
          ))}
        </div>
      )}

      <main className="pc-grid">
        {widgets.map((w) => (
          <section key={w.id} className={`pc-widget ${w.wide ? 'wide' : ''}`}>
            <header className="pc-widget-head">
              <span className="pb-glyph">{moduleDef(w.id).glyph}</span>
              <strong>{moduleDef(w.id).label}</strong>
              <span style={{ flex: 1 }} />
              {editing ? (
                <>
                  <button className="pa-ghost" onClick={() => resize(w.id)}>{w.wide ? '⇤' : '⇥'}</button>
                  <button className="pa-ghost" onClick={() => remove(w.id)}>×</button>
                </>
              ) : (
                <button className="pa-ghost" onClick={() => setExpanded(w.id)}>⤢</button>
              )}
            </header>
            <div className="pc-widget-body">
              <ModuleContent id={w.id} empty={empty} />
            </div>
          </section>
        ))}
      </main>

      {expanded && (
        <div className="pc-modal" onClick={() => setExpanded(null)}>
          <div className="pc-modal-panel" onClick={(e) => e.stopPropagation()}>
            <header className="pc-widget-head">
              <strong>{moduleDef(expanded).label}</strong>
              <span className="hint">{moduleDef(expanded).blurb}</span>
              <span style={{ flex: 1 }} />
              <button className="pa-ghost" onClick={() => setExpanded(null)}>×</button>
            </header>
            <div className="pc-modal-body">
              <ModuleContent id={expanded} empty={empty} />
            </div>
          </div>
        </div>
      )}
    </div>
  )
}
