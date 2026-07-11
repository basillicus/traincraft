// PROTOTYPE variant B — "Tabbed Workbench": JupyterLab-style. One module per
// top-level tab, full-bleed workspace, config as a slide-over drawer anywhere.

import { useState } from 'react'
import { MODULES, moduleDef, type ModuleId } from './mock'
import { ModuleContent } from './ModuleContent'

export const NAME_B = 'Tabbed Workbench (full-bleed tabs)'

export function VariantB({ empty }: { empty: boolean }) {
  const [tabs, setTabs] = useState<ModuleId[]>(['workflow', 'jobs'])
  const [active, setActive] = useState<ModuleId>('workflow')
  const [adding, setAdding] = useState(false)
  const [drawer, setDrawer] = useState(false)

  const closable = MODULES.filter((m) => m.id !== 'config')
  const open = (id: ModuleId) => {
    if (!tabs.includes(id)) setTabs([...tabs, id])
    setActive(id)
    setAdding(false)
  }
  const close = (id: ModuleId) => {
    const next = tabs.filter((t) => t !== id)
    setTabs(next)
    if (active === id && next.length) setActive(next[next.length - 1])
  }

  return (
    <div className="pb-shell">
      <header className="pb-bar">
        <span className="pb-brand">TrainCraft</span>
        <div className="pb-tabs">
          {tabs.map((t) => (
            <span key={t} className={`pb-tab ${active === t ? 'active' : ''}`} onClick={() => setActive(t)}>
              <span className="pb-glyph">{moduleDef(t).glyph}</span> {moduleDef(t).label}
              {tabs.length > 1 && (
                <button className="pb-x" onClick={(e) => { e.stopPropagation(); close(t) }}>×</button>
              )}
            </span>
          ))}
          <span className="pb-tab pb-add" onClick={() => setAdding(!adding)}>+</span>
          {adding && (
            <div className="pb-menu">
              {closable.filter((m) => !tabs.includes(m.id)).map((m) => (
                <button key={m.id} onClick={() => open(m.id)}>
                  <span className="pb-glyph">{m.glyph}</span> {m.label}
                  <span className="hint"> — {m.blurb}</span>
                </button>
              ))}
            </div>
          )}
        </div>
        <span style={{ flex: 1 }} />
        <button className={`pb-config ${drawer ? 'active' : ''}`} onClick={() => setDrawer(!drawer)}>
          ⛭ config.toml
        </button>
      </header>

      <main className="pb-stage">
        {tabs.length === 0 ? (
          <p className="hint" style={{ padding: 40 }}>All tabs closed — add one with +.</p>
        ) : (
          <ModuleContent id={active} empty={empty} />
        )}
      </main>

      {drawer && (
        <aside className="pb-drawer">
          <header className="pb-drawer-head">
            <strong>config.toml</strong>
            <span className="hint">source of truth</span>
            <span style={{ flex: 1 }} />
            <button className="pb-x" onClick={() => setDrawer(false)}>×</button>
          </header>
          <ModuleContent id="config" empty={empty} />
        </aside>
      )}
    </div>
  )
}
