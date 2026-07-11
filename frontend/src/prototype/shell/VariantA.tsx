// PROTOTYPE variant A — "Mission Control": IDE-style shell. Icon rail, split
// main + pinnable side dock, persistent jobs strip at the bottom, status bar.

import { useState } from 'react'
import { MODULES, moduleDef, type ModuleId } from './mock'
import { ModuleContent } from './ModuleContent'

export const NAME_A = 'Mission Control (rail + docks)'

export function VariantA({ empty }: { empty: boolean }) {
  const [main, setMain] = useState<ModuleId>('workflow')
  const [side, setSide] = useState<ModuleId | null>('config')
  const [jobsOpen, setJobsOpen] = useState(true)

  return (
    <div className="pa-shell">
      <nav className="pa-rail">
        <span className="pa-logo">TC</span>
        {MODULES.map((m) => (
          <button
            key={m.id}
            title={m.label}
            className={`pa-rail-btn ${main === m.id ? 'active' : ''} ${side === m.id ? 'pinned' : ''}`}
            onClick={() => setMain(m.id)}
          >
            {m.glyph}
          </button>
        ))}
      </nav>

      <div className="pa-body">
        <div className="pa-row">
          <section className="pa-panel pa-main">
            <header className="pa-panel-head">
              <strong>{moduleDef(main).label}</strong>
              <span className="hint">{moduleDef(main).blurb}</span>
              <span style={{ flex: 1 }} />
              {side !== main && (
                <button className="pa-ghost" onClick={() => setSide(main)}>pin to side ▸</button>
              )}
            </header>
            <div className="pa-panel-body">
              <ModuleContent id={main} empty={empty} />
            </div>
          </section>

          {side && (
            <section className="pa-panel pa-side">
              <header className="pa-panel-head">
                <strong>{moduleDef(side).label}</strong>
                <span style={{ flex: 1 }} />
                <button className="pa-ghost" onClick={() => setSide(null)}>×</button>
              </header>
              <div className="pa-panel-body">
                <ModuleContent id={side} empty={empty} />
              </div>
            </section>
          )}
        </div>

        {jobsOpen && (
          <section className="pa-panel pa-bottom">
            <header className="pa-panel-head">
              <strong>Jobs</strong>
              <span style={{ flex: 1 }} />
              <button className="pa-ghost" onClick={() => setJobsOpen(false)}>×</button>
            </header>
            <div className="pa-panel-body">
              <ModuleContent id="jobs" empty={empty} />
            </div>
          </section>
        )}

        <footer className="pa-status">
          <span>runs dir: ./runs</span>
          <span>service: 127.0.0.1:8137</span>
          <span style={{ flex: 1 }} />
          {!jobsOpen && (
            <button className="pa-ghost" onClick={() => setJobsOpen(true)}>▲ jobs</button>
          )}
        </footer>
      </div>
    </div>
  )
}
