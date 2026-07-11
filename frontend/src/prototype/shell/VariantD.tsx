// PROTOTYPE variant D — "The Mix" (David's verdict, 2026-07-11):
// C's widget grid with in-place maximize + B's summonable config panel +
// A's left panel repurposed as project switcher / agent chat / context block.
// The config TOML is central state: selecting a canvas node highlights its
// section, editing the sampling temperature rewrites the TOML, and editing
// the TOML re-renders the canvas. Two-way sync, for real, in miniature.

import { useState } from 'react'
import { useSearchParams } from 'react-router-dom'
import { GridLayout, useContainerWidth, type Layout } from 'react-grid-layout'
import 'react-grid-layout/css/styles.css'
import { MODULES, moduleDef, type ModuleId } from './mock'
import { ModuleContent } from './ModuleContent'
import { SAMPLE_TOML } from './mock'

export const NAME_D = 'The Mix (grid + config panel + left rail)'

const PROJECTS = ['water-mlip', 'tio2-defects', 'hea-alloys']

type Section = 'run' | 'geometry' | 'sampling' | 'labeling' | 'training' | 'validation'

const NODE_SECTION: Record<string, Section> = {
  geometry: 'geometry',
  sample: 'sampling',
  label: 'labeling',
  train: 'training',
  validate: 'validation',
}
const WIDGET_SECTION: Partial<Record<ModuleId, Section>> = {
  geometry: 'geometry',
  training: 'training',
  jobs: 'run',
}

// real drag/resize via react-grid-layout: x/y/w/h in grid units (12 cols)
const DEFAULT_LAYOUT: Layout = [
  { i: 'workflow', x: 0, y: 0, w: 12, h: 4, minW: 4, minH: 3 },
  { i: 'jobs', x: 0, y: 4, w: 12, h: 3, minW: 4, minH: 2 },
  { i: 'training', x: 0, y: 7, w: 6, h: 4, minW: 3, minH: 3 },
  { i: 'geometry', x: 6, y: 7, w: 6, h: 4, minW: 3, minH: 3 },
  { i: 'dataset', x: 0, y: 11, w: 6, h: 4, minW: 3, minH: 2 },
]

export function VariantD({ empty }: { empty: boolean }) {
  const [layout, setLayout] = useState<Layout>(DEFAULT_LAYOUT)
  const { width, containerRef, mounted } = useContainerWidth()
  const [editing, setEditing] = useState(false)
  const [leftOpen, setLeftOpen] = useState(true)
  const [addOpen, setAddOpen] = useState(false)
  const [maximized, setMaximized] = useState<ModuleId | null>(null)
  const [params] = useSearchParams()
  const [selectedWidget, setSelectedWidget] = useState<ModuleId>('workflow')
  const [selectedNode, setSelectedNode] = useState<string | null>(params.get('sel'))
  const [project, setProject] = useState(PROJECTS[0])

  const [configOpen, setConfigOpen] = useState(true)
  const [configEdit, setConfigEdit] = useState(false)
  const [linkOn, setLinkOn] = useState(true)
  const [toml, setToml] = useState(SAMPLE_TOML)
  const [validation, setValidation] = useState<string | null>(null)

  const activeSection: Section | null =
    selectedNode ? NODE_SECTION[selectedNode] : (WIDGET_SECTION[selectedWidget] ?? null)

  const temperature = toml.match(/temperature_K\s*=\s*(\d+)/)?.[1] ?? '?'
  const setTemperature = (t: string) =>
    setToml(toml.replace(/temperature_K\s*=\s*\d+/, `temperature_K = ${t || '0'}`))

  const validate = async () => {
    try {
      const res = await fetch('/api/config/validate', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ toml }),
      })
      const body = await res.json()
      setValidation(body.valid ? `✓ valid — ${body.stages.join(' → ')}` : `✗ ${body.errors}`)
    } catch {
      setValidation('service unreachable — start `traincraft serve`')
    }
  }

  const widgets = layout.map((l) => l.i as ModuleId)
  const remove = (id: ModuleId) => setLayout(layout.filter((l) => l.i !== id))
  const add = (id: ModuleId) =>
    setLayout([...layout, { i: id, x: 0, y: 1000, w: 6, h: 4, minW: 3, minH: 2 }])
  const missing = MODULES.filter((m) => m.id !== 'config' && !widgets.includes(m.id))

  const renderWidget = (id: ModuleId) => (
    <section
      className={`pc-widget pd-cell ${maximized ? 'pd-max' : ''} ${
        selectedWidget === id ? 'pd-selected' : ''
      }`}
      onClick={() => {
        setSelectedWidget(id)
        if (id !== 'workflow') setSelectedNode(null)
      }}
    >
      <header className="pc-widget-head">
        <span className="pb-glyph">{moduleDef(id).glyph}</span>
        <strong>{moduleDef(id).label}</strong>
        <span style={{ flex: 1 }} />
        {editing && !maximized && (
          <button className="pa-ghost" onClick={() => remove(id)}>×</button>
        )}
        <button
          className="pa-ghost"
          title={maximized ? 'restore grid' : 'maximize in place'}
          onClick={(e) => {
            e.stopPropagation()
            setMaximized(maximized === id ? null : id)
          }}
        >
          {maximized === id ? '⤡' : '⤢'}
        </button>
      </header>
      <div className="pc-widget-body">
        {id === 'workflow' ? (
          <LinkedWorkflow
            empty={empty}
            selected={selectedNode}
            onSelect={setSelectedNode}
            temperature={temperature}
            onTemperature={setTemperature}
          />
        ) : (
          <ModuleContent id={id} empty={empty} />
        )}
      </div>
    </section>
  )

  return (
    <div className="pd-shell">
      {!leftOpen && (
        <aside className="pd-left-collapsed">
          <div className="pa-logo">TC</div>
          <button className="pa-ghost" title="expand panel" onClick={() => setLeftOpen(true)}>»</button>
        </aside>
      )}
      <aside className="pd-left" style={leftOpen ? undefined : { display: 'none' }}>
        <div style={{ display: 'flex', alignItems: 'center' }}>
          <div className="pa-logo" style={{ margin: '2px 0 6px' }}>TC</div>
          <span style={{ flex: 1 }} />
          <button className="pa-ghost" title="collapse panel" onClick={() => setLeftOpen(false)}>«</button>
        </div>
        <label className="pd-label">project</label>
        <select className="pd-project" value={project} onChange={(e) => setProject(e.target.value)}>
          {PROJECTS.map((p) => (
            <option key={p}>{p}</option>
          ))}
        </select>

        <label className="pd-label">agent</label>
        <div className="pd-chat">
          <div className="pd-msg pd-msg-agent">
            Labeling is 35% through — 2 frames quarantined (SCF non-convergence). Want me to
            requeue them with a softer mixer?
          </div>
          <div className="pd-msg pd-msg-user">yes, requeue</div>
          <div className="pd-msg pd-msg-agent">
            Requeued 2 frames with amix=0.1. I'll flag them in the review inbox when done.
          </div>
        </div>
        <input className="pd-chat-input" placeholder="Ask the agent…" />

        <details className="pd-context" open>
          <summary className="pd-label">context</summary>
          <p>
            <strong>{moduleDef(selectedWidget).label}</strong> — {moduleDef(selectedWidget).blurb}.
            {selectedNode && (
              <>
                {' '}Selected node: <code>{selectedNode}</code>
                {linkOn && ' (section highlighted in config.toml)'}
              </>
            )}
          </p>
        </details>
      </aside>

      <div className="pd-center">
        <header className="pc-bar">
          <span className="pb-brand">TrainCraft</span>
          <span className="hint">{project}</span>
          <span style={{ flex: 1 }} />
          {!maximized && (
            <div className="pd-add-wrap">
              <button className={`pc-edit ${addOpen ? 'active' : ''}`} onClick={() => setAddOpen(!addOpen)}>
                + widget
              </button>
              {addOpen && (
                <div className="pb-menu">
                  {missing.length === 0 && <span className="hint" style={{ padding: 8 }}>all widgets are on the board</span>}
                  {missing.map((m) => (
                    <button key={m.id} onClick={() => { add(m.id); setAddOpen(false) }}>
                      <span className="pb-glyph">{m.glyph}</span> {m.label}
                      <span className="hint"> — {m.blurb}</span>
                    </button>
                  ))}
                </div>
              )}
            </div>
          )}
          {!maximized && (
            <button className={`pc-edit ${editing ? 'active' : ''}`} onClick={() => setEditing(!editing)}>
              {editing ? '✓ done' : '✎ edit layout'}
            </button>
          )}
          <button className={`pb-config ${configOpen ? 'active' : ''}`} onClick={() => setConfigOpen(!configOpen)}>
            ⛭ config.toml
          </button>
        </header>

        {maximized ? (
          <main className="pd-maxarea">{renderWidget(maximized)}</main>
        ) : (
          <main className="pd-gridwrap" ref={containerRef}>
            {mounted && (
              <GridLayout
                width={width}
                layout={layout}
                gridConfig={{ cols: 12, rowHeight: 72, margin: [14, 14] }}
                dragConfig={{ handle: '.pc-widget-head', cancel: 'button, input, select' }}
                onLayoutChange={setLayout}
              >
                {widgets.map((id) => (
                  <div key={id}>{renderWidget(id)}</div>
                ))}
              </GridLayout>
            )}
          </main>
        )}
      </div>

      {configOpen && (
        <aside className="pd-config">
          <header className="pd-config-head">
            <strong>config.toml</strong>
            <span className="hint">source of truth</span>
            <span style={{ flex: 1 }} />
            <button className="pa-ghost" onClick={() => setConfigOpen(false)}>×</button>
          </header>
          <div className="pd-config-tools">
            <label className="pd-check">
              <input type="checkbox" checked={linkOn} onChange={(e) => setLinkOn(e.target.checked)} />
              link selection
            </label>
            <span style={{ flex: 1 }} />
            <button className="pa-ghost" onClick={() => setConfigEdit(!configEdit)}>
              {configEdit ? 'view' : 'edit'}
            </button>
            <button className="pt-cta" onClick={validate}>Validate</button>
          </div>
          {configEdit ? (
            <textarea className="pt-toml" value={toml} onChange={(e) => setToml(e.target.value)} spellCheck={false} />
          ) : (
            <TomlView toml={toml} highlight={linkOn ? activeSection : null} />
          )}
          {validation && (
            <p className={validation.startsWith('✓') ? 'pt-ok' : 'pt-bad'}>{validation}</p>
          )}
        </aside>
      )}
    </div>
  )
}

/** Read-only TOML split into sections; the section linked to the selection glows. */
function TomlView({ toml, highlight }: { toml: string; highlight: Section | null }) {
  const blocks: { header: string | null; text: string }[] = []
  for (const line of toml.split('\n')) {
    const isHeader = /^\[/.test(line)
    if (isHeader || blocks.length === 0) {
      blocks.push({ header: isHeader ? line : null, text: line })
    } else {
      blocks[blocks.length - 1].text += '\n' + line
    }
  }
  return (
    <div className="pd-toml-view">
      {blocks.map((b, i) => {
        const hot = highlight && b.header?.startsWith(`[${highlight}`)
        return (
          <pre key={i} className={hot ? 'pd-toml-hl' : undefined}>
            {b.text}
          </pre>
        )
      })}
    </div>
  )
}

/** Workflow canvas whose nodes are selectable and whose sampling node is truly
 * bound to the TOML: the temperature field rewrites the config, and the node
 * label re-renders from it. */
function LinkedWorkflow({
  empty,
  selected,
  onSelect,
  temperature,
  onTemperature,
}: {
  empty: boolean
  selected: string | null
  onSelect: (n: string | null) => void
  temperature: string
  onTemperature: (t: string) => void
}) {
  const nodes = [
    { x: 30, y: 60, label: 'geometry', sub: 'smiles: O ×4³' },
    { x: 190, y: 60, label: 'sample', sub: `md @ ${temperature} K` },
    { x: 350, y: 60, label: 'label', sub: 'vasp' },
    { x: 510, y: 20, label: 'train', sub: 'mace' },
    { x: 510, y: 110, label: 'validate', sub: '2 thresholds' },
  ]
  return (
    <div className="pt-fill">
      <div className="pt-toolbar">
        {selected === 'sample' ? (
          <>
            <span className="pt-chip">sampling · temperature_K</span>
            <input
              className="pd-inline-input"
              value={temperature}
              onChange={(e) => onTemperature(e.target.value.replace(/\D/g, ''))}
            />
            <span className="hint">edits rewrite config.toml →</span>
          </>
        ) : (
          <span className="hint">click a node to select it — its config section lights up</span>
        )}
        <span style={{ flex: 1 }} />
        <button className="pt-cta">Submit run ▶</button>
      </div>
      <svg viewBox="0 0 660 170" className="pt-canvas" onClick={() => onSelect(null)}>
        {empty ? (
          <>
            <rect x="230" y="45" width="200" height="70" rx="10" className="pt-node-ghost" />
            <text x="330" y="85" className="pt-svg-hint" textAnchor="middle">
              drop a geometry source here
            </text>
          </>
        ) : (
          <>
            {[
              [140, 85, 190, 85],
              [300, 85, 350, 85],
              [460, 85, 510, 45],
              [460, 85, 510, 135],
            ].map(([x1, y1, x2, y2], i) => (
              <path key={i} d={`M${x1} ${y1} C ${x1 + 30} ${y1}, ${x2 - 30} ${y2}, ${x2} ${y2}`} className="pt-edge" />
            ))}
            {nodes.map((n) => (
              <g
                key={n.label}
                transform={`translate(${n.x},${n.y})`}
                className="pd-node-hit"
                onClick={(e) => {
                  e.stopPropagation()
                  onSelect(n.label)
                }}
              >
                <rect width="110" height="50" rx="8" className={`pt-node ${selected === n.label ? 'pd-node-sel' : ''}`} />
                <text x="12" y="21" className="pt-node-title">{n.label}</text>
                <text x="12" y="38" className="pt-node-sub">{n.sub}</text>
              </g>
            ))}
          </>
        )}
      </svg>
    </div>
  )
}
