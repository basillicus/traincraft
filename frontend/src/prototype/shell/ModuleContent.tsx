// PROTOTYPE — shared module *content* (not layout) rendered inside every shell
// variant. Variants disagree about structure; a loss curve looks the same in all.

import { useState } from 'react'
import { useQuery } from '@tanstack/react-query'
import { listRuns } from '../../api/client'
import { StatusBadge } from '../../components/StatusBadge'
import { LOSS, MOCK_FRAMES, MOCK_RUNS, SAMPLE_TOML, VAL_LOSS, type ModuleId } from './mock'

export function ModuleContent({ id, empty }: { id: ModuleId; empty: boolean }) {
  switch (id) {
    case 'workflow':
      return <WorkflowCanvas empty={empty} />
    case 'geometry':
      return <GeometryStudio empty={empty} />
    case 'dataset':
      return <DatasetExplorer empty={empty} />
    case 'training':
      return <TrainingMonitor empty={empty} />
    case 'jobs':
      return <JobsPanel empty={empty} />
    case 'config':
      return <ConfigEditor />
  }
}

function EmptyState({ headline, action }: { headline: string; action: string }) {
  return (
    <div className="pt-empty">
      <p>{headline}</p>
      <button className="pt-cta">{action}</button>
    </div>
  )
}

/* ---------- workflow: node canvas ---------- */

const NODES = [
  { x: 30, y: 60, label: 'geometry', sub: 'smiles: O ×4³' },
  { x: 190, y: 60, label: 'sample', sub: 'md @ 300 K' },
  { x: 350, y: 60, label: 'label', sub: 'vasp' },
  { x: 510, y: 20, label: 'train', sub: 'mace' },
  { x: 510, y: 110, label: 'validate', sub: '2 thresholds' },
]

function WorkflowCanvas({ empty }: { empty: boolean }) {
  return (
    <div className="pt-fill">
      <div className="pt-toolbar">
        <span className="pt-chip">+ geometry</span>
        <span className="pt-chip">+ sample</span>
        <span className="pt-chip">+ label</span>
        <span className="pt-chip">+ train</span>
        <span className="pt-chip">+ validate</span>
        <span style={{ flex: 1 }} />
        <button className="pt-cta">Submit run ▶</button>
      </div>
      <svg viewBox="0 0 660 170" className="pt-canvas">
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
            {NODES.map((n) => (
              <g key={n.label} transform={`translate(${n.x},${n.y})`}>
                <rect width="110" height="50" rx="8" className="pt-node" />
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

/* ---------- geometry: fake structure viewer ---------- */

// The same structure population at different pipeline stages — a data-stage
// selector, not tabs: same viewer, different slice of the run.
const GEO_STAGES = [
  { id: 'seeds', count: 4, note: 'from [geometry]' },
  { id: 'candidates', count: 96, note: 'sampled @ 300 K' },
  { id: 'selected', count: 24, note: 'FPS-selected' },
  { id: 'labeled', count: 21, note: '2 failed, 1 pending' },
] as const

function GeometryStudio({ empty }: { empty: boolean }) {
  const [stage, setStage] = useState<(typeof GEO_STAGES)[number]['id']>('seeds')
  if (empty)
    return <EmptyState headline="No structures yet." action="Generate from SMILES / CIF" />
  const info = GEO_STAGES.find((s) => s.id === stage)!
  const jitter = GEO_STAGES.findIndex((s) => s.id === stage) * 5
  const atoms = Array.from({ length: 26 }, (_, i) => ({
    cx: 60 + (i % 6) * 52 + (Math.floor(i / 6) % 2) * 26 + ((i * jitter) % 11) - 5,
    cy: 40 + Math.floor(i / 6) * 46 + ((i * jitter * 3) % 9) - 4,
    r: i % 3 === 0 ? 11 : 7,
  }))
  return (
    <div className="pt-fill">
      <div className="pt-toolbar">
        <span className="pt-seg">
          {GEO_STAGES.map((s) => (
            <button key={s.id} className={stage === s.id ? 'active' : ''} onClick={() => setStage(s.id)}>
              {s.id}
            </button>
          ))}
        </span>
        <span className="pt-chip">{info.count} structures</span>
        <span className="pt-chip">{info.note}</span>
      </div>
      <svg viewBox="0 0 400 230" className="pt-canvas">
        {atoms.map((a, i) => (
          <circle key={i} {...a} className={i % 3 === 0 ? 'pt-atom-o' : 'pt-atom-h'} />
        ))}
      </svg>
    </div>
  )
}

/* ---------- dataset ---------- */

function DatasetExplorer({ empty }: { empty: boolean }) {
  if (empty) return <EmptyState headline="Dataset is empty." action="Run sampling to add frames" />
  return (
    <div className="pt-fill pt-scroll">
      <div className="pt-toolbar">
        <span className="pt-chip">237 frames</span>
        <span className="pt-chip">energy −931.2 ± 0.6 eV</span>
      </div>
      <table className="data-table">
        <thead>
          <tr><th>#</th><th>formula</th><th>energy (eV)</th><th>fmax</th><th>source</th></tr>
        </thead>
        <tbody>
          {MOCK_FRAMES.map((f) => (
            <tr key={f.id}>
              <td className="num">{f.id}</td><td>{f.formula}</td>
              <td className="num">{f.energy.toFixed(2)}</td>
              <td className="num">{f.fmax.toFixed(2)}</td><td>{f.source}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  )
}

/* ---------- training ---------- */

function Sparkline({ data, cls }: { data: number[]; cls: string }) {
  const pts = data.map((v, i) => `${(i / (data.length - 1)) * 300},${90 - v * 80}`).join(' ')
  return <polyline points={pts} className={cls} />
}

function TrainingMonitor({ empty }: { empty: boolean }) {
  if (empty) return <EmptyState headline="No training runs yet." action="Submit a workflow with a train stage" />
  return (
    <div className="pt-fill">
      <div className="pt-tiles">
        <div className="pt-tile"><span>epoch</span><strong>142/200</strong></div>
        <div className="pt-tile"><span>E RMSE</span><strong>2.1 meV/at</strong></div>
        <div className="pt-tile"><span>F RMSE</span><strong>78 meV/Å</strong></div>
      </div>
      <svg viewBox="0 0 300 100" className="pt-canvas" style={{ maxHeight: 130 }}>
        <Sparkline data={LOSS} cls="pt-line-train" />
        <Sparkline data={VAL_LOSS} cls="pt-line-val" />
      </svg>
      <p className="hint" style={{ margin: '4px 0 0' }}>loss / validation loss · water-64</p>
    </div>
  )
}

/* ---------- jobs: real API with mock fallback ---------- */

function JobsPanel({ empty }: { empty: boolean }) {
  const q = useQuery({ queryKey: ['runs'], queryFn: listRuns, retry: 0 })
  const runs = empty ? [] : (q.data?.length ? q.data : MOCK_RUNS)
  if (runs.length === 0)
    return <EmptyState headline="No runs yet." action="Design a workflow and submit it" />
  return (
    <div className="pt-fill pt-scroll">
      <table className="data-table">
        <thead>
          <tr><th>run</th><th>status</th><th>stage</th><th>engine</th><th>updated</th></tr>
        </thead>
        <tbody>
          {runs.map((r) => (
            <tr key={r.name}>
              <td>{r.name}</td>
              <td><StatusBadge status={r.status} /></td>
              <td>{r.last_stage}</td><td>{r.engine}</td><td>{r.updated}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  )
}

/* ---------- config: TOML, wired to /config/validate ---------- */

function ConfigEditor() {
  const [text, setText] = useState(SAMPLE_TOML)
  const [result, setResult] = useState<string | null>(null)
  const validate = async () => {
    try {
      const res = await fetch('/api/config/validate', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ toml: text }),
      })
      const body = await res.json()
      setResult(body.valid ? `✓ valid — stages: ${body.stages.join(' → ')}` : `✗ ${body.errors}`)
    } catch {
      setResult('service unreachable — start `traincraft serve`')
    }
  }
  return (
    <div className="pt-fill">
      <div className="pt-toolbar">
        <span className="pt-chip">config.toml — source of truth</span>
        <span style={{ flex: 1 }} />
        <button className="pt-cta" onClick={validate}>Validate</button>
      </div>
      <textarea className="pt-toml" value={text} onChange={(e) => setText(e.target.value)} spellCheck={false} />
      {result && <p className={result.startsWith('✓') ? 'pt-ok' : 'pt-bad'}>{result}</p>}
    </div>
  )
}
