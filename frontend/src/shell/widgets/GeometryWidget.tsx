// Structures at each pipeline stage — one viewer, a data-stage selector
// (seeds | candidates | selected | labeled) instead of tabs. The counts derive
// from the live config; the viewer itself is a placeholder until the
// chemiscope structure viewer (3Dmol-based) is wired in.

import { useState } from 'react'
import { getValue } from '../../lib/toml'
import { useWorkspace } from '../../state/workspace'

const STAGE_IDS = ['seeds', 'candidates', 'selected', 'labeled'] as const
type StageId = (typeof STAGE_IDS)[number]

function stageInfo(toml: string, stage: StageId): { count: string; note: string } {
  const steps = Number(getValue(toml, 'sampling', 'steps') ?? 0)
  const interval = Number(getValue(toml, 'sampling', 'interval') ?? 1)
  const candidates = interval > 0 ? Math.floor(steps / interval) : 0
  const budget = getValue(toml, 'selection', 'budget') ?? '?'
  const temperature = getValue(toml, 'sampling', 'temperature') ?? '?'
  switch (stage) {
    case 'seeds':
      return { count: '1', note: `from [geometry] — ${getValue(toml, 'geometry', 'name') ?? '?'}` }
    case 'candidates':
      return { count: String(candidates), note: `sampled @ ${temperature} K` }
    case 'selected':
      return { count: String(budget), note: 'FPS budget' }
    case 'labeled':
      return { count: `≤ ${budget}`, note: 'after a run — see Jobs' }
  }
}

export function GeometryWidget() {
  const { toml } = useWorkspace()
  const [stage, setStage] = useState<StageId>('seeds')
  const info = stageInfo(toml, stage)
  const jitter = STAGE_IDS.indexOf(stage) * 5
  const atoms = Array.from({ length: 26 }, (_, i) => ({
    cx: 60 + (i % 6) * 52 + (Math.floor(i / 6) % 2) * 26 + ((i * jitter) % 11) - 5,
    cy: 40 + Math.floor(i / 6) * 46 + ((i * jitter * 3) % 9) - 4,
    r: i % 3 === 0 ? 11 : 7,
  }))
  return (
    <div className="ws-fill">
      <div className="ws-toolbar">
        <span className="ws-seg">
          {STAGE_IDS.map((s) => (
            <button key={s} className={stage === s ? 'active' : ''} onClick={() => setStage(s)}>
              {s}
            </button>
          ))}
        </span>
        <span className="ws-chip">{info.count} structures</span>
        <span className="ws-chip">{info.note}</span>
      </div>
      <svg viewBox="0 0 400 230" className="ws-canvas">
        {atoms.map((a, i) => (
          <circle key={i} {...a} className={i % 3 === 0 ? 'ws-atom-a' : 'ws-atom-b'} />
        ))}
        <text x="200" y="222" textAnchor="middle" className="ws-svg-hint">
          placeholder — chemiscope structure viewer lands here
        </text>
      </svg>
    </div>
  )
}
