// The pipeline as a node chain, derived from the live config: the node list
// comes from /config/validate (the same staging the backend will run), the
// subtitles from the TOML text, and the temperature editor writes back through
// the workspace patch path. Selecting a node highlights its config section.

import { useEffect, useState } from 'react'
import { useQueryClient } from '@tanstack/react-query'
import { submitRun } from '../../api/client'
import { getValue } from '../../lib/toml'
import { useWorkspace } from '../../state/workspace'

const FALLBACK_STAGES = ['geometry', 'sample', 'select', 'label', 'validate']

const NODE_W = 110
const NODE_H = 50
const STEP = 160

function nodeSub(toml: string, stage: string): string {
  switch (stage) {
    case 'geometry':
      return getValue(toml, 'geometry', 'name') ?? getValue(toml, 'geometry', 'type') ?? ''
    case 'sample': {
      const kind = getValue(toml, 'sampling', 'type') ?? ''
      const t = getValue(toml, 'sampling', 'temperature')
      return t ? `${kind} @ ${t} K` : kind
    }
    case 'select': {
      const budget = getValue(toml, 'selection', 'budget')
      return budget ? `budget ${budget}` : ''
    }
    case 'label':
      return getValue(toml, 'labeling', 'type') ?? ''
    case 'train':
      return getValue(toml, 'training', 'model') ?? 'mace'
    case 'validate':
      return getValue(toml, 'validation', 'type') ?? 'thresholds'
    default:
      return ''
  }
}

export function WorkflowWidget() {
  const { toml, validation, selection, select, patch, configPath } = useWorkspace()
  const queryClient = useQueryClient()
  const [submitState, setSubmitState] = useState<string | null>(null)

  const stages = validation?.valid && validation.stages.length > 0
    ? validation.stages
    : FALLBACK_STAGES
  const selected = selection.node

  const submit = async () => {
    if (configPath === null) return
    setSubmitState('submitting…')
    try {
      const out = await submitRun(configPath)
      setSubmitState(`▶ ${out.run} (${out.engine})`)
      queryClient.invalidateQueries({ queryKey: ['runs'] })
      queryClient.invalidateQueries({ queryKey: ['frame-stages'] })
      queryClient.invalidateQueries({ queryKey: ['frames'] })
    } catch (err) {
      setSubmitState(`✗ ${err instanceof Error ? err.message : 'submit failed'}`)
    }
  }

  const width = 20 + stages.length * STEP
  return (
    <div className="ws-fill">
      <div className="ws-toolbar">
        {selected === 'sample' ? (
          <TemperatureEditor
            value={getValue(toml, 'sampling', 'temperature') ?? ''}
            onCommit={(t) => patch({ 'sampling.temperature': t })}
          />
        ) : (
          <span className="hint">click a node — its config section lights up</span>
        )}
        <span style={{ flex: 1 }} />
        {submitState && <span className="hint">{submitState}</span>}
        <button
          className="ws-cta"
          disabled={configPath === null || validation?.valid === false}
          title={
            configPath === null
              ? 'needs a file-backed config (serve --config)'
              : validation?.valid === false
                ? 'fix the config first'
                : 'start the pipeline'
          }
          onClick={submit}
        >
          Submit run ▶
        </button>
      </div>
      <svg viewBox={`0 0 ${width} 170`} className="ws-canvas" onClick={() => select('workflow', null)}>
        {stages.map((stage, i) => {
          const x = 20 + i * STEP
          const y = 60
          return (
            <g key={stage}>
              {i > 0 && (
                <path
                  d={`M${x - STEP + NODE_W} ${y + NODE_H / 2} C ${x - 30} ${y + NODE_H / 2}, ${x - 30} ${y + NODE_H / 2}, ${x} ${y + NODE_H / 2}`}
                  className="ws-edge"
                />
              )}
              <g
                transform={`translate(${x},${y})`}
                className="ws-node-hit"
                onClick={(e) => {
                  e.stopPropagation()
                  select('workflow', stage)
                }}
              >
                <rect
                  width={NODE_W}
                  height={NODE_H}
                  rx="8"
                  className={`ws-node ${selected === stage ? 'ws-node-sel' : ''}`}
                />
                <text x="12" y="21" className="ws-node-title">{stage}</text>
                <text x="12" y="38" className="ws-node-sub">{nodeSub(toml, stage)}</text>
              </g>
            </g>
          )
        })}
      </svg>
    </div>
  )
}

/** Local draft, committed on blur/Enter — widget edits become config edits. */
function TemperatureEditor({
  value,
  onCommit,
}: {
  value: string
  onCommit: (t: number) => void
}) {
  const [draft, setDraft] = useState(value)
  useEffect(() => setDraft(value), [value])
  const commit = () => {
    const t = Number(draft)
    if (Number.isFinite(t) && draft !== '' && t !== Number(value)) onCommit(t)
  }
  return (
    <>
      <span className="ws-chip">sampling.temperature</span>
      <input
        className="ws-inline-input"
        value={draft}
        onChange={(e) => setDraft(e.target.value.replace(/[^\d.]/g, ''))}
        onBlur={commit}
        onKeyDown={(e) => e.key === 'Enter' && (e.target as HTMLInputElement).blur()}
      />
      <span className="hint">K — rewrites config.toml →</span>
    </>
  )
}
