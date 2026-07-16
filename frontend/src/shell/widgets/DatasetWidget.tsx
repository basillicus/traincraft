// Labeled frames as the real chemiscope explorer: a property map linked to a 3D
// structure viewer over one pipeline stage's frames. Same run-name + stage
// plumbing as the Geometry widget, but it defaults to the labeled stage (the
// finished dataset) and hands the whole chemiscope dataset to ChemiscopeView,
// whose info panel replaces the old sample table. The run is the config's
// [run].name.

import { useEffect, useState } from 'react'
import { useQuery } from '@tanstack/react-query'
import { getFrameStages, getFrames } from '../../api/client'
import type { FrameStage } from '../../api/types'
import { getValue } from '../../lib/toml'
import { useWorkspace } from '../../state/workspace'
import { ChemiscopeView } from './ChemiscopeView'

const STAGES: FrameStage[] = ['seeds', 'candidates', 'selected', 'labeled']

export function DatasetWidget() {
  const { toml } = useWorkspace()
  const runName = String(getValue(toml, 'run', 'name') ?? '').trim()

  const stagesQ = useQuery({
    queryKey: ['frame-stages', runName],
    queryFn: () => getFrameStages(runName),
    enabled: runName !== '',
    refetchInterval: 5000,
  })
  const available = stagesQ.data ?? []

  const [stage, setStage] = useState<FrameStage>('labeled')
  // Prefer the finished dataset; fall back to the furthest stage the run reached.
  useEffect(() => {
    const avail = stagesQ.data ?? []
    if (avail.length && !avail.includes(stage)) {
      setStage(avail.includes('labeled') ? 'labeled' : avail[avail.length - 1])
    }
  }, [stagesQ.data, stage])

  const framesQ = useQuery({
    queryKey: ['frames', runName, stage],
    queryFn: () => getFrames(runName, stage),
    enabled: runName !== '' && available.includes(stage),
  })
  const ds = framesQ.data

  return (
    <div className="ws-fill">
      <div className="ws-toolbar">
        <span className="ws-seg">
          {STAGES.map((s) => (
            <button
              key={s}
              className={stage === s ? 'active' : ''}
              disabled={!available.includes(s)}
              title={available.includes(s) ? '' : 'not produced yet'}
              onClick={() => setStage(s)}
            >
              {s}
            </button>
          ))}
        </span>
        {ds && <span className="ws-chip">{ds.structures.length} frames</span>}
      </div>

      {runName === '' ? (
        <div className="ws-empty"><p>set <code>[run].name</code> to explore its frames</p></div>
      ) : stagesQ.isError ? (
        <div className="ws-empty"><p>service unreachable — start <code>traincraft serve</code></p></div>
      ) : stagesQ.isPending ? (
        <div className="ws-empty"><p className="hint">loading…</p></div>
      ) : available.length === 0 ? (
        <div className="ws-empty">
          <p>no frames yet for <code>{runName}</code></p>
          <p className="hint">submit the run ▶ — seeds appear first</p>
        </div>
      ) : framesQ.isError ? (
        <div className="ws-empty"><p>could not load {stage} frames</p></div>
      ) : framesQ.isPending ? (
        <div className="ws-empty"><p className="hint">loading…</p></div>
      ) : ds && ds.structures.length === 0 ? (
        <div className="ws-empty"><p>no frames in {stage}</p></div>
      ) : ds ? (
        <ChemiscopeView key={`${runName}/${stage}`} dataset={ds} />
      ) : null}
    </div>
  )
}
