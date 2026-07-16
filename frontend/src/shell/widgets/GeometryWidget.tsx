// Structures at each pipeline stage, in a real 3D viewer. One StructureView, a
// data-stage selector (seeds | candidates | selected | labeled) lit up by what
// the run actually produced, and a frame stepper for multi-frame stages. On the
// seeds stage atoms are pickable → "freeze" writes a geometry constraints
// transform back to the config (server-side, the reviewable diff shows in the
// config panel). The run is the config's [run].name.

import { useEffect, useState } from 'react'
import { useQuery } from '@tanstack/react-query'
import { getFrameStages, getFrames } from '../../api/client'
import type { ChemiscopeDataset, FrameStage } from '../../api/types'
import { getValue } from '../../lib/toml'
import { useWorkspace } from '../../state/workspace'
import { StructureView } from './StructureView'

const STAGES: FrameStage[] = ['seeds', 'candidates', 'selected', 'labeled']

/** A structure-level property value at one frame, formatted for a chip. */
function propChip(ds: ChemiscopeDataset, key: string, i: number, digits = 2): string | null {
  const p = ds.properties[key]
  if (!p) return null
  const v = p.values[i]
  const text = typeof v === 'number' ? v.toFixed(digits) : String(v)
  return p.units ? `${text} ${p.units}` : text
}

export function GeometryWidget() {
  const { toml, canEditConfig, setConstraints } = useWorkspace()
  const runName = String(getValue(toml, 'run', 'name') ?? '').trim()

  const stagesQ = useQuery({
    queryKey: ['frame-stages', runName],
    queryFn: () => getFrameStages(runName),
    enabled: runName !== '',
    refetchInterval: 5000,
  })
  const available = stagesQ.data ?? []

  const [stage, setStage] = useState<FrameStage>('seeds')
  // Follow the funnel: default to the furthest stage the run reached.
  useEffect(() => {
    const avail = stagesQ.data ?? []
    if (avail.length && !avail.includes(stage)) setStage(avail[avail.length - 1])
  }, [stagesQ.data, stage])

  const framesQ = useQuery({
    queryKey: ['frames', runName, stage],
    queryFn: () => getFrames(runName, stage),
    enabled: runName !== '' && available.includes(stage),
  })
  const ds = framesQ.data
  const nFrames = ds?.structures.length ?? 0

  const [frame, setFrame] = useState(0)
  const [picked, setPicked] = useState<number[]>([])
  const [constraintsErr, setConstraintsErr] = useState<string | null>(null)
  // Reset the frame, the atom picks and any stale error when the frames change.
  useEffect(() => {
    setFrame(0)
    setPicked([])
    setConstraintsErr(null)
  }, [runName, stage])

  const i = Math.min(frame, Math.max(nFrames - 1, 0))
  const structure = ds?.structures[i] ?? null

  // Constraints pin the *seed* geometry (index-stable), so picking is a
  // seeds-stage affordance only.
  const picking = stage === 'seeds'
  const toggleAtom = (a: number) =>
    setPicked((p) => (p.includes(a) ? p.filter((x) => x !== a) : [...p, a]))

  const [busy, setBusy] = useState(false)
  const freeze = async () => {
    setBusy(true)
    setConstraintsErr(null)
    try {
      await setConstraints({ indices: [...picked].sort((a, b) => a - b) })
      setPicked([])
    } catch (err) {
      setConstraintsErr(err instanceof Error ? err.message : 'constraints update failed')
    } finally {
      setBusy(false)
    }
  }
  const clearConstraints = async () => {
    setBusy(true)
    setConstraintsErr(null)
    try {
      await setConstraints({})
    } catch (err) {
      setConstraintsErr(err instanceof Error ? err.message : 'constraints update failed')
    } finally {
      setBusy(false)
    }
  }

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
        {ds && nFrames > 1 && (
          <span className="ws-stepper">
            <button onClick={() => setFrame((f) => Math.max(0, Math.min(f, nFrames - 1) - 1))} disabled={i <= 0}>
              ‹
            </button>
            <span className="num">{i + 1} / {nFrames}</span>
            <button onClick={() => setFrame(Math.min(nFrames - 1, i + 1))} disabled={i >= nFrames - 1}>
              ›
            </button>
          </span>
        )}
        {ds && structure && (
          <>
            <span className="ws-chip">{structure.size} atoms</span>
            {propChip(ds, 'origin', i) && <span className="ws-chip">{propChip(ds, 'origin', i)}</span>}
            {propChip(ds, 'energy', i, 3) && <span className="ws-chip">E {propChip(ds, 'energy', i, 3)}</span>}
            {propChip(ds, 'fmax', i) && <span className="ws-chip">fmax {propChip(ds, 'fmax', i)}</span>}
          </>
        )}
      </div>

      {picking && ds && structure && (
        <div className="ws-toolbar">
          <span className="ws-chip">{picked.length} picked</span>
          <button
            className="ws-mini"
            disabled={busy || !canEditConfig || picked.length === 0}
            title={canEditConfig ? 'freeze picked atoms (FixAtoms)' : 'needs a saved, file-backed config'}
            onClick={freeze}
          >
            freeze selected ▣
          </button>
          <button className="ws-mini" disabled={busy || picked.length === 0} onClick={() => setPicked([])}>
            deselect
          </button>
          <button
            className="ws-mini"
            disabled={busy || !canEditConfig}
            title={canEditConfig ? 'remove the constraints transform' : 'needs a saved, file-backed config'}
            onClick={clearConstraints}
          >
            clear constraints
          </button>
          <span className="hint">click atoms to select</span>
          {constraintsErr && <span className="ws-bad-line">{constraintsErr}</span>}
        </div>
      )}

      {runName === '' ? (
        <div className="ws-empty"><p>set <code>[run].name</code> to load its structures</p></div>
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
      ) : (
        <StructureView
          structure={structure}
          selected={picking ? picked : []}
          onToggleAtom={picking ? toggleAtom : undefined}
        />
      )}
    </div>
  )
}
