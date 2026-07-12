// The shared 3D structure viewer — a thin React wrapper around 3Dmol.js that
// renders one chemiscope structure (symbols + xyz, and the unit cell when
// periodic) as ball-and-stick, with drag-to-rotate / scroll-to-zoom for free.
// Atoms are clickable: clicks toggle a controlled selection (the Geometry
// widget turns that into a constraints edit). 3Dmol is loaded on demand so it
// never weighs on the initial bundle.

import { useEffect, useRef, useState } from 'react'
import type { ChemiscopeStructure } from '../../api/types'

// 3Dmol ships no first-class types; treat the handle as opaque.
//
// NB: 3Dmol's own `atom.index` is NOT the atom's position in the structure — it
// keeps counting up across the clear()/addModel() cycles we do on every redraw,
// so it drifts out of range. We therefore stamp each atom with `tcIndex` (its
// real 0-based index, matching ASE and the config's constraint indices) and only
// ever use 3Dmol's index for styling the *current* model.
type Atom = { index: number; tcIndex: number }
type Model = { selectedAtoms: (sel: object) => Atom[] }
type Viewer = {
  clear: () => void
  addModel: (data: string, format: string) => Model
  setStyle: (sel: object, style: object) => void
  setClickable: (sel: object, clickable: boolean, cb: (atom: Atom) => void) => void
  addLine: (spec: object) => void
  zoomTo: () => void
  render: () => void
  resize: () => void
}

function toXYZ(s: ChemiscopeStructure): string {
  const rows = [String(s.size), '']
  for (let i = 0; i < s.size; i++) rows.push(`${s.names[i]} ${s.x[i]} ${s.y[i]} ${s.z[i]}`)
  return rows.join('\n')
}

function cssVar(name: string): string {
  return getComputedStyle(document.documentElement).getPropertyValue(name).trim() || '#888888'
}

/** Draw the 12 edges of the unit-cell parallelepiped (origin at 0). */
function drawCell(viewer: Viewer, cell: number[]): void {
  const v = [cell.slice(0, 3), cell.slice(3, 6), cell.slice(6, 9)]
  const corner = (i: number, j: number, k: number) => ({
    x: i * v[0][0] + j * v[1][0] + k * v[2][0],
    y: i * v[0][1] + j * v[1][1] + k * v[2][1],
    z: i * v[0][2] + j * v[1][2] + k * v[2][2],
  })
  const color = cssVar('--text-dim')
  const edges: [number[], number[]][] = []
  for (const j of [0, 1]) for (const k of [0, 1]) edges.push([[0, j, k], [1, j, k]])
  for (const i of [0, 1]) for (const k of [0, 1]) edges.push([[i, 0, k], [i, 1, k]])
  for (const i of [0, 1]) for (const j of [0, 1]) edges.push([[i, j, 0], [i, j, 1]])
  for (const [s, e] of edges) {
    viewer.addLine({ start: corner(s[0], s[1], s[2]), end: corner(e[0], e[1], e[2]), color })
  }
}

const BASE = { sphere: { scale: 0.3 }, stick: { radius: 0.14 } }

export function StructureView({
  structure,
  selected = [],
  onToggleAtom,
}: {
  structure: ChemiscopeStructure | null | undefined
  selected?: number[]
  onToggleAtom?: (index: number) => void
}) {
  const containerRef = useRef<HTMLDivElement>(null)
  const [viewer, setViewer] = useState<Viewer | null>(null)
  const [failed, setFailed] = useState(false)
  const prevStructure = useRef<ChemiscopeStructure | null>(null)
  // Always call the latest handler without re-binding the 3Dmol click callback.
  const toggleRef = useRef(onToggleAtom)
  toggleRef.current = onToggleAtom

  // Create the 3Dmol viewer once the container exists (lazy import).
  useEffect(() => {
    let cancelled = false
    ;(async () => {
      try {
        const mod: { default?: unknown; createViewer?: unknown } = await import('3dmol')
        const $3Dmol = (mod.default ?? mod) as {
          createViewer: (el: HTMLElement, cfg: object) => Viewer
        }
        const el = containerRef.current
        if (cancelled || !el) return
        el.innerHTML = '' // drop any canvas a prior (StrictMode) mount left behind
        setViewer($3Dmol.createViewer(el, { backgroundAlpha: 0 }))
      } catch (err) {
        // no WebGL (headless/remote/blocked GPU) — say so instead of a blank box
        if (!cancelled) {
          console.warn('3D viewer unavailable:', err)
          setFailed(true)
        }
      }
    })()
    return () => {
      cancelled = true
      setViewer(null)
    }
  }, [])

  // Redraw on structure or selection change. Only re-fit the camera when the
  // structure itself changed, so toggling an atom doesn't j/zoom the view.
  useEffect(() => {
    if (!viewer) return
    const refit = prevStructure.current !== structure
    prevStructure.current = structure ?? null

    viewer.clear()
    if (structure && structure.size > 0) {
      const model = viewer.addModel(toXYZ(structure), 'xyz')
      // model order == the order we wrote the XYZ == the structure's atom order
      const atoms = model.selectedAtoms({})
      atoms.forEach((atom, k) => {
        atom.tcIndex = k
      })

      viewer.setStyle({}, BASE)
      if (selected.length) {
        // map our stable indices onto this model's live 3Dmol indices
        const live = selected.map((k) => atoms[k]?.index).filter((v) => v !== undefined)
        if (live.length) {
          viewer.setStyle(
            { index: live },
            { sphere: { scale: 0.34, color: cssVar('--accent') }, stick: { radius: 0.14 } },
          )
        }
      }
      if (structure.cell?.length === 9) drawCell(viewer, structure.cell)
      viewer.setClickable({}, true, (atom) => toggleRef.current?.(atom.tcIndex))
      if (refit) viewer.zoomTo()
    }
    viewer.render()
  }, [viewer, structure, selected])

  // Keep the canvas sized to the (resizable) widget.
  useEffect(() => {
    const el = containerRef.current
    if (!viewer || !el) return
    const ro = new ResizeObserver(() => {
      viewer.resize()
      viewer.render()
    })
    ro.observe(el)
    return () => ro.disconnect()
  }, [viewer])

  if (failed) {
    return (
      <div className="ws-empty">
        <p>3D viewer unavailable — no WebGL in this browser</p>
      </div>
    )
  }
  return <div ref={containerRef} className="ws-viewer" />
}
