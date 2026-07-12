// The shared 3D structure viewer — a thin React wrapper around 3Dmol.js that
// renders one chemiscope structure (symbols + xyz, and the unit cell when
// periodic) as ball-and-stick, with drag-to-rotate / scroll-to-zoom for free.
// The Geometry widget owns it now; the Dataset widget's chemiscope embed will
// reuse the same live-frames plumbing. 3Dmol is loaded on demand so it never
// weighs on the initial bundle.

import { useEffect, useRef, useState } from 'react'
import type { ChemiscopeStructure } from '../../api/types'

// 3Dmol ships no first-class types; treat the handle as opaque.
type Viewer = {
  clear: () => void
  addModel: (data: string, format: string) => void
  setStyle: (sel: object, style: object) => void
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

export function StructureView({ structure }: { structure: ChemiscopeStructure | null | undefined }) {
  const containerRef = useRef<HTMLDivElement>(null)
  const [viewer, setViewer] = useState<Viewer | null>(null)

  // Create the 3Dmol viewer once the container exists (lazy import).
  useEffect(() => {
    let cancelled = false
    ;(async () => {
      const mod: { default?: unknown; createViewer?: unknown } = await import('3dmol')
      const $3Dmol = (mod.default ?? mod) as { createViewer: (el: HTMLElement, cfg: object) => Viewer }
      const el = containerRef.current
      if (cancelled || !el) return
      el.innerHTML = '' // drop any canvas a prior (StrictMode) mount left behind
      setViewer($3Dmol.createViewer(el, { backgroundAlpha: 0 }))
    })()
    return () => {
      cancelled = true
      setViewer(null)
    }
  }, [])

  // Redraw whenever the structure changes.
  useEffect(() => {
    if (!viewer) return
    viewer.clear()
    if (structure && structure.size > 0) {
      viewer.addModel(toXYZ(structure), 'xyz')
      viewer.setStyle({}, { sphere: { scale: 0.3 }, stick: { radius: 0.14 } })
      if (structure.cell?.length === 9) drawCell(viewer, structure.cell)
      viewer.zoomTo()
    }
    viewer.render()
  }, [viewer, structure])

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

  return <div ref={containerRef} className="ws-viewer" />
}
