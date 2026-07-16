// The real chemiscope explorer, wrapped for the widget board: a property map
// linked to a 3D structure viewer over one stage's labeled frames. chemiscope
// (plotly + 3Dmol inside, ~MBs) is loaded on demand so it never weighs on the
// initial bundle; its stylesheet ships baked in and self-injects on load. The
// map needs ≥2 numeric structure properties for its axes — with fewer we fall
// back to chemiscope's structure-only visualizer instead of a blank plot.
//
// Two quirks of the shipped chemiscope 0.5.2 bundle force how we load it:
//   1. Its bundled (older) 3Dmol reads a *global* `$`/`jQuery` at eval time but
//      never exposes the jQuery it also bundles — an undeclared peer dep. We put
//      jQuery on window first, from a sibling on-demand import.
//   2. It's a UMD bundle that mutates its own exports (`$3Dmol.createViewer=…`).
//      Imported as ESM, Vite's dep-prebundle makes those exports getter-only and
//      the mutation throws, so we inject it as a plain <script> (its documented
//      usage) via a `?url` asset and read the `window.Chemiscope` global.
// jQuery + the 2.9 MB bundle are both fetched only when a Dataset widget mounts.

import { useEffect, useRef, useState } from 'react'
import type { Dataset, DefaultVisualizer, StructureVisualizer } from 'chemiscope'
import type { ChemiscopeDataset } from '../../api/types'

type Handle = { remove: () => void }
type ChemiscopeGlobal = {
  DefaultVisualizer: typeof DefaultVisualizer
  StructureVisualizer: typeof StructureVisualizer
}

async function ensureJQuery(): Promise<void> {
  const w = window as unknown as { $?: unknown; jQuery?: unknown }
  if (w.jQuery) return
  // jquery ships no type declarations; it's only here to satisfy chemiscope.
  // @ts-expect-error no types for 'jquery'
  const mod = (await import('jquery')) as { default?: unknown }
  w.$ = w.jQuery = mod.default ?? mod
}

// One global chemiscope, shared across widget mounts (the UMD self-registers on
// window and must run once). Reset on failure so a remount can retry.
let chemiscopePromise: Promise<ChemiscopeGlobal> | null = null

function loadChemiscope(): Promise<ChemiscopeGlobal> {
  if (!chemiscopePromise) {
    chemiscopePromise = (async () => {
      await ensureJQuery()
      const w = window as unknown as { Chemiscope?: ChemiscopeGlobal; $3Dmol?: unknown }
      if (!w.Chemiscope) {
        // ?url hands us the raw asset's URL (TS ignores the query suffix).
        const { default: url } = (await import('chemiscope/dist/chemiscope.min.js?url')) as {
          default: string
        }
        const resp = await fetch(url)
        if (!resp.ok) throw new Error('failed to fetch chemiscope')
        const code = await resp.text()
        // Our ESM 3dmol (Geometry widget) leaks a frozen module-namespace object
        // onto window.$3Dmol; chemiscope's bundled 3Dmol patches that global at
        // eval time and would throw on its getter-only exports. Drop the global
        // and evaluate in the same tick (a <script> tag would let the 3dmol
        // import re-attach it in between). Indirect eval = global scope, same as
        // chemiscope's documented script-tag usage; nothing in the app reads the
        // global afterwards.
        delete w.$3Dmol
        ;(0, eval)(code)
      }
      if (!w.Chemiscope) throw new Error('chemiscope failed to initialise')
      return w.Chemiscope
    })().catch((err) => {
      chemiscopePromise = null
      throw err
    })
  }
  return chemiscopePromise
}

function numericPropCount(ds: ChemiscopeDataset): number {
  return Object.values(ds.properties).filter(
    (p) => p.target === 'structure' && p.values.every((v) => typeof v === 'number'),
  ).length
}

export function ChemiscopeView({ dataset }: { dataset: ChemiscopeDataset }) {
  const rootRef = useRef<HTMLDivElement>(null)
  const metaRef = useRef<HTMLDivElement>(null)
  const mapRef = useRef<HTMLDivElement>(null)
  const structureRef = useRef<HTMLDivElement>(null)
  const infoRef = useRef<HTMLDivElement>(null)
  const [failed, setFailed] = useState<string | null>(null)
  const [loading, setLoading] = useState(true)

  // A map needs two numeric axes; without them show the structure viewer alone.
  const hasMap = numericPropCount(dataset) >= 2

  useEffect(() => {
    let cancelled = false
    let handle: Handle | null = null
    setFailed(null)
    setLoading(true)
    ;(async () => {
      try {
        const cs = await loadChemiscope()
        if (cancelled || !metaRef.current || !structureRef.current || !infoRef.current) return
        // chemiscope's Property.values is string[] | number[]; our per-frame
        // payload is homogeneous by construction, so the cast is safe.
        const data = dataset as unknown as Dataset
        if (hasMap && mapRef.current) {
          handle = await cs.DefaultVisualizer.load(
            { meta: metaRef.current, map: mapRef.current, info: infoRef.current, structure: structureRef.current },
            data,
          )
        } else {
          handle = await cs.StructureVisualizer.load(
            { meta: metaRef.current, info: infoRef.current, structure: structureRef.current },
            data,
          )
        }
        if (cancelled) {
          handle.remove()
          handle = null
          return
        }
        setLoading(false)
      } catch (err) {
        // WebGL missing, plotly/worker init failure, … — say so, don't hang.
        if (!cancelled) {
          console.warn('chemiscope unavailable:', err)
          setFailed(err instanceof Error ? err.message : 'viewer failed to load')
        }
      }
    })()
    return () => {
      cancelled = true
      handle?.remove()
    }
  }, [dataset, hasMap])

  // Nudge chemiscope's plotly map to re-fit when the grid cell resizes; the
  // structure grid tracks its own size internally.
  useEffect(() => {
    const el = rootRef.current
    if (!el) return
    let raf = 0
    const ro = new ResizeObserver(() => {
      cancelAnimationFrame(raf)
      raf = requestAnimationFrame(() => window.dispatchEvent(new Event('resize')))
    })
    ro.observe(el)
    return () => {
      cancelAnimationFrame(raf)
      ro.disconnect()
    }
  }, [])

  if (failed) {
    return (
      <div className="ws-empty">
        <p>explorer unavailable — {failed}</p>
      </div>
    )
  }
  return (
    <div ref={rootRef} className="cs-root">
      {loading && <p className="cs-loading hint">loading explorer…</p>}
      <div ref={metaRef} className="cs-meta" />
      <div className="cs-panels">
        {hasMap ? (
          <>
            <div ref={mapRef} className="cs-panel cs-map" />
            <div ref={structureRef} className="cs-panel cs-structure" />
          </>
        ) : (
          <div ref={structureRef} className="cs-panel cs-structure" />
        )}
      </div>
      <div ref={infoRef} className="cs-info" />
    </div>
  )
}
