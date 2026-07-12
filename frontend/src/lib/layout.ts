// Widget-grid layout: defaults + per-project persistence (localStorage).
// Grid units are react-grid-layout's: 12 columns, x/y/w/h in cells.

import type { Layout, LayoutItem } from 'react-grid-layout'

export const DEFAULT_LAYOUT: Layout = [
  { i: 'workflow', x: 0, y: 0, w: 12, h: 4, minW: 4, minH: 3 },
  { i: 'jobs', x: 0, y: 4, w: 12, h: 3, minW: 4, minH: 2 },
  { i: 'training', x: 0, y: 7, w: 6, h: 4, minW: 3, minH: 3 },
  { i: 'geometry', x: 6, y: 7, w: 6, h: 4, minW: 3, minH: 3 },
  { i: 'dataset', x: 0, y: 11, w: 12, h: 4, minW: 3, minH: 2 },
]

const key = (project: string) => `traincraft.layout.${project}`

export function loadLayout(project: string, knownIds: readonly string[]): Layout {
  try {
    const raw = localStorage.getItem(key(project))
    if (!raw) return DEFAULT_LAYOUT
    const stored = JSON.parse(raw) as Layout
    const valid = stored.filter((l) => knownIds.includes(l.i))
    return valid.length > 0 ? valid : DEFAULT_LAYOUT
  } catch {
    return DEFAULT_LAYOUT
  }
}

export function saveLayout(project: string, layout: Layout): void {
  try {
    localStorage.setItem(key(project), JSON.stringify(layout))
  } catch {
    // storage full/blocked — layout just won't persist
  }
}

export function resetLayout(project: string): Layout {
  try {
    localStorage.removeItem(key(project))
  } catch {
    // ignore
  }
  return DEFAULT_LAYOUT
}

/** Append a widget below everything currently on the board. */
export function withWidget(layout: Layout, id: string): Layout {
  const item: LayoutItem = { i: id, x: 0, y: 1000, w: 6, h: 4, minW: 3, minH: 2 }
  return [...layout, item]
}

export function withoutWidget(layout: Layout, id: string): Layout {
  return layout.filter((l) => l.i !== id)
}
