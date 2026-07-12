// Shell top bar: brand + project, the add-widget menu, layout edit toggle,
// reset layout, and the always-accessible config.toml button.

import { useEffect, useRef, useState } from 'react'
import { WIDGETS, type WidgetId } from './widgets/registry'
import { useWorkspace } from '../state/workspace'

interface TopBarProps {
  boardIds: string[]
  onAdd: (id: WidgetId) => void
  onResetLayout: () => void
  editing: boolean
  onEditing: (on: boolean) => void
  configOpen: boolean
  onConfigOpen: (open: boolean) => void
  maximized: boolean
}

export function TopBar({
  boardIds,
  onAdd,
  onResetLayout,
  editing,
  onEditing,
  configOpen,
  onConfigOpen,
  maximized,
}: TopBarProps) {
  const { validation, dirty } = useWorkspace()
  const [addOpen, setAddOpen] = useState(false)
  const menuRef = useRef<HTMLDivElement>(null)

  useEffect(() => {
    if (!addOpen) return
    const close = (e: MouseEvent) => {
      if (!menuRef.current?.contains(e.target as Node)) setAddOpen(false)
    }
    window.addEventListener('mousedown', close)
    return () => window.removeEventListener('mousedown', close)
  }, [addOpen])

  const missing = WIDGETS.filter((w) => !boardIds.includes(w.id))
  const project = validation?.name ?? 'workspace'

  return (
    <header className="ws-bar">
      <span className="ws-brand">TrainCraft</span>
      <span className="hint">{project}{dirty && ' — unsaved config'}</span>
      <span style={{ flex: 1 }} />
      {!maximized && (
        <div className="ws-add-wrap" ref={menuRef}>
          <button
            className={`ws-btn ${addOpen ? 'active' : ''}`}
            onClick={() => setAddOpen(!addOpen)}
          >
            + widget
          </button>
          {addOpen && (
            <div className="ws-menu">
              {missing.length === 0 && (
                <span className="hint" style={{ padding: 8 }}>
                  all widgets are on the board
                </span>
              )}
              {missing.map((w) => (
                <button
                  key={w.id}
                  onClick={() => {
                    onAdd(w.id)
                    setAddOpen(false)
                  }}
                >
                  <span className="ws-glyph">{w.glyph}</span> {w.label}
                  <span className="hint"> — {w.blurb}</span>
                </button>
              ))}
              <button onClick={() => { onResetLayout(); setAddOpen(false) }}>
                ⟲ reset layout
                <span className="hint"> — back to the default board</span>
              </button>
            </div>
          )}
        </div>
      )}
      {!maximized && (
        <button className={`ws-btn ${editing ? 'active' : ''}`} onClick={() => onEditing(!editing)}>
          {editing ? '✓ done' : '✎ edit layout'}
        </button>
      )}
      <button
        className={`ws-btn ${configOpen ? 'active' : ''}`}
        onClick={() => onConfigOpen(!configOpen)}
      >
        ⛭ config.toml
      </button>
    </header>
  )
}
