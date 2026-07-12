// The widget board: react-grid-layout drag (by header) + resize (corner
// handle), layout persisted per project. Maximize expands a widget in place;
// Esc restores (handled by the shell).

import { GridLayout, useContainerWidth, type Layout } from 'react-grid-layout'
import 'react-grid-layout/css/styles.css'
import { widgetDef, type WidgetId } from './widgets/registry'
import { useWorkspace } from '../state/workspace'

interface WidgetGridProps {
  layout: Layout
  onLayout: (layout: Layout) => void
  editing: boolean
  maximized: WidgetId | null
  onMaximize: (id: WidgetId | null) => void
  onRemove: (id: WidgetId) => void
}

export function WidgetGrid({
  layout,
  onLayout,
  editing,
  maximized,
  onMaximize,
  onRemove,
}: WidgetGridProps) {
  const { width, containerRef, mounted } = useContainerWidth()

  if (maximized) {
    return (
      <main className="ws-maxarea">
        <WidgetFrame
          id={maximized}
          editing={false}
          maximized
          onMaximize={onMaximize}
          onRemove={onRemove}
        />
      </main>
    )
  }

  return (
    <main className="ws-gridwrap" ref={containerRef}>
      {mounted && (
        <GridLayout
          width={width}
          layout={layout}
          gridConfig={{ cols: 12, rowHeight: 72, margin: [14, 14] }}
          dragConfig={{ handle: '.ws-widget-head', cancel: 'button, input, select, a' }}
          resizeConfig={{ enabled: true, handles: ['se', 's', 'e'] }}
          onLayoutChange={onLayout}
        >
          {layout.map((l) => (
            <div key={l.i}>
              <WidgetFrame
                id={l.i as WidgetId}
                editing={editing}
                maximized={false}
                onMaximize={onMaximize}
                onRemove={onRemove}
              />
            </div>
          ))}
        </GridLayout>
      )}
    </main>
  )
}

function WidgetFrame({
  id,
  editing,
  maximized,
  onMaximize,
  onRemove,
}: {
  id: WidgetId
  editing: boolean
  maximized: boolean
  onMaximize: (id: WidgetId | null) => void
  onRemove: (id: WidgetId) => void
}) {
  const { selection, select } = useWorkspace()
  const def = widgetDef(id)
  if (!def) return null
  const Body = def.component
  return (
    <section
      className={`ws-widget ${maximized ? 'ws-max' : ''} ${selection.widget === id ? 'ws-selected' : ''}`}
      onClick={() => {
        if (selection.widget !== id) select(id)
      }}
    >
      <header className="ws-widget-head" title="drag to move">
        <span className="ws-glyph">{def.glyph}</span>
        <strong>{def.label}</strong>
        <span style={{ flex: 1 }} />
        {editing && !maximized && (
          <button className="ws-ghost" title="remove from board" onClick={() => onRemove(id)}>
            ×
          </button>
        )}
        <button
          className="ws-ghost"
          title={maximized ? 'restore grid (Esc)' : 'maximize in place'}
          onClick={(e) => {
            e.stopPropagation()
            onMaximize(maximized ? null : id)
          }}
        >
          {maximized ? '⤡' : '⤢'}
        </button>
      </header>
      <div className="ws-widget-body">
        <Body />
      </div>
    </section>
  )
}
