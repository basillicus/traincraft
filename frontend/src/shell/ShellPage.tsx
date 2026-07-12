// The TrainCraft workbench shell — route '/'. Three resizable panels (left
// rail | widget board | config panel) around the workspace state, whose single
// source of truth is the config TOML.

import { useCallback, useEffect, useState } from 'react'
import { Group, Panel, Separator, useDefaultLayout } from 'react-resizable-panels'
import type { Layout } from 'react-grid-layout'
import { WorkspaceProvider } from '../state/workspace'
import { loadLayout, resetLayout, saveLayout, withWidget, withoutWidget } from '../lib/layout'
import { WIDGETS, type WidgetId } from './widgets/registry'
import { TopBar } from './TopBar'
import { LeftRail } from './LeftRail'
import { ConfigPanel } from './ConfigPanel'
import { WidgetGrid } from './WidgetGrid'
import './shell.css'

const WIDGET_IDS = WIDGETS.map((w) => w.id)
const PROJECT = 'default' // becomes the real project key with the projects API

export default function ShellPage() {
  return (
    <WorkspaceProvider>
      <Shell />
    </WorkspaceProvider>
  )
}

function Shell() {
  const [layout, setLayoutState] = useState<Layout>(() => loadLayout(PROJECT, WIDGET_IDS))
  const [editing, setEditing] = useState(false)
  const [maximized, setMaximized] = useState<WidgetId | null>(null)
  const [leftOpen, setLeftOpen] = useState(true)
  const [configOpen, setConfigOpen] = useState(true)

  const setLayout = useCallback((l: Layout) => {
    setLayoutState(l)
    saveLayout(PROJECT, l)
  }, [])

  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      if (e.key === 'Escape') setMaximized(null)
    }
    window.addEventListener('keydown', onKey)
    return () => window.removeEventListener('keydown', onKey)
  }, [])

  const panels = useDefaultLayout({
    id: 'traincraft-shell-panels',
    panelIds: ['left', 'board', 'config'],
  })

  return (
    <div className="ws-shell">
      {!leftOpen && (
        <aside className="ws-left-collapsed">
          <div className="ws-logo">TC</div>
          <button className="ws-ghost" title="expand panel" onClick={() => setLeftOpen(true)}>
            »
          </button>
        </aside>
      )}
      <Group
        orientation="horizontal"
        className="ws-group"
        defaultLayout={panels.defaultLayout}
        onLayoutChanged={panels.onLayoutChanged}
      >
        {leftOpen && (
          <>
            <Panel id="left" className="ws-panel" defaultSize="260px" minSize="200px" maxSize="420px" groupResizeBehavior="preserve-pixel-size">
              <LeftRail onCollapse={() => setLeftOpen(false)} />
            </Panel>
            <Separator className="ws-sep" />
          </>
        )}
        <Panel id="board" className="ws-panel ws-center">
          <TopBar
            boardIds={layout.map((l) => l.i)}
            onAdd={(id) => setLayout(withWidget(layout, id))}
            onResetLayout={() => setLayoutState(resetLayout(PROJECT))}
            editing={editing}
            onEditing={setEditing}
            configOpen={configOpen}
            onConfigOpen={setConfigOpen}
            maximized={maximized !== null}
          />
          <WidgetGrid
            layout={layout}
            onLayout={setLayout}
            editing={editing}
            maximized={maximized}
            onMaximize={setMaximized}
            onRemove={(id) => setLayout(withoutWidget(layout, id))}
          />
        </Panel>
        {configOpen && (
          <>
            <Separator className="ws-sep" />
            <Panel id="config" className="ws-panel" defaultSize="400px" minSize="300px" maxSize="640px" groupResizeBehavior="preserve-pixel-size">
              <ConfigPanel onClose={() => setConfigOpen(false)} />
            </Panel>
          </>
        )}
      </Group>
    </div>
  )
}
