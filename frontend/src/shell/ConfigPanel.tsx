// The config panel — the TOML is the single source of truth. View mode
// highlights the section linked to the current selection; edit mode is a plain
// textarea over the same text. Validate hits the real endpoint; Save PUTs the
// file (refused server-side when invalid).

import { useState } from 'react'
import { splitBlocks } from '../lib/toml'
import { NODE_SECTION, widgetDef } from './widgets/registry'
import { useWorkspace } from '../state/workspace'

export function ConfigPanel({ onClose }: { onClose: () => void }) {
  const { toml, setToml, configPath, dirty, validation, selection, linkOn, setLinkOn, validate, save } =
    useWorkspace()
  const [editMode, setEditMode] = useState(false)
  const [status, setStatus] = useState<string | null>(null)

  const activeSection = linkOn
    ? (selection.node && NODE_SECTION[selection.node]) ||
      (selection.widget ? (widgetDef(selection.widget)?.section ?? null) : null)
    : null

  const doValidate = async () => {
    try {
      await validate()
      setStatus(null) // the validation line below renders the result
    } catch {
      setStatus('service unreachable — start `traincraft serve`')
    }
  }

  const doSave = async () => {
    try {
      await save()
      setStatus(null)
    } catch {
      setStatus('save failed — service unreachable?')
    }
  }

  return (
    <aside className="ws-config">
      <header className="ws-config-head">
        <strong>config.toml</strong>
        <span className="hint">{configPath ?? 'in-memory — serve --config to persist'}</span>
        <span style={{ flex: 1 }} />
        <button className="ws-ghost" onClick={onClose}>×</button>
      </header>
      <div className="ws-config-tools">
        <label className="ws-check">
          <input type="checkbox" checked={linkOn} onChange={(e) => setLinkOn(e.target.checked)} />
          link selection
        </label>
        <span style={{ flex: 1 }} />
        <button className="ws-ghost" onClick={() => setEditMode(!editMode)}>
          {editMode ? 'view' : 'edit'}
        </button>
        <button className="ws-ghost" onClick={doValidate}>Validate</button>
        <button
          className="ws-cta"
          disabled={configPath === null || !dirty}
          title={configPath === null ? 'no file behind the service (serve --config)' : undefined}
          onClick={doSave}
        >
          Save
        </button>
      </div>
      {editMode ? (
        <textarea
          className="ws-toml"
          value={toml}
          onChange={(e) => setToml(e.target.value)}
          spellCheck={false}
        />
      ) : (
        <TomlView toml={toml} highlight={activeSection} />
      )}
      {status && <p className="ws-bad-line">{status}</p>}
      {!status && validation && (
        <p className={validation.valid ? 'ws-ok-line' : 'ws-bad-line'}>
          {validation.valid
            ? `✓ valid — ${validation.stages.join(' → ')}`
            : `✗ ${validation.errors}`}
        </p>
      )}
    </aside>
  )
}

/** Read-only TOML split into blocks; the one linked to the selection glows. */
function TomlView({ toml, highlight }: { toml: string; highlight: string | null }) {
  return (
    <div className="ws-toml-view">
      {splitBlocks(toml).map((b, i) => (
        <pre key={i} className={highlight !== null && b.section === highlight ? 'ws-toml-hl' : undefined}>
          {b.text}
        </pre>
      ))}
    </div>
  )
}
