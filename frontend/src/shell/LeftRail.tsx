// Left rail: project switcher (single project until the service grows a
// projects API), the agent chat (placeholder — the agent lands here and will
// act on the current selection), and the context block describing what's
// selected right now.

import { widgetDef, NODE_SECTION } from './widgets/registry'
import { useWorkspace } from '../state/workspace'

export function LeftRail({ onCollapse }: { onCollapse: () => void }) {
  const { validation, selection, linkOn } = useWorkspace()
  const project = validation?.name ?? 'workspace'
  const widget = selection.widget ? widgetDef(selection.widget) : null

  return (
    <aside className="ws-left">
      <div className="ws-left-top">
        <div className="ws-logo">TC</div>
        <span style={{ flex: 1 }} />
        <button className="ws-ghost" title="collapse panel" onClick={onCollapse}>
          «
        </button>
      </div>

      <label className="ws-label">project</label>
      <select className="ws-project" value={project} disabled title="multi-project switching lands with the service projects API">
        <option>{project}</option>
      </select>

      <label className="ws-label">agent</label>
      <div className="ws-chat">
        <div className="ws-msg ws-msg-agent">
          I'll live here: ask about runs, edit the config in plain words, or select
          atoms/nodes and tell me what to change. Every edit shows as a reviewable
          diff before it lands.
        </div>
      </div>
      <input className="ws-chat-input" placeholder="agent chat — coming soon" disabled />

      <details className="ws-context" open>
        <summary className="ws-label">context</summary>
        <p>
          {widget ? (
            <>
              <strong>{widget.label}</strong> — {widget.blurb}.
              {selection.node && (
                <>
                  {' '}Selected node: <code>{selection.node}</code>
                  {linkOn && NODE_SECTION[selection.node] && (
                    <> (section <code>[{NODE_SECTION[selection.node]}]</code> highlighted)</>
                  )}
                </>
              )}
            </>
          ) : (
            <span className="hint">nothing selected</span>
          )}
        </p>
      </details>
    </aside>
  )
}
