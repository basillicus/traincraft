// Labeled frames — this widget IS chemiscope once wired: a property map and a
// structure viewer over the same frames. Until a frames endpoint exists it
// shows sample data behind the agreed segmented map|table toggle.

import { useState } from 'react'

const SAMPLE_FRAMES = [
  { id: 0, formula: 'H128O64', energy: -931.24, fmax: 0.41, source: 'md@300K' },
  { id: 1, formula: 'H128O64', energy: -930.87, fmax: 0.66, source: 'md@300K' },
  { id: 2, formula: 'H128O64', energy: -931.02, fmax: 0.52, source: 'md@300K' },
  { id: 3, formula: 'H128O64', energy: -929.75, fmax: 1.08, source: 'rattle' },
  { id: 4, formula: 'H128O64', energy: -930.44, fmax: 0.73, source: 'rattle' },
]

export function DatasetWidget() {
  const [view, setView] = useState<'map' | 'table'>('table')
  return (
    <div className="ws-fill">
      <div className="ws-toolbar">
        <span className="ws-seg">
          <button className={view === 'map' ? 'active' : ''} onClick={() => setView('map')}>
            map
          </button>
          <button className={view === 'table' ? 'active' : ''} onClick={() => setView('table')}>
            table
          </button>
        </span>
        <span className="ws-chip">sample data</span>
      </div>
      {view === 'table' ? (
        <div className="ws-scroll">
          <table className="data-table">
            <thead>
              <tr><th>#</th><th>formula</th><th>energy (eV)</th><th>fmax</th><th>source</th></tr>
            </thead>
            <tbody>
              {SAMPLE_FRAMES.map((f) => (
                <tr key={f.id}>
                  <td className="num">{f.id}</td>
                  <td>{f.formula}</td>
                  <td className="num">{f.energy.toFixed(2)}</td>
                  <td className="num">{f.fmax.toFixed(2)}</td>
                  <td>{f.source}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      ) : (
        <svg viewBox="0 0 400 200" className="ws-canvas">
          {SAMPLE_FRAMES.flatMap((_f, i) =>
            Array.from({ length: 8 }, (_, j) => (
              <circle
                key={`${i}-${j}`}
                cx={40 + ((i * 67 + j * 41) % 330)}
                cy={30 + ((i * 43 + j * 29) % 140)}
                r={3.5}
                className="ws-map-dot"
              />
            )),
          )}
          <text x="200" y="192" textAnchor="middle" className="ws-svg-hint">
            placeholder — chemiscope property map (map ↔ structure selection)
          </text>
        </svg>
      )}
    </div>
  )
}
