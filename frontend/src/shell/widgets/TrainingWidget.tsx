// Training monitor — loss curves and headline errors. Sample data until the
// service exposes training telemetry (the MACE log parser feeds this later).

const LOSS = Array.from({ length: 60 }, (_, i) => 0.9 * Math.exp(-i / 14) + 0.06 + 0.03 * Math.sin(i / 3))
const VAL_LOSS = Array.from({ length: 60 }, (_, i) => 0.95 * Math.exp(-i / 17) + 0.09 + 0.04 * Math.sin(i / 2.2 + 1))

function Sparkline({ data, cls }: { data: number[]; cls: string }) {
  const pts = data.map((v, i) => `${(i / (data.length - 1)) * 300},${90 - v * 80}`).join(' ')
  return <polyline points={pts} className={cls} />
}

export function TrainingWidget() {
  return (
    <div className="ws-fill">
      <div className="ws-toolbar">
        <span className="ws-chip">sample data</span>
      </div>
      <div className="ws-tiles">
        <div className="ws-tile"><span>epoch</span><strong>142/200</strong></div>
        <div className="ws-tile"><span>E RMSE</span><strong>2.1 meV/at</strong></div>
        <div className="ws-tile"><span>F RMSE</span><strong>78 meV/Å</strong></div>
      </div>
      <svg viewBox="0 0 300 100" className="ws-canvas" style={{ maxHeight: 130 }}>
        <Sparkline data={LOSS} cls="ws-line-train" />
        <Sparkline data={VAL_LOSS} cls="ws-line-val" />
      </svg>
      <p className="hint" style={{ margin: 0 }}>loss / validation loss</p>
    </div>
  )
}
