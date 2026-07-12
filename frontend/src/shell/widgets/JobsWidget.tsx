// Runs and live stage status — fully real: polls GET /runs and links each row
// to the run detail page. The roadmap adds per-node live state on the workflow
// canvas and a submission-target selector (cluster profiles) here.

import { Link } from 'react-router-dom'
import { useQuery } from '@tanstack/react-query'
import { listRuns } from '../../api/client'
import { StatusBadge } from '../../components/StatusBadge'
import { relativeTime } from '../../lib/time'

export function JobsWidget() {
  const q = useQuery({ queryKey: ['runs'], queryFn: listRuns, refetchInterval: 5000 })

  if (q.isPending) return <p className="hint">loading runs…</p>
  if (q.isError)
    return (
      <div className="ws-empty">
        <p>service unreachable — start <code>traincraft serve</code></p>
      </div>
    )
  if (q.data.length === 0)
    return (
      <div className="ws-empty">
        <p>No runs yet.</p>
        <p className="hint">design the workflow above and hit Submit run ▶</p>
      </div>
    )

  return (
    <div className="ws-scroll">
      <table className="data-table">
        <thead>
          <tr><th>run</th><th>status</th><th>stage</th><th>engine</th><th>updated</th></tr>
        </thead>
        <tbody>
          {q.data.map((r) => (
            <tr key={r.name}>
              <td><Link to={`/runs/${encodeURIComponent(r.name)}`}>{r.name}</Link></td>
              <td><StatusBadge status={r.status} /></td>
              <td>{r.last_stage ?? '—'}</td>
              <td>{r.engine ?? '—'}</td>
              <td className="hint">{relativeTime(r.updated)}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  )
}
