import { useQuery } from '@tanstack/react-query'
import { Link } from 'react-router-dom'
import { listRuns } from '../api/client'
import { StatusBadge } from '../components/StatusBadge'
import { relativeTime } from '../lib/time'

export default function RunsPage() {
  const { data: runs, error, isPending } = useQuery({
    queryKey: ['runs'],
    queryFn: listRuns,
    refetchInterval: 5000,
  })

  if (isPending) return <p className="hint">Loading runs…</p>
  if (error) {
    return (
      <div className="error-box">
        <p>Could not reach the TrainCraft service: {error.message}</p>
        <p className="hint">
          Is it running? Start it with <code>traincraft serve [OUTDIR]</code>.
        </p>
      </div>
    )
  }
  if (runs.length === 0) {
    return <p className="hint">No runs yet in this runs directory.</p>
  }

  return (
    <>
      <h1>Runs</h1>
      <table className="data-table">
        <thead>
          <tr>
            <th>name</th>
            <th>status</th>
            <th>last stage</th>
            <th>engine</th>
            <th>started</th>
            <th>updated</th>
          </tr>
        </thead>
        <tbody>
          {runs.map((run) => (
            <tr key={run.name}>
              <td>
                <Link to={`/runs/${encodeURIComponent(run.name)}`}>{run.name}</Link>
              </td>
              <td>
                <StatusBadge status={run.status} />
              </td>
              <td>{run.last_stage ?? '—'}</td>
              <td>{run.engine ?? '—'}</td>
              <td title={run.started ?? undefined}>{relativeTime(run.started)}</td>
              <td title={run.updated ?? undefined}>{relativeTime(run.updated)}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </>
  )
}
