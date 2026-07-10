import { useQuery } from '@tanstack/react-query'
import { useParams } from 'react-router-dom'
import { ApiError, getEvents, getReport, getRun } from '../api/client'
import type { QualityReport, RunEvent } from '../api/types'
import { StatusBadge } from '../components/StatusBadge'
import { stageRows } from '../lib/stages'
import { duration, relativeTime } from '../lib/time'

export default function RunDetailPage() {
  const { name = '' } = useParams()

  const detailQ = useQuery({
    queryKey: ['run', name],
    queryFn: () => getRun(name),
    refetchInterval: (q) => (q.state.data?.status === 'running' ? 3000 : false),
  })
  const eventsQ = useQuery({
    queryKey: ['events', name],
    queryFn: () => getEvents(name),
    refetchInterval: detailQ.data?.status === 'running' ? 3000 : false,
  })
  const reportQ = useQuery({
    queryKey: ['report', name],
    queryFn: () => getReport(name),
    retry: false, // 404 just means "no validate stage yet"
  })

  if (detailQ.isPending) return <p className="hint">Loading run…</p>
  if (detailQ.error) return <div className="error-box">{detailQ.error.message}</div>
  const detail = detailQ.data

  const noReport = reportQ.error instanceof ApiError && reportQ.error.status === 404

  return (
    <>
      <header className="run-header">
        <h1>{detail.name}</h1>
        <StatusBadge status={detail.status} />
        {detail.engine && <span className="meta">engine: {detail.engine}</span>}
        <span className="meta" title={detail.started ?? undefined}>
          started {relativeTime(detail.started)}
        </span>
        <span className="meta" title={detail.updated ?? undefined}>
          updated {relativeTime(detail.updated)}
        </span>
      </header>

      <section>
        <h2>Stages</h2>
        <div className="stage-list">
          {stageRows(detail, eventsQ.data).map((stage) => (
            <div key={stage.name} className="stage-card">
              <div className="stage-title">
                <strong>{stage.name}</strong>
                <StatusBadge status={stage.state} />
              </div>
              <div className="stage-meta">
                {stage.started && (
                  <span>
                    {stage.state === 'running' ? 'running for ' : ''}
                    {duration(stage.started, stage.ended) ?? relativeTime(stage.started)}
                  </span>
                )}
                {stage.progress && (
                  <span>
                    {stage.progress.n_done} labeled
                    {stage.progress.n_failed > 0 && `, ${stage.progress.n_failed} failed`}
                  </span>
                )}
                {typeof stage.error === 'string' && (
                  <span className="stage-error">{stage.error}</span>
                )}
              </div>
            </div>
          ))}
          {Object.keys(detail.stages).length === 0 && (
            <p className="hint">No stage events yet.</p>
          )}
        </div>
      </section>

      <section>
        <h2>Quality report</h2>
        {noReport && <p className="hint">No quality report (no validate stage yet).</p>}
        {reportQ.error && !noReport && (
          <div className="error-box">{reportQ.error.message}</div>
        )}
        {reportQ.data && <ReportView report={reportQ.data} />}
      </section>

      <section>
        <h2>Events</h2>
        {eventsQ.data ? <EventLog events={eventsQ.data} /> : <p className="hint">Loading…</p>}
      </section>
    </>
  )
}

function ReportView({ report }: { report: QualityReport }) {
  return (
    <>
      <p>
        {report.passed !== null && (
          <StatusBadge status={report.passed ? 'passed' : 'failed'} />
        )}{' '}
        <span className="meta">
          {report.n_compared}/{report.n_frames} frames compared
          {report.n_failed > 0 && `, ${report.n_failed} failed`}
        </span>
      </p>
      {report.checks.length > 0 && (
        <table className="data-table">
          <thead>
            <tr>
              <th>metric</th>
              <th>value</th>
              <th>threshold</th>
              <th>passed</th>
            </tr>
          </thead>
          <tbody>
            {report.checks.map((c) => (
              <tr key={c.metric}>
                <td>{c.metric}</td>
                <td className="num">{formatNumber(c.value)}</td>
                <td className="num">{formatNumber(c.threshold)}</td>
                <td>
                  <StatusBadge status={c.passed ? 'passed' : 'failed'} />
                </td>
              </tr>
            ))}
          </tbody>
        </table>
      )}
      <details>
        <summary>All metrics ({Object.keys(report.metrics).length})</summary>
        <table className="data-table">
          <tbody>
            {Object.entries(report.metrics).map(([key, value]) => (
              <tr key={key}>
                <td>{key}</td>
                <td className="num">
                  {typeof value === 'number' ? formatNumber(value) : String(value)}
                </td>
              </tr>
            ))}
          </tbody>
        </table>
      </details>
    </>
  )
}

function EventLog({ events }: { events: RunEvent[] }) {
  if (events.length === 0) return <p className="hint">No events.</p>
  return (
    <table className="data-table">
      <thead>
        <tr>
          <th>time</th>
          <th>stage</th>
          <th>event</th>
          <th>details</th>
        </tr>
      </thead>
      <tbody>
        {events.map((e, i) => {
          const { ts, stage, event, ...rest } = e
          return (
            <tr key={i}>
              <td className="num" title={ts}>
                {relativeTime(ts)}
              </td>
              <td>{stage}</td>
              <td>{event}</td>
              <td className="event-data">
                {Object.keys(rest).length > 0 ? JSON.stringify(rest) : ''}
              </td>
            </tr>
          )
        })}
      </tbody>
    </table>
  )
}

function formatNumber(x: number): string {
  if (Number.isInteger(x)) return String(x)
  return x.toPrecision(4)
}
