import type { QualityReport, RunDetail, RunEvent, RunSummary } from './types'

const BASE = '/api'

export class ApiError extends Error {
  readonly status: number

  constructor(status: number, detail: string) {
    super(detail)
    this.name = 'ApiError'
    this.status = status
  }
}

async function fetchJson<T>(path: string): Promise<T> {
  const res = await fetch(`${BASE}${path}`)
  if (!res.ok) {
    let detail = `${res.status} ${res.statusText}`
    try {
      const body = await res.json()
      if (typeof body?.detail === 'string') detail = body.detail
    } catch {
      // non-JSON error body; keep the status line
    }
    throw new ApiError(res.status, detail)
  }
  return res.json() as Promise<T>
}

export const listRuns = () => fetchJson<RunSummary[]>('/runs')

export const getRun = (name: string) =>
  fetchJson<RunDetail>(`/runs/${encodeURIComponent(name)}`)

export const getEvents = (name: string) =>
  fetchJson<RunEvent[]>(`/runs/${encodeURIComponent(name)}/events`)

export const getReport = (name: string) =>
  fetchJson<QualityReport>(`/runs/${encodeURIComponent(name)}/report`)
