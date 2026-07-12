import type {
  ChemiscopeDataset,
  ConfigRead,
  ConfigWriteResult,
  ConstraintSelection,
  FrameStage,
  QualityReport,
  RunDetail,
  RunEvent,
  RunSummary,
  ValidationResult,
} from './types'

const BASE = '/api'

export class ApiError extends Error {
  readonly status: number

  constructor(status: number, detail: string) {
    super(detail)
    this.name = 'ApiError'
    this.status = status
  }
}

async function fetchJson<T>(path: string, init?: RequestInit): Promise<T> {
  const res = await fetch(`${BASE}${path}`, init)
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

/** Which data stages of a run have frames on disk (funnel order). */
export const getFrameStages = (name: string) =>
  fetchJson<FrameStage[]>(`/runs/${encodeURIComponent(name)}/frame-stages`)

/** One data stage's structures + properties as a chemiscope dataset. */
export const getFrames = (name: string, stage: FrameStage) =>
  fetchJson<ChemiscopeDataset>(
    `/runs/${encodeURIComponent(name)}/frames?stage=${encodeURIComponent(stage)}`,
  )

const json = (method: string, body: unknown): RequestInit => ({
  method,
  headers: { 'Content-Type': 'application/json' },
  body: JSON.stringify(body),
})

export const getConfig = () => fetchJson<ConfigRead>('/config')

export const putConfig = (toml: string) =>
  fetchJson<ConfigWriteResult>('/config', json('PUT', { toml }))

/** Dotted-key updates, e.g. { "sampling.temperature": 400 } — comment-preserving. */
export const patchConfig = (updates: Record<string, unknown>) =>
  fetchJson<ConfigWriteResult>('/config/patch', json('POST', { updates }))

export const validateConfig = (toml: string) =>
  fetchJson<ValidationResult>('/config/validate', json('POST', { toml }))

/** Freeze atoms (upsert the geometry constraints transform); empty body clears. */
export const setConstraints = (sel: ConstraintSelection) =>
  fetchJson<ConfigWriteResult>('/config/constraints', json('POST', sel))

/** Start the pipeline for a server-side config file; returns immediately. */
export const submitRun = (configPath: string, force = false) =>
  fetchJson<{ run: string; dir: string; engine: string }>(
    '/runs',
    json('POST', { config_path: configPath, force }),
  )
