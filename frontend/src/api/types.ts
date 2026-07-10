// Mirrors the shapes produced by src/traincraft/state.py (run_status) and
// src/traincraft/service/core.py. Keep in sync with the backend by hand until
// we generate these from the OpenAPI schema.

export type RunStatus = 'empty' | 'running' | 'failed' | 'completed' | 'partial'
export type StageState = 'running' | 'done' | 'cached' | 'failed'

export interface RunSummary {
  name: string
  status: RunStatus
  last_stage: string | null
  engine: string | null
  started: string | null
  updated: string | null
}

/** Live per-frame counts for a running label stage. */
export interface LabelProgress {
  n_done: number
  n_failed: number
}

export interface StageStatus {
  state: StageState
  started?: string
  progress?: LabelProgress
  [extra: string]: unknown
}

export interface RunDetail {
  name: string
  status: RunStatus
  engine: string | null
  planned: string[] | null
  stages: Record<string, StageStatus>
  started: string | null
  updated: string | null
}

export interface RunEvent {
  ts?: string
  stage?: string
  event?: string
  [extra: string]: unknown
}

export interface ThresholdCheck {
  metric: string
  value: number
  threshold: number
  passed: boolean
}

export interface QualityReport {
  n_frames: number
  n_compared: number
  n_failed: number
  properties: string[]
  metrics: Record<string, number | null>
  thresholds: Record<string, number>
  checks: ThresholdCheck[]
  /** null when the config declares no thresholds */
  passed: boolean | null
  [extra: string]: unknown
}
