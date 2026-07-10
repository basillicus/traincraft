import type { RunStatus, StageState } from '../api/types'

/** Colored pill for both run statuses and stage states (the names never clash). */
export function StatusBadge({ status }: { status: RunStatus | StageState | string }) {
  return <span className={`badge badge-${status}`}>{status}</span>
}
