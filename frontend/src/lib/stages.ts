import type { RunDetail, RunEvent, StageStatus } from '../api/types'

export interface StageRow extends StageStatus {
  name: string
  /** timestamp of the event that finished the stage, if any */
  ended?: string
}

const FINISHING = new Set(['done', 'failed', 'skipped'])

/**
 * Order stages by the run's plan (extras appended in event order) and attach
 * each stage's end timestamp, which the folded status omits but the raw event
 * log still has.
 */
export function stageRows(detail: RunDetail, events: RunEvent[] = []): StageRow[] {
  const ended = new Map<string, string>()
  for (const e of events) {
    if (e.stage && e.ts && e.event && FINISHING.has(e.event)) ended.set(e.stage, e.ts)
  }

  const seen = new Set<string>()
  const order: string[] = []
  for (const name of [...(detail.planned ?? []), ...Object.keys(detail.stages)]) {
    if (name in detail.stages && !seen.has(name)) {
      seen.add(name)
      order.push(name)
    }
  }

  return order.map((name) => ({
    name,
    ...detail.stages[name],
    ended: ended.get(name),
  }))
}
