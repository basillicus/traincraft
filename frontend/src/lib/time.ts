const UNITS: [Intl.RelativeTimeFormatUnit, number][] = [
  ['day', 86_400],
  ['hour', 3_600],
  ['minute', 60],
  ['second', 1],
]

const rtf = new Intl.RelativeTimeFormat(undefined, { numeric: 'auto' })

/** "3 minutes ago" for recent timestamps, locale date beyond a week. */
export function relativeTime(iso: string | null | undefined): string {
  if (!iso) return '—'
  const then = Date.parse(iso)
  if (Number.isNaN(then)) return iso
  const secs = Math.round((then - Date.now()) / 1000)
  if (Math.abs(secs) >= 7 * 86_400) return new Date(then).toLocaleDateString()
  for (const [unit, size] of UNITS) {
    if (Math.abs(secs) >= size || unit === 'second') {
      return rtf.format(Math.trunc(secs / size), unit)
    }
  }
  return iso
}

/** Compact "1h 4m" / "3m 12s" / "45s" between two ISO stamps (end defaults to now). */
export function duration(
  startIso: string | null | undefined,
  endIso?: string | null,
): string | null {
  if (!startIso) return null
  const start = Date.parse(startIso)
  const end = endIso ? Date.parse(endIso) : Date.now()
  if (Number.isNaN(start) || Number.isNaN(end)) return null
  const secs = Math.max(0, Math.round((end - start) / 1000))
  const h = Math.floor(secs / 3600)
  const m = Math.floor((secs % 3600) / 60)
  const s = secs % 60
  if (h) return `${h}h ${m}m`
  if (m) return `${m}m ${s}s`
  return `${s}s`
}
