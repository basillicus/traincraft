// PROTOTYPE — floating variant switcher. Dev-only; never ships.

import { useEffect } from 'react'
import { useSearchParams } from 'react-router-dom'

export function PrototypeSwitcher({
  variants,
  names,
}: {
  variants: string[]
  names: Record<string, string>
}) {
  const [params, setParams] = useSearchParams()
  const current = params.get('variant') ?? variants[0]
  const empty = params.get('empty') === '1'
  const idx = Math.max(0, variants.indexOf(current))

  const go = (delta: number) => {
    const next = variants[(idx + delta + variants.length) % variants.length]
    setParams((p) => {
      p.set('variant', next)
      return p
    }, { replace: true })
  }
  const toggleEmpty = () =>
    setParams((p) => {
      if (empty) p.delete('empty')
      else p.set('empty', '1')
      return p
    }, { replace: true })

  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      const t = e.target as HTMLElement
      if (t.tagName === 'INPUT' || t.tagName === 'TEXTAREA' || t.isContentEditable) return
      if (e.key === 'ArrowLeft') go(-1)
      if (e.key === 'ArrowRight') go(1)
    }
    window.addEventListener('keydown', onKey)
    return () => window.removeEventListener('keydown', onKey)
  })

  if (!import.meta.env.DEV) return null

  return (
    <div className="pt-switcher">
      <button onClick={() => go(-1)}>←</button>
      <span>
        {current} — {names[current]}
      </span>
      <button onClick={() => go(1)}>→</button>
      <button className={empty ? 'active' : ''} onClick={toggleEmpty} title="simulate a brand-new, empty workspace">
        empty state
      </button>
    </div>
  )
}
