// Light-touch TOML *text* helpers for display and linkage. The frontend never
// authoritatively parses config — the service does (tomlkit / pydantic); these
// only slice the text into sections for highlighting and pull a few values for
// widget labels.

export interface TomlBlock {
  /** root section name ("sampling" for [sampling.thermostat]), null for the preamble */
  section: string | null
  text: string
}

/** Split TOML text into display blocks, one per top-level `[section…]` header. */
export function splitBlocks(toml: string): TomlBlock[] {
  const blocks: TomlBlock[] = []
  for (const line of toml.split('\n')) {
    const header = line.match(/^\[+\s*([A-Za-z0-9_-]+)/)
    if (header || blocks.length === 0) {
      const section = header ? header[1] : null
      const last = blocks[blocks.length - 1]
      // sub-tables ([validation.thresholds]) stay inside their root's block
      if (header && last && last.section === section) {
        last.text += '\n' + line
      } else {
        blocks.push({ section, text: line })
      }
    } else {
      blocks[blocks.length - 1].text += '\n' + line
    }
  }
  return blocks
}

/** The raw text of `key = …` inside a root section, or null. Display only. */
export function getValue(toml: string, section: string, key: string): string | null {
  const block = splitBlocks(toml).find((b) => b.section === section)
  const m = block?.text.match(new RegExp(`^\\s*${key}\\s*=\\s*(.+?)\\s*$`, 'm'))
  return m ? m[1].replace(/^["']|["']$/g, '') : null
}

/**
 * Best-effort local fallback for widget edits when the service can't persist
 * (started without --config): rewrite `key = value` in place. The real path
 * is POST /config/patch, which goes through tomlkit server-side.
 */
export function patchLocal(toml: string, updates: Record<string, unknown>): string {
  let out = toml
  for (const [dotted, value] of Object.entries(updates)) {
    const parts = dotted.split('.')
    const [section, key] = [parts[0], parts[parts.length - 1]]
    const rendered = typeof value === 'string' ? `"${value}"` : String(value)
    const blocks = splitBlocks(out)
    const block = blocks.find((b) => b.section === section)
    if (!block) continue
    block.text = block.text.replace(
      new RegExp(`^(\\s*${key}\\s*=\\s*).*$`, 'm'),
      `$1${rendered}`,
    )
    out = blocks.map((b) => b.text).join('\n')
  }
  return out
}
