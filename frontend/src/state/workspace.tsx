// Workspace state — the config TOML is the app's central state; widgets are
// views/editors of it. This provider owns the text, the selection (which
// widget/node the user is on), and the service round-trips: load (GET
// /config), save (PUT), widget edits (POST /config/patch, comment-preserving
// via tomlkit server-side; local text rewrite as an offline fallback).

/* eslint-disable react-refresh/only-export-components */

import { createContext, useCallback, useContext, useEffect, useMemo, useState } from 'react'
import type { ReactNode } from 'react'
import {
  ApiError,
  getConfig,
  patchConfig,
  putConfig,
  setConstraints as setConstraintsApi,
  validateConfig,
} from '../api/client'
import type { ConstraintSelection, ValidationResult } from '../api/types'
import { patchLocal } from '../lib/toml'

/** Shown when the service has no config to front (or is down) — real schema. */
const STARTER_TOML = `# TrainCraft starter config — the service is not fronting a file, so edits
# stay in this browser tab. Start it with: traincraft serve RUNS --config config.toml

[run]
name = "my-project"
seed = 1
outdir = "runs"

[geometry.builder]
type = "crystal"
name = "Cu"
crystalstructure = "fcc"
a = 3.6
cubic = true
supercell = [2, 2, 2]

[calculator]
type = "emt"

[sampling]
type = "md"
temperature = 300.0
steps = 500
interval = 10

[selection]
budget = 24

[labeling.calculator]
type = "emt"

[validation.calculator]
type = "emt"

[validation.thresholds]
forces_rmse = 0.05
`

export interface Selection {
  widget: string | null
  node: string | null
}

interface Workspace {
  toml: string
  /** server-side path of the config file, null when editing in-memory only */
  configPath: string | null
  /** true once the initial GET /config attempt settled (either way) */
  loaded: boolean
  /** unsaved local edits (always true in in-memory mode once touched) */
  dirty: boolean
  validation: ValidationResult | null
  selection: Selection
  linkOn: boolean
  /** true when config edits persist server-side (file-backed and in sync) */
  canEditConfig: boolean

  setToml: (text: string) => void
  validate: () => Promise<void>
  save: () => Promise<void>
  /** a widget edit: dotted keys → values, e.g. { "sampling.temperature": 400 } */
  patch: (updates: Record<string, unknown>) => Promise<void>
  /** freeze atoms server-side (geometry constraints transform); empty clears */
  setConstraints: (sel: ConstraintSelection) => Promise<void>
  select: (widget: string | null, node?: string | null) => void
  setLinkOn: (on: boolean) => void
}

const WorkspaceContext = createContext<Workspace | null>(null)

export function WorkspaceProvider({ children }: { children: ReactNode }) {
  const [toml, setTomlState] = useState(STARTER_TOML)
  const [configPath, setConfigPath] = useState<string | null>(null)
  const [loaded, setLoaded] = useState(false)
  const [dirty, setDirty] = useState(false)
  const [validation, setValidation] = useState<ValidationResult | null>(null)
  const [selection, setSelection] = useState<Selection>({ widget: 'workflow', node: null })
  const [linkOn, setLinkOn] = useState(true)

  useEffect(() => {
    let cancelled = false
    ;(async () => {
      try {
        const cfg = await getConfig()
        if (cancelled) return
        setTomlState(cfg.toml)
        setConfigPath(cfg.path)
      } catch (err) {
        // 404 = serve without --config; network error = service down.
        // Either way the starter text stands and edits stay in-memory.
        if (!cancelled && err instanceof ApiError && err.status >= 500) {
          console.warn('config load failed:', err.message)
        }
      } finally {
        if (!cancelled) setLoaded(true)
      }
    })()
    return () => {
      cancelled = true
    }
  }, [])

  // validate whenever the settled text changes, so the workflow nodes and the
  // status line always reflect the current config (cheap: text-only endpoint)
  useEffect(() => {
    if (!loaded) return
    let cancelled = false
    const t = setTimeout(async () => {
      try {
        const result = await validateConfig(toml)
        if (!cancelled) setValidation(result)
      } catch {
        if (!cancelled) setValidation(null) // service unreachable — nothing to show
      }
    }, 400)
    return () => {
      cancelled = true
      clearTimeout(t)
    }
  }, [toml, loaded])

  const setToml = useCallback((text: string) => {
    setTomlState(text)
    setDirty(true)
  }, [])

  const validate = useCallback(async () => {
    setValidation(await validateConfig(toml))
  }, [toml])

  const save = useCallback(async () => {
    if (configPath === null) return
    const result = await putConfig(toml)
    setValidation(result)
    if (result.saved) setDirty(false)
  }, [configPath, toml])

  const patch = useCallback(
    async (updates: Record<string, unknown>) => {
      if (configPath !== null && !dirty) {
        // clean file-backed state: let tomlkit rewrite the file in place
        const result = await patchConfig(updates)
        setValidation(result)
        if (result.toml !== undefined) setTomlState(result.toml)
        return
      }
      // in-memory mode, or unsaved local edits we must not clobber
      setToml(patchLocal(toml, updates))
    },
    [configPath, dirty, toml, setToml],
  )

  // Config edits live server-side (single source of truth). Only touch the file
  // when it is the source and holds no unsaved draft, so we never clobber edits.
  const setConstraints = useCallback(
    async (sel: ConstraintSelection) => {
      if (configPath === null || dirty) return
      const result = await setConstraintsApi(sel)
      setValidation(result)
      if (result.toml !== undefined) setTomlState(result.toml)
    },
    [configPath, dirty],
  )

  const select = useCallback((widget: string | null, node: string | null = null) => {
    setSelection({ widget, node })
  }, [])

  const value = useMemo<Workspace>(
    () => ({
      toml, configPath, loaded, dirty, validation, selection, linkOn,
      canEditConfig: configPath !== null && !dirty,
      setToml, validate, save, patch, setConstraints, select, setLinkOn,
    }),
    [toml, configPath, loaded, dirty, validation, selection, linkOn,
     setToml, validate, save, patch, setConstraints, select],
  )

  return <WorkspaceContext.Provider value={value}>{children}</WorkspaceContext.Provider>
}

export function useWorkspace(): Workspace {
  const ws = useContext(WorkspaceContext)
  if (!ws) throw new Error('useWorkspace outside <WorkspaceProvider>')
  return ws
}
