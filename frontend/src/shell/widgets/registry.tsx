// The widget catalog: what can live on the board, how it's labeled, and which
// config section it reflects (drives TOML highlighting via link-selection).
// Widgets evolve independently — the shell only knows this contract.

import type { ComponentType } from 'react'
import { WorkflowWidget } from './WorkflowWidget'
import { GeometryWidget } from './GeometryWidget'
import { DatasetWidget } from './DatasetWidget'
import { TrainingWidget } from './TrainingWidget'
import { JobsWidget } from './JobsWidget'

export type WidgetId = 'workflow' | 'geometry' | 'dataset' | 'training' | 'jobs'

export interface WidgetDef {
  id: WidgetId
  label: string
  glyph: string
  blurb: string
  /** root config section this widget reflects; null = the whole file */
  section: string | null
  component: ComponentType
}

export const WIDGETS: readonly WidgetDef[] = [
  {
    id: 'workflow',
    label: 'Workflow',
    glyph: '⬡',
    blurb: 'the pipeline as nodes — select one to edit its config section',
    section: null,
    component: WorkflowWidget,
  },
  {
    id: 'geometry',
    label: 'Geometry',
    glyph: '◈',
    blurb: 'structures at each pipeline stage (chemiscope viewer lands here)',
    section: 'geometry',
    component: GeometryWidget,
  },
  {
    id: 'dataset',
    label: 'Dataset',
    glyph: '▦',
    blurb: 'labeled frames — property map ↔ structures (chemiscope)',
    section: 'labeling',
    component: DatasetWidget,
  },
  {
    id: 'training',
    label: 'Training',
    glyph: '∿',
    blurb: 'loss curves and error metrics',
    section: 'training',
    component: TrainingWidget,
  },
  {
    id: 'jobs',
    label: 'Jobs',
    glyph: '▶',
    blurb: 'runs and live stage status',
    section: 'run',
    component: JobsWidget,
  },
]

export const widgetDef = (id: string): WidgetDef | undefined =>
  WIDGETS.find((w) => w.id === id)

/** pipeline stage (workflow node) → root config section */
export const NODE_SECTION: Record<string, string> = {
  geometry: 'geometry',
  sample: 'sampling',
  select: 'selection',
  label: 'labeling',
  train: 'training',
  validate: 'validation',
}
