// PROTOTYPE — throwaway mock data for the shell variants. Delete with the prototype.

export type ModuleId = 'workflow' | 'geometry' | 'dataset' | 'training' | 'jobs' | 'config'

export interface ModuleDef {
  id: ModuleId
  label: string
  glyph: string
  blurb: string
}

export const MODULES: ModuleDef[] = [
  { id: 'workflow', label: 'Workflow', glyph: '⬡', blurb: 'Design the pipeline as nodes' },
  { id: 'geometry', label: 'Geometry', glyph: '◈', blurb: 'Generate & inspect structures' },
  { id: 'dataset', label: 'Dataset', glyph: '▦', blurb: 'Browse labeled frames' },
  { id: 'training', label: 'Training', glyph: '∿', blurb: 'Loss curves & model cards' },
  { id: 'jobs', label: 'Jobs', glyph: '▶', blurb: 'Runs & live stage status' },
  { id: 'config', label: 'Config', glyph: '⛭', blurb: 'TOML — the source of truth' },
]

export const moduleDef = (id: ModuleId) => MODULES.find((m) => m.id === id)!

export const SAMPLE_TOML = `[run]
name = "water-64"
outdir = "runs"

[geometry]
source = "smiles"
smiles = ["O"]
replicate = [4, 4, 4]

[sampling]
kind = "md"
temperature_K = 300
n_frames = 96

[labeling]
calculator = "vasp"

[training]
model = "mace"
epochs = 200

[validation.thresholds]
energy_rmse = 0.005
forces_rmse = 0.1
`

export const MOCK_RUNS = [
  { name: 'tio2-anatase', status: 'completed', last_stage: 'validate', engine: 'local', updated: '16 min ago' },
  { name: 'water-64', status: 'running', last_stage: 'label', engine: 'slurm', updated: '2 min ago' },
  { name: 'mgo-slab', status: 'failed', last_stage: 'train', engine: 'local', updated: 'yesterday' },
]

export const MOCK_FRAMES = [
  { id: 0, formula: 'H128O64', energy: -931.24, fmax: 0.41, source: 'md@300K' },
  { id: 1, formula: 'H128O64', energy: -930.87, fmax: 0.66, source: 'md@300K' },
  { id: 2, formula: 'H128O64', energy: -931.02, fmax: 0.52, source: 'md@300K' },
  { id: 3, formula: 'H128O64', energy: -929.75, fmax: 1.08, source: 'rattle' },
  { id: 4, formula: 'H128O64', energy: -930.44, fmax: 0.73, source: 'rattle' },
]

// pseudo loss curves (epoch, value) normalised to 0..1 for sparkline drawing
export const LOSS = Array.from({ length: 60 }, (_, i) => 0.9 * Math.exp(-i / 14) + 0.06 + 0.03 * Math.sin(i / 3))
export const VAL_LOSS = Array.from({ length: 60 }, (_, i) => 0.95 * Math.exp(-i / 17) + 0.09 + 0.04 * Math.sin(i / 2.2 + 1))
