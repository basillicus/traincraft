// PROTOTYPE — three variants of the TrainCraft workbench shell, switchable via
// ?variant=A|B|C on /prototype/shell; &empty=1 simulates a brand-new workspace.
// Question: what shape should the modular workbench be? Delete when answered.

import { useSearchParams } from 'react-router-dom'
import { PrototypeSwitcher } from '../PrototypeSwitcher'
import { VariantA, NAME_A } from './VariantA'
import { VariantB, NAME_B } from './VariantB'
import { VariantC, NAME_C } from './VariantC'
import './prototype.css'

const NAMES: Record<string, string> = { A: NAME_A, B: NAME_B, C: NAME_C }

export default function ShellPrototypePage() {
  const [params] = useSearchParams()
  const variant = params.get('variant') ?? 'A'
  const empty = params.get('empty') === '1'

  return (
    <>
      {variant === 'A' && <VariantA empty={empty} />}
      {variant === 'B' && <VariantB empty={empty} />}
      {variant === 'C' && <VariantC empty={empty} />}
      <PrototypeSwitcher variants={['A', 'B', 'C']} names={NAMES} />
    </>
  )
}
