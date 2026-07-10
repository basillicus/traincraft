"""Source: build a molecule from a SMILES string via RDKit ETKDG.

``n_conformers > 1`` returns every embedded conformer as its own seed
structure (they all share the fragment SMILES, so MC conformer moves work
on each).
"""

from __future__ import annotations

import numpy as np

from ...core import Provenance, Structure, register, set_fragments


@register("source", "smiles")
def source_smiles(cfg) -> Structure | list[Structure]:
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
    except ImportError as e:
        raise ImportError(
            "SMILES source needs RDKit. "
            "Install it with: pixi install -e science  (or: uv pip install rdkit)"
        ) from e

    from ..builders._adsorbate import _reject_smiles_whitespace

    _reject_smiles_whitespace(cfg.smiles)
    mol = Chem.MolFromSmiles(cfg.smiles)
    if mol is None:
        raise ValueError(f"RDKit could not parse SMILES: {cfg.smiles!r}")
    mol = Chem.AddHs(mol)

    seed = cfg.seed if cfg.seed is not None else 0xF00D
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.numThreads = 1

    ids = AllChem.EmbedMultipleConfs(mol, numConfs=cfg.n_conformers, params=params)
    if len(ids) == 0:
        raise RuntimeError(
            f"ETKDG conformer embedding failed for SMILES {cfg.smiles!r}. "
            "Try a simpler molecule or check the SMILES string."
        )

    if cfg.optimize:
        AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=1)

    from ase import Atoms

    symbols = [atom.GetSymbol() for atom in mol.GetAtoms()]
    canonical = Chem.MolToSmiles(Chem.MolFromSmiles(cfg.smiles))

    structures: list[Structure] = []
    for k, conf_id in enumerate(ids):
        positions = np.array(mol.GetConformer(conf_id).GetPositions())
        atoms = Atoms(symbols=symbols, positions=positions)
        atoms.center(vacuum=cfg.vacuum / 2)

        # All atoms form a single mobile fragment (id 0).
        set_fragments(atoms, np.zeros(len(atoms), dtype=int))

        extra = {
            "smiles": canonical,
            "n_conformers": cfg.n_conformers,
            # Record the *original* SMILES (not the canonical one) so a conformer
            # rebuild reproduces the exact atom order of `atoms` — the MC
            # conformer move copies coordinates index-for-index, so a reordered
            # rebuild would put each element's coords on the wrong atom. See
            # sampling.monte_carlo._move_conformer.
            "fragment_smiles": {"0": cfg.smiles},
        }
        if len(ids) > 1:
            extra["conformer"] = k
        structures.append(
            Structure.from_ase(
                atoms,
                provenance=Provenance(
                    origin="generated",
                    source=f"source:smiles:{cfg.smiles}",
                    extra=extra,
                ),
            )
        )

    return structures if len(structures) > 1 else structures[0]
