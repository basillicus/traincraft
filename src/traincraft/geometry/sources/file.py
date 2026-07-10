"""Source: read structure(s) from any ASE-readable file.

``index`` selects which image(s) of a multi-frame file to use: an int picks one
(-1, the last, by default), a slice string like ``":"`` yields every frame as
its own seed structure — how a trajectory or an externally generated set (e.g.
diffusion-model output) enters the pipeline.
"""

from __future__ import annotations

from ase.io import read

from ...core import Provenance, Structure, register


@register("source", "file")
def source_file(cfg) -> Structure | list[Structure]:
    images = read(cfg.path, index=cfg.index)
    if not isinstance(images, list):
        images = [images]
    structures = [
        Structure.from_ase(
            atoms,
            provenance=Provenance(
                origin="generated",
                source=f"source:file:{cfg.path}",
                extra={"frame": i} if len(images) > 1 else {},
            ),
        )
        for i, atoms in enumerate(images)
    ]
    return structures if len(structures) > 1 else structures[0]
