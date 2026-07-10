from __future__ import annotations

import pytest
from ase.build import bulk
from ase.io import write

from traincraft.config.models import (
    AlloyComponent,
    CrystalBuilder,
    FileSource,
    GeometryConfig,
    MoleculeBuilder,
    NanotubeBuilder,
    VacuumTransform,
)
from traincraft.geometry import build_geometries, build_geometry


def test_nanotube_builder():
    s = build_geometry(GeometryConfig(builder=NanotubeBuilder(n=5, m=0, length=1)))
    assert len(s.atoms) > 0
    assert s.provenance.source.startswith("builder:nanotube")


def test_molecule_builder_with_transform():
    g = GeometryConfig(
        builder=MoleculeBuilder(name="H2O"),
        transforms=[VacuumTransform(amount=8.0)],
    )
    s = build_geometry(g)
    assert len(s.atoms) == 3
    assert "vacuum" in s.provenance.transforms


def test_build_geometries_single_config_gives_one():
    structures = build_geometries(GeometryConfig(builder=MoleculeBuilder(name="H2O")))
    assert len(structures) == 1


def _alloy(replicate):
    return GeometryConfig(
        builder=CrystalBuilder(
            name="Cu", crystalstructure="fcc", a=3.6, cubic=True, supercell=(2, 2, 2),
            composition=[AlloyComponent(element="Ni", ratio=0.5)], seed=7,
        ),
        replicate=replicate,
    )


def test_replicate_builds_independent_structures():
    structures = build_geometries(_alloy(3))
    assert len(structures) == 3
    assert [s.provenance.extra["replica"] for s in structures] == [0, 1, 2]
    # derived per-replica seeds -> different alloy arrangements...
    assert len({tuple(s.atoms.get_chemical_symbols()) for s in structures}) > 1
    # ...but the same composition
    assert len({tuple(sorted(s.atoms.get_chemical_symbols())) for s in structures}) == 1


def test_replicate_is_deterministic():
    first = [s.hash for s in build_geometries(_alloy(3))]
    second = [s.hash for s in build_geometries(_alloy(3))]
    assert first == second


def test_build_geometry_rejects_multi_structure_config():
    with pytest.raises(ValueError, match="expands to 2"):
        build_geometry(_alloy(2))


def test_replicate_must_be_positive():
    with pytest.raises(ValueError, match="replicate"):
        GeometryConfig(builder=MoleculeBuilder(name="H2O"), replicate=0)


def test_file_source_reads_all_frames(tmp_path):
    path = tmp_path / "seeds.extxyz"
    write(str(path), [bulk("Cu", "fcc", a=3.6 + 0.05 * i) for i in range(3)])

    structures = build_geometries(
        GeometryConfig(source=FileSource(path=str(path), index=":"))
    )
    assert len(structures) == 3
    assert [s.provenance.extra["frame"] for s in structures] == [0, 1, 2]

    # default index keeps the old behavior: one structure, the last frame
    last = build_geometry(GeometryConfig(source=FileSource(path=str(path))))
    assert last.hash == structures[-1].hash
