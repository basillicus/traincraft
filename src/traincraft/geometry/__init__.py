"""Geometry subsystem: Source x Builder x Transform.

A geometry workflow is a declared ``source|builder`` followed by ordered
``transforms``. Plugins self-register on import below.

A source or builder may yield one structure or many — SMILES conformers,
multi-frame files, generative models. :func:`build_geometries` is the pipeline
entry point and always returns a list; every downstream stage treats its
elements as independent seed structures. ``replicate = N`` on the geometry
config builds the whole thing N times, deriving a distinct seed per replica
for stochastic plugins (independent packings, alloy arrangements, ...).
"""

from __future__ import annotations

from ..core import Structure, get
from . import builders, sources, transforms  # noqa: F401  (register plugins)


def build_source(cfg) -> Structure | list[Structure]:
    return get("source", cfg.type)(cfg)


def build_builder(cfg) -> Structure | list[Structure]:
    return get("builder", cfg.type)(cfg)


def apply_transform(structure: Structure, cfg) -> Structure:
    return get("transform", cfg.type)(structure, cfg)


def _reseeded(model, offset: int):
    """Copy of a source/builder config with a replica-derived seed.

    Models without a ``seed`` field pass through unchanged (their replicas can
    still differ through stochastic transforms such as ``perturb``).
    """
    if "seed" not in type(model).model_fields:
        return model
    base = model.seed if model.seed is not None else 0
    return model.model_copy(update={"seed": base + offset})


def _build_once(geom_cfg, replica: int | None) -> list[Structure]:
    cfg = geom_cfg.builder if geom_cfg.builder is not None else geom_cfg.source
    if replica is not None:
        cfg = _reseeded(cfg, replica)
    kind = "builder" if geom_cfg.builder is not None else "source"
    built = get(kind, cfg.type)(cfg)
    structures = built if isinstance(built, list) else [built]
    out: list[Structure] = []
    for s in structures:
        for transform_cfg in geom_cfg.transforms:
            s = apply_transform(s, transform_cfg)
        if replica is not None:
            s.provenance.extra["replica"] = replica
        out.append(s)
    return out


def build_geometries(geom_cfg) -> list[Structure]:
    """Resolve a :class:`GeometryConfig` into its list of seed structures."""
    if geom_cfg.replicate == 1:
        return _build_once(geom_cfg, None)
    structures: list[Structure] = []
    for i in range(geom_cfg.replicate):
        structures.extend(_build_once(geom_cfg, i))
    return structures


def build_geometry(geom_cfg) -> Structure:
    """Resolve a config declaring exactly **one** structure (raise otherwise).

    Convenience for callers that need a single seed; the pipeline itself uses
    :func:`build_geometries` so nothing is silently dropped.
    """
    structures = build_geometries(geom_cfg)
    if len(structures) != 1:
        raise ValueError(
            f"geometry expands to {len(structures)} structures "
            "(replicate/conformers/multi-frame source); use build_geometries()"
        )
    return structures[0]


__all__ = [
    "apply_transform",
    "build_builder",
    "build_geometries",
    "build_geometry",
    "build_source",
]
