"""Read stored graph fields for export invalidation without perceiving chemistry."""

from __future__ import annotations

import sys
from collections.abc import Iterator
from typing import Any


def graph_records(value: object, *, strict: bool) -> Iterator[tuple[Any, ...] | str] | None:
    """Only inspect graphs already supplied by the caller.

    Neither backend exposes a mutation counter. Sizes are cheap to check by
    default. In strict mode read individual records without a graph copy,
    a serializer, a conformer matrix or a request for calculated properties.
    """
    rd = sys.modules.get("rdkit.Chem.rdchem")
    if rd is not None and isinstance(value, rd.Mol):
        return _rdkit(value, rd, strict)
    ob = sys.modules.get("openbabel.openbabel")
    if ob is not None and isinstance(value, ob.OBMol):
        return _openbabel(value, ob, strict)
    return None


def _properties(record: Any) -> Iterator[str]:
    # Private fields include the title, atom maps and stereo annotations.
    # Computed properties include transient caches that an ordinary read can fill.
    for name in record.GetPropNames(True, False):
        yield name
        yield record.GetProp(name)


def _rdkit(graph: Any, rd: Any, strict: bool) -> Iterator[tuple[Any, ...] | str]:
    yield graph.GetNumAtoms(), graph.GetNumBonds(), graph.GetNumConformers()
    if not strict:
        return
    yield from _properties(graph)
    for atom in graph.GetAtoms():
        yield (
            atom.GetAtomicNum(),
            atom.GetIsotope(),
            atom.GetFormalCharge(),
            atom.GetNumRadicalElectrons(),
            atom.GetNumExplicitHs(),
            atom.GetNoImplicit(),
            atom.GetIsAromatic(),
            int(atom.GetChiralTag()),
            int(atom.GetHybridization()),
        )
        yield from _properties(atom)
    for bond in graph.GetBonds():
        yield (
            bond.GetBeginAtomIdx(),
            bond.GetEndAtomIdx(),
            int(bond.GetBondType()),
            bond.GetIsAromatic(),
            bond.GetIsConjugated(),
            int(bond.GetBondDir()),
            int(bond.GetStereo()),
            tuple(bond.GetStereoAtoms()),
        )
        yield from _properties(bond)
    for conformer in graph.GetConformers():
        yield conformer.GetId(), conformer.Is3D()
        for index in range(conformer.GetNumAtoms()):
            yield tuple(conformer.GetAtomPosition(index))
    # Enhanced stereochemistry and data SGroups can change the serialized
    # record without touching any atom, bond, conformer or molecular property.
    for group in graph.GetStereoGroups():
        yield ("stereo", int(group.GetGroupType()))
        yield from (("atom", atom.GetIdx()) for atom in group.GetAtoms())
        # Older RDKit versions support only atom membership.
        if hasattr(group, "GetBonds"):
            yield from (("bond", bond.GetIdx()) for bond in group.GetBonds())
    for group in rd.GetMolSubstanceGroups(graph):
        yield ("substance",)
        yield from _properties(group)
        yield from (("atom", index) for index in group.GetAtoms())
        yield from (("parent", index) for index in group.GetParentAtoms())
        yield from (("bond", index) for index in group.GetBonds())
        for point in group.GetAttachPoints():
            yield ("attach", point.aIdx, point.lvIdx, point.id)
        for state in group.GetCStates():
            yield ("state", state.bondIdx, tuple(state.vector))
        for bracket in group.GetBrackets():
            yield ("bracket", tuple(tuple(point) for point in bracket))


def _openbabel(graph: Any, ob: Any, strict: bool) -> Iterator[tuple[Any, ...] | str]:
    yield graph.NumAtoms(), graph.NumBonds(), graph.NumConformers()
    if not strict:
        return
    from molgr.utils.converter import METAL_UNPAIRED_ELECTRONS_PROP

    from molop.structure.FormatConverter import _UNPAIRED
    from molop.structure.topology import COUPLED_SPIN_FIELD

    yield graph.GetTitle()
    yield (graph.GetDimension(),)
    # Open Babel can store explicit molecular totals independently of its
    # atomic fields. Reading an unset total would calculate and cache it.
    yield (
        graph.GetTotalCharge() if graph.HasFlag(ob.OB_TCHARGE_MOL) else None,
        graph.GetTotalSpinMultiplicity() if graph.HasFlag(ob.OB_TSPIN_MOL) else None,
    )
    # Graph conversion reads these spin annotations, not the whole data store.
    for key in (COUPLED_SPIN_FIELD, f"atom.iprop.{METAL_UNPAIRED_ELECTRONS_PROP}"):
        if graph.HasData(key):
            yield key
            yield graph.GetData(key).GetValue()
    # False disables perception. These configurations are separate from
    # the ordinary atom and bond flags, even on a graph with no coordinates.
    facade = ob.OBStereoFacade(graph, False)
    tetrahedral = facade.NumTetrahedralStereo()
    square = facade.NumSquarePlanarStereo()
    cis_trans = facade.NumCisTransStereo()
    yield tetrahedral, square, cis_trans
    # GetPartialCharge, GetHyb and IsAromatic can trigger perception. The
    # writers consume the current coordinates, so never switch conformers.
    for atom in ob.OBMolAtomIter(graph):
        yield (
            atom.GetAtomicNum(),
            atom.GetIsotope(),
            atom.GetFormalCharge(),
            atom.GetSpinMultiplicity(),
            atom.GetImplicitHCount(),
            atom.GetX(),
            atom.GetY(),
            atom.GetZ(),
        )
        if atom.HasData(_UNPAIRED):
            yield _UNPAIRED
            yield atom.GetData(_UNPAIRED).GetValue()
        if tetrahedral and facade.HasTetrahedralStereo(atom.GetId()):
            stereo = facade.GetTetrahedralStereo(atom.GetId())
            config = stereo.GetConfig()
            yield (
                "tetrahedral",
                config.center,
                config.from_or_towards,
                tuple(config.refs),
                config.winding,
                config.view,
                config.specified,
                stereo.IsSpecified(),
            )
        if square and facade.HasSquarePlanarStereo(atom.GetId()):
            config = facade.GetSquarePlanarStereo(atom.GetId()).GetConfig()
            yield ("square", config.center, tuple(config.refs), config.shape, config.specified)
    for bond in ob.OBMolBondIter(graph):
        yield (
            bond.GetBeginAtomIdx(),
            bond.GetEndAtomIdx(),
            bond.GetBondOrder(),
            bond.GetFlags(),
        )
        if cis_trans and facade.HasCisTransStereo(bond.GetId()):
            stereo = facade.GetCisTransStereo(bond.GetId())
            config = stereo.GetConfig()
            yield (
                "cis_trans",
                config.begin,
                config.end,
                tuple(config.refs),
                config.shape,
                config.specified,
                stereo.IsSpecified(),
            )
