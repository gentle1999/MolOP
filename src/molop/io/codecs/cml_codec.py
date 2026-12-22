from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import Any, Literal, cast
from xml.etree import ElementTree as ET

from openbabel import openbabel as ob
from rdkit import Chem

from molop.io.codec_exceptions import MissingExportData
from molop.io.codec_registry import Registry
from molop.io.codec_types import StructureLevel, WriterCodec
from molop.io.frame_selection import FrameSelector, normalize_frame_selector


def _normalize_frame_ids(value: object, frame: FrameSelector) -> list[int]:
    typed_value = cast(Any, value)
    return normalize_frame_selector(
        frame, len(typed_value.frames), parameter_name="frame", validate_range=True
    )


def _render_cml_frame(frame: object, *, engine: Literal["rdkit", "openbabel"] = "rdkit") -> str:
    typed_frame = cast(Any, frame)
    if engine == "rdkit":
        rdmol_factory = getattr(typed_frame, "qm_embedded_rdmol", None)
        rdmol = rdmol_factory() if callable(rdmol_factory) else getattr(typed_frame, "rdmol", None)
        if (
            rdmol is None
            or getattr(typed_frame, "topology_reconstruction_status", None) == "suspicious_fallback"
        ):
            raise MissingExportData(
                "CML building failed. No RDKit molecule recovered.",
                "graph",
                hint="Inspect topology_reconstruction_diagnostics or supply a structure with bonds.",
            )
        return Chem.MolToMrvBlock(rdmol)
    if engine == "openbabel":
        omol = getattr(typed_frame, "omol", None)
        if omol is None:
            raise MissingExportData(
                "CML building failed. No Openbabel molecule recovered.",
                "graph",
                hint="Inspect topology_reconstruction_diagnostics or supply a structure with bonds.",
            )
        try:
            cml_text = omol.write("cml")
        except ValueError:
            # Some Open Babel builds omit the XML plugins. Check the same
            # capability as Pybel so that errors from a working writer propagate.
            if ob.OBConversion().SetOutFormat("cml"):
                raise
            rdmol = getattr(typed_frame, "rdmol", None)
            serializer = getattr(Chem, "MolToCMLBlock", None)
            if (
                rdmol is None
                or not callable(serializer)
                or getattr(typed_frame, "topology_reconstruction_status", None)
                in {"failed", "suspicious_fallback"}
            ):
                raise
            warnings.warn(
                "Open Babel has no CML writer. Using RDKit MolToCMLBlock for CML output.",
                RuntimeWarning,
                stacklevel=3,
            )
            cml_text = serializer(rdmol)
        if not isinstance(cml_text, str) or not cml_text.strip():
            raise ValueError("CML building failed. No CML text recovered.")
        return cml_text
    raise ValueError(f"Unsupported engine: {engine}")


def _combine_cml_frames(blocks: list[str], engine: str) -> str:
    """Keep one XML document, with separate molecules in selection order."""
    if len(blocks) <= 1:
        return "".join(blocks)

    if engine == "rdkit":
        document = ET.fromstring(blocks[0])
        container = document.find("./{*}MDocument/{*}MChemicalStruct")
        if container is None:
            raise ValueError("Missing chemical structure in RDKit Marvin XML")
        container.clear()
    else:
        document = container = ET.Element("{http://www.xml-cml.org/schema}cml")

    for number, block in enumerate(blocks, 1):
        root = ET.fromstring(block)
        if engine == "rdkit":
            molecule = root.find("./{*}MDocument/{*}MChemicalStruct/{*}molecule")
        elif root.tag.rsplit("}", 1)[-1] == "cml":
            # MolToCMLBlock wraps its molecule in a CML document.
            children = root.findall("./{*}molecule")
            if len(children) != 1:
                raise ValueError(f"Expected one molecule in XML frame {number}")
            molecule = children[0]
        else:
            molecule = root
        if molecule is None or molecule.tag.rsplit("}", 1)[-1] != "molecule":
            raise ValueError(f"Missing molecule in XML frame {number}")
        molecule.set("molID" if engine == "rdkit" else "id", f"m{number}")
        # Each backend starts its atom and bond IDs over for each frame.
        for element in molecule.iter():
            if element is not molecule and "id" in element.attrib:
                element.set("id", f"m{number}_{element.attrib['id']}")
            for key, value in element.attrib.items():
                if key.startswith(("atomRef", "bondRef")):
                    element.set(key, " ".join(f"m{number}_{ref}" for ref in value.split()))
        container.append(molecule)

    # Keep the default namespace. RDKit does not recognize prefixed MRV tags.
    namespace = document.tag.partition("}")[0].lstrip("{")
    document.set("xmlns", namespace)
    for element in document.iter():
        element.tag = element.tag.removeprefix(f"{{{namespace}}}")
    return ET.tostring(document, encoding="utf-8", xml_declaration=True).decode()


@dataclass(frozen=True, slots=True)
class CMLWriter:
    format_id: str
    required_level: StructureLevel
    priority: int

    def write(
        self,
        value: object,
        *,
        frame: FrameSelector = -1,
        embed_in_one_file: bool = True,
        engine: Literal["rdkit", "openbabel"] = "rdkit",
        **kwargs: Any,
    ) -> object:
        if kwargs.get("file_path") is not None:
            kwargs.pop("file_path")
        if not hasattr(value, "frames"):
            raise TypeError("CML writer requires a BaseChemFile-compatible input.")
        typed_value = cast(Any, value)
        selected_frame_ids = _normalize_frame_ids(value, frame)
        rendered_frames = [
            _render_cml_frame(typed_value.frames[index], engine=engine)
            for index in selected_frame_ids
        ]
        if embed_in_one_file:
            return _combine_cml_frames(rendered_frames, engine)
        return rendered_frames


@dataclass(frozen=True, slots=True)
class CMLFrameWriter:
    format_id: str
    required_level: StructureLevel
    priority: int

    def write(
        self,
        value: object,
        *,
        engine: Literal["rdkit", "openbabel"] = "rdkit",
        **kwargs: Any,
    ) -> object:
        _ = kwargs.pop("file_path", None)
        kwargs.pop("frame", None)
        kwargs.pop("embed_in_one_file", None)
        return _render_cml_frame(value, engine=engine)


def register(registry: Registry) -> None:
    priority = 100

    @registry.writer_factory(
        format_id="cml",
        required_level=StructureLevel.GRAPH,
        domain="file",
        default_graph_policy="prefer",
        priority=priority,
    )
    def _factory() -> WriterCodec:
        return cast(
            WriterCodec,
            CMLWriter(
                format_id="cml",
                required_level=StructureLevel.GRAPH,
                priority=priority,
            ),
        )

    @registry.writer_factory(
        format_id="cml",
        required_level=StructureLevel.GRAPH,
        domain="frame",
        default_graph_policy="prefer",
        priority=priority,
    )
    def _frame_factory() -> WriterCodec:
        return cast(
            WriterCodec,
            CMLFrameWriter(
                format_id="cml",
                required_level=StructureLevel.GRAPH,
                priority=priority,
            ),
        )


__all__ = ["register"]
