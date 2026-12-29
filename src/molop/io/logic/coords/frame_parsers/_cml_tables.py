"""Read row and column CML tables without losing the document's atom order."""

from __future__ import annotations

from xml.etree import ElementTree as ET

from molop.io.base_models.data_classes.periodic_cell import PeriodicCell
from molop.io.codec_exceptions import ParseError
from molop.io.logic.coords._cml import _check_cml_coordinates


_ATOM_COLUMNS = {
    "atomID",
    "atomId",
    "elementType",
    "formalCharge",
    "hydrogenCount",
    "isotope",
    "isotopeNumber",
    "spinMultiplicity",
    "x2",
    "y2",
    "x3",
    "y3",
    "z3",
    "xFract",
    "yFract",
    "zFract",
    "mrvMap",
}
_BOND_COLUMNS = {"atomRef1", "atomRef2", "order"}


def crystal_cell(record: ET.Element) -> PeriodicCell:
    """Decode the six inline crystal scalars for fractional atom positions."""
    keys = ("a", "b", "c", "alpha", "beta", "gamma")
    crystals = record.findall("crystal")
    scalars = crystals[0].findall("scalar") if len(crystals) == 1 else []
    if len(scalars) != len(keys):
        raise ParseError("Fractional CML coordinates require six parameters in one crystal")
    titles = [row.get("title", "").lower() for row in scalars]
    if any(titles):
        if set(titles) != set(keys):
            raise ParseError("Invalid CML crystal parameter names")
        named = dict(zip(titles, scalars, strict=True))
        scalars = [named[name] for name in keys]
    values = []
    for key, row in zip(keys, scalars, strict=True):
        expected = "angstrom" if key in ("a", "b", "c") else "degree"
        unit = row.get("units", expected).rsplit(":", 1)[-1].lower()
        if unit not in {expected, expected + "s"}:
            raise ParseError(f"Unsupported CML crystal unit for {key}: {unit!r}")
        value = (row.text or "").strip()
        try:
            if not value.isascii() or "_" in value:
                raise ValueError
            values.append(float(value))
        except ValueError as exc:
            raise ParseError(f"Invalid CML crystal parameter {key}={value!r}") from exc
    try:
        return PeriodicCell.from_parameters(lengths=values[:3], angles=values[3:], pbc=None)
    except ValueError as exc:
        raise ParseError(f"Invalid CML crystal: {exc}") from exc


def _legacy_fields(node: ET.Element, *, array: bool) -> dict[str, str]:
    """CML 1 uses typed children with a builtin name, including two atomRefs."""
    result: dict[str, str] = {}
    for child in node:
        key = child.get("builtin")
        if not key or child.tag.endswith("Array") != array:
            continue
        if key == "atomRef":
            key = "atomRef2" if "atomRef1" in result else "atomRef1"
        if key in result:
            raise ParseError(f"Duplicate CML field {key}")
        result[key] = (child.text or "").strip()
    return result


def entries(record: ET.Element, kind: str) -> list[ET.Element]:
    """Support both individual XML elements and CML's column-array form."""
    entries = record.findall(kind)
    names = _ATOM_COLUMNS if kind == "atom" else _BOND_COLUMNS
    for container in record.findall(kind + "Array"):
        children = container.findall(kind)
        attributes = {**_legacy_fields(container, array=True), **container.attrib}
        columns = {key: value.split() for key, value in attributes.items() if key in names}
        if not columns:
            entries.extend(children)
            continue
        if children or len({len(values) for values in columns.values()}) != 1:
            raise ParseError(f"Inconsistent CML {kind}Array columns")
        for values in zip(*columns.values(), strict=True):
            fields = dict(zip(columns, values, strict=True))
            entries.append(ET.Element(kind, fields))
    for row in entries:
        if len(row):
            for key, value in _legacy_fields(row, array=False).items():
                row.attrib.setdefault(key, value)
        if kind == "atom":
            _check_cml_coordinates(row.attrib)
        elif "atomRefs2" not in row.attrib:
            if not row.get("atomRef1") or not row.get("atomRef2"):
                raise ParseError("Missing CML bond atomRefs2")
            row.set("atomRefs2", row.attrib["atomRef1"] + " " + row.attrib["atomRef2"])
    return entries


def one_molecule(record: ET.Element) -> ET.Element:
    """Combine disconnected components, keeping references local to each child."""
    fragments = record.findall("molecule")
    if not fragments:
        return record
    if any(record.find(name) is not None for name in ("atomArray", "bondArray", "atom", "bond")):
        raise ParseError("CML mixes nested molecules with a parent connection table")
    result = ET.Element("molecule", record.attrib)
    result.extend(record.findall("crystal"))
    atoms = ET.SubElement(result, "atomArray")
    bonds = ET.SubElement(result, "bondArray")
    for i, fragment in enumerate(fragments):
        if fragment.get("count", "1") not in {"1", "1.0"}:
            raise ParseError("Cannot expand a CML component with a non-unit count")
        part = one_molecule(fragment)
        rows = entries(part, "atom")
        links = entries(part, "bond")
        if not rows or (len(rows) > 1 and not links and part.find("bondArray") is None):
            raise ParseError("Incomplete nested CML component connection table")
        charge = part.get("formalCharge")
        if charge is not None and len(rows) == 1:
            rows[0].attrib.setdefault("formalCharge", charge)
        if charge is not None:
            try:
                equal = sum(int(row.get("formalCharge", "0")) for row in rows) == int(charge)
            except ValueError:
                equal = False
            if not equal:
                raise ParseError("CML component charge disagrees with its atom formal charges")
        if len(rows) == 1 and "spinMultiplicity" in part.attrib:
            rows[0].attrib.setdefault("spinMultiplicity", part.attrib["spinMultiplicity"])
        for j, row in enumerate(rows):
            key = row.get("id") or row.get("atomID") or row.get("atomId") or f"a{j}"
            row.set("id", f"c{i}_{key}")
        for node in (*rows, *links):
            for item in node.iter():
                for key, value in item.items():
                    if key.startswith("atomRef"):
                        item.set(key, " ".join(f"c{i}_{ref}" for ref in value.split()))
        atoms.extend(rows)
        bonds.extend(links)
    return result
