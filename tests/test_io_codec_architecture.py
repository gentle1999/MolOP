"""Enforce ownership of format rules regardless of what a shared file is named."""

from __future__ import annotations

import ast
from collections import Counter
from importlib import import_module
from importlib.util import resolve_name
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from _helpers_export import Frame as _Frame

from molop import AutoParser
from molop.io import codec_registry
from molop.io.base_models.ChemFile import BaseChemFile
from molop.io.base_models.ChemFileFrame import BaseChemFileFrame
from molop.io.base_models.FileParser import BaseFileParserDisk, BaseFileParserMemory
from molop.io.base_models.FrameParser import BaseFrameParser
from molop.io.base_models.Mixins import DiskStorageMixin, MemoryStorageMixin
from molop.io.codec_exceptions import ConversionError, UnsupportedFormatError
from molop.io.codec_registry import Registry
from molop.io.codec_types import ConversionWarning, StructureLevel, WriterPlan
from molop.io.codecs._shared.export_diagnostics import ExportProfile, loss_flags
from molop.io.codecs._shared.reader_helpers import ParserDiskReader
from molop.io.codecs._shared.writer_helpers import (
    FileRendererWriter,
    FrameRendererWriter,
    register_writer,
)
from molop.io.codecs.catalog import load_builtin_codecs
from molop.io.codecs.writer_requirements import WriterField, WriterMode
from molop.io.export_report import warn_on_export


ROOT = Path(codec_registry.__file__).parent

# These modules may only re-export names. No format implementation belongs in codecs/.
COMPATIBILITY_IMPORTS = {
    "codecs/cml_codec.py",
    "codecs/cml_reader.py",
    "codecs/openbabel_reader.py",
    "codecs/sdf_codec.py",
    "codecs/xyz_codec.py",
}
RECORD_READERS = {
    "logic/qm/parsers/CheckpointFileParser.py",
    "logic/qm/frame_models/EngradFileFrame.py",
    "logic/qm/frame_parsers/_engrad.py",
    "logic/qm/frame_parsers/EngradFileFrameParser.py",
    "logic/qm/models/EngradFile.py",
    "logic/qm/parsers/EngradFileParser.py",
}
# A legacy method may delegate to its named implementation. An exception
# applies to one imported symbol in one function, never to the whole file.
DELEGATIONS = {
    ("codec_registry.py", "register_openbabel_fallback", "openbabel_reader.set_fallback"),
    ("codec_registry.py", "upgrade_coords_to_graph", "xyz_codec.graph_upgrade_xyz"),
    ("base_models/Molecule.py", "to_XYZ", "xyz_codec.render_molecule_xyz"),
    ("base_models/data_classes/coordinates.py", "to_XYZ_block", "xyz_codec.render_internal_xyz"),
    ("base_models/ChemFileFrame.py", "qm_embedded_rdmol", "sdf_codec.embed_qm_properties"),
    (
        "base_models/ChemFileFrame.py",
        "to_population_embedded_SDF_block",
        "sdf_codec.render_population_sdf",
    ),
    (
        "base_models/ChemFileFrame.py",
        "to_population_embedded_SDF_file",
        "sdf_codec.write_population_sdf",
    ),
}
NATIVE_FIELDS = {
    "cp2k_sections",
    "kind_labels",
    "coordinate_suffixes",
    "configuration_index",
    "selective_dynamics",
    "link0_commands",
    "route_section",
    "add_gjf_connectivity",
    "parsed_additional_sections",
    "molecule_specifications",
    "title_card",
    "psi4_options",
    "psi4_blocks",
    "product_coords",
    "include_selective_dynamics",
    "xyz_comment",
    "source_atomic_numbers",
    "incar",
    "kpoints",
    "potcar",
}
NATIVE_PREFIXES = ("&force_eval", "lattice=", "%chk=", "$coord", "[molden format]", "$$$$")


def _shared(path: str) -> bool:
    if path in COMPATIBILITY_IMPORTS | RECORD_READERS:
        return False
    if not path.startswith("logic/") or path.count("/") == 1 or path.startswith("logic/qm/"):
        return True
    if path.startswith("logic/wavefunction/") and path.count("/") == 2:
        return Path(path).stem not in {
            "_requirements",
            "_diagnostics",
            "_molden_renderer",
            "_wfn_renderer",
            "_cube_renderer",
        }
    if path.split("/")[1] not in {
        "gaussian",
        "orca",
        "qchem",
        "psi4",
        "pyscf",
        "xtb",
        "vasp",
        "cp2k",
        "coords",
        "wavefunction",
    }:
        return True
    return path in {
        "logic/wavefunction/parsers/_basis.py",
        "logic/wavefunction/parsers/_common.py",
        "logic/wavefunction/parsers/_tables.py",
    }


@pytest.fixture(scope="module")
def reserved():
    registry = Registry(autoload_defaults=False)
    load_builtin_codecs(registry)
    return {
        *registry._readers_by_format,
        *registry._writers_by_format,
        *registry._readers_by_extension,
        *registry._readers_by_filename,
        *NATIVE_FIELDS,
        "gaussian",
        "orca",
        "psi4",
        "qchem",
        "q-chem",
        "xtb",
        "g-xtb",
        "cp2k",
        "vasp",
        "pyscf",
        "contcar",
        "potcar",
        "molden.input",
        "openbabel",
        "smiles",
    }


def _violations(path: str, text: str, reserved: set[str]) -> list[str]:
    """Inspect executable literals, dispatch tables, defaults, lazy imports and attributes."""
    tree = ast.parse(text, filename=path)
    package = ".".join(("molop.io", *Path(path).parent.parts))
    failures = []
    parents = {child: parent for parent in ast.walk(tree) for child in ast.iter_child_nodes(parent)}
    # These names are also scientific quantities, irrespective of a source.
    # As filenames they should still be rejected in filename dispatch.
    data_names = {"energy", "gradient", "hessian"}
    if path == "base_models/Molecule.py":
        data_names.add("smiles")  # Cached molecular identifier.
    site_model = path in {
        "base_models/data_classes/periodic_structure.py",
        "logic/qm/periodic.py",
        "logic/qm/periodic_writer.py",
    }
    if site_model:
        data_names.update(("kind_labels", "selective_dynamics"))

    class Check(ast.NodeVisitor):
        function = ""

        def fail(self, node, reason):
            failures.append(f"{path}:{node.lineno} {self.function} {reason}")

        def visit_FunctionDef(self, node):
            prior = self.function
            self.function = node.name
            self.generic_visit(node)
            self.function = prior

        visit_AsyncFunctionDef = visit_FunctionDef

        def visit_Expr(self, node):
            if not isinstance(node.value, ast.Constant):  # Ignore docstrings.
                self.generic_visit(node)

        def visit_Subscript(self, node):
            if ast.unparse(node.value) not in {"Literal", "typing.Literal"}:
                self.generic_visit(node)

        def imported(self, node, name):
            if name.startswith("."):
                name = resolve_name(name, package)
            if name.startswith("molop.io.logic."):
                module = name.removeprefix("molop.io.").replace(".", "/")
                if any((module + "/").startswith(file[:-3] + "/") for file in RECORD_READERS):
                    self.fail(node, "record reader import " + name)
                    return
                if path.startswith("logic/qm/") and name.startswith("molop.io.logic.qm."):
                    return
                if (
                    path.startswith("logic/wavefunction/")
                    and name.startswith("molop.io.logic.wavefunction.")
                    and not any(
                        token in name for token in ("._wfn", "._molden", "._cube", "._orca")
                    )
                ):
                    return
                if (
                    path == "codecs/input_sources.py"
                    and name == "molop.io.logic.qm._writer_data.InputSource"
                ):
                    return
                self.fail(node, "concrete import " + name)
            if name.startswith("molop.io.codecs."):
                symbol = name.removeprefix("molop.io.codecs.")
                if (
                    any(
                        part.endswith(("_codec", "_reader", "_writer"))
                        for part in symbol.split(".")
                    )
                    and (path, self.function, symbol) not in DELEGATIONS
                ):
                    self.fail(node, "direct codec import " + name)

        def visit_Import(self, node):
            for alias in node.names:
                self.imported(node, alias.name)

        def visit_ImportFrom(self, node):
            prefix = "." * node.level + (node.module or "")
            for alias in node.names:
                self.imported(node, prefix + ("." if node.module else "") + alias.name)

        def visit_Constant(self, node):
            token = node.value
            if isinstance(token, bytes):
                token = token.decode("ascii", errors="replace")
            if not isinstance(token, str):
                return
            value = token.strip().casefold()
            if value.startswith(NATIVE_PREFIXES):
                self.fail(node, "native record signature " + repr(node.value))
            if value.startswith(("molop.io.", ".logic.", "..logic.", ".codecs.", "..codecs.")):
                self.imported(node, value)
            if value in data_names:
                parent = parents[node]
                if isinstance(parent, (ast.Compare, ast.Call)) and any(
                    name in ast.unparse(parent).lower()
                    for name in ("filename", "basename", "suffix", "file_path", "format_id")
                ):
                    self.fail(node, "filename dispatch " + repr(node.value))
                return
            if (
                value == "xyz"
                and path == "logic/wavefunction/parsers/_basis.py"
                and isinstance(parents[node], (ast.Tuple, ast.arguments, ast.AnnAssign))
            ):
                return  # Cartesian component and axis order.
            if value in reserved or value.lstrip("*.") in reserved:
                self.fail(node, "format token " + repr(node.value))

        def visit_Attribute(self, node):
            if node.attr in NATIVE_FIELDS and node.attr not in data_names:
                self.fail(node, "native attribute " + node.attr)
            self.generic_visit(node)

        def visit_Name(self, node):
            if not isinstance(node.ctx, ast.Store):
                return
            name = node.id.lstrip("_")
            prefix = name.split("_", 1)[0].lower()
            if name.isupper() and prefix in reserved and prefix not in data_names:
                self.fail(node, "format-specific declaration " + node.id)
            if name in NATIVE_FIELDS and name not in data_names:
                self.fail(node, "native field " + node.id)

        def visit_arg(self, node):
            if node.arg in NATIVE_FIELDS and node.arg not in data_names:
                self.fail(node, "native parameter " + node.arg)
            self.generic_visit(node)

        def visit_keyword(self, node):
            if node.arg in NATIVE_FIELDS and node.arg not in data_names:
                self.fail(node, "native option " + node.arg)
            self.generic_visit(node)

    Check().visit(tree)
    return failures


def test_shared_layers_are_independent_of_concrete_formats(reserved):
    errors = []
    for path in sorted(ROOT.rglob("*.py")):
        relative = path.relative_to(ROOT).as_posix()
        if _shared(relative):
            errors.extend(_violations(relative, path.read_text(encoding="utf-8"), reserved))
    assert not errors, "\n" + "\n".join(errors)


def test_export_plan_internals_belong_to_codecs():
    """The public report and model entry points can borrow a plan without owning it."""
    from molop.io.codecs._export.prepared import PreparedExport
    from molop.io.codecs._export.records import RecordCache
    from molop.io.codecs._export.refresh import ExportSelection
    from molop.io.codecs._export.revision import Revision

    for kind, name, previous in (
        (PreparedExport, "prepared", "_prepared_export"),
        (RecordCache, "records", "_export_records"),
        (ExportSelection, "refresh", "_export_refresh"),
        (Revision, "revision", "_export_revision"),
    ):
        assert kind.__module__ == f"molop.io.codecs._export.{name}"
        assert not (ROOT / f"{previous}.py").exists()


def test_legacy_codec_modules_are_imports_only():
    """Compatibility modules can neither execute a registration nor contain a decoder."""
    assert {
        path.relative_to(ROOT).as_posix()
        for path in (ROOT / "codecs").rglob("*.py")
        if path.stem.endswith(("_codec", "_reader", "_writer"))
    } == COMPATIBILITY_IMPORTS
    for relative in COMPATIBILITY_IMPORTS:
        tree = ast.parse((ROOT / relative).read_text(encoding="utf-8"))
        for node in tree.body:
            if isinstance(node, ast.ImportFrom):
                assert node.module.startswith("molop.io.logic."), relative
            elif isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant):
                assert isinstance(node.value.value, str), relative
            else:
                assert isinstance(node, ast.Assign), (relative, node.lineno)
                assert [ast.unparse(t) for t in node.targets] == ["__all__"], relative
                assert all(isinstance(name, str) for name in ast.literal_eval(node.value)), relative


def test_builtin_parser_and_writer_registration_use_the_shared_adapters():
    """Keep per-format discovery separate from the two domain adapters."""
    registry = Registry(autoload_defaults=False)
    load_builtin_codecs(registry)
    targets = []
    readers = []
    for path in ROOT.glob("logic/**/*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        module = "molop.io." + ".".join(path.relative_to(ROOT).with_suffix("").parts)
        for member in tree.body:
            if isinstance(member, ast.FunctionDef) and member.name == "register":
                calls = {
                    ast.unparse(call.func)
                    for call in ast.walk(member)
                    if isinstance(call, ast.Call)
                }
                required = {"parsers": "register_parser_reader", "models": "register_writer"}
                assert required.get(path.parent.name) in calls, (path, calls)
        assert path.stem not in {"_writer", "_writers"}, path
        for node in ast.walk(tree):
            if isinstance(node, ast.ClassDef):
                assert not node.name.endswith("Writer"), (path, node.name)
                # A format cannot bypass its file and frame containers by defining
                # another writer under an arbitrary name.
                assert not any(
                    isinstance(method, ast.FunctionDef) and method.name in {"read", "write"}
                    for method in node.body
                ), (path, node.name)
            if not isinstance(node, ast.Call):
                continue
            name = ast.unparse(node.func)
            assert name not in {
                "registry.reader_factory",
                "registry.register_reader_factory",
                "registry.writer_factory",
                "registry.register_writer_factory",
            }, (path, node.lineno)
            if name == "register_parser_reader":
                assert path.parent.name == "parsers" and path.name.endswith("FileParser.py"), path
                disk, memory = (
                    getattr(import_module(module), ast.unparse(arg)) for arg in node.args[1:3]
                )
                assert disk.__module__ == memory.__module__ == module, path
                readers.append((disk.format_id, disk, memory))
            elif name == "register_writer":
                assert path.parent.name == "models" and path.name.endswith("File.py"), path
                options = {kw.arg for kw in node.keywords}
                assert "frame_cls" in options and "writer_cls" not in options
                target = ast.literal_eval(node.args[1])
                domain = next(
                    (ast.literal_eval(kw.value) for kw in node.keywords if kw.arg == "domain"), None
                )
                entries = (domain,) if domain else ("file", "frame")
                if "file" in entries:
                    assert "file_cls" in options
                targets.extend((target, entry, module) for entry in entries)
            elif name == "WriterMode":
                assert path.name == "_requirements.py", path
            elif name == "ExportProfile":
                assert path.name in {"_diagnostics.py", "_input_diagnostics.py"}, path
    registered = []
    for target, specs in registry._writers_by_format.items():
        for spec in specs:
            writer = spec.factory()
            if isinstance(writer, FileRendererWriter):
                owner = writer.file_cls.__module__
            else:
                owner = writer.frame_cls.__module__.replace(
                    ".frame_models.", ".models."
                ).removesuffix("Frame")
            registered.append((target, spec.domain, owner))
    assert Counter(targets) == Counter(registered)
    assert registry._unmatched_reader is not None
    activated = [spec.factory() for specs in registry._readers_by_format.values() for spec in specs]
    activated.append(registry._unmatched_reader._factory())
    assert Counter(readers) == Counter(
        (reader.format_id, reader.parser_cls, reader.memory_parser_cls) for reader in activated
    )


def test_builtin_readers_bind_parsers_and_models_in_both_storage_backends():
    """Follow live bindings so related formats can share modules and container classes."""
    registry = Registry(autoload_defaults=False)
    load_builtin_codecs(registry)
    assert registry._unmatched_reader is not None
    readers = [spec.factory() for specs in registry._readers_by_format.values() for spec in specs]
    readers.append(registry._unmatched_reader._factory())
    for reader in readers:
        target = reader.format_id
        assert type(reader) is ParserDiskReader, target
        for parser_cls, base, storage in (
            (reader.parser_cls, BaseFileParserDisk, DiskStorageMixin),
            (reader.memory_parser_cls, BaseFileParserMemory, MemoryStorageMixin),
        ):
            assert issubclass(parser_cls, base) and parser_cls.format_id == target, target
            parser = parser_cls()
            frame_parser = parser._frame_parser
            assert issubclass(frame_parser, BaseFrameParser), target
            file_cls = parser._chem_file
            frame_cls = frame_parser()._file_frame_class_
            assert issubclass(file_cls, BaseChemFile) and issubclass(file_cls, storage), target
            assert issubclass(frame_cls, BaseChemFileFrame) and issubclass(frame_cls, storage), (
                target
            )
            for cls, directory, hooks in (
                (parser_cls, "parsers", ("_quick_check_file_format", "_locate_segments")),
                (frame_parser, "frame_parsers", ("_parse_block_to_result", "_parse_frame")),
                (file_cls, "models", ()),
                (frame_cls, "frame_models", ()),
            ):
                family, role, name = cls.__module__.rsplit(".", 2)
                assert family == parser_cls.__module__.rsplit(".", 2)[0], (target, cls)
                assert role == directory, (target, cls)
                assert name.endswith(
                    {
                        "parsers": "FileParser",
                        "frame_parsers": "FileFrameParser",
                        "frame_models": "FileFrame",
                        "models": "File",
                    }[role]
                ), (target, cls)
                for hook in hooks:
                    # A parser mixin can bind a format-local locator as a static method.
                    owner = next(c for c in cls.__mro__ if hook in vars(c))
                    assert owner.__module__.split(".")[-2] == directory, (target, hook, owner)

            if storage is DiskStorageMixin:
                for entry in registry._writers_by_format.get(target, ()):
                    writer = entry.factory()
                    # A specialized frame subclass may add optional fields, e.g. extended XYZ.
                    assert issubclass(writer.frame_cls, frame_cls), target
                    if isinstance(writer, FileRendererWriter):
                        assert issubclass(writer.file_cls, file_cls), target


def _memory_model(disk_cls):
    assert issubclass(disk_cls, DiskStorageMixin)
    assert disk_cls.__name__.endswith("Disk")
    name = disk_cls.__name__.removesuffix("Disk") + "Memory"
    memory_cls = getattr(import_module(disk_cls.__module__), name)
    assert issubclass(memory_cls, MemoryStorageMixin)
    assert memory_cls.__module__ == disk_cls.__module__
    return memory_cls


def test_every_builtin_uses_its_formats_own_modes_and_profile_in_each_domain():
    """A declaration must drive the live codecs, in addition to existing on disk."""
    registry = Registry(autoload_defaults=False)
    load_builtin_codecs(registry)
    components = []
    for path in ROOT.glob("logic/**/_requirements.py"):
        package = "molop.io." + ".".join(path.parent.relative_to(ROOT).parts)
        components.append(
            (import_module(package + "._requirements"), import_module(package + "._diagnostics"))
        )
    for target, specs in registry._writers_by_format.items():
        modes_name, profile_name = target.upper() + "_MODES", target.upper() + "_PROFILE"
        owners = [(req, diag) for req, diag in components if hasattr(req, modes_name)]
        assert len(owners) == 1, target
        req, diag = owners[0]
        modes = getattr(req, modes_name)
        profile = getattr(diag, profile_name)
        assert modes and profile.probes(registry.export_metadata) is not None, target
        assert specs and len({s.domain for s in specs}) == len(specs), target
        for spec in specs:
            writer = spec.factory()
            assert type(writer) in (FileRendererWriter, FrameRendererWriter), target
            assert ".frame_models." in writer.frame_cls.__module__
            # File assembly may also service the frame domain, but its body
            # renderer still belongs to the frame model, never to Molecule.
            memory_frame = _memory_model(writer.frame_cls)
            for frame_cls in (writer.frame_cls, memory_frame):
                assert issubclass(frame_cls, BaseChemFileFrame), target
                assert frame_cls._render.__module__ == frame_cls.__module__, target
                assert frame_cls.writer_requirements is modes, target
                assert frame_cls.export_profile is profile, target
            if isinstance(writer, FileRendererWriter):
                assert issubclass(writer.file_cls, BaseChemFile)
                assert ".models." in writer.file_cls.__module__
                assert (
                    writer.frame_cls.__module__
                    == writer.file_cls.__module__.replace(".models.", ".frame_models.") + "Frame"
                ), target
                assert writer.single_frame == (spec.domain == "frame")
                assert getattr(writer.file_cls, "_frame_type", writer.frame_cls) is writer.frame_cls
                memory_file = _memory_model(writer.file_cls)
                assert issubclass(memory_file, BaseChemFile), target
                assert getattr(memory_file, "_frame_type", memory_frame) is memory_frame, target
            else:
                assert spec.domain == "frame" and callable(writer.frame_cls._render)
            assert writer.format_id == target and writer.required_level == spec.required_level
            assert writer.priority == spec.priority
            assert writer.writer_requirements is modes, target
            assert writer.export_profile is profile, target
            assert callable(writer.prepare), target


def test_new_format_converters_are_registered_instead_of_added_to_the_public_api(reserved):
    import molop
    from molop.io.base_models.ChemFile import BaseChemFile
    from molop.io.base_models.ChemFileFrame import BaseCalcFrame
    from molop.io.base_models.Molecule import Molecule
    from molop.io.FileBatchModelDisk import FileBatchModelDisk

    legacy = {
        "to_XYZ",
        "to_SMILES",
        "to_canonical_SMILES",
        "to_mapped_rxn_smiles",
        "to_population_embedded_SDF_block",
        "to_population_embedded_SDF_file",
    }
    for owner in (
        molop,
        molop.io,
        Molecule,
        BaseCalcFrame,
        BaseChemFile,
        FileBatchModelDisk,
        molop.PeriodicStructure,
    ):
        for name in dir(owner):
            verb, _, suffix = name.casefold().partition("_")
            if (
                verb in {"build", "convert", "create", "export", "render", "to", "write"}
                and set(suffix.split("_")) & reserved
            ):
                assert name in legacy, f"Use a registered writer for {owner.__name__}.{name}"


@pytest.mark.parametrize("path,method,symbol", sorted(DELEGATIONS))
def test_legacy_model_methods_delegate_record_syntax(path, method, symbol):
    module = ast.parse((ROOT / path).read_text(encoding="utf-8"))
    name = symbol.split(".")[-1]
    called = {
        ast.unparse(node.func)
        for function in ast.walk(module)
        if isinstance(function, ast.FunctionDef) and function.name == method
        for node in ast.walk(function)
        if isinstance(node, ast.Call)
    }
    assert name in called
    assert not called.intersection({"Chem.MolToMolBlock", "Chem.MolToXYZBlock", "Chem.SDWriter"})


@pytest.mark.parametrize(
    ("path", "symbols"),
    [
        (
            "logic/coords/frame_parsers/_coords_extractors.py",
            {"_parse_coordinate_record", "_topology_payload"},
        ),
        (
            "logic/wavefunction/frame_parsers/WavefunctionFileFrameParser.py",
            {"WavefunctionFileFrameParserMixin"},
        ),
        (
            "logic/wavefunction/parsers/WavefunctionFileParser.py",
            {"_WavefunctionMemory", "_WavefunctionDisk", "_single_wavefunction"},
        ),
    ],
)
def test_shared_record_helpers_do_not_choose_a_decoder(path, symbols, reserved):
    tree = ast.parse((ROOT / path).read_text(encoding="utf-8"))
    entries = {
        node.name: node for node in tree.body if isinstance(node, (ast.FunctionDef, ast.ClassDef))
    }
    for name in symbols:
        assert not _violations(path, ast.unparse(entries[name]), reserved)


@pytest.mark.parametrize(
    ("path", "code"),
    [
        ("_reader_precedence.py", "priority = {'g16log': 2}"),
        ("codecs/_shared/renamed.py", "if reader.format_id in {'xyz', 'sdf'}: pass"),
        ("codecs/catalog.py", "import molop.io.logic.orca.log as implementation"),
        ("base_models/new/future.py", "from ...logic.vasp import common"),
        (
            "base_models/_format_transform.py",
            "def render():\n from ..codecs.xyz_codec import render_molecule_xyz",
        ),
        ("memory_parser.py", "load = import_module('molop.io.logic.qchem.input')"),
        ("_output_paths.py", "if path.lower().endswith('.poscar'): pass"),
        ("export_report.py", "match dest:\n case 'cp2kinp': pass"),
        ("logic/qm/sidecars.py", "if settings.psi4_options: pass"),
        ("logic/qm/_writer_data.py", "def write(fmt='gjf'): pass"),
        ("codec_registry.py", "help_text = {'add_gjf_connectivity': 'connection lines'}"),
        ("logic/new_shared/policies.py", "if filename == 'energy': pass"),
        ("logic/wavefunction/_writers.py", "if mode == 'molden': pass"),
        ("logic/qm/_new.py", "from .frame_parsers._engrad import read_engrad"),
        ("logic/wavefunction/_shared.py", "MOLDEN_MODES = WriterMode('modes', ())"),
        ("codecs/_shared/probe.py", "if block.startswith(b'&FORCE_EVAL'): pass"),
        ("_shared.py", "if 'Lattice=' in comment: pass"),
        ("base_models/Bases.py", "def export(*, kpoints=None): pass"),
        ("codecs/_shared/fields.py", "save(cp2k_sections=sections)"),
    ],
)
def test_guard_detects_rules_even_in_new_or_renamed_modules(reserved, path, code):
    assert _shared(path)
    assert _violations(path, code, reserved)


def test_registry_specific_last_resort_reader_is_lazy_and_transactional():
    reg = Registry(autoload_defaults=False)
    calls = []

    def backend():
        calls.append(True)
        return SimpleNamespace(
            read=lambda path, **opts: str(path), read_text=lambda text, **opts: text
        )

    reg.register_unmatched_reader(backend, format_id="generic-document", priority=-91)
    (disk,) = reg.select_reader("unknown.zzz")
    (memory,) = reg.select_memory_reader()
    assert disk.format_id == memory.format_id == "generic-document" and disk.priority == -91
    assert calls == [] and disk.read("file") == "file" and memory.read_text("source") == "source"
    assert len(calls) == 2
    with pytest.raises(RuntimeError), reg._registration():
        reg.register_openbabel_fallback(backend)
        assert reg.select_reader("unknown.zzz")[0].format_id == "openbabel"
        reg.register_export_metadata(lambda analysis, frame: None)
        raise RuntimeError("undo")
    assert reg.select_reader("unknown.zzz")[0].format_id == "generic-document"
    assert reg.export_metadata == ()


def _declared_loss(result, frame):
    result.omitted.add("custom_loss")


class _Custom:
    required_level = StructureLevel.COORDS
    priority = 100
    output_extension = ".custom"
    output_basenames = frozenset({"MODEL"})
    writer_requirements = (WriterMode("custom", (), extra_args=("engine", "chk")),)
    export_profile = ExportProfile((_declared_loss,))
    option_help = {"engine": "Choose a custom engine."}

    def write(self, value, *, engine="custom", chk=None, file_path=None, **kwargs):
        return f"{engine} {chk} {file_path}"


def test_builtin_adapter_keeps_domain_factories_lazy_and_independent(monkeypatch):
    from molop.io.codecs._shared import writer_helpers
    from molop.io.logic.coords.frame_models.XYZFileFrame import ExtendedXYZFileFrameDisk
    from molop.io.logic.coords.models.XYZFile import XYZFileDisk

    loaded = []

    def file_factory(*args, **kwargs):
        loaded.append("file")
        return FileRendererWriter(*args, **kwargs)

    def frame_factory(*args, **kwargs):
        loaded.append("frame")
        return FrameRendererWriter(*args, **kwargs)

    monkeypatch.setattr(writer_helpers, "FileRendererWriter", file_factory)
    monkeypatch.setattr(writer_helpers, "FrameRendererWriter", frame_factory)
    registry = Registry(autoload_defaults=False)
    register_writer(
        registry,
        "custom",
        domain="file",
        file_cls=XYZFileDisk,
        frame_cls=ExtendedXYZFileFrameDisk,
        priority=33,
    )
    with pytest.raises(UnsupportedFormatError, match="No frame writer"):
        registry.resolve_writer("custom", domain="frame")
    register_writer(
        registry,
        "custom",
        domain="frame",
        frame_cls=ExtendedXYZFileFrameDisk,
        required_level=StructureLevel.GRAPH,
        default_graph_policy="prefer",
    )
    assert not loaded
    assert isinstance(registry.resolve_writer("custom", domain="frame"), FrameRendererWriter)
    assert loaded == ["frame"]
    assert isinstance(registry.resolve_writer("custom", domain="file"), FileRendererWriter)
    assert loaded == ["frame", "file"]
    assert {
        s.domain: (s.priority, s.default_graph_policy)
        for s in registry._writers_by_format["custom"]
    } == {"file": (33, "coords"), "frame": (100, "prefer")}


def test_model_adapter_can_register_one_frame_without_a_file_class():
    from molop.io.logic.coords.frame_models.XYZFileFrame import ExtendedXYZFileFrameDisk

    registry = Registry(autoload_defaults=False)
    register_writer(registry, "custom", domain="frame", frame_cls=ExtendedXYZFileFrameDisk)
    assert registry.resolve_writer("custom", domain="frame").frame_cls is ExtendedXYZFileFrameDisk
    with pytest.raises(UnsupportedFormatError, match="No file writer"):
        registry.resolve_writer("custom", domain="file")


def _install(registry, key, writer, *, priority=1):
    for domain in ("file", "frame"):
        registry.register_writer_factory(
            writer,
            format_id=key,
            domain=domain,
            required_level=writer.required_level,
            priority=priority,
        )


def test_custom_plan_uses_declared_paths_and_not_the_payload_projection(monkeypatch):
    events = []

    @loss_flags
    def describe_note(result, frame):
        if note := getattr(frame, "annotation", None):
            result.note("annotation", note.split()[0], ("annotation",))

    class Custom(_Custom):
        # Old projection helpers are not a second source of dependencies.
        _writer_fields = ("unrelated",)
        export_profile = ExportProfile((describe_note,))
        writer_requirements = (
            WriterMode(
                "custom",
                (WriterField("metadata", ("header.text",)).accepting("title"),),
                extra_paths=("enabled",),
            ),
        )

        def prepare(self, frame, *, title=None, **kwargs):
            events.append("preflight")
            if not frame.enabled:
                raise ValueError("Disabled")
            text = frame.header.text if title is None else title

            def render():
                events.append("render")
                return text

            return WriterPlan(render)

    registry = Registry(autoload_defaults=False)
    _install(registry, "xyz", Custom)
    monkeypatch.setattr(codec_registry, "default_registry", registry)
    source = _Frame(enabled=True, header=SimpleNamespace(text="original"))
    check = source.check_export("xyz", strict=True)
    assert source.format_transform(check) == "original"
    source.header.other = 5
    source.unrelated = 10
    source.coords = np.zeros((100_000, 3))
    assert source.format_transform(check) == "original"
    assert events == ["preflight", "render"]
    source.annotation = "first version"
    result = source.format_transform(check, return_report=True)
    assert result.warnings == (ConversionWarning("annotation", "first", ("annotation",)),)
    source.annotation = "first revision"
    assert source.format_transform(check, return_report=True) == result
    assert events == ["preflight", "render"] * 2
    source.annotation = "second version"
    assert source.format_transform(check, return_report=True).warnings[0].message == "second"
    source.header.text = "current"
    assert source.format_transform(check) == "current"
    assert events == ["preflight", "render"] * 4

    events.clear()
    override = source.check_export("xyz", title="fixed")
    source.header.text = "ignored"
    assert source.format_transform(override) == "fixed"
    assert events == ["preflight", "render"]
    source.enabled = False
    assert not source.format_transform(override, return_report=True).ok
    source.enabled = True
    assert source.format_transform(override) == "fixed"
    assert events == ["preflight", "render", "preflight", "preflight", "render"]


@pytest.mark.parametrize("target", ["poscar", "cp2kinp", "xyz", "custom"])
def test_metadata_belongs_to_the_selected_writer_even_under_an_existing_id(
    tmp_path, monkeypatch, target
):
    registry = Registry(autoload_defaults=False)
    _install(registry, target, _Custom)
    monkeypatch.setattr(codec_registry, "default_registry", registry)
    frame = _Frame(coords=[[1, 2, 3]], cell=np.eye(3), cp2k_sections=["data"], energies=[])
    info = {item.name: item for item in registry.get_writer_option_specs(target)}
    assert info["engine"].help.startswith("Choose a custom engine.")
    assert "Gaussian" not in info["chk"].help
    for requested, expected in [("POSCAR", "POSCAR.custom"), ("mOdEl", "mOdEl")]:
        path = tmp_path / requested
        check = frame.check_export(target, file_path=path, chk="test")
        assert check.ok and check.output_paths == (str(tmp_path / expected),)
        assert check.writer_modes == ("custom",)
        assert [note.fields for note in check.warnings] == [("custom_loss",)]
        result = frame.format_transform(
            target, file_path=path, write_to_disk=True, return_report=True, chk="test"
        )
        assert result.ok and result.warnings == check.warnings
        assert (
            result.value
            == (tmp_path / expected).read_text()
            == f"custom test {tmp_path / expected}"
        )


def test_alias_keeps_the_concrete_writers_policy_without_a_name_lookup(monkeypatch, tmp_path):
    from molop.io.logic.vasp.structure.models.VASPStructureFile import POSCARWriter

    registry = Registry(autoload_defaults=False)
    load_builtin_codecs(registry)
    _install(registry, "geometry-alias", POSCARWriter)
    monkeypatch.setattr(codec_registry, "default_registry", registry)
    frame = _Frame(
        atoms=[6], coords=[[0, 0, 0]], cell=np.eye(3), pbc=(False, True, True), cp2k_sections=[1]
    )
    options = {"file_path": tmp_path / "CONTCAR"}
    alias = frame.check_export("geometry-alias", **options)
    original = frame.check_export("poscar", **options)
    assert alias.ok and alias.output_paths == original.output_paths == (str(options["file_path"]),)
    assert alias.warnings == original.warnings
    assert {"cp2k_sections", "pbc"} <= set(alias.warnings[0].fields)


def test_diagnostics_follow_the_successful_graph_fallback(monkeypatch, tmp_path):
    class Graph(_Custom):
        required_level = StructureLevel.GRAPH
        accepts_frame_data = True
        output_extension = "graph"
        writer_requirements = (WriterMode("unusable", ()),)
        export_profile = None

        def write(self, value, **kwargs):
            warn_on_export(ConversionWarning("from_failed_writer", "discard this warning"))
            raise ConversionError("graph unavailable")

    registry = Registry(autoload_defaults=False)
    _install(registry, "choice", Graph, priority=20)
    _install(registry, "choice", _Custom)
    monkeypatch.setattr(codec_registry, "default_registry", registry)
    frame = _Frame()
    with pytest.warns(RuntimeWarning, match="discard this warning"):
        outcome = frame.format_transform(
            "choice", file_path=tmp_path / "example", write_to_disk=True, return_report=True
        )
    assert outcome.ok, outcome.failure
    assert outcome.writer_modes == ("custom",)
    assert [n.fields for n in outcome.warnings] == [("custom_loss",)]
    assert outcome.output_paths == (str(tmp_path / "example.custom"),)
    assert outcome.value.endswith("example.custom")


@pytest.mark.parametrize("policy", ["coords", "prefer"])
def test_batch_preflight_protects_inputs_for_each_possible_file_writer(
    monkeypatch, tmp_path, policy
):
    class Graph(_Custom):
        required_level = StructureLevel.GRAPH
        accepts_frame_data = True
        output_extension = "graph"

        def write(self, value, **kwargs):
            raise ConversionError("unavailable")

    first, second = tmp_path / "left.xyz", tmp_path / "right.xyz"
    for source in (first, second):
        source.write_text("1\nHe\nHe 0 0 0\n")
    batch = AutoParser([str(first), str(second)], n_jobs=1)
    output = tmp_path / "out"
    output.mkdir()
    (output / "left.custom").hardlink_to(second)
    registry = Registry(autoload_defaults=False)
    _install(registry, "choice", Graph, priority=20)
    _install(registry, "choice", _Custom)
    monkeypatch.setattr(codec_registry, "default_registry", registry)
    options = {"output_dir": output, "graph_policy": policy, "n_jobs": 1}
    plan = batch.check_export("choice", **options)
    assert len(plan.outcomes) == 2
    assert all(item.failure and "overwrite input" in item.failure.message for item in plan.outcomes)
    with pytest.raises(FileExistsError, match="overwrite input"):
        batch.format_transform("choice", write_to_disk=True, **options)
    assert (output / "left.custom").samefile(second)
    assert not (output / "right.custom").exists()


@pytest.mark.parametrize("batch", [False, True])
@pytest.mark.parametrize("stale", [False, True])
def test_planned_fallback_uses_its_own_metadata_and_checked_path(
    monkeypatch, tmp_path, stale, batch
):
    from molop.io.codec_types import WriterPlan

    events = []

    class Primary(_Custom):
        required_level = StructureLevel.GRAPH
        accepts_frame_data = True
        output_extension = "graph"
        writer_requirements = (WriterMode("primary", ()),)
        export_profile = None

        def prepare(self, value, **kwargs):
            events.append("prepare")

            def render():
                events.append("graph")
                raise ConversionError("requires a fallback")

            return WriterPlan(render)

    class Fallback(_Custom):
        def write(self, value, **kwargs):
            events.append("coords")
            return super().write(value, **kwargs)

    if batch:
        path = tmp_path / "job.xyz"
        path.write_text("1\nHe\nHe 0 0 0\n")
        source = AutoParser(path, n_jobs=1)
        options = {"output_dir": tmp_path, "n_jobs": 1}
    else:
        source = _Frame()
        options = {"file_path": tmp_path / "job"}
    registry = Registry(autoload_defaults=False)
    _install(registry, "choice", Primary, priority=30)
    _install(registry, "choice", Fallback)
    monkeypatch.setattr(codec_registry, "default_registry", registry)
    checked = source.check_export("choice", **options)
    initial = checked.outcomes[0] if batch else checked
    assert events == ["prepare"] and initial.writer_modes == ("primary",)
    output = tmp_path / "job.custom"
    if stale:
        output.write_text("existing")
    result = source.format_transform(checked, return_report=True, write_to_disk=True)
    report = result.outcomes[0] if batch else result
    assert not (tmp_path / "job.graph").exists()
    assert report.writer_modes == ("custom",)
    assert report.output_paths == (str(output),)
    if stale:
        assert report.failure.code == "output_conflict" and output.read_text() == "existing"
        assert source.format_transform(checked, return_report=True, write_to_disk=True) == result
    else:
        assert report.ok
        assert output.read_text() == report.value and report.value.endswith(str(output))
        assert [n.fields for n in report.warnings] == [("custom_loss",)]
    preview = source.format_transform(checked)
    assert (preview[initial.file_path] if batch else preview).endswith(str(output))
    assert events == ["prepare", "graph", "coords"]


@pytest.mark.parametrize("phase", ["prepare", "render"])
def test_failed_fallback_reports_the_attempted_writer_and_its_path(monkeypatch, tmp_path, phase):
    from molop.io.codec_types import WriterPlan

    calls = []

    class Primary(_Custom):
        required_level = StructureLevel.GRAPH
        accepts_frame_data = True
        output_extension = "graph"
        writer_requirements = (WriterMode("primary", ()),)

        def write(self, value, **kwargs):
            calls.append("primary")
            raise ConversionError("try coordinates")

    class Fallback(_Custom):
        def prepare(self, value, **kwargs):
            calls.append("prepare")
            if phase == "prepare":
                raise ValueError("invalid input")

            def render():
                calls.append("render")
                raise ValueError("failed to render")

            return WriterPlan(render)

    registry = Registry(autoload_defaults=False)
    _install(registry, "choice", Primary, priority=30)
    _install(registry, "choice", Fallback)
    monkeypatch.setattr(codec_registry, "default_registry", registry)
    frame = _Frame()
    path = tmp_path / "job"
    options = {"write_to_disk": True, "return_report": True}
    direct = frame.format_transform("choice", file_path=path, **options)
    assert direct.writer_modes == ("custom",) and not direct.ok
    assert direct.output_paths == (str(tmp_path / "job.custom"),)
    calls.clear()
    check = frame.check_export("choice", file_path=path)
    assert check.ok and check.writer_modes == ("primary",) and calls == ["prepare"]
    for _ in range(2):
        assert frame.format_transform(check, **options) == direct
    assert calls == (
        ["prepare", "primary"] if phase == "prepare" else ["prepare", "primary", "render"]
    )
    assert not list(tmp_path.iterdir())
