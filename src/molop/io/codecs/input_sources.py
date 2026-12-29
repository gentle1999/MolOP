"""Compose the geometry safeguards declared by the built-in molecular input codecs."""

from types import MappingProxyType

from molop.io.codecs.catalog import builtin_declarations
from molop.io.logic.qm._writer_data import InputSource


INPUT_SOURCES: tuple[InputSource, ...] = builtin_declarations("input._source", "SOURCE")
NEW_JOB_FIELDS: tuple[str, ...] = tuple(
    key for source in INPUT_SOURCES for key in source.new_job_fields
)
NEW_JOB_NON_NULL_FIELDS: tuple[str, ...] = tuple(
    key for source in INPUT_SOURCES for key in source.new_job_non_null_fields
)
METHOD_ALIASES = MappingProxyType(
    {alias: name for source in INPUT_SOURCES for alias, name in source.method_aliases}
)
