"""Lightweight codec exception definitions."""


class UnsupportedFormatError(ValueError):
    """Raised when no codec supports the requested format."""


class UnsupportedVersionError(UnsupportedFormatError):
    """A reader recognized the input, but cannot read its format version."""


class FormatMismatchError(ValueError):
    """Raised when a reader's fast format fingerprint does not match the input."""


class ParseError(ValueError):
    """Raised when a reader codec cannot parse input data."""


class ConversionError(ValueError):
    """Raised when converting between structure levels fails."""


class MissingExportData(ValueError):
    """The selected writer lacks required fields. Preserve normal ValueError handling."""

    def __init__(self, message: str, *fields: str, hint: str | None = None):
        super().__init__(message)
        self.fields = fields
        self.hint = hint


class MissingOptionalDependencyError(ImportError):
    """Raised when a codec requires an unavailable optional dependency."""
