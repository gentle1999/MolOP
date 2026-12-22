"""Accepted reaction-path steps and potential-energy scan points."""

from __future__ import annotations

from typing import Annotated, Any, ClassVar, Literal

from pint._typing import UnitLike
from pint.facets.plain import PlainQuantity
from pydantic import Field, field_serializer

from molop.io.base_models.Bases import BaseDataClassWithUnit
from molop.io.base_models.summary import SummaryDict, summary_column, summary_item
from molop.unit import atom_ureg


class ScanCoordinate(BaseDataClassWithUnit):
    """A requested scan axis. Atom indices follow the zero-based source geometry."""

    kind: str = Field(description="Distance, angle, dihedral or a compound coordinate")
    atom_indices: tuple[Annotated[int, Field(ge=0)], ...] = Field(min_length=2)
    start: PlainQuantity
    stop: PlainQuantity
    increment: PlainQuantity
    force_constant: float | None = Field(default=None, description="Restraint in source units")
    source_keyword: str

    @field_serializer("start", "stop", "increment", when_used="json")
    def _serialize_limit(self, value: PlainQuantity) -> dict[str, float | str]:
        """Keep physical units in the JSON evidence attached to the source job."""
        return {"value": float(value.magnitude), "unit": str(value.units)}


class _PathPoint(BaseDataClassWithUnit):
    default_units: ClassVar[dict[str, UnitLike]] = {"energy": atom_ureg.hartree}
    set_default_units: ClassVar[bool] = True

    step: int = Field(ge=1, description="One-based step within the scan or IRC direction")
    energy: PlainQuantity | None = Field(default=None, description="Energy in the path report")
    converged: bool | None = Field(default=None, description="Explicit convergence at this step")


class IRCPoint(_PathPoint):
    """Distances and gradient norms use atomic units of the reported coordinate system."""

    kind: Literal["irc"] = "irc"
    direction: Literal[-1, 1] | None = Field(default=None, description="Sign of the initial mode")
    coordinate_system: str | None = None
    gradient_norm: float | None = Field(default=None, ge=0)
    displacement: float | None = Field(default=None, ge=0, description="Distance from the TS")
    path_length: float | None = Field(default=None, ge=0, description="Cumulative distance")

    def to_summary_dict(self, **kwargs: Any) -> SummaryDict:
        return {
            summary_column("IRC", "Step"): self.step,
            summary_column("IRC", "Direction"): self.direction,
            summary_column("IRC", "Coordinates"): self.coordinate_system,
            summary_column("IRC", "PathLength", "a.u."): self.path_length,
            summary_column("IRC", "Displacement", "a.u."): self.displacement,
            summary_column("IRC", "GradientNorm", "a.u."): self.gradient_norm,
            summary_column("IRC", "Converged"): self.converged,
        }


class ScanPoint(_PathPoint):
    """One reported grid point, with values in the order of the requested axes."""

    kind: Literal["scan"] = "scan"
    values: tuple[PlainQuantity | float, ...] = Field(
        min_length=1, description="Reported scan values. Bare numbers have unknown units."
    )
    actual_values: tuple[PlainQuantity, ...] = Field(
        default=(), description="Measured constraint values, when all axes can be matched"
    )

    def to_summary_dict(self, **kwargs: Any) -> SummaryDict:
        data: SummaryDict = {
            summary_column("Scan", "Step"): self.step,
            summary_column("Scan", "Converged"): self.converged,
        }
        for name, values in (("Value", self.values), ("Actual", self.actual_values)):
            for idx, value in enumerate(values, 1):
                if item := summary_item("Scan", f"{name}{idx}", value):
                    data[item[0]] = item[1]
        return data


PathPoint = Annotated[IRCPoint | ScanPoint, Field(discriminator="kind")]
