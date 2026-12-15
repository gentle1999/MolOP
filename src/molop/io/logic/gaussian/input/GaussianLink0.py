from __future__ import annotations

from pint.facets.plain import PlainQuantity
from pydantic import Field

from molop.io.base_models.Bases import BaseDataClassWithUnit
from molop.io.logic.gaussian.input.GaussianInputPatterns import g16_input_patterns
from molop.unit import atom_ureg


_CPU_COUNT_KEYS = {"nproc", "nprocs", "nprocshared"}


class GaussianLink0Command(BaseDataClassWithUnit):
    key: str = Field(description="Gaussian Link0 keyword key")
    value: str | None = Field(description="Gaussian Link0 keyword value")

    def _render(self, **kwargs) -> str:
        return f"%{self.key}={self.value}\n" if self.value is not None else f"%{self.key}\n"

    def memory_request(self) -> PlainQuantity | None:
        if self.key.lower() != "mem" or not self.value:
            return None
        match = g16_input_patterns.LINK0_MEMORY.match(self.value.strip())
        if match is None:
            return None
        # Gaussian counts binary multiples of bytes or eight-byte words.
        prefix = match.group("prefix")
        unit = f"{prefix[0].upper()}iB" if prefix else "B"
        size = atom_ureg.Quantity(float(match.group("amount")), unit)
        # A bare %Mem count is in words.
        return size * 8 if (match.group("unit") or "W").upper() == "W" else size

    def cpu_request(self) -> int | None:
        if not self.value:
            return None
        key = self.key.lower()
        if key == "cpu":
            intervals = []
            for item in self.value.split(","):
                first, separator, last = item.partition("-")
                first, last = first.strip(), last.strip()
                if not first.isdecimal() or (separator and not last.isdecimal()):
                    return None
                start, stop = int(first), int(last if separator else first)
                intervals.append((min(start, stop), max(start, stop)))
            # Count overlapping affinity ranges once without expanding CPU IDs.
            count, previous = 0, -1
            for start, stop in sorted(intervals):
                count += max(0, stop - max(previous, start - 1))
                previous = max(previous, stop)
            return count
        if key in _CPU_COUNT_KEYS and self.value.strip().isdecimal():
            return int(self.value) or None
        return None

    def shared_memory_cpu_value(self) -> str | None:
        if self.key.lower() != "nprocshared" or self.value is None:
            return None
        return self.value.strip()


class GaussianLink0Commands(BaseDataClassWithUnit):
    link0_keywords: list[GaussianLink0Command] = Field(
        default_factory=list, description="Gaussian Link0 keywords"
    )

    @classmethod
    def from_dict(cls, data: dict[str, str | None]) -> GaussianLink0Commands:
        link0_keywords: list[GaussianLink0Command] = []
        for key, value in data.items():
            link0_keywords.append(GaussianLink0Command(key=key.removeprefix("%"), value=value))
        return cls(link0_keywords=link0_keywords)

    @classmethod
    def from_str(cls, data: str) -> GaussianLink0Commands:
        from molop.io.logic.gaussian.input.GaussianInputParsing import (
            parse_gjf_link0_commands,
        )

        return parse_gjf_link0_commands(data)

    def _render(self, **kwargs) -> str:
        return "".join([link0._render() for link0 in self.link0_keywords])

    def explicit_memory_request(self) -> PlainQuantity | None:
        for link0 in self.link0_keywords:
            if (memory_request := link0.memory_request()) is not None:
                return memory_request
        return None

    def memory_request(self) -> PlainQuantity | None:
        if any(command.key.lower() == "mem" for command in self.link0_keywords):
            return self.explicit_memory_request()
        return atom_ureg.Quantity("800MiB")

    def explicit_cpu_request(self) -> int | None:
        for link0 in self.link0_keywords:
            if (cpu_request := link0.cpu_request()) is not None:
                return cpu_request
        return None

    def cpu_request(self) -> int | None:
        if any(command.key.lower() in _CPU_COUNT_KEYS | {"cpu"} for command in self.link0_keywords):
            return self.explicit_cpu_request()
        return 1

    def shared_memory_cpu_value(self) -> str | None:
        for link0 in self.link0_keywords:
            if (value := link0.shared_memory_cpu_value()) is not None:
                return value
        return None

    def shared_memory_cpu_render_line(self) -> str | None:
        nproc = self.shared_memory_cpu_value()
        if nproc is None:
            return None
        return (
            f" Will use up to {int(nproc):4d} processors via shared memory."
            if nproc.isdigit()
            else " Will use up to shared-memory processors."
        )

    def add_link0_keyword(self, key: str, value: str | None = None) -> None:
        self.link0_keywords.append(GaussianLink0Command(key=key, value=value))


def render_gaussian_link0_shared_memory_line(raw_link0: str) -> str | None:
    return GaussianLink0Commands.from_str(raw_link0).shared_memory_cpu_render_line()


GJFLink0 = GaussianLink0Command
GJFLink0Commands = GaussianLink0Commands
