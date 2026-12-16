"""Machine-dependent settings.

These used to be module-level globals edited in place.  They are now a frozen
dataclass so that a job's input is a pure function of (geometry, method, basis,
task, config).  Override them from a JSON file (``--config``) or ``--set k=v``.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, fields, replace
from pathlib import Path


@dataclass(frozen=True)
class MachineConfig:
    # Memory in MB per MPI process; roughly right for 4 GB/process.
    stack_mem: int = 8000
    heap_mem: int = 100
    global_mem: int = 8000

    # Do not store semidirect CCSD integrals on disk (CPU much faster than filesystem).
    nodisk: bool = False
    # OpenMP / OpenACC in semidirect CCSD(T); needs a binary built with the matching option.
    openmp: bool = False
    openacc: bool = True
    # Emit the CCSD + two (T) variants used for GPU benchmarking.
    gpubench: bool = True

    # RTDB and MOVECS go in permanent_dir (shared filesystem); scratch_dir is node-local.
    # Do not use /tmp on Cray or Blue Gene systems.
    permanent_dir: str = "."
    scratch_dir: str = "/tmp"

    # Force C1 symmetry in every geometry.
    nosymmetry: bool = False
    # Force the integral code to use SIMINT only.
    simint: bool = False

    @classmethod
    def from_json(cls, path: str | Path) -> "MachineConfig":
        return cls().updated(json.loads(Path(path).read_text()))

    def updated(self, values: dict) -> "MachineConfig":
        known = {f.name: f for f in fields(self)}
        bad = sorted(set(values) - set(known))
        if bad:
            raise ValueError(f"unknown config key(s): {', '.join(bad)}; valid: {', '.join(known)}")
        return replace(self, **values)

    def with_overrides(self, assignments: list[str]) -> "MachineConfig":
        """Apply ``key=value`` strings, coercing to the field's current type."""
        values = {}
        for item in assignments:
            key, sep, raw = item.partition("=")
            if not sep:
                raise ValueError(f"expected key=value, got {item!r}")
            current = getattr(self, key, None)
            if current is None:
                raise ValueError(f"unknown config key {key!r}")
            if isinstance(current, bool):
                if raw.lower() not in ("true", "false", "1", "0", "yes", "no"):
                    raise ValueError(f"{key} expects a boolean, got {raw!r}")
                values[key] = raw.lower() in ("true", "1", "yes")
            else:
                values[key] = type(current)(raw)
        return self.updated(values)
