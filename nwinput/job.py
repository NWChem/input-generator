"""Assemble a complete NWChem input from its parts."""

from __future__ import annotations

from dataclasses import dataclass, field

from .basis import Basis, BasisError
from .config import MachineConfig
from .geometry import Geometry
from .methods import Method, MethodError


class JobError(ValueError):
    pass


def normalize_task(task: str) -> str:
    if "opt" in task:
        return "optimize"
    if "freq" in task:  # also accepts "frequency"
        return "freq"
    return task


@dataclass(frozen=True)
class Job:
    geometry: Geometry
    method: Method
    basis: Basis
    task: str  # as typed by the user; used for the file name
    config: MachineConfig = field(default_factory=MachineConfig)
    # What the user called the system (e.g. an alias like "w6"); defaults to the geometry's name.
    label: str = ""

    def __post_init__(self):
        # Fail before anything is written.
        if normalize_task(self.task) == "freq" and self.method.has_numerical_hessian_only:
            raise JobError("Numerical second derivatives are bad. I will not let you do this.")
        if self.method.needs_ri_basis and not self.basis.has_ri:
            raise BasisError(f"<basis> = {self.basis.spec} does not have a corresponding RI basis.")
        if self.config.nosymmetry and self.geometry.symmetry and self.geometry.symmetry.lower() != "c1":
            raise JobError(
                f"geometry {self.geometry.name} requires {self.geometry.symmetry} symmetry "
                "and cannot be used with nosymmetry"
            )

    @property
    def system(self) -> str:
        return self.label or self.geometry.name

    @property
    def name(self) -> str:
        """Used for the file name, the NWChem ``start`` name and MOVECS files."""
        return f"{self.system}_{self.method.file_label}_{self.basis.spec}_{self.task}"

    @property
    def filename(self) -> str:
        return self.name + ".nw"

    @property
    def warnings(self) -> list[str]:
        out = []
        if self.method.unrecognized_functional:
            out.append(f"<method> = {self.method.spec} not recognized.  It is being treated as a DFT functional.")
        return out

    def render(self) -> str:
        cfg, task = self.config, normalize_task(self.task)
        parts = [
            "echo\n\n",
            f"start {self.name}\n\n",
            f"memory stack {cfg.stack_mem} mb heap {cfg.heap_mem} mb global {cfg.global_mem} mb noverify\n\n",
            f"permanent_dir {cfg.permanent_dir}\n",
            f"scratch_dir {cfg.scratch_dir}\n\n",
            self.geometry.to_nwchem(nosymmetry=cfg.nosymmetry),
            self.basis.render(ri=self.method.needs_ri_basis),
        ]
        if cfg.simint:
            parts.append("".join(f"set int:cando_{k} F\n" for k in ("sp", "nw", "txs", "hnd")) + "\n")
        if task in ("optimize", "freq"):
            parts.append("driver\n  maxiter 100\n  #tight # this is very hard to achieve\n  clear\nend\n\n")
        parts.append(self.method.render(self.system, self.basis.spec, task, cfg))
        return "".join(parts)
