"""Electronic-structure methods and the NWChem input sections each one needs.

``Method.parse`` classifies the user's method string once; everything after
that dispatches on ``Method.family`` instead of re-testing substrings.
"""

from __future__ import annotations

from dataclasses import dataclass

from .config import MachineConfig


class MethodError(ValueError):
    pass


KNOWN_FUNCTIONALS = ("b3lyp", "pbe0", "hfx")
# Methods whose SCF reference is direct; every other SCF-based method is semidirect.
DIRECT_SCF_REFERENCE = ("d-scf", "d-mp2")


@dataclass(frozen=True)
class Method:
    spec: str
    family: str  # "scf" | "mp2" | "rccsd" | "tce" | "dft"

    @classmethod
    def parse(cls, spec: str) -> "Method":
        # Order matters: "rccsd" contains "cc", so it must be tested before TCE.
        if "scf" in spec:
            family = "scf"
        elif "mp2" in spec:
            family = "mp2"
        elif "rccsd" in spec:
            family = "rccsd"
        elif "cc" in spec or "mbpt" in spec or "cis" in spec:
            family = "tce"
        else:
            family = "dft"
        m = cls(spec, family)
        if family == "mp2" and spec not in _MP2_TASKS:
            raise MethodError(f"unknown MP2 variant {spec!r}; use one of: {', '.join(_MP2_TASKS)}")
        return m

    # -- naming -------------------------------------------------------------
    @property
    def file_label(self) -> str:
        """Method name safe for file names (no parentheses)."""
        return self.spec.replace("(t)", "-t")

    @property
    def nwchem_name(self) -> str:
        """e.g. rccsd(t)/rccsd-t -> ccsd(t)."""
        return self.spec.replace("r", "").replace("-t", "(t)")

    @property
    def has_numerical_hessian_only(self) -> bool:
        return self.family in ("mp2", "rccsd", "tce")

    @property
    def needs_ri_basis(self) -> bool:
        return self.spec == "ri-mp2"

    @property
    def functional(self) -> str:
        """DFT functional name; ``d-hfx`` (documented as direct HF exchange) is ``hfx``."""
        return "hfx" if self.spec == "d-hfx" else self.spec

    @property
    def unrecognized_functional(self) -> bool:
        return self.family == "dft" and self.functional not in KNOWN_FUNCTIONALS

    # -- rendering ----------------------------------------------------------
    def render(self, geom_name: str, basis_spec: str, task: str, cfg: MachineConfig) -> str:
        return _RENDERERS[self.family](self, geom_name, basis_spec, task, cfg)


# -- section builders --------------------------------------------------------

def scf_block(method_spec: str, geom_name: str, basis_spec: str, cfg: MachineConfig,
              guess_mos: bool = False) -> str:
    out = "scf\n"
    if method_spec in DIRECT_SCF_REFERENCE:
        out += "  direct\n"
    else:
        # semidirect cache input uses units of words (1 word = 8 bytes).
        out += f"  semidirect memsize {cfg.stack_mem * 100000} filesize 0\n"
    out += "  singlet\n  rhf\n  thresh 1e-7\n  maxiter 100\n"
    if guess_mos:
        out += f"  vectors input atomic output {geom_name}_scf_{basis_spec}.movecs\n"
    out += '  noprint "final vectors analysis" "final vector symmetries"\nend\n\n'
    return out


def dft_block(functional: str, geom_name: str, basis_spec: str, read_mos: bool = True) -> str:
    out = "dft\n  direct\n"
    if functional == "hfx":
        out += "  xc HFexch\n"
    else:
        out += f"  xc {functional}\n"
        # Not the default grid, but water clusters may need it for convergence.
        out += "  grid fine\n"
    out += "  iterations 100\n"
    if read_mos:
        out += f"  vectors input {geom_name}_scf_{basis_spec}.movecs\n"
    else:
        out += "  vectors input atomic\n"
    out += '  noprint "final vectors analysis" "final vector symmetries"\nend\n\n'
    return out


def _mp2_block() -> str:
    # scratchdisk is in MB; 8 GB is the most one should use on most machines.
    return "mp2\n  freeze atomic\n  scratchdisk 8192\nend\n\n"


def _ccsd_block(cfg: MachineConfig) -> str:
    out = "ccsd\n  freeze atomic\n  thresh 1e-6\n  maxiter 100\n"
    # Regenerating integrals can beat reading them from disk on fast CPUs.
    out += "  nodisk\n" if cfg.nodisk else "  #nodisk\n"
    out += "end\n\n"
    if not cfg.gpubench:
        out += "#set ccsdt:memlimit 8000\n\n#set ccsd:converged T\n\n"
        if cfg.openacc:
            out += "set ccsd:use_ccsd_omp F\nset ccsd:use_trpdrv_openacc T\n\n"
        elif cfg.openmp:
            out += "set ccsd:use_ccsd_omp T\nset ccsd:use_trpdrv_omp T\n\n"
        else:
            out += "set ccsd:use_ccsd_omp F\nset ccsd:use_trpdrv_omp T\n\n"
    return out


def _tce_block(method_spec: str, nwchem_name: str) -> str:
    out = f"tce\n  freeze atomic\n  scf           \n  {nwchem_name}\n  thresh 1e-6\n  maxiter 100\n"
    if method_spec in ("ccsd", "ccsd(t)", "ccsd-t"):
        out += "  2eorb         \n  2emet 13      \n"
    out += "  attilesize 40\n"
    triples = method_spec in ("ccsd(t)", "ccsd-t", "mp4sdq(t)")
    out += f"  tilesize {16 if triples else 32}\n"
    out += "end\n\nset tce:nts T\n\nset tce:xmem 1000\n\n"
    return out


# -- per-family renderers ----------------------------------------------------

_MP2_TASKS = {"d-mp2": "direct_mp2", "sd-mp2": "mp2", "ri-mp2": "rimp2"}


def _scf(m, g, b, task, cfg):
    out = scf_block(m.spec, g, b, cfg)
    if task == "freq":
        return out + "task scf optimize\ntask scf freq\n\n"
    return out + f"task scf {task}\n\n"


def _mp2(m, g, b, task, cfg):
    return scf_block(m.spec, g, b, cfg) + _mp2_block() + f"task {_MP2_TASKS[m.spec]} {task}\n\n"


def _rccsd(m, g, b, task, cfg):
    out = scf_block(m.spec, g, b, cfg) + _ccsd_block(cfg)
    if cfg.gpubench:
        out += (
            "task ccsd energy\n\n"
            "set ccsdt:memlimit 8000\nset ccsd:converged T\nset ccsd:use_ccsd_omp F\n"
            "set ccsd:use_trpdrv_omp F\nset ccsd:use_trpdrv_openacc T\n\n"
            "task ccsd(t) energy\n\n"
            "set ccsdt:memlimit 8000\nset ccsd:converged T\nset ccsd:use_ccsd_omp F\n"
            "set ccsd:use_trpdrv_omp T\nset ccsd:use_trpdrv_openacc F\n\n"
            "task ccsd(t) energy\n\n"
        )
    else:
        out += f"task {m.nwchem_name} {task}\n\n"
    return out


def _tce(m, g, b, task, cfg):
    return scf_block(m.spec, g, b, cfg) + _tce_block(m.spec, m.nwchem_name) + f"task tce {task}\n\n"


def _dft(m, g, b, task, cfg):
    # A direct SCF first provides the starting MOs; almost always a good idea.
    out = scf_block("d-scf", g, b, cfg, guess_mos=True) + "task scf energy ignore\n\n"
    out += dft_block(m.functional, g, b, read_mos=True)
    if task == "freq":
        return out + "task dft optimize\ntask dft freq\n\n"
    return out + f"task dft {task}\n\n"


_RENDERERS = {"scf": _scf, "mp2": _mp2, "rccsd": _rccsd, "tce": _tce, "dft": _dft}
