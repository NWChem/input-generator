"""Basis-set specification parsing and NWChem rendering."""

from __future__ import annotations

from dataclasses import dataclass
from importlib import resources


class BasisError(ValueError):
    pass


@dataclass(frozen=True)
class Basis:
    """A basis set as the user typed it, classified into a family.

    Shorthand accepted: ``s``/``p`` for ``*``/``+`` in Pople names (``6-311ppGss``)
    and ``atz``/``datz`` for ``aug-cc-pvtz``/``d-aug-cc-pvtz``.
    """

    spec: str
    family: str  # "sto" | "pople" | "dunning" | "roos"
    library: str  # name passed to NWChem's `* library`

    @classmethod
    def parse(cls, spec: str) -> "Basis":
        if "sto" in spec:
            return cls(spec, "sto", spec)
        if "6-31" in spec:
            return cls(spec, "pople", spec.replace("s", "*").replace("p", "+"))
        if "cc-pv" in spec or "cc-pcv" in spec:
            return cls(spec, "dunning", spec)
        if len(spec) > 2 and spec[0] == "a" and spec[2] == "z":
            return cls(spec, "dunning", "aug-cc-pv" + spec[1] + "z")
        if len(spec) > 3 and spec[:2] == "da" and spec[3] == "z":
            return cls(spec, "dunning", "d-aug-cc-pv" + spec[2] + "z")
        if "roos" in spec and "dz" in spec:
            return cls(spec, "roos", spec)
        raise BasisError(f"<basis> = {spec} not recognized.")

    @property
    def has_ri(self) -> bool:
        return self.family == "dunning"

    @property
    def spherical(self) -> bool:
        return self.family in ("dunning", "roos")

    def ri_libraries(self) -> list[str]:
        lib = self.library
        if lib.startswith("cc"):
            return [f"{lib}-ri"]
        if lib.startswith("aug"):
            return [f"{lib[4:]}-ri", f"{lib}-ri_diffuse"]
        if lib.startswith("d-aug"):  # untested upstream
            return [f"{lib[6:]}-ri", f"{lib[3:]}-ri_diffuse", f"{lib}-ri_diffuse"]
        return []

    def render(self, ri: bool = False) -> str:
        if ri and not self.has_ri:
            raise BasisError(f"<basis> = {self.spec} does not have a corresponding RI basis.")
        if self.family == "roos":
            return (resources.files("nwinput") / "data" / "basis" / "roos-adz.nw").read_text()
        shape = "spherical" if self.spherical else "cartesian"
        out = f'basis "ao basis" {shape} noprint\n  * library {self.library}\nend\n\n'
        if ri:
            out += 'basis "ri-mp2 basis" spherical noprint\n'
            out += "".join(f"  * library {lib}\n" for lib in self.ri_libraries())
            out += "end\n\n"
        return out
