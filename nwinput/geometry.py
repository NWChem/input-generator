"""Molecular geometries as data.

A geometry is an immutable ``Geometry`` of ``Atom`` objects.  Stored geometries
live in ``data/geometries/**/*.xyz`` (standard XYZ) with their NWChem-specific
metadata (units, symmetry, aliases, citation) in ``data/geometries/index.json``.
Synthetic geometries (e.g. a chain of N waters) are built by composing and
translating other geometries instead of being special-cased in the CLI.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, field, replace
from functools import lru_cache
from importlib import resources
from typing import Iterable, Iterator

BOHR_PER_ANGSTROM = 1.0 / 0.52917721067
_UNITS = {"angstrom": 1.0, "bohr": 0.52917721067}  # in angstrom


class UnknownGeometry(KeyError):
    def __str__(self) -> str:  # KeyError would repr() the message
        return str(self.args[0])


@dataclass(frozen=True)
class Atom:
    symbol: str
    x: float
    y: float
    z: float

    @property
    def xyz(self) -> tuple[float, float, float]:
        return (self.x, self.y, self.z)

    def translated(self, dx: float = 0.0, dy: float = 0.0, dz: float = 0.0) -> "Atom":
        return Atom(self.symbol, self.x + dx, self.y + dy, self.z + dz)


@dataclass(frozen=True)
class Geometry:
    atoms: tuple[Atom, ...]
    name: str = ""
    title: str = ""
    units: str = "angstrom"
    # Symmetry the stored coordinates require (e.g. "d2h" when only the unique
    # atoms are listed).  Such a geometry cannot be forced to C1.
    symmetry: str | None = None
    autosym: bool = False
    print_xyz: bool = False
    # False for synthetic geometries whose internal coordinates AUTOZ cannot build.
    autoz: bool = True
    citation: str | None = None
    # Point group of the structure, for information only (NWChem detects it itself).
    point_group: str | None = None

    def __post_init__(self):
        if self.units not in _UNITS:
            raise ValueError(f"units must be one of {sorted(_UNITS)}, got {self.units!r}")

    # -- container protocol -------------------------------------------------
    def __len__(self) -> int:
        return len(self.atoms)

    def __iter__(self) -> Iterator[Atom]:
        return iter(self.atoms)

    @property
    def formula(self) -> str:
        counts: dict[str, int] = {}
        for a in self.atoms:
            counts[a.symbol] = counts.get(a.symbol, 0) + 1
        return "".join(f"{s}{n if n > 1 else ''}" for s, n in sorted(counts.items()))

    # -- composition --------------------------------------------------------
    def translated(self, dx=0.0, dy=0.0, dz=0.0) -> "Geometry":
        return replace(self, atoms=tuple(a.translated(dx, dy, dz) for a in self.atoms))

    def __add__(self, other: "Geometry") -> "Geometry":
        if other.units != self.units:
            raise ValueError("cannot combine geometries with different units")
        return replace(self, atoms=self.atoms + other.atoms, name="", title="", citation=None)

    # -- I/O ----------------------------------------------------------------
    @classmethod
    def from_xyz(cls, text: str, **meta) -> "Geometry":
        lines = text.splitlines()
        try:
            n = int(lines[0])
        except (IndexError, ValueError):
            raise ValueError("XYZ: first line must be the atom count") from None
        body = [ln.split() for ln in lines[2:] if ln.strip()]
        if len(body) != n:
            raise ValueError(f"XYZ: header says {n} atoms, found {len(body)}")
        atoms = []
        for t in body:
            if len(t) != 4 or not re.fullmatch(r"[A-Za-z]{1,2}", t[0]):
                raise ValueError(f"XYZ: bad atom line {' '.join(t)!r}")
            atoms.append(Atom(t[0], float(t[1]), float(t[2]), float(t[3])))
        meta.setdefault("title", lines[1].strip() if len(lines) > 1 else "")
        return cls(tuple(atoms), **meta)

    def to_xyz(self) -> str:
        out = [str(len(self)), self.title]
        out += [f"{a.symbol:<2s} {a.x:15.10f} {a.y:15.10f} {a.z:15.10f}" for a in self.atoms]
        return "\n".join(out) + "\n"

    def to_nwchem(self, nosymmetry: bool = False) -> str:
        """Render as an NWChem ``geometry`` block (with trailing blank line)."""
        if nosymmetry and self.symmetry and self.symmetry.lower() != "c1":
            raise ValueError(
                f"geometry {self.name or '?'} is stored with {self.symmetry} symmetry "
                "(unique atoms only) and cannot be used with nosymmetry"
            )
        opts = ["geometry"]
        if self.print_xyz:
            opts += ["print", "xyz"]
        opts += ["units", self.units]
        if self.autosym:
            opts.append("autosym")
        if not self.autoz:
            opts.append("noautoz")
        lines = [" ".join(opts)]
        if nosymmetry:
            lines.append("  symmetry c1")
        elif self.symmetry:
            lines.append(f"  symmetry {self.symmetry}")
        lines += [f"  {a.symbol:<2s} {a.x:15.10f} {a.y:15.10f} {a.z:15.10f}" for a in self.atoms]
        lines.append("end")
        return "\n".join(lines) + "\n\n"


# -- registry ---------------------------------------------------------------

_DATA = resources.files("nwinput") / "data" / "geometries"


@lru_cache(maxsize=1)
def _index() -> dict[str, dict]:
    return json.loads((_DATA / "index.json").read_text())


@lru_cache(maxsize=1)
def _aliases() -> dict[str, str]:
    table = {}
    for name, entry in _index().items():
        for alias in entry.get("aliases", ()):
            table[alias] = name
    return table


def available() -> dict[str, str]:
    """Map of canonical geometry name -> title."""
    return {k: v["title"] for k, v in _index().items()}


def aliases() -> dict[str, str]:
    return dict(_aliases())


def water_monomer() -> Geometry:
    return get_geometry("w1")


def water_chain(n: int, spacing: float = 2.0) -> Geometry:
    """``n`` non-interacting-ish waters spaced ``spacing`` angstrom apart along y.

    A synthetic workload for scaling studies when no optimised cluster exists.
    """
    if n < 1:
        raise ValueError("need at least one water")
    mono = water_monomer()
    out = mono
    for i in range(1, n):
        out = out + mono.translated(dy=spacing * i)
    return replace(out, name=f"w{n}", title=f"{n} waters in a chain, {spacing} A apart", autoz=False)


def get_geometry(name: str) -> Geometry:
    """Look up a geometry by canonical name, alias, or ``w<N>`` for N waters."""
    key = name.lower()
    key = _aliases().get(key, key)
    entry = _index().get(key)
    if entry is not None:
        text = (_DATA / entry["file"]).read_text()
        return Geometry.from_xyz(
            text,
            name=key,
            title=entry["title"],
            units=entry.get("units", "angstrom"),
            symmetry=entry.get("symmetry"),
            autosym=entry.get("autosym", False),
            print_xyz=entry.get("print_xyz", False),
            citation=entry.get("citation"),
            point_group=entry.get("point_group"),
            autoz=entry.get("autoz", True),
        )
    m = re.fullmatch(r"w(\d+)", key)
    if m and int(m.group(1)) >= 1:
        return water_chain(int(m.group(1)))
    raise UnknownGeometry(
        f"unknown geometry {name!r}; known: {', '.join(sorted(_index()))} "
        "(or wN for a chain of N waters)"
    )
