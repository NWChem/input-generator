"""Command-line interface."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from .basis import Basis, BasisError
from .citations import citation_for
from .config import MachineConfig
from .geometry import UnknownGeometry, aliases, available, get_geometry
from .job import Job, JobError
from .methods import Method, MethodError

EPILOG = """\
<method> can be pbe0, b3lyp or other supported functional represented by a single string
    d-hfx      - direct SCF using the DFT module
    d-scf      - direct SCF using the SCF module
    sd-scf     - semidirect SCF using the SCF module
    d-mp2      - direct MP2
    sd-mp2     - semidirect MP2
    ri-mp2     - resolution-of-identity MP2 (must use Dunning basis)
    "rccsd(t)" - partial-direct RHF-CCSD(T) (does not use point-group symmetry)
    "ccsd(t)"  - canonical ROHF-CCSD(T) via TCE (exploits D2h and subgroups thereof)
    <r>ccsd-t  - same as above but avoids parentheses in file names
    <tce>      - any method with cc, mbpt or cis in the name is treated as a TCE method

<basis> can be 6-31[1][++]G[**] and [aug-]cc-p[c]v[*]z
    (where s = * and p = + because otherwise input files are awkward to handle)
    Pople basis sets have no predefined RI basis, so ri-mp2 requires a Dunning basis.

<task> can be energy, optimize, frequency, etc.
"""


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="make_nwchem_input.py",
        description="Generate an NWChem input file.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("cluster", nargs="?", help="geometry name (see --list), or wN for N waters")
    p.add_argument("method", nargs="?")
    p.add_argument("basis", nargs="?")
    p.add_argument("task", nargs="?")
    p.add_argument("--list", action="store_true", help="list available geometries and exit")
    p.add_argument("-o", "--output-dir", type=Path, default=Path("."), help="where to write the .nw file")
    p.add_argument("--stdout", action="store_true", help="print the input instead of writing a file")
    p.add_argument("--config", type=Path, help="JSON file overriding machine settings")
    p.add_argument("--set", dest="overrides", action="append", default=[], metavar="KEY=VALUE",
                   help="override one machine setting, e.g. --set stack_mem=4000 (repeatable)")
    p.add_argument("--no-symmetry", action="store_true", help="shorthand for --set nosymmetry=true")
    p.add_argument("--citations", action="store_true", help="print the citation required by the geometry")
    return p


def _list_geometries() -> None:
    alias_of: dict[str, list[str]] = {}
    for a, target in aliases().items():
        alias_of.setdefault(target, []).append(a)
    for name, title in available().items():
        extra = f"  (alias: {', '.join(alias_of[name])})" if name in alias_of else ""
        print(f"{name:10s} {title}{extra}")
    print("wN         N waters in a chain, for any N not listed")


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.list:
        _list_geometries()
        return 0
    if None in (args.cluster, args.method, args.basis, args.task):
        parser.print_usage(sys.stderr)
        parser.exit(2, "error: <cluster> <method> <basis> <task> are all required\n")

    try:
        cfg = MachineConfig.from_json(args.config) if args.config else MachineConfig()
        if args.no_symmetry:
            cfg = cfg.updated({"nosymmetry": True})
        cfg = cfg.with_overrides(args.overrides)
        job = Job(get_geometry(args.cluster), Method.parse(args.method),
                  Basis.parse(args.basis), args.task, cfg, label=args.cluster)
        text = job.render()
    except (UnknownGeometry, BasisError, MethodError, JobError, ValueError, OSError) as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1

    for w in job.warnings:
        print(f"WARNING: {w}", file=sys.stderr)
    if args.citations and (c := citation_for(job.geometry.citation)):
        print(c, file=sys.stderr)

    if args.stdout:
        sys.stdout.write(text)
    else:
        (args.output_dir / job.filename).write_text(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
