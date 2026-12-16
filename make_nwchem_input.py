#!/usr/bin/env python3
"""Compatibility entry point: ./make_nwchem_input.py <cluster> <method> <basis> <task>"""

import sys

from nwinput.cli import main

if __name__ == "__main__":
    sys.exit(main())
