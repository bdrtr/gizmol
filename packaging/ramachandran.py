#!/usr/bin/env python3
"""Writes how often each pair of backbone angles is seen, for core/src/ramachandran.rs.

    python3 packaging/ramachandran.py FOLDER > core/src/ramachandran/top8000.bin.gz

FOLDER has the rama8000-*.data of the Richardson Lab's Top8000 (Top8000/Top8000_ramachandran_pct_contour_grids
in https://github.com/rlabduke/reference_data, CC BY 4.0). Each is a grid of 180 by 180 places, two degrees
apart: the share of well-resolved residues of a kind that are somewhere rarer. They are kept in the order of
KINDS, phi after phi, each a whole number of two bytes, the lowest first: 0 for none, else its logarithm,
from 1 for 1e-7 to 65535 for 1, which is it to one part in eight thousand.
"""

import gzip
import math
import pathlib
import struct
import sys

KINDS = ["general-noGPIVpreP", "ileval-nopreP", "prepro-noGP", "gly-sym", "transpro", "cispro"]
LEAST = 1e-7


def grid(path):
    places = [0] * (180 * 180)
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        phi, psi, share = map(float, line.split())
        row, column = (round((angle + 179) / 2) for angle in (phi, psi))
        code = 0
        if share > 0:
            code = 1 + round(65534 * (1 - math.log(share) / math.log(LEAST)))
        assert share == 0 or 1 <= code <= 65535, (path, line)
        places[row * 180 + column] = code
    return struct.pack(f"<{len(places)}H", *places)


folder = pathlib.Path(sys.argv[1])
grids = b"".join(grid(folder / f"rama8000-{kind}.data") for kind in KINDS)
sys.stdout.buffer.write(gzip.compress(grids, 9, mtime=0))
