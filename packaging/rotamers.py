#!/usr/bin/env python3
"""Writes how often side chains are bent each way, for core/src/rotamers.rs.

    python3 packaging/rotamers.py FOLDER > core/src/rotamers/top8000.bin.gz

FOLDER has the rota8000-*.data of the Richardson Lab's Top8000 (Top8000/Top8000_rotamer_pct_contour_grids in
https://github.com/rlabduke/reference_data, CC BY 4.0). Each is a grid over the angles of a side chain, of one
to four of them: the share of well-resolved residues of a kind that are bent some rarer way. Every share of a
grid is a count out of one whole number, so they are kept as they are: for each of KINDS that whole number and
then its counts, the last angle the fastest, seven bits to a byte with the lowest first, and the eighth bit set
where more of the number follows.
"""

import gzip
import pathlib
import sys

KINDS = "arg asn asp cys gln glu his ile leu lys met phetyr pro ser thr trp val".split()


def number(value):
    out = bytearray()
    while value > 127:
        out.append(value & 127 | 128)
        value >>= 7
    out.append(value)
    return out


def grid(path):
    spans, places, shares = [], [], {}
    for line in path.read_text().splitlines():
        if line.startswith("#   x"):
            low, high, count, wraps = line.split(":")[1].split()
            assert float(low) == 0 and wraps == "true", (path, line)
            spans.append(float(high))
            places.append(int(count))
        elif not line.startswith("#"):
            *angles, share = map(float, line.split())
            at = 0
            for angle, span, count in zip(angles, spans, places):
                at = at * count + int(angle / span * count)
            assert at not in shares, (path, line)
            shares[at] = share
    count = 1
    for of_it in places:
        count *= of_it
    whole = round(1 / min(share for share in shares.values() if share > 0))
    counts = [0] * count
    for at, share in shares.items():
        counts[at] = round(share * whole)
        assert abs(share * whole - counts[at]) < 0.01, (path, at, share)
    assert 0.999 * whole < max(counts) <= whole, path
    print(path.name, places, spans, "of", whole, file=sys.stderr)
    return b"".join(map(number, [whole, *counts]))


folder = pathlib.Path(sys.argv[1])
grids = b"".join(grid(folder / f"rota8000-{kind}.data") for kind in KINDS)
sys.stdout.buffer.write(gzip.compress(grids, 9, mtime=0))
