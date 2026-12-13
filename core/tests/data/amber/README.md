# Amber's files

Made by `make.sh`, beside them, with AmberTools 26.0 from conda-forge, on GitHub's machines
(`.github/workflows/written-by-others.yml`, 2026-12-13): a peptide, Lys-Ala-Asp between an acetyl and an
N-methyl cap, with ff14SB; with one sodium and one chloride, in 434 TIP3P waters in a truncated
octahedron, 1360 atoms; minimised, then run for half a picosecond.

| file | what | written by |
|---|---|---|
| `alone.parm7`, `alone.rst7` | the peptide alone, in no box: its topology, and its coordinates as text | tleap |
| `peptide.parm7`, `peptide.rst7` | the same in water | tleap |
| `min.rst7` | minimised: a restart of text, with its time and box | sander |
| `md.nc` | the run: five frames in NetCDF (CDF-2), with velocities, times and boxes | sander |
| `md.ncrst` | where the run ended: a restart in NetCDF, of doubles | sander |
| `md.pdb.gz` | the run as cpptraj reads it, five models, to check gizmol against | cpptraj |

`tests/amber.rs` reads them. They are what those programs wrote of a sequence typed in `make.sh`, which
makes them again.
