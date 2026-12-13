# CHARMM's and NAMD's files

Made by `make.sh` and `build.py`, beside them, on GitHub's machines
(`.github/workflows/written-by-others.yml`, 2026-12-13), as NAMD's people build a system: Trp-cage
(1L2Y's first model, from the PDB, its heavy atoms) built by psfgen 1.0.5 with CHARMM36m (the
MacKerell lab's files of July 2024), in TIP3P water with salt laid in by OpenMM 8.6.1 in a rhombic
dodecahedron: 2,790 atoms, of them 827 waters, 2 sodiums and 3 chlorides. OpenMM ran it with
CHARMM's own parameters for 5 ps, its energy brought down first; ParmEd 4.3.1 wrote the PSF again.

| file | what | written by |
|---|---|---|
| `trp-cage.psf.gz` | the system's topology, as NAMD reads it (x-plor: types by name), with CMAP | psfgen |
| `trp-cage-charmm.psf.gz` | the same, as CHARMM reads it: types by number, each −1, as CHARMM36 leaves them | psfgen |
| `trp-cage-parmed.psf.gz` | the same, in wider columns (`EXT`) | ParmEd |
| `trp-cage.pdb.gz` | where the atoms are, as psfgen placed them; residue names of four letters (`TIP3`) | psfgen |
| `trp-cage.coor` | the same, in NAMD's binary coordinates | psfgen |
| `trp-cage.dcd` | the run: a frame every picosecond, 5, with its box | OpenMM |

`tests/charmm.rs` reads them: the PSF over each file of coordinates, whoever wrote it, its atoms'
elements as CHARMM's types say, its segments as chains, its bonds those its atoms' distances show
but for a water's hydrogens. They are what those programs wrote of 1L2Y, and `make.sh` makes them
again, if not atom for atom: OpenMM lays in the water and the ions a little differently each time,
and the run is not the same twice. The PDB's data is free of all copyright restrictions (CC0 1.0); CHARMM's parameter files are
not kept here.
