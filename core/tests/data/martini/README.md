# Martini's files

Made by `make.sh`, beside them, on GitHub's machines (`.github/workflows/written-by-others.yml`,
2026-12-13), with the programs that Martini's people write: martinize2 of vermouth 0.15.0 mapped
ubiquitin (1UBQ, from the PDB) to Martini 3's beads, insane 1.2.0 solvated it and built a bilayer,
and GROMACS 2026.3 (conda-forge) wrote their run inputs, with Martini 3.0.0's force field as its
repository has it (marrink-lab/martini-forcefields, Apache-2.0).

| file | what |
|---|---|
| `ubiquitin.pdb` | ubiquitin's 166 beads, as martinize2 wrote them: no elements |
| `ubiquitin.itp` | its topology, by martinize2, with an elastic network; its head says the secondary structure DSSP found, a letter a residue |
| `water.gro.gz`, `water.top`, `water.tpr.gz` | ubiquitin in 1,927 beads of water, with 21 sodiums and 21 chlorides, 2,135 beads |
| `bilayer.gro.gz`, `bilayer.top`, `bilayer.tpr.gz` | 128 POPCs in two leaflets, in water with salt, 2,609 beads |

`tests/martini.rs` reads them: each bead its size and kind by its type, its bonds as the
topology lists them, and ubiquitin's backbone drawn as a cartoon.
