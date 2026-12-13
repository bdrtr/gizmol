# GROMACS's files

Made by `make.sh`, beside them, on GitHub's machines (`.github/workflows/written-by-others.yml`,
2026-12-13), with GROMACS from conda-forge and bioconda: the systems once, by GROMACS 2026.3, then
their run inputs by eleven versions, as the file has changed with them.

| system | what | its run inputs |
|---|---|---|
| `water.gro`, `water.top` | Lys-Ala-Asp, its heavy atoms from `../amber/md.pdb.gz`, built anew by pdb2gmx with AMBER99SB-ILDN; with a sodium and a chloride in 216 TIP3P waters in a rhombic dodecahedron, 697 atoms; its bonds to hydrogens constraints, its waters held by SETTLE | `*-water.tpr.gz` |
| `vacuum.gro`, `vacuum.top` | the same peptide with CHARMM27, alone in a cube: CMAP's grids | `*-vacuum.tpr.gz` |
| `beads.gro`, `beads.top` | the peptide in six beads and twenty beads of water, written in `make.sh`: no elements; bonds, a constraint, and an angle bent as Martini's are | `*-beads.tpr.gz` |

| version | the file's version | its generation | |
|---|---|---|---|
| 4.6.5 | 83 | 24 | (bioconda; no beads, whose angle came in GROMACS 5) |
| 2018.6 | 112 | 26 | (bioconda) |
| 2019.6 | 116 | 26 | the last in XDR throughout |
| 2020.6 | 119 | 27 | (bioconda) the first with GROMACS's own serialiser after its head |
| 2021.3 | 122 | 28 | (bioconda) |
| 2022.4 | 127 | 28 | |
| 2023.4 | 129 | 28 | |
| 2024.5 | 134 | 28 | |
| 2025.4 | 137 | 28 | |
| 2026.3 | 138 | 29 | |
| 2026.3-double | 138 | 29 | in double precision |

`tests/gromacs.rs` reads them, against the `.gro` each was made of and the bonds its `.top` lists.
`make.sh systems` makes the systems again, `make.sh tpr NAME` their run inputs.
