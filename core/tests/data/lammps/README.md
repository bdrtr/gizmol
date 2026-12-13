# LAMMPS's files

Made by `make.sh`, beside them, on GitHub's machines (`.github/workflows/written-by-others.yml`,
2026-12-13), with LAMMPS of 22 July 2025 from conda-forge, of its example of a peptide in water
(`examples/peptide`, 2,004 atoms: 84 of a peptide and 640 waters, in real units), which `make.sh`
downloads and checks: LAMMPS read it, wrote it again, ran it as the example runs it for 200 steps,
then tilted its box and ran it on.

| file | what |
|---|---|
| `peptide.data.gz` | the example as `write_data` writes it: `Atoms # full`, with velocities, bonds, angles and the rest |
| `peptide.lammpstrj` | its run: `id type x y z` every 100 steps, 3 frames, the atoms in no order |
| `peptide-atom.lammpstrj` | its last step as the style atom writes it, in parts of the box (`xs ys zs`) |
| `tilted.data.gz` | the same in a box tilted by 4, 2 and 3 Å (`xy xz yz`) |
| `tilted.lammpstrj` | its run: `id mol type xu yu zu`, unwrapped, in order, 2 frames |
| `tilted-atom.lammpstrj` | its last step as the style atom writes it, in parts of the tilted box |

`tests/lammps.rs` reads them: each type's element from its mass, each molecule a residue, the
bonds the file lists, the dumps' atoms put in the order of their numbers and in the data file's
places, the tilted box as LAMMPS tilted it. They are what LAMMPS wrote, and `make.sh` makes them
again.
