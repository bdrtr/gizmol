# gizmol

A molecular viewer for researchers, built on the [Gizmo](https://github.com/bdrtr/Gizmo) engine.

```bash
cargo run --release -- path/to/structure.pdb   # a structure or a trajectory
cargo run --release                            # benzene, built in
```

- **XYZ**, single- or multi-frame: what every quantum-chemistry and MD code can write (ORCA,
  xtb, CP2K, ASE, GROMACS `trjconv`, LAMMPS `dump xyz`…). Symbols, atomic numbers and labels
  like `C12` are read; extra columns are ignored.
- **PDB**: `ATOM`/`HETATM` with the element from columns 77–78 (or, in older files, from the atom
  name), `MODEL`s as frames, `CONECT` bonds, the first alternate location of a disordered atom.
- **mmCIF** (PDBx), the wwPDB's archive format and the only one for the largest structures:
  `_atom_site` (models as frames, the first alternate location), `_struct_conn` bonds — covalent
  links, disulfides, metal coordination — and the title. A 59,000-atom entry reads in 0.2 s.
- **Bonds** from distances — closer than the covalent radii's sum plus 0.45 Å, the criterion Jmol
  and Open Babel use — and those the file states. Taken from the first frame and kept.
- **Styles**: ball and stick, space filling, licorice (keys 1–3). CPK colours (Jmol's palette).
- **Trajectories**: space plays at 30 frames/s, ←/→ step, Home/End jump.
- **Live**: the file is watched and read again when it changes; at the last frame the view
  follows new ones — point gizmol at the output of a running simulation. A file that cannot be
  read (half-written, broken) is refused with its line number, and the last good one stays.
- **Large structures**: every ball and every stick is a copy in one of two instance sets, so a
  frame costs the GPU's triangles and nothing per atom; their meshes get coarser past a triangle
  budget. A 59,000-atom entry (1AON) opens in under 2 s and turns at ~75 frames/s on a laptop
  (RTX 3050).
- **Picking and measuring**: a click picks the atom under the cursor — marked with a halo drawn
  over everything and a number — and the HUD names it: element, atom, residue, number and chain
  as the PDB or mmCIF file has them (the authors' numbering), its number in the file and its
  position. Two atoms give their distance, three the angle at the second, four the dihedral
  angle (IUPAC's sign), each in the frame shown, so a trajectory's measurement is followed as it
  plays. A picked atom clicked again is let go; a click on nothing or Esc lets them all go.
- Drag to turn, wheel to zoom, R to reset the view.

Element data covers hydrogen to curium: covalent radii from Cordero et al. 2008; van der Waals
radii from Bondi 1964, then Mantina et al. 2009, then Alvarez 2013; colours from Jmol. An element
missing a value is drawn with a stand-in and named on screen.

## Building

Rust 1.96 or later. On Linux, first install `libasound2-dev libudev-dev pkg-config
libwayland-dev libxkbcommon-dev` (Debian/Ubuntu names). The engine is fetched at its released
tag.

```bash
cargo test --release --workspace   # gizmol-core: elements, formats, bonds, styles
cargo run --release -- --test      # the viewer driven without a window
```

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md): how the code is laid out, and how to add a file format,
a drawing style or a key — usually one module and one line in a list.

## Licence

MIT OR Apache-2.0, at your option.
