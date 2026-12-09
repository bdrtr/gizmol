# gizmol

A molecular viewer for researchers, built on the [Gizmo](https://github.com/bdrtr/Gizmo) engine.

```bash
cargo run --release -- path/to/structure.xyz   # a structure or a trajectory
cargo run --release                            # benzene, built in
```

- **XYZ files**, single- or multi-frame: the format every quantum-chemistry and MD code can
  write (ORCA, Gaussian via conversion, CP2K, ASE, GROMACS `trjconv`, LAMMPS `dump xyz`…).
  Symbols, atomic numbers and labels like `C12` are read; extra columns are ignored.
- **Ball-and-stick**, CPK colours (Jmol palette), balls a quarter of the van der Waals radius.
- **Bonds from distances**: bonded when closer than the covalent radii's sum plus 0.45 Å, the
  criterion Jmol and Open Babel use, found with a spatial hash (linear in atoms). They are taken
  from the first frame and kept for the trajectory.
- **Trajectories**: space plays at 30 frames/s, ←/→ step, Home/End jump.
- **Live**: the file is watched. When it changes it is read again, and at the last frame the view
  follows new frames — point gizmol at the output of a running simulation. A file that cannot be
  read (half-written, broken) is refused with its line number and the last good one stays shown.
- Drag to turn, wheel to zoom, R to reset the view.

## Layout

| crate | what |
|---|---|
| `core/` (`gizmol-core`) | elements and their data, file formats, bonds — no engine, tested on its own |
| `app/` (`gizmol`) | the viewer on Gizmo: drawing, camera, playback, reload |

Element data: covalent radii from Cordero et al. 2008, van der Waals radii from Bondi 1964 and
Mantina et al. 2009, colours from Jmol. Elements without data yet (Z > 36, except I) are drawn
magenta and named on screen.

## Tests

```bash
cargo test --release --workspace   # gizmol-core: parser, bonds, samples
./target/release/gizmol --test     # the viewer driven without a window: 13 checks
```

The engine is expected at `../Gizmo` (a path dependency).

## Licence

MIT OR Apache-2.0, at your option.
