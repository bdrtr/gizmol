# Changelog

What changed for someone who uses gizmol. Versions are [semantic](https://semver.org); before 1.0
any of them may change how something works.

## [0.1.0] — 2026-12-11

The first release.

- Opens PDB, mmCIF and XYZ files, gzipped or not, and entries of the Protein Data Bank and of
  AlphaFold's database by their identifier. A file is read again when it changes, so a running
  simulation can be followed.
- Ball and stick, space filling, licorice, cartoon, molecular surface and see-through surface;
  coloured by element and structure, by chain, along each chain, by B factor or by AlphaFold's
  confidence.
- Biological assemblies, as the file states them.
- Picks atoms, measures distances, angles and dihedrals, narrows the view to a binding site, hides
  chains, and shows each chain's sequence.
- Pictures at twice the window's size on grey, white, black or nothing; and from a script, without a
  window.
- Plays trajectories of many frames.

[0.1.0]: https://github.com/bdrtr/gizmol/releases/tag/v0.1.0
