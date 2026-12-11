# gizmol

A molecular viewer for researchers, built on the [Gizmo](https://github.com/bdrtr/Gizmo) engine.

```bash
cargo run --release -- path/to/structure.pdb   # a structure or a trajectory
cargo run --release -- 4hhb                    # an entry of the PDB, fetched
cargo run --release -- P69905                  # AlphaFold's model of a protein, by UniProt accession
cargo run --release                            # benzene, built in
cargo run --release -- 1crn.pdb --image crambin.png --size 1600x1000
                                               # no window: the first view, as a PNG, for figures
cargo run --release -- 4hhb.cif.gz --colour chain --style ball-and-stick
                                               # first shown otherwise than by default
```

Files gzipped as the PDB serves them (`1aon.cif.gz`, `pdb1crn.ent.gz`) are read as they are.

- **XYZ**, single- or multi-frame: what every quantum-chemistry and MD code can write (ORCA,
  xtb, CP2K, ASE, GROMACS `trjconv`, LAMMPS `dump xyz`…). Symbols, atomic numbers and labels
  like `C12` are read; extra columns are ignored.
- **PDB**: `ATOM`/`HETATM` with the element from columns 77–78 (or, in older files, from the atom
  name), `MODEL`s as frames, `CONECT` bonds, the first alternate location of each disordered
  residue, `HELIX` and `SHEET`.
- **mmCIF** (PDBx), the wwPDB's archive format and the only one for the largest structures:
  `_atom_site` (models as frames, the first alternate location of each residue), `_struct_conn`
  bonds — covalent links, disulfides, metal coordination — the bonds and their orders of each kind
  of residue (`_chem_comp_bond`, which the wwPDB's files carry from the Chemical Component Dictionary),
  helices and strands (`_struct_conf`, `_struct_sheet_range`), and the title. A 59,000-atom entry reads in 0.2 s.
- **Bonds** from distances — closer than the covalent radii's sum plus 0.45 Å, the criterion Jmol
  and Open Babel use — and those the file states. Taken from the first frame and kept.
- **Biological assemblies**: a crystal's file lists what is different in it, which can be half of
  the molecule or two of it. Where the file says how to make the whole (`REMARK 350`,
  `_pdbx_struct_assembly`), the first assembly it states is what opens — hemoglobin's four chains
  from a file of two, a virus's shell from one protein — and A goes to the next, then to the atoms
  as the file lists them (`--assembly 2`, `--assembly none`). The copies of chain `A` are `A-2`,
  `A-3` and on; a picked atom keeps its number in the file. Checked against the wwPDB's own
  assembly files.
- **Styles**: ball and stick, space filling, licorice, cartoon, surface, see-through surface (keys
  1–6). In ball and stick, and for the ligands of the last three, a double or triple bond the file states is two or three thinner
  sticks side by side, in the plane of the ring or group it is in; aromatic rings in their Kekulé
  form, as the dictionary writes them. A file that states no orders (PDB, or an mmCIF file
  without `_chem_comp_bond`) has the standard amino acids' and nucleotides' from a table of the
  dictionary's, so a protein, DNA or RNA looks the same from either; its ligands' bonds are
  single, as are an XYZ file's.
- **Colours** (key C): standard — atoms by element (CPK, Jmol's palette), the cartoon by
  structure; by chain — the cartoon and each chain's carbons, ten colours told apart at a glance
  (Tableau 10), other elements still by element; rainbow — each chain blue at its first amino
  acid to red at its last, to see how it folds; by B factor — blue, grey, red from the lowest to
  the highest, whatever the column holds: a crystal's, or the fluctuations `gmx rmsf -oq` writes
  there; and for a file that says it is AlphaFold's, by confidence (pLDDT) in the colours of its
  database. The HUD says what the ends of a scale are.
- **Cartoon**, the first view of anything with a protein, DNA or RNA: each protein chain a
  smooth band through its alpha carbons — a ribbon coiled along each helix, a broad one ending
  in an arrow along each strand, a tube between — by default coloured by structure (Jmol's
  scheme); ligands, ions and cofactors in ball and stick, water left out. Helices and strands
  are the file's when it states them, else worked out from the backbone's hydrogen bonds by
  DSSP's rules (Kabsch and Sander 1983), frame by frame: on GroEL–GroES (1AON) 95 % of residues
  agree with the deposited assignment, and the HUD says which it is. DNA and RNA are a tube
  through their sugars with a rung out to each base, where it pairs — the rungs of a base pair
  meet across the double helix — violet for DNA and magenta for RNA. A click on the band picks
  the alpha carbon there, or the sugar's C4′.
- **Surface**: the molecular surface (Richards and Connolly's, solvent-excluded) of the proteins,
  DNA and RNA — what a water molecule, a ball of 1.4 Å, can touch rolling over them — in their
  atoms' colours, with ligands in ball and stick in their pockets; of everything but water where
  there is none of these. Radii are Bondi's, and hydrogens count only if the file has them. Hiding
  a chain closes the surface over, so the face it was bound to shows. It is worked out from exact
  distances on a grid 0.3 Å apart for small proteins, wider for large ones (0.44 Å for hemoglobin,
  1.4 Å for GroEL–GroES, to keep to about half a million triangles), while the window goes on
  with what it showed: 0.2 s for hemoglobin, a second or so for GroEL–GroES's 59,000 atoms.
  A trajectory plays at its own pace, leaving out the frames there is no time for. Colours, and a
  site's part of it, end where two atoms are equally near, not along the grid. A click on the
  surface picks the atom whose it is there.
- **See-through surface**: the cartoon and the ligands inside that surface, which hides less than
  half of them: its nearest layer alone is drawn, not its far side over it. A click goes to what
  is inside, and where there is nothing, to the surface.
- **Trajectories**: space plays at 30 frames/s, ←/→ step, Home/End jump.
- **Live**: the file is watched and read again when it changes; at the last frame the view
  follows new ones — point gizmol at the output of a running simulation. A file that cannot be
  read (half-written, broken) is refused with its line number, and the last good one stays.
- **Large structures**: every ball and every stick is a copy in one of two instance sets, so a
  frame costs the GPU's triangles and nothing per atom; their meshes get coarser past a triangle
  budget. The HIV-1 capsid (3J3Q, 2.4 million atoms) opens as a cartoon in some 12 s and turns at
  ~35 frames/s. A 59,000-atom entry (1AON) opens in under 2 s and turns at ~75 frames/s on a laptop
  (RTX 3050); as a cartoon, 8,000 amino acids in half a million triangles, in the same time.
- **Picking and measuring**: a click picks the atom under the cursor — marked with a halo drawn
  over everything and a number — and the HUD names it: element, atom, residue, number and chain
  as the PDB or mmCIF file has them (the authors' numbering), its number in the file and its
  position. Two atoms give their distance, three the angle at the second, four the dihedral
  angle (IUPAC's sign), each in the frame shown, so a trajectory's measurement is followed as it
  plays. A picked atom clicked again is let go; a click on nothing or Esc lets them all go.
- **Sites**: N narrows the view to the residues within 5 Å of the picked atoms' residues — pick
  one atom of a ligand for its binding pocket, waters bridging it included — whole, in ball and
  stick over the cartoon (in other styles, the site alone), and turns the camera about it; the
  ribbons in front of it are clipped away, as PyMOL and Mol* clip. In the surface style it is the
  pocket: the part of the surface that is the site's, with the ligand in it; walls seen
  from behind are not drawn, so one looks in through the near one. In the see-through surface
  it is that, with the residues lining the pocket behind its walls. N again, or R, shows
  everything. The site is found in the frame shown and kept as a trajectory plays.
- **Sequence**: along the bottom of the window, a chain's amino acids and nucleotides as
  one-letter codes, coloured as the cartoon is, in tens, a gap where residues are missing from
  the model; a tab for each chain above them, S to hide them. A click on a letter picks its
  residue (its alpha carbon or C4′); the pointer on one names it. Letters of picked residues are
  marked, and picking an atom of another chain on the molecule shows that chain, scrolled to it.
- **Hiding chains**: H hides the chains of the picked atoms — ribbons, ligands and all — to
  see past them; H with nothing picked shows them all again.
- **Pictures**: P draws what the window shows — turned, zoomed, the frame, style and colours as
  they are — into a PNG beside the file (`1crn-1.png`, `1crn-2.png`…), at twice the window's
  size and without the text, while the window goes on; the HUD says where it went. T draws it with
  nothing behind the molecule: a transparent PNG, a see-through surface see-through in it too. For
  many pictures from a script, `--image` (above), with `--background transparent` for the same.
- **Background** (key B): dark grey, white or black. White is the paper's white, and colours are
  the ones the colouring names, not shifted by a film curve, a glow or a vignette.
- **Menus** along the top list everything gizmol does, each with its key.
- **Identifiers**: typed into the field beside the menus (key F), or given in place of a file,
  `4HHB` is that entry of the PDB and `P69905` or `AF-P69905-F1` the protein's structure from
  AlphaFold's database. What is fetched is kept in the platform's cache folder, under `gizmol`,
  and read from there the next time. Nothing else in gizmol uses the network.
- **Opening**: O opens another file in the platform's own file dialog, listing what gizmol
  reads; it takes the place of what is shown and is watched from then on. A file that cannot be
  read is refused with its line, and the view stays.
- **Moving about**: drag to turn, wheel to zoom, drag with the right or the middle button (or
  Shift and the left) to move the view sideways. A double click on an atom, or on a letter of the
  sequence, brings it to the middle and turns the view about it. R puts the view back.

Element data covers hydrogen to curium: covalent radii from Cordero et al. 2008; van der Waals
radii from Bondi 1964, then Mantina et al. 2009, then Alvarez 2013; colours from Jmol. An element
missing a value is drawn with a stand-in and named on screen.

## Building

Rust 1.96 or later. On Linux, first install `libasound2-dev libudev-dev pkg-config
libwayland-dev libxkbcommon-dev` (Debian/Ubuntu names). The engine is fetched at the
commit `Cargo.toml` names.

```bash
cargo test --release --workspace   # gizmol-core: elements, formats, bonds, styles, cartoons
cargo run --release -- --test      # the viewer driven without a window
```

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md): how the code is laid out, and how to add a file format,
a drawing style or a key — usually one module and one line in a list. [ROADMAP.md](ROADMAP.md) says
what is missing and in what order it is meant to come.

## Licence

MIT OR Apache-2.0, at your option.
