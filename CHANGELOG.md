# Changelog

What changed for someone who uses gizmol. Versions are [semantic](https://semver.org); before 1.0
any of them may change how something works.

## [Unreleased]

- Crystals as chemistry and materials write them: a CIF with its atoms in fractions of the cell (the
  Crystallography Open Database's, a refinement program's) opens as the contents of its unit cell, every atom
  that the symmetry makes; and VASP's `POSCAR` and `CONTCAR` are read. Ctrl+B, or `neighbours within 2.2 of
  all`, puts the atoms of the next cells beside it, so that what the cell's faces cut is whole; `cells 2 2 2
  into larger.vasp` writes the cell several times over and shows that. Two metals of such a crystal are not
  bonded.
- Vibrations: a Molden file, as ORCA, Gaussian, PySCF and others write it, or an XYZ file of modes as ASE writes
  it, is read with the molecule's normal modes. `vibrations` says what there is, `vibration 7` draws a mode as
  arrows on the atoms, `vibration 7 into FILE.xyz` writes it as a run that swings and shows that, and
  `vibration-list` has every mode's wavenumber. Sessions and scripts with a vibration drawn are refused by
  earlier versions.
- Polyhedra: *polyhedra* in the Show menu, `polyhedra metal` or `--polyhedra metal`, draws the neighbours of
  each atom asked for as the corners of a solid, the octahedron about a titanium, where all of them are there;
  `polyhedron-list` has each with its corners, their distance and its volume, and `metal` selects the metals.
  Sessions and scripts with polyhedra are refused by earlier versions.
- Which protein a chain is, and where in it: `proteins all` says which proteins of UniProt's the chains are and
  which of their amino acids are there, `uniprot 58-87` and `uniprot P69905` select by the protein's own numbers,
  a click on an atom has them too, and `protein-numbers` is the table. With an entry opened by its identifier
  the numbers are those of SIFTS, asked of PDBe once and kept beside the entry: the file's own are often older
  than UniProt's.
- What UniProt says of a protein, on the structure: *what UniProt says of its proteins* in the Show menu, or
  `features`, fetches the entries of the proteins shown; then `feature active-site` or `feature binding-site`
  selects by a kind of feature, a click on an atom names what its residue is, and `feature-list` has every
  feature with how much of it the structure has.
- The variants UniProt knows of a protein, on the structure: `variant` selects the residues that have one, a click
  says what is changed into what, and `variant-list` has each with the residue of every chain that lies there and
  whether the structure has the protein's amino acid there or the variant's.
- The wwPDB's validation report of an entry, on the structure: *the wwPDB's validation report of it* in the Show
  menu, or `validation`, fetches it; `validation RSRZ`, `RSCC`, `clashes`, `geometry` or `outliers` colours the
  residues by it, `validation-list` has what it says of each, and `validation FILE.xml` reads a report of your
  own, as a deposition gives it.
- Domains, as Pfam and CATH have them: *domains* in the Show menu, or `domains`, fetches those of the entries
  shown; `colour pfam` and `colour cath` have each domain in a colour of its own, `domain PF00186` selects one
  by its accession or name, and `domain-list` is the table. An antibody's variable domains, which are of no
  protein of UniProt's, are had by their chains. Sessions and scripts with these colourings are refused by
  earlier versions.

## [0.7.0] — 2026-12-20

What differs between two structures, what a run does, and what holds a complex together: how far each residue
moved and a morph from the one to the other, pockets and where water stays, the motions a run mostly makes and
which parts keep their fold, the interfaces between chains and the base pairs of DNA and RNA. Its engine is
Gizmo 0.15.0, as 0.6.0's. Sessions of 0.6.0 open as they were.

- How far each residue lies from its like in the structure it is laid over: what moves when a ligand binds, or where
  a mutant is another than its wild type. `--colour displacement`, C or the Colour menu, with two structures or
  more: blue where they agree, red from 5 Å on. `displacements all into moved.csv` has them as a table.
- A morph from one structure to the next: *a morph of the structures* in the Show menu shows it as a run, to be
  played and made a film of, and `morph into way.pdb` writes it for other programs too. What turns turns as a
  whole, and bonds keep their lengths on the way.
- Which side chains are bent as hardly any is: *rotamers of the side chains* in the Show menu, `rotamers on` or `--rotamers`
  shows each kind's angles over where good structures have them, as the Ramachandran plot does for backbones, and
  goes from one outlier to the next. `side-chains all into rotamers.csv` has the angles, the rotamers' names and the
  verdicts, which are those of the wwPDB's validation reports.
- A contact map: which residues touch which, as a square at the foot of the window, and, of two structures, what
  touches in both, in the first alone and in the second alone, with a button that selects the residues of what differs.
  *Contact map* in the Show menu, `contact-map` or `--contact-map`; `touching all into touching.csv` has it as a table.
- Sugars as the symbols that papers draw them by (SNFG): *Sugar symbols* in the Style menu, Ctrl+4, or
  `--style sugar-symbols` is the cartoon with a blue cube for each GlcNAc and a green ball for each mannose, joined by
  sticks to one another and to the protein. The sugars of the PDB are known, modified ones too, and CHARMM's and
  GLYCAM's. `sugar` selects them. Sessions and scripts with this style are refused by earlier versions.
- Where water, ions or a ligand are through a run: *density* in the Frames menu counts what is selected, or water,
  in every frame, and shows where it stays as a map on the structure; `density water into water.dx` writes it, in
  cells of 1 Å or `with cells of 0.5`. The numbers are atoms per Å³, those of MDAnalysis's `DensityAnalysis`, and of
  water the level has beside it how many times bulk water's it is. The OpenDX file says what it is of, and other
  programs read it.
- Pockets and cavities: *pockets* in the Show menu, `pockets protein` or `--pockets protein` finds the room between
  the atoms, as fpocket does, and fills each pocket in a colour of its own, the largest first; a click on one selects
  the residues it is between. `pocket-list protein into pockets.csv` has how large each is, whether a water has a way
  out of it, and what it is between. Through a run, each frame has its own, and *pockets through the run* in the
  Frames menu, or `pocket-density protein into open.dx`, has where they are as a map, in percent of the frames.
  Sessions and scripts with pockets are refused by earlier versions.
- How compact a run stays: the plots (V) have each frame's radius of gyration beside its RMSD, at a button, and
  `follow-gyration protein into compact.csv` writes it as a table; the numbers are those of GROMACS's `gyrate`.
- Which parts keep their fold: *helices and strands through the run* in the Frames menu, `secondary protein` or
  `--secondary protein`, shows which amino acid is in a helix or a strand in every frame, as a square of amino acids
  by frames; a press on it goes to the frame. `follow-secondary protein into folds.csv` has every frame's as letters.
- How long a contact lasts: the table of `follow-contacts` has, beside in how much of the run each is there, how many
  times it formed, how long it lasts on average and at the longest.
- The motions a run mostly makes: *motions* in the Frames menu, `pca protein` or `--pca protein`, finds the principal
  components of the alpha carbons, shows the frames along the first two as a square and how much of all the motion
  each is, draws one on the molecule as arrows, and plays the frames of the run that lie along it. `modes` and
  `follow-modes` have them as tables, and `mode 1 of protein into swing.pdb` writes the frames along one.
- The interface of two parts of a complex: `interface chain A with chain B` says how large it is and what each
  buries of the other, as PISA counts it, and selects the residues there; `interface-residues` has them as a table.
  It says what crosses the interface too, how many hydrogen bonds, salt bridges and other contacts, and
  `interface-contacts` lists them. *Interfaces* in the Show menu, `interfaces on` or `--interfaces`, has every two
  chains that touch as a square and a list, where a click selects the residues at one; `interface-list` is the table.
- The base pairs of DNA and RNA: *base pairs* in the Show menu, `base-pairs nucleic` or `--base-pairs nucleic`, finds
  which base holds which and whether as Watson and Crick's, as a wobble or otherwise, and draws what holds each pair.
  `paired` and `unpaired` select by it, and `base-pair-list` has the pairs as a table. Sessions and scripts with base
  pairs are refused by earlier versions.

[0.7.0]: https://github.com/bdrtr/gizmol/releases/tag/v0.7.0

## [0.6.0] — 2026-12-16

How far a structure can be trusted, and what it says: AlphaFold's predicted aligned error, the Ramachandran
plot, how well a model fits its map, the few frames that stand for a run, and values of your own on the
residues. What is drawn can go on into slides as a 3D model. Its engine is Gizmo 0.15.0, as 0.5.0's. Sessions of
0.5.0 open as they were.

- Residues coloured by values of your own, out of a table: how conserved each is, what its mutations do, or the
  RMSF and areas that gizmol writes itself. `values scores.csv column grade from 1 to 9`, `--values`, or the
  Colour menu; on the cartoon, surfaces, and the carbons, with its scale in the key to the colours. A residue that
  the table has no value for is yellow, so that it is not taken for a middling one. Sessions and scripts keep
  which table it was; a session with one is refused by earlier versions.
- Structures laid over one another by what is selected: a pocket on a pocket, a domain on a domain, a ligand on
  the same ligand. M does it when something is selected, and by whole chains, as before, when nothing is; in
  scripts `superpose by within 5 of ligand`, and `--superpose-by`. Residues are paired by sequence, whatever
  their numbers, and the chains of a pocket between two by how they lie, whatever their names.
- The map of an entry, fetched: *Fetch the map of the entry shown* in the File menu, `fetch maps` in a script. Of
  an X-ray structure its density and the differences to it, from PDBe; of one by cryo-EM what the EMDB has, at the
  level its authors recommend. By identifier too: `1iep-density`, `1iep-differences`, `EMD-11638`. How large it
  is, is said first. Sessions name them like other entries, and are then refused by earlier versions.
- How far to trust a prediction: AlphaFold's predicted aligned error, as the square its database shows. `pae`, or
  the Show menu; fetched for what is from the database, and found beside the structures of ColabFold and
  AlphaFold 3. A drag over it selects those residues on the model and has their mean error, and what is selected
  is marked along its sides.
- Which residues of a protein are bent as hardly any is: the Ramachandran plot, over the favoured and allowed regions
  that MolProbity has, for each of its six kinds of residue. `ramachandran on`, `--ramachandran`, or the Show
  menu. A click on a dot picks the residue, and the arrows under the plot go from one doubtful one to the next.
  `backbone all into angles.csv` has the angles and verdicts as a table. Of 193,575 residues of 273 entries all but
  62 are judged as in the wwPDB's validation reports.
- What a long run comes down to: its frames in clusters that are alike, the share of the run in each, and the frame
  that stands for it, by the method `gromos` of GROMACS's `cluster`. `clusters all within 1.5`, `--clusters`, or the
  Frames menu; without a distance one is found. A click goes to a frame, the few that stand for all can be
  drawn at once, and `follow-clusters all into clusters.csv` has the cluster of each frame.
- What is drawn as a 3D model: `export drawn.glb` for slides, Blender and web pages, with its colours and each part by
  its name, or `export drawn.stl` for a printer; also in the File menu.
- How well a model fits its map: the Q-score of each residue, as the EMDB gives it. `--colour q-score`, C or the
  Colour menu, with a density open: blue where a residue fits it well, red where it does not. `q-scores all into
  q.csv` has them as a table. Of 6028 residues of three entries all but eleven have the number the EMDB has.
- Fixed: a CCP4 map of a crystal described along other axes than is usual for its space group, such as P 21 2 21
  of 1AKE, was taken for a microscope's: its level was not in σ, and it ended at the unit cell's walls.

[0.6.0]: https://github.com/bdrtr/gizmol/releases/tag/v0.6.0

## [0.5.0] — 2026-12-16

What a figure of a ligand in its pocket still needed another program for: colours of one's own, every kind
of contact that PLIP names, a crystal's neighbours, the models of an NMR entry over one another, and what is
drawn saved as PDB or mmCIF. Its engine is Gizmo 0.15.0, as 0.4.0's. Sessions of 0.4.0 open as they
were, but that those with all contacts have the new kinds too.

- A colour of your own for what is selected, or for everything: Ctrl+Shift+C, the Colour menu, `colour
  orange`, `draw ligand as licorice, #2e8b57`, `--colour teal`; by any of the names CSS has or as `#rrggbb`.
  The cartoon, surfaces, and the carbons have it. It is kept in sessions and scripts, and the key to the
  colours says what has it. A session with one is refused by earlier versions, which say that they do not know
  the colouring.
- What is selected, or all of it, saved as PDB or mmCIF where it is drawn: Ctrl+E, the File menu, or `write
  ligand into ligand.pdb`. A structure laid over another, an assembly with its copies, a frame of a run; with
  the bonds and orders of ligands, and chains of one name told apart. Of 109 files written, most of them PDB
  entries, gemmi, Biopython and PyMOL read every atom.
- X finds more of what holds a ligand: π stacks, cation–π contacts, halogen bonds and water bridges, by PLIP's
  criteria, each in a colour of its own, beside the hydrogen bonds, salt bridges and hydrophobic contacts. On
  61 entries every π stack that PLIP finds is found. `contacts SELECTION` and sessions that have all contacts
  draw these too; `polar-contacts` is as it was.
- In how much of a run each contact is there, in percent: Ctrl+X writes it beside those drawn, `contacts-percent
  SELECTION` and `--contacts-percent` too, and `follow-contacts ligand into held.csv` makes a table of all there
  are in any frame, each with its mean length.
- Hydrophobicity as a colouring, of the cartoon, of carbons and of surfaces, by Kyte and Doolittle's numbers: C,
  the Colour menu, `colour hydrophobicity`, `--colour hydrophobicity`; from teal to ochre, which eyes that do not
  tell red from green see too.
- What a crystal has beside a molecule: the chains that its symmetry puts within 5 Å of what is selected, or of
  everything, with Ctrl+B or the Show menu; `neighbours within 8 of ligand` and `--neighbours` for another distance,
  and `neighbours` as a selection. They are drawn, measured, saved and reached by contacts as the file's own atoms
  are. In 1183 files of PDB entries every one is where gemmi puts it. A session with them is refused by earlier
  versions.
- Several frames drawn at once: the models of an NMR entry, or some of a run's, with Ctrl+G or the Frames menu;
  `frames all`, `frames 1-1000 by 50`, and `--frames` for a picture. Each is a structure by itself, which no bond
  nor contact joins to another: `structure "2k39 frame 3"` selects it, `colour structure` gives each its colour.
- Fixed: in a browser, and where a computer's font has none, arrows, the circles of the list, the tick of the
  menus, and ≤ and ≥ in the key to the colours were empty boxes. gizmol now has these signs itself.
- Fixed: the page in a browser stayed black on a Linux computer with two graphics cards, and wherever it failed
  after it had started. It now asks for the card that draws the window, and says what failed.
- The page in a browser says how much of gizmol has come, and there is a quarter less of it to fetch: 5.4 MB.

[0.5.0]: https://github.com/bdrtr/gizmol/releases/tag/v0.5.0

## [0.4.0] — 2026-12-15

gizmol opens in a browser, at <https://bdrtr.github.io/gizmol/>; and it opens what Amber, GROMACS, NAMD
and LAMMPS write, with the bonds their topologies state, coarse-grained systems among them, also on
ARM. Its engine is Gizmo 0.15.0.

- In a browser, with nothing to install: [a page](https://bdrtr.github.io/gizmol/) shows gizmol's window
  as it is on a computer, its menus, panels and styles, where the browser has WebGPU; each release puts
  its own there, and `web/build.sh` builds one. Its address opens an entry,
  [`?open=4hhb`](https://bdrtr.github.io/gizmol/?open=4hhb); files dropped on it, or chosen with O, are opened as the program opens them, a PSF with its
  PDB and DCD among them; what is saved, a session, a table or a picture (P), is downloaded. A picture is
  drawn as on a computer, twice the window's size, on the window's GPU. A run's file larger than 256 MiB is
  read a frame at a time, as it is shown, by a worker of the page's: a 4.5 GB DCD of 143,727 frames played
  in Chrome with 4 MB of the page's memory in use, its plots measured as it played. What a computer makes
  on threads of its own is made by another worker while the page goes on: surfaces, maps' surfaces and
  lines, a film's coding. GroEL–GroES's surface held the page 1.9 s, now 0.3; a map's level changed, 0.3 s,
  now not at all. A film is drawn on the window's GPU between the page's frames, coded as on a computer,
  and downloaded; plots and tables over a run are measured a few frames at a time.
- For ARM too: the program, and the Python package with it, for Linux on ARM (`aarch64`, glibc 2.34 or
  later, as for x86-64: servers such as NVIDIA Grace and AWS Graviton, a Raspberry Pi 5) and for Windows on
  ARM (Snapdragon laptops). Each is built, and its checks run, on an ARM machine of that system.
- Amber's runs open as Amber wrote them, `gizmol system.prmtop md.nc`: its topology (`.prmtop`, `.parm7`),
  with the bonds and charges it states, and its coordinates — trajectories in NetCDF (`.nc`), read a frame
  at a time as XTC is, and restarts (`.rst7`, `.ncrst`, `.inpcrd`), in text or NetCDF. Checked against
  cpptraj on a run that AmberTools made: the same atoms, elements, places and boxes.
- GROMACS' run input (`.tpr`) opens, alone or under its run, `gizmol md.tpr md.xtc`: the atoms' names,
  residues, elements and charges, where they are and their box, and every bond its topology states —
  constraints, SETTLE's waters and a coarse-grained system's too, which distances would not find. Of
  GROMACS 4.0 and later, in either precision; checked on files that eleven versions, 4.6 to 2026.3,
  wrote of the same three systems.
- Coarse-grained systems, Martini's, are drawn bead by bead, each as large as its size and in the colour of
  its kind — apolar, intermediate, polar, charged, water — which the key names; they were atoms of elements
  they have not, sulfur and tungsten among them. A run input gives each bead's type and its bonds, but for
  martinize2's elastic network; a GRO file, or the PDB file martinize2 writes, is told to be coarse-grained by
  how far apart its atoms are, and its beads are of the kinds their names say. A protein's backbone beads are
  its cartoon, its helices and strands worked out from their trace: on ubiquitin as martinize2 and GROMACS
  made it, as DSSP finds them in its atoms, also through 5 ns of a run.
- CHARMM's and NAMD's PSF: the atoms' names, residues and segments, their charges and their bonds,
  opened with a DCD file, NAMD's binary coordinates (`.coor`, also read now) or a PDB file after it —
  `gizmol system.psf system.pdb md.dcd`. A PSF names no elements: an atom's is the one its name says,
  where its mass agrees, else the one its mass is. A PDB file's residue names of four letters, as
  CHARMM's programs write them (`TIP3`), are read whole.
- Faster on a Mac and on Windows with DirectX 12, where the balls of the styles that draw them are
  tested against what is drawn before their pixels are worked out, as on Vulkan: the engine's naga writes
  that test for Metal and DirectX too. On GitHub's Mac, Apple's graphics through its virtual machine, the
  HIV-1 capsid (3J3Q, 2.4 million atoms) took 36.2 → 33.1 ms a frame space filling and 58.5 → 56.2 in
  balls and sticks, every picture the same byte for byte there and on Windows; no Mac or Windows machine
  of its own has measured it yet. Also: a few pixels of thin sticks far away, a virus's seen whole, were
  lost on a graphics card that tests each pixel's depth first, as AMD's do (10 of 1.6 million).
- LAMMPS's data file and its dump as text: atoms of the usual styles, their charges, molecules and bonds,
  the box tilted or not, each type's element from its mass or its label; a dump's frames, its atoms put in
  the order of their numbers, wrapped, unwrapped or scaled. `data.peptide` and `dump.peptide` are known by
  their names, as LAMMPS's examples name them.
- A press of the mouse turns the view only by how it is moved while it is held: a cursor brought back into
  the window and pressed at once, or a click another program makes, turned it as far as it had jumped,
  and was then no click.

[0.4.0]: https://github.com/bdrtr/gizmol/releases/tag/v0.4.0

## [0.3.1] — 2026-12-13

A version of the source alone, with no packages: 0.4.0 is the release after 0.3.0. What gizmol does is as it
was in 0.3.0. [CITATION.cff](CITATION.cff) says how to cite it, and GitHub shows that as *Cite this
repository*; the first version with a DOI is 0.4.0.

Its engine is a release of Gizmo, 0.14.0: the same code as 0.3.0's, which was built on the commit that
became it. For whoever reads gizmol's own code, the largest files are split by what they are about, none
over 1000 lines; [ARCHITECTURE.md](ARCHITECTURE.md) says where things are.

[0.3.1]: https://github.com/bdrtr/gizmol/releases/tag/v0.3.1

## [0.3.0] — 2026-12-13

Faster on the graphics card, sturdier against damaged files, and on PyPI: `pip install gizmol` has the
program in it.

What is another than in 0.2.0: from Python, the program that came with the package is driven before one on
the PATH (the environment variable `GIZMOL` still names another); and a file with an atom farther than a
millimetre from the origin is refused, the atom named, where it was opened and showed nothing.

### Faster

- Space filling twice as fast: the graphics card tests each atom against what is drawn before it draws it,
  and leaves out those hidden behind others. The HIV-1 capsid, from the side it opens on: 14.6 → 7.8 ms of
  the graphics card's a frame. Balls and sticks and licorice, where most atoms show, are drawn as they were:
  there the test would cost more than it spares. A picture is the same every time it is drawn, to the
  byte; next to one drawn before, at most 0.02 % of the pixels differ, where two atoms lie at the same
  depth.
- Balls and sticks are round however near they are, and drawn four times as fast: each is drawn as the
  sphere or cylinder it stands for, four corners and each pixel within them worked out, where it was a mesh
  of triangles that had to grow coarser the more atoms there were — as coarse as an octahedron for a virus.
  The HIV-1 capsid, in ms of the graphics card's a frame: balls and sticks 46.9 → 10.0, licorice 41.8 →
  9.1, space filling 26.0 → 10.1 seen from one side, 14.6 from the side it opens on (the timing had turned
  each style on from where the one before it left off). A ball hidden behind others is passed over before
  it is worked out (with Vulkan, which Linux and Windows draw with; not on a Mac), and its pixels read the
  atom they are of rather than have its corners hand it on. Of the hundred figures 28 are the same to the
  byte; in the rest at most 0.03 % of the pixels differ, at the edges of balls and sticks.
- Everything solid is drawn faster: the engine drew each triangle twice, the first time for its depth alone,
  and now once. The HIV-1 capsid, in ms of the graphics card's a frame: balls and sticks 77.5 → 46.9,
  licorice 69.1 → 41.8, space filling 28.7 → 26.0, ribbons 12.6 → 8.9, its surface 30.8 → 23.5. The pictures
  are the same but for a few pixels, where two surfaces lie at the same depth.
- Ribbons and surfaces take less memory, and are drawn faster: each corner is kept in 28 bytes where it took
  104, and as such on the graphics card, where it took 60. The HIV-1 capsid as a cartoon: 2.0 → 1.2 GB, and
  1239 → 997 MB of the card's, each frame 12.8 ms of the card's time where it was 14.8; its surface 2075 →
  1299 MB of the card's, each frame 32 ms where it was 43. The pictures are the same.

### Sturdier

- A spoiled file is refused, with what is wrong with it, and no longer hangs gizmol, closes it with what
  was not saved, or draws what is not there. 29 real files of every kind gizmol reads were each spoiled
  4000 ways — a character changed, a number made huge or no number, lines dropped, the end cut off — and
  read and drawn as the viewer does (`core/examples/spoiled.rs`). What they found is mended:
  - an mmCIF file with a form feed between two values was read for ever: a form feed is space, as a tab is;
  - an XYZ file whose first line says it has billions of atoms, a cube or OpenDX map that says it has more
    points than it has numbers, and a cube of a million orbitals asked for more memory than there is, and
    closed the window: each is refused, and says why;
  - an atom farther than a millimetre from the origin (10⁷ Å: a spoiled number, or a run that blew up)
    left the picture empty: such a file is refused, the atom named; such a frame of a run is refused, and
    the others are shown;
  - a biological assembly whose operations stretch or skew what they copy (none of 2042 real entries has
    one) drew nonsense: it is left out of the list;
  - a simulation's box narrower than 5 Å had gizmol look for bonds across it for ever when its molecules
    were to be made whole: such a box is no simulation's, it says, and the molecules stay where the file
    has them;
  - in a file of several molecules, each in a frame of its own, a cartoon through an amino acid or a
    nucleotide not in the frame shown had corners that were no numbers: it is drawn up to it and on from it;
  - a session, or a `camera` line, with a distance of 0 or a number that is not one left the picture empty:
    it is refused, and says which.
- OpenDX maps whose numbers follow `follows` alone, where OpenDX writes `data follows`, are read.

### From Python

- gizmol is on PyPI: `pip install gizmol` brings the program and its Python module together, for Linux
  (glibc 2.34 or later: RHEL 9 and Ubuntu 22.04 among them), Windows and macOS 11 or later. The module
  drives the program pip put beside it, in a notebook too, where that is not on the PATH.

[0.3.0]: https://github.com/bdrtr/gizmol/releases/tag/v0.3.0

## [0.2.0] — 2026-12-11

Selections, simulations, ligands and their density, figures and films, scripts and Python.
[First steps](https://github.com/bdrtr/gizmol/blob/main/docs/FIRST-STEPS.md) goes through the most of it in a
quarter of an hour.

What is another than in 0.1.0: P and T are in the Picture menu, no longer in File; chains, the rainbow and
difference maps have new colours; and a key is the letter it writes, on every keyboard.

### What is shown

- Selections: by a click, by a drag along the sequence, from a menu, or in words, such as
  `chain A and 40-60` or `residues within 5 of ligand`.
- A part of a structure can be drawn its own way: styles and colours are for what is selected. A
  list on the right has every part, to turn off, move, restyle or take away.
- Several structures at once (D, or `+ 1hho` in the identifier field), each in a colour of its own if
  you like, and M lays the others over the first and gives the RMSD. `gizmol 1ake 4ake --superpose`
  on the command line.
- I writes the names of residues or atoms beside them, and K keeps a measurement on the molecule, with
  as many others as you like. Both are in pictures.
- Residues in several conformations: 0 shows all of them, and not the first of each alone; an atom
  picked says which it is of and how much of the crystal is so. `alt B` and `occupancy < 1` as
  selections, `--all-conformations` on the command line.
- N with nothing selected shows the site around the ligands, where it did nothing before.
- Colours by charge, and `charge < 0` as a selection.
- New colours for chains, the rainbow and difference maps: those before could not all be told apart by someone
  who does not see red or green as others do, and now they can.
- A ring that a file calls aromatic is drawn as such.
- `--draw`, `--hide`, `--around`, `--label` and `--measure` say the same on the command line.

### Ligands and densities

- SDF and MOL2 files, with the bonds, their orders and the charges they state. A docked ligand's poses
  are gone through beside their protein, each with its score, and so are the molecules of a library.
- X draws the hydrogen bonds, salt bridges and hydrophobic contacts of what is selected, or of the
  ligands, by published criteria that the corner names, with hydrogens placed where the file has none;
  `--contacts` and `--polar-contacts` on the command line.
- Electron densities, cryo-EM maps, orbitals and electrostatic potentials, from CCP4, MRC, Gaussian cube
  and OpenDX files: as lines or a surface, near the atoms drawn or those selected, at a level to drag
  in the list or turn with Ctrl+wheel; `--level` on the command line.
- A surface in the colours of an electrostatic potential, such as APBS writes: `--colour potential`, as far
  as `--scale` or its line in the list says.

### Simulations

- An XTC, TRR or DCD trajectory over the structure of its atoms, in one part or several
  (`gizmol md.gro md.xtc`), and GRO files. Frames are read as they are shown, so a run may be larger than
  memory, a 10 GB one opens in a second, and one that is still being written is followed.
- Molecules that a simulation's box breaks are made whole, with the protein, DNA or RNA at the middle
  and the water around it. J shows them as the file has them, as does `--as-filed`.
- U, or `--box`, draws a simulation's box or a crystal's unit cell, from GRO, PDB, mmCIF, extended XYZ
  and the trajectories.
- G lays every frame of a run over the one shown, by the alpha carbons and C4′s of what is selected or
  of everything; `--fit` on the command line.
- V plots each frame's RMSD and each residue's RMSF. A click goes to the frame or picks the residue, and
  a button writes the numbers as CSV; `--plot` on the command line.
- A timeline along the bottom of the window, to click on and drag through a run, and its pace from 1 to
  5000 frames a second (↑ and ↓). The text in the corner says when each frame is.
- E draws each atom at its mean over 3 to 31 frames, and Q over fewer; `--smooth 5` on the command line.
  What is measured stays of the one frame.
- Long runs of many atoms play faster: balls and sticks of 95,000 atoms in 34 ms a frame, 50 before.

### Figures and films

- 9 steps the light from a lamp's to a soft one from all around, dark where the molecule is deep, and to
  none, with every colour exactly as it is; 7 draws lines round what stands in front of something else; and
  8 has what is far fade into the background. `--light`, `--outlines` and `--depth-cue` on the command line.
- A picture's size in print, such as 85 × 60 mm at 600 dots per inch, with Ctrl+P or `--size 85x60mm`: a
  frame shows what will be in it, letters are 7 points, and the PNG states its resolution.
- Ctrl+K, or `--key`, adds a key to the colours of what is drawn, in the window and in pictures.
- Views that are kept: Ctrl+D keeps what is shown and from where, Tab goes from one to the next, and the
  list has a line for each.
- Films, as MP4 (H.264): of a full turn, of a run, or from view to view, from the menus while the window
  goes on being used, or with `--film`, `--film-of` and `--seconds` without one.

### Scripts and Python

- Everything the keys and menus do, and all the command line's options, as commands in a text file, one to a
  line; `--run figure.gzs`, and with `--no-window` nothing on the screen. `--pipe` answers another program in
  JSON.
- Enter opens a line to type commands into, with their answers over it.
- File, Save as a script…, writes what was done as a script that does it again: what is shown, and each
  picture, film and table saved on the way.
- The distance or angle between atoms in every frame, RMSD, RMSF and the atoms themselves as CSV.
- The area water can touch, of anything that can be selected, alone or beside something else: `area`, of
  each of its residues `areas`, and in every frame `follow-area`.
- A Python package, in `python/`, for scripts and notebooks: every command as a method, numbers and tables
  for what is measured, and pictures that show themselves.
- Pictures one after another are drawn by one renderer: a hundred figures take a third of the time, and on
  Windows, where readying one takes most of a minute, far less than that.

### Large structures

- They open in a third of the time and in less memory: the HIV-1 capsid, 2.4 million atoms, is there after
  7 seconds in 2 GB, where it took 20 and 3 GB, and as balls and sticks in a third of the graphics card's
  memory.
- They turn smoothly in other styles than a cartoon too: the capsid space-filling goes from 3 frames a second
  to 34.
- BinaryCIF files, an mmCIF file in fewer bytes: entries are fetched as such, the largest in half the bytes.

### The window

- Ctrl+Z undoes what was done to the drawing, structures closed or opened included, and Ctrl+Shift+Z
  does it again.
- Sessions: Ctrl+S saves what is shown as a text file that opens as it was, and that `--image` draws
  again without a window.
- What a window shows is kept by itself: closed before that was saved, or cut off, it is there again with
  File, As it was the last time.
- What is written in the window, its menus and its panels are larger with Ctrl + and smaller with Ctrl −, and so
  again the next time; `--text-size` on the command line.
- Without a mouse: F10 and the arrows go about the menus, the arrows turn the view with Shift and move it with
  Ctrl, and + and − go nearer and farther.
- Ctrl+I takes away what the corner says of the molecule, and leaves what was asked for last.
- What is drawn fills what the panels leave of the window: the molecule is no longer partly behind them, and
  a cartoon no longer framed with the waters it leaves out.
- `--version`.

### Mended

- A key did what an American keyboard has in its place and not what the menus say of its letter: on a French
  keyboard, A did nothing that they say it does, and Q did it.
- Atoms of different conformations were bonded, such as a water that is there only with a side chain's second
  one to the first.
- A link that an mmCIF file states alone, its only one, was passed over, and drawn only where distances show it.
- Strands worked out from the hydrogen bonds were cut in two by a bulge, and took in a lone bridge beside
  them. They are DSSP's to the residue now: what gizmol works out is held against DSSP and CE on a hundred
  entries in [docs/CHECKED.md](https://github.com/bdrtr/gizmol/blob/main/docs/CHECKED.md).
- In PDB files without elements, ions are known by the force fields' names, and names that all begin
  in column 13 are read as names: no more calcium for alpha carbons.
- The double bonds of proteins, DNA and RNA in GRO files, and of residues under the names that force
  fields give them, such as `HIE` and `DA5`.
- Hydrogens that a file lists after all other atoms, as Open Babel writes them, are of their amino acid
  and no longer of a ligand.
- An atom's number, `#120`, is its place among all the atoms the file lists, also where some are not
  read.
- What drifts far from where its run began was cut off.
- Pictures had a faint trace of the view before in their edges.

[0.2.0]: https://github.com/bdrtr/gizmol/releases/tag/v0.2.0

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
