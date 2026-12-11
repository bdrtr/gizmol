# Changelog

What changed for someone who uses gizmol. Versions are [semantic](https://semver.org); before 1.0
any of them may change how something works.

## Unreleased

- Electron densities, cryo-EM maps, orbitals and electrostatic potentials, from CCP4, MRC, Gaussian cube
  and OpenDX files: as lines or a surface, near the atoms drawn or those selected, at a level to drag
  in the list or turn with Ctrl+wheel; `--level` on the command line.
- A surface in the colours of an electrostatic potential, such as APBS writes: `--colour potential`, as far
  as `--scale` or its line in the list says.
- SDF and MOL2 files, with the bonds, their orders and the charges they state. A docked ligand's poses
  are gone through beside their protein, each with its score, and so are the molecules of a library.
- BinaryCIF files, an mmCIF file in fewer bytes: entries are fetched as such, the largest in half the
  bytes, and opened sooner.
- A link that an mmCIF file states alone, its only one, is drawn also where distances do not show it.
- X draws the hydrogen bonds, salt bridges and hydrophobic contacts of what is selected, or of the
  ligands, by published criteria that the corner names, with hydrogens placed where the file has none;
  `--contacts` and `--polar-contacts` on the command line.
- Figures for print: 9 steps the light from a lamp's to a soft one from all around, dark where the molecule
  is deep, and to none, with every colour exactly as it is; 7 draws lines round what stands in front of
  something else; and 8 has what is far fade into the background. `--light`, `--outlines` and
  `--depth-cue` on the command line.
- A picture's size in print, such as 85 × 60 mm at 600 dots per inch, with Ctrl+P or `--size 85x60mm`: a
  frame shows what will be in it, letters are 7 points, and the PNG states its resolution.
- Ctrl+K, or `--key`, adds a key to the colours of what is drawn, in the window and in pictures.
- A menu for pictures, where P and T have moved from the File menu.
- Views that are kept: Ctrl+D keeps what is shown and from where, Tab goes from one to the next, and the
  list has a line for each. Sessions keep them.
- Films, as MP4 (H.264): of a full turn, of a run, or from view to view, from the menus while the window
  goes on being used, or with `--film`, `--film-of` and `--seconds` without one.
- Scripts: everything the keys and menus do, and all the command line's options, as commands in a text file,
  one to a line; `--run figure.gzs`, and with `--no-window` nothing on the screen. The distance or angle
  between atoms in every frame, RMSD, RMSF and the atoms themselves as CSV. `--pipe` answers another
  program in JSON.
- Pictures one after another, in a script or from Python, are drawn by one renderer: a hundred figures take a
  third of the time, and on Windows, where readying one takes most of a minute, far less than that.
- N with nothing selected shows the site around the ligands, where it did nothing before.
- A selection in brackets with no `and` or `or` between two of its words is said to lack that, and no longer a
  bracket.
- Structures of millions of atoms turn smoothly in other styles than a cartoon too: space-filling, the HIV-1
  capsid's 2.4 million atoms go from 3 frames a second to 30.
- Large structures open in a third of the time and in less memory: the capsid is there after 7 seconds in
  2 GB, where it took 20 and 3 GB, and as balls and sticks in a third of the graphics card's memory.
- What a window shows is kept by itself: closed before that was saved, or cut off, it is there again with
  File, As it was the last time.
- Enter opens a line to type commands into, with their answers over it.
- File, Save as a script…, writes what was done as a script that does it again: what is shown, and each
  picture, film and table saved on the way.
- What is written in the window, its menus and its panels are larger with Ctrl + and smaller with Ctrl −, and so
  again the next time; `--text-size` on the command line.
- Without a mouse: F10 and the arrows go about the menus, the arrows turn the view with Shift and move it with
  Ctrl, and + and − go nearer and farther.
- Ctrl+I takes away what the corner says of the molecule, and leaves what was asked for last.
- New colours for chains, the rainbow and difference maps: those before could not all be told apart by someone
  who does not see red or green as others do, and now they can.
- A key is the letter it writes, on every keyboard, and no longer what an American one has in that place: on a
  French one, A did nothing that the menus say it does, and Q did it.
- A Python package, in `python/`, for scripts and notebooks: every command as a method, numbers and tables
  for what is measured, and pictures that show themselves.
- The area water can touch, of anything that can be selected, alone or beside something else: `area`, of
  each of its residues `areas`, and in every frame `follow-area`.
- Strands worked out from the hydrogen bonds are DSSP's to the residue: a bulge no longer cuts one in two,
  and a lone bridge beside one is no longer part of it.
- What gizmol works out, held against DSSP and CE on a hundred entries:
  [docs/CHECKED.md](docs/CHECKED.md).
- Residues in several conformations: 0 shows all of them, and not the first of each alone; an atom
  picked says which it is of and how much of the crystal is so. `alt B` and `occupancy < 1` as
  selections, `--all-conformations` on the command line.
- Atoms of different conformations are no longer bonded, such as a water that is there only with a side
  chain's second one to the first.
- An atom's number, `#120`, is its place among all the atoms the file lists, also where some are not
  read.
- A ring that a file calls aromatic is drawn as such.
- The double bonds of proteins, DNA and RNA in GRO files, and of residues under the names that force
  fields give them, such as `HIE` and `DA5`.
- Colours by charge, and `charge < 0` as a selection.
- Hydrogens that a file lists after all other atoms, as Open Babel writes them, are of their amino acid
  and no longer of a ligand.
- Simulations: an XTC, TRR or DCD trajectory over the structure of its atoms, in one part or several
  (`gizmol md.gro md.xtc`). Frames are read as they are shown, so a run may be larger than memory, and
  one that is still being written is followed. The text in the corner says when each frame is.
- Molecules that a simulation's box breaks are made whole, with the protein, DNA or RNA at the middle
  and the water around it. J shows them as the file has them, as does `--as-filed`.
- U, or `--box`, draws a simulation's box or a crystal's unit cell, from GRO, PDB, mmCIF, extended XYZ
  and the trajectories.
- G lays every frame of a run over the one shown, by the alpha carbons and C4′s of what is selected or
  of everything; `--fit` on the command line.
- V plots each frame's RMSD and each residue's RMSF. A click goes to the frame or picks the residue, and
  a button writes the numbers as CSV; `--plot` on the command line.
- A timeline along the bottom of the window, to click on and drag through a run, and its pace from 1 to
  5000 frames a second (↑ and ↓).
- E draws each atom at its mean over 3 to 31 frames, and Q over fewer; `--smooth 5` on the command line.
  What is measured stays of the one frame.
- What drifts far from where its run began is no longer cut off.
- The molecule is in the middle of what the panels leave of the window, and no longer partly behind them.
- Long runs of many atoms play faster: balls and sticks of 95,000 atoms in 34 ms a frame, 50 before.
  The next frame is read while the one before it is drawn, and a 10 GB trajectory opens in a second,
  also where nothing of it is in memory yet.
- GRO files.
- In PDB files without elements, ions are known by the force fields' names, and names that all begin
  in column 13 are read as names: no more calcium for alpha carbons.
- Selections: by a click, by a drag along the sequence, from a menu, or in words, such as
  `chain A and 40-60` or `residues within 5 of ligand`.
- A part of a structure can be drawn its own way: styles and colours are for what is selected. A
  list on the right has every part, to turn off, move, restyle or take away.
- I writes the names of residues or atoms beside them, and K keeps a measurement on the molecule, with
  as many others as you like. Both are in pictures.
- Ctrl+Z undoes what was done to the drawing, structures closed or opened included, and Ctrl+Shift+Z
  does it again.
- Sessions: Ctrl+S saves what is shown as a text file that opens as it was, and that `--image` draws
  again without a window.
- `--version`.
- `--draw`, `--hide`, `--around`, `--label` and `--measure` say the same on the command line.
- Several structures at once (D, or `+ 1hho` in the identifier field), each in a colour of its own if
  you like, and M lays the others over the first and gives the RMSD. `gizmol 1ake 4ake --superpose`
  on the command line.
- What is drawn fills the view: a cartoon is no longer framed with the waters it leaves out.
- Pictures no longer have a faint trace of the view before in their edges.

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
