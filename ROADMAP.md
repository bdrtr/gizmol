# Roadmap

Where gizmol is going, in the order it is meant to get there. A stage is done when its *done when*
holds, not when its list is ticked: the list is the best guess at what that takes. Numbers are
targets, not measurements.

Today gizmol opens one file (XYZ, PDB, mmCIF) and shows it well: six styles, secondary structure,
the molecular surface, sites, measurements, the sequence, pictures without a window, 59,000 atoms
at 75 frames/s. What it lacks is below. *(first)* marks a good first contribution: one module, with
something beside it to copy.

## 0.1 — The first five minutes

Someone new should get from nothing to a figure without being told how.

**Done when** a person who has never seen gizmol installs it from a release page on Linux, Windows
or macOS, types a PDB identifier and saves a figure on a white background, reading nothing but the
screen.

- [ ] Move the view sideways, not only around and nearer; a double click on an atom or a letter of
      the sequence centres on it.
- [ ] Open by identifier: `gizmol 4hhb`, or from the window — the PDB, and AlphaFold's models. The
      network is used for nothing else, and only when asked; what was fetched is kept.
- [ ] Every action within reach of the mouse: a menu or a toolbar, from the table the keys come
      from. The line of keys has outgrown the screen.
- [ ] White, black and transparent backgrounds, in the window and in `--image`.
- [ ] Colour by B factor, and by the confidence AlphaFold writes in its place. *(first, once the
      readers keep the column)*
- [ ] The biological assembly (`_pdbx_struct_assembly`, `REMARK 350`): what a file lists is often a
      half of the molecule, or two of it.
- [ ] A thousand entries of the PDB, picked at random, read without a failure, and each failure
      found on the way a test.
- [ ] No pause on going back to a large surface from another style.
- [ ] A first release: programs built by CI for the three systems, pictures in the README, a
      changelog.

## 0.2 — Say what to show

Today a style is the whole molecule's. Nearly everything after this stage builds on ending that, so
it comes before any of it.

**Done when** the figure every paper has — the protein as a cartoon, its ligand in sticks, the
residues touching it labelled, a surface round the pocket — is made, saved, and opened again the
same.

- [ ] Selections: a small language (`chain A and 40-60`, `ligand`, `within 5 of ligand`) in
      `gizmol-core`, and the same made by clicking, in the molecule and the sequence.
- [ ] A drawing is a list: each entry a selection, a style, a colouring, shown or hidden. What N and
      H do now become entries of it.
- [ ] A panel with that list.
- [ ] Several structures at once, one laid over another, with the RMSD.
- [ ] Labels on residues and atoms; measurements that stay, more than one at a time.
- [ ] Undo and redo.
- [ ] Sessions: a text file, with a version in it, that opens as it was saved.

## 0.3 — Follow a simulation

**Done when** ten gigabytes of trajectory of 100,000 atoms open within five seconds and play at 30
frames/s, in no more memory than the first frame takes.

- [ ] XTC, TRR and DCD over a structure; GRO. *(first: GRO)*
- [ ] Frames read as they are shown: today every one is held in memory.
- [ ] The unit cell: drawn, molecules broken across it made whole, the system centred.
- [ ] Every frame laid over a reference; RMSD and RMSF as plots, where a click goes to the frame.
- [ ] A timeline to drag, the speed, smoothing.

## 0.4 — See the chemistry

**Done when** a docked ligand can be judged — its contacts, its fit to the density — without another
program.

- [ ] SDF and MOL2, with the bond orders and charges they state. *(first: SDF)*
- [ ] Hydrogen bonds, salt bridges and contacts, dashed, by published criteria that the HUD names.
- [ ] Density maps (MRC/CCP4) and orbitals (Gaussian cube) as surfaces at a level one drags.
- [ ] The electrostatic potential on the surface, from a map APBS wrote.
- [ ] Alternate locations: today the first is read and the others are left out.

## 0.5 — Figures and films

**Done when** a paper's figures and its supplementary film come from gizmol alone.

- [ ] Outlines, depth cueing, and shading meant for print.
- [ ] A picture's size in millimetres and dots per inch; a key to its colours.
- [ ] Views that are saved and moved between; a film of them, of a full turn, or of a trajectory.

## 0.6 — Scripts

**Done when** a notebook makes a hundred figures overnight, and the same ones again the next night.

- [ ] Every action a command: one table for keys, menus and scripts.
- [ ] A command line in the window, with a history that saves as a script.
- [ ] A Python package that loads, selects, shows and draws without a window.

## 1.0 — To rely on

- [ ] Sessions and scripts of 1.0 open in every 1.x.
- [ ] Held against others on a hundred entries: secondary structure against DSSP, surface areas and
      RMSDs against a reference program, and the differences explained.
- [ ] A virus capsid (2.4 million atoms) turns at 30 frames/s on a laptop.
- [ ] A user's guide, and a paper and a DOI to cite.
- [ ] Usable without a mouse, at any text size, and by someone who cannot tell red from green.
- [ ] No known fault that draws a molecule wrong or loses work.

## Not before 1.0

Building and editing molecules, docking, running simulations: others do these well, and gizmol
should open what they write. Nor the browser, though the engine runs there.

## How the order was chosen

People first, since what they trip over is worth more than any guess here, so 0.1 is small and ends
in a release. Then the one change that is dear to put off: every style, colouring, label, session
and script written while a molecule has a single style would be written again. The stages 0.3 to 0.6
need 0.2 and not each other; if those who use gizmol need another order, that is the order.
