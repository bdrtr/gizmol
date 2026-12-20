# Roadmap

Where gizmol is going, in the order it is meant to get there. A stage is done when its *done when*
holds, not when its list is ticked: the list is the best guess at what that takes. Numbers are
targets, not measurements.

0.7.0 has what the stages 0.2 to 0.6, 1.1 and 1.3 to 1.8 list, and 1.9 and 1.10 are done since; of 1.0 all but a paper, and of 1.2 all but
the measurements on machines of their own. What gizmol lacks is below. *(first)* marks a good first
contribution: one module, with something beside it to copy.

## 0.1 — The first five minutes

Someone new should get from nothing to a figure without being told how.

**Done when** a person who has never seen gizmol installs it from a release page on Linux, Windows
or macOS, types a PDB identifier and saves a figure on a white background, reading nothing but the
screen.

- [x] Move the view sideways, not only around and nearer; a double click on an atom or a letter of
      the sequence centres on it.
- [x] Open by identifier: `gizmol 4hhb`, or from the window — the PDB, and AlphaFold's models. The
      network is used for nothing else, and only when asked; what was fetched is kept.
- [x] Every action within reach of the mouse: menus, from the table the keys come from.
- [x] White, black and transparent backgrounds, in the window and in `--image`.
- [x] Colour by B factor, and by the confidence AlphaFold writes in its place.
- [x] The biological assembly (`_pdbx_struct_assembly`, `REMARK 350`): what a file lists is often a
      half of the molecule, or two of it.
- [x] A thousand entries of the PDB, picked at random, read without a failure, and each failure
      found on the way a test.
- [x] No pause on going back to a large surface from another style.
- [x] A first release: programs built by CI for the three systems, pictures in the README, a
      changelog.

## 0.2 — Say what to show

Today a style is the whole molecule's. Nearly everything after this stage builds on ending that, so
it comes before any of it.

**Done when** the figure every paper has — the protein as a cartoon, its ligand in sticks, the
residues touching it labelled, a surface round the pocket — is made, saved, and opened again the
same.

- [x] Selections: a small language (`chain A and 40-60`, `ligand`, `within 5 of ligand`) in
      `gizmol-core`, and the same made by clicking, in the molecule and the sequence.
- [x] A drawing is a list: each entry a selection, a style, a colouring, shown or hidden. What N and
      H do now become entries of it.
- [x] A panel with that list.
- [x] Several structures at once, one laid over another, with the RMSD.
- [x] Labels on residues and atoms; measurements that stay, more than one at a time.
- [x] Undo and redo.
- [x] Sessions: a text file, with a version in it, that opens as it was saved.

## 0.3 — Follow a simulation

**Done when** ten gigabytes of trajectory of 100,000 atoms open within five seconds and play at 30
frames/s, in no more memory than the first frame takes. *(Measured on a laptop, 10 GB of 95,000 atoms:
open in 0.6 s; a frame of balls and sticks takes the processor 22 ms and the card 16;
300 MB when open and up to 600 while played, however long the run is.)*

- [x] XTC, TRR and DCD over a structure; GRO.
- [x] Frames read as they are shown: a trajectory may be larger than memory.
- [x] The unit cell: drawn, molecules broken across it made whole, the system centred.
- [x] Every frame laid over a reference; RMSD and RMSF as plots, where a click goes to the frame.
- [x] A timeline to drag, the speed, smoothing.

## 0.4 — See the chemistry

**Done when** a docked ligand can be judged — its contacts, its fit to the density — without another
program.

- [x] SDF and MOL2, with the bond orders and charges they state.
- [x] Hydrogen bonds, salt bridges and contacts, dashed, by published criteria that the HUD names.
- [x] Density maps (MRC/CCP4) and orbitals (Gaussian cube) as surfaces at a level one drags.
- [x] The electrostatic potential on the surface, from a map APBS wrote.
- [x] Alternate locations: the first of each residue, or all of them, each with its bonds and contacts.

## 0.5 — Figures and films

**Done when** a paper's figures and its supplementary film come from gizmol alone.

- [x] Outlines, depth cueing, and shading meant for print.
- [x] A picture's size in millimetres and dots per inch; a key to its colours.
- [x] Views that are saved and moved between; a film of them, of a full turn, or of a trajectory.

## 0.6 — Scripts

**Done when** a notebook makes a hundred figures overnight, and the same ones again the next night.

- [x] Every action a command: one table for keys, menus and scripts.
- [x] A command line in the window, with a history that saves as a script.
- [x] A Python package that loads, selects, shows and draws without a window.

## 1.0 — To rely on

- [x] Sessions and scripts of 1.0 open in every 1.x: `app/formats` has the files that say so.
- [x] Held against others on a hundred entries: secondary structure against DSSP, surface areas and
      RMSDs against a reference program, and the differences explained.
- [x] A virus capsid (2.4 million atoms) turns at 30 frames/s on a laptop.
- [x] A user's guide: [first steps](docs/FIRST-STEPS.md), and [all of it](docs/GUIDE.md).
- [x] A DOI to cite: [10.5281/zenodo.25254216](https://doi.org/10.5281/zenodo.25254216); Zenodo keeps each release
      from 0.4.0 on, and gives it one.
- [ ] A paper. The Journal of Open Source Software asks for six months of open development and for research
      done with the program, so not before June 2027.
- [x] Usable without a mouse, at any text size, and by someone who cannot tell red from green.
- [x] No known fault that draws a molecule wrong or loses work. 29 real files of every kind, each spoiled
      4000 ways, are refused with a reason or read and drawn (`core/examples/spoiled.rs`); what a window
      shows is kept every 3 seconds, for one closed before it was saved.

## 1.1 — Where simulations are run

Simulations run on clusters, more of them ARM's each year, and in four engines. gizmol reads what
GROMACS writes and NAMD's trajectories, but not Amber's, LAMMPS's, or the topologies that name what
is bonded to what; and a coarse-grained system, Martini's, is drawn as atoms it has not — its
backbone's beads (`BB`) as stand-ins, its side chains' (`SC1`) as sulfur, its water (`W`) as
tungsten — bonded to nothing, as beads are farther apart than atoms.

**Done when** a run of each of GROMACS, Amber, NAMD and LAMMPS opens from the files the engine wrote,
with the bonds its topology states, on Linux for x86-64 or ARM; and a Martini system is drawn bead by
bead, each its size, with its bonds. 0.3's numbers hold for Amber's trajectories as for GROMACS's: ten
gigabytes of 100,000 atoms open within five seconds and play at 30 frames/s.

- [x] Packages for ARM, the program and its Python package: Linux (servers and clusters such as NVIDIA
      Grace and AWS Graviton) and Windows (Snapdragon laptops), each built and checked on an ARM
      machine.
- [x] Amber: its topology (`.prmtop`, `.parm7`), its coordinates (`.inpcrd`, `.rst7`), and its NetCDF
      trajectories (`.nc`), what it writes by default: read frame by frame, as XTC is.
- [x] NAMD and CHARMM: the PSF, with the bonds and segments a DCD lacks.
- [x] LAMMPS: its data file, and its dump, as text.
- [x] GROMACS: the run input (`.tpr`), for its bonds and its molecules.
- [x] Coarse-grained beads: their sizes and colours from the topology's types, bonds from the topology
      alone, and cartoons of a protein's backbone beads.

## 1.2 — As fast on a Mac

With Vulkan a ball hidden behind others is passed over before its pixels are worked out: its fragment
shader writes its depth, and Vulkan is told that the depth written is never nearer than the ball's
quad, so the test can come first. wgpu, the engine's graphics layer, tells only Vulkan and OpenGL ES
that; on a Mac (Metal), and on Windows where the driver knows DirectX 12 but not Vulkan, each hidden
ball is worked out and then thrown away.

**Done when** the HIV-1 capsid, space filling, is drawn with the early test on a Mac and on Windows
with DirectX 12, every picture as it is without it, and the CHANGELOG says how much faster.

- [x] naga writes it for Metal (`[[depth(greater)]]`) and DirectX (`SV_DepthGreaterEqual`), and wgpu
      lets a device ask for it there: in the engine's copy of wgpu (Gizmo's `vendor/`).
- [x] The same in wgpu itself: wgpu 31.0 (December 2026) writes it for Metal and DirectX 12 and lets
      a device ask for it there, so the engine's copy goes when the engine moves to wgpu 31.
- [x] Measured where GitHub's machines can, before and after: on its Mac, Apple's graphics through a
      virtual machine, and on Windows with DirectX 12 drawn by WARP; every picture the same, byte for
      byte (`.github/workflows/gizmo-on-mac-and-windows.yml`, which tries any commit of Gizmo's so).
- [ ] Measured on a Mac with Apple's graphics and on a Windows machine with a graphics card, before and
      after: by whoever has one.

## 1.3 — In a browser

A link that opens a structure, with nothing to install: for a reader of a paper, a class, a
colleague without the program. The engine runs in a browser already; gizmol's windows, files and
threads do not.

**Done when** a page shows `4hhb`, or a file dropped on it, as the window does, with its menus,
selections and styles; opens a session; plays a trajectory larger than the browser lets a page keep,
read as it is shown; and saves a picture.

- [x] Files from the page: dropped, chosen, or fetched by identifier; trajectories read a frame at a
      time from the file the person chose.
- [x] What runs in a thread now (films, plots, surfaces) run where a browser lets it.
- [x] A page with gizmol on it, built by CI with each release: <https://bdrtr.github.io/gizmol/>, since 0.4.0.

## 1.4 — What a figure still needs another program for

A reader of a paper sees chain A orange and its inhibitor green, the stacking on a tyrosine, the
neighbour in the crystal that a loop leans on. Each of these sends whoever draws it to another
program today, and what was laid over something else in gizmol cannot be taken there.

**Done when** a figure of a ligand in its pocket, in colours of one's own, with every kind of contact
that PLIP names between them, is made in gizmol alone; a selection or a superposed structure, saved,
is read by PyMOL, ChimeraX and gemmi with every atom where gizmol draws it; and what a crystal's
symmetry puts beside a molecule is where gemmi puts it.

- [x] A colour of one's own for what is selected, by name or as `#rrggbb`: by key, menu and command,
      kept in sessions and scripts, and in the key to the colours.
- [x] What is selected, or all of it, saved as PDB or mmCIF, where it is drawn: one structure laid
      over another, an assembly, a frame of a run.
- [x] The contacts not found yet: aromatic rings stacked, a cation over a ring, halogen bonds; and water
      bridges, as PLIP names these too.
- [x] How much of a run each contact is there, in percent of its frames: in a table, and beside what
      is drawn.
- [x] Colour by hydrophobicity, of amino acids and of surfaces.
- [x] A crystal's neighbours: the molecules its symmetry puts within a distance of what is selected.
- [x] Several frames drawn at once: the models of an NMR entry, some of a run's.

## 1.5 — How far a structure can be trusted, and what it says

1.4 was for the figure; this is for the reading before it. Which residues a family keeps, how well a
model fits its map, whether two domains of a prediction lie as drawn, what a long run comes down to:
each is looked up in another program today, or in none.

**Done when** someone with an AlphaFold model, a cryo-EM entry and a run of their own can say from
gizmol alone which parts of each to believe; and every number shown for it is the one that the
database, MolProbity or GROMACS gives.

- [x] Colour by values of one's own: a table with a number for each residue, such as how conserved it
      is, drawn on the cartoon and on surfaces, with its key.
- [x] Structures laid over one another by what is selected: a pocket on a pocket, a domain on a domain.
- [x] An entry's map fetched with its identifier, of X-ray and of cryo-EM entries; how large it is
      said first.
- [x] AlphaFold's predicted aligned error as a plot, where what is marked is selected on the model.
- [x] A Ramachandran plot: the residues whose backbone is doubtful, a click away.
- [x] The clusters of a run: a few frames that stand for all, and how much of the run each does.
- [x] What is drawn as a 3D model, GLB and STL, for slides and for printers.
- [x] How well a model fits its map, residue by residue: the Q-score, as the EMDB gives it.

## 1.6 — What differs between two structures, and where something could bind

An enzyme open and closed, a mutant beside its wild type, a protein with a drug and without: two structures
are laid over one another today, and what differs is then looked for by eye. And the question before any
of it, where there is room for a drug, takes another program.

**Done when** someone with two structures of one protein can say from gizmol alone which parts moved, how
far and what they touch now, and where its pockets are; and every number shown for it is the one that the
wwPDB's reports, MDAnalysis or fpocket gives, or why not is said.

- [x] How far each residue lies from its like in the structure it is laid over: as a colour and as a table.
- [x] From one structure to another as a film: the way between two that are alike.
- [x] Side chains that are bent as hardly any is, as the Ramachandran plot has it for backbones.
- [x] A map of contacts: which residue is near which, in one structure, and what differs in two.
- [x] Sugars as the symbols that papers draw them by (SNFG).
- [x] Where water, ions or a ligand are through a run, as a density.
- [x] Pockets and cavities: where, how large, between which residues, and through a run.

## 1.7 — What a run does, beyond how far it moves

A run is laid over itself, plotted as RMSD and RMSF, clustered, and its contacts and waters counted. What it
does in between takes other programs: whether it stays as compact as it was, which parts keep their fold,
how long a bond lasts, and along which few motions it mostly goes.

**Done when** someone with a run can say from gizmol alone how compact it is through it, which residues are
helix or strand in which frames, how long its hydrogen bonds last, and which motions it mostly makes; and
every number shown for it is the one that GROMACS or MDAnalysis gives, or why not is said.

- [x] How compact it is: the radius of gyration through the run, as a plot and as a table.
- [x] Which parts keep their fold: the helices and strands of every frame, residue by frame.
- [x] How long a hydrogen bond lasts, and how often it forms again, beside in how much of the run it is there.
- [x] The motions it mostly makes: the principal components of its alpha carbons, how much of all its
      motion each is, the run along the first two, and each drawn as arrows and played.

## 1.8 — What holds a complex together

Two chains that lie against one another are shown, and their contacts are drawn if one is selected. How much of
each the other covers, which residues that is, what crosses between them, and which base of a double helix
pairs with which, is asked of PISA and of DSSR today.

**Done when** someone with a complex can say from gizmol alone which residues of two chains are at their
interface, how much area it buries and what holds it, of every pair of chains that touch; and which bases of
a DNA or an RNA pair, and how. Every number shown for it is the one that PDBePISA or the wwPDB's own files
give, or why not is said.

- [x] The interface between two parts: its residues, how much of each the other buries, and its area; as a
      table, and selected.
- [x] What crosses it: the hydrogen bonds and salt bridges between the two, counted and listed.
- [x] All the interfaces of what is shown at once: each two chains that touch, how large and how held, in the
      window; a click selects one.
- [x] The base pairs of DNA and RNA: which base pairs with which and how, drawn, selected, and as a table.

## 1.9 — What is known of it already

A structure is opened to see something that is known of its protein by other means: the active site, the
domain a paper is about, the residue a disease changes. All of that is written in the protein's own numbers, in
UniProt and the databases around it, and is looked up there today, and then counted over to the structure's
numbers by hand.

**Done when** someone who opens an entry can say from gizmol alone which protein each chain is and which of its
amino acids each residue is, where UniProt has its sites, its domains and its variants, and which residues the
archive's own validation doubts: each selected, coloured and listed. Every number is the one SIFTS, UniProt or
the wwPDB gives, or why not is said.

- [x] Which protein a chain is, and where in it: every residue's number in its protein of UniProt's, as SIFTS
      has it; said, selected by, and as a table.
- [x] What UniProt says of the protein there: its sites, regions and modified residues, fetched by its
      accession; selected by kind, named at a click, and listed.
- [x] Its domains, Pfam's and CATH's: each in a colour of its own, and selected by name.
- [x] Its variants: the ones UniProt knows and what each does, on the structure; selected and listed.
- [x] What the wwPDB's validation report says of each residue: its fit to the density, its clashes, its
      outliers; as colours and a table.

## 1.10 — Crystals and materials

gizmol reads what biology and simulations write. A mineral, a battery's cathode or a framework comes as a CIF
with its atoms in fractions of a cell, or out of VASP, and is looked at in VESTA or OVITO: by its cell and how
it repeats, the bonds that go on into the next cell, the polyhedra about its metals, and how it vibrates.

**Done when** someone with a crystal's CIF or a POSCAR can make the figure a paper on it has, with the cell,
the atoms and bonds the cell's faces cut made whole, and the polyhedra about the atoms they choose; and can
watch a mode a program worked out. Every atom is where gemmi and ASE have it.

- [x] What crystals are written in: a CIF with atoms in fractions of the cell, filled by its symmetry, and
      VASP's POSCAR.
- [x] More of it than the cell: cells side by side, and the atoms and bonds that its faces cut made whole.
- [x] Polyhedra: about the atoms asked for, their neighbours as the corners of a solid.
- [x] Vibrations: the modes a program found, each as arrows and as a motion to play.

## Not in 1.x

Building and editing molecules, docking, running simulations: others do these well, and gizmol
should open what they write.

## How the order was chosen

People first, since what they trip over is worth more than any guess here, so 0.1 is small and ends
in a release. Then the one change that is dear to put off: every style, colouring, label, session
and script written while a molecule has a single style would be written again. The stages 0.3 to 0.6
need 0.2 and not each other; if those who use gizmol need another order, that is the order.

After 1.0, those who run simulations first, as before: they have the files gizmol reads least of, and
clusters to read them on. Then a Mac as fast as the rest, which needs a change to the engine's
graphics layer and a Mac to measure it on. The browser last: the largest change, for those who have
other viewers there already.

Then, with 1.4, back to the figure: what other viewers draw and gizmol does not. The colours first, as
the smallest; the rest by a guess at how many figures need it, which whoever draws them may correct.

1.5 turns from showing to judging. The two small ones first, which anyone may need; then by how often
the answer is looked up elsewhere, again a guess.

1.6 goes from the smallest to the largest. Clashes between atoms are left out, as MolProbity finds them only
once it has placed every hydrogen its own way; so are working out a potential, which APBS does, and a
ligand drawn flat.

1.7 is for those who run simulations again, the owner's choice among four (20 December 2026): the other three were
what holds a complex together, what the databases know of an entry, and materials. From the smallest to the largest,
as 1.6; each has GROMACS and MDAnalysis to be held against.

1.10 is the last of the four, which the owner left to be taken when the rest was done (21 December 2026). What
is read first; then by what a figure of a crystal needs before it is one.

1.9 is the third of them, chosen after 0.7.0 (20 December 2026). The numbers first, as all the rest is written in
them; then by how near to hand each is: UniProt's own entry has the sites and the variants, the domains and the
validation are each another's.

1.8 is the second of those four, chosen next (20 December 2026). It builds on what there is, the area water can
touch and the contacts, so the two small ones first; the base pairs last, as they are a thing of their own.
