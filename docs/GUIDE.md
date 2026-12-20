# Guide

What gizmol does, and how it decides what to draw. Everything here is in the menus along the top of
the window, with its key beside it. Who opens it for the first time is better off with
[first steps](FIRST-STEPS.md).

- [Opening something](#opening-something)
- [Moving about](#moving-about): [without a mouse](#without-a-mouse), [larger text](#larger-text)
- [Picking and measuring](#picking-and-measuring)
- [Selecting](#selecting)
- [Styles](#styles): [cartoon](#cartoon), [surface](#surface)
- [Colours](#colours)
- [One part another way](#one-part-another-way)
- [Names and measurements that stay](#names-and-measurements-that-stay)
- [Hydrogen bonds and contacts](#hydrogen-bonds-and-contacts)
- [Densities, orbitals and potentials](#densities-orbitals-and-potentials)
- [Sites and hidden parts](#sites-and-hidden-parts)
- [Undo](#undo)
- [The sequence](#the-sequence)
- [Several structures](#several-structures): [what moved](#what-moved), [from one to another](#from-one-to-another)
- [Biological assemblies](#biological-assemblies)
- [What a crystal has beside it](#what-a-crystal-has-beside-it)
- [Trajectories](#trajectories): [whole molecules](#whole-molecules-and-the-box), [frames at once](#several-frames-at-once)
- [Sessions](#sessions)
- [Pictures](#pictures)
- [Views and films](#views-and-films)
- [Scripts](#scripts): [typed in the window](#typed-in-the-window),
  [made of what was done](#made-of-what-was-done), [from Python](#from-python),
  [for another program](#for-another-program)
- [The command line](#the-command-line)
- [In a browser](#in-a-browser)
- [What is read from a file](#what-is-read-from-a-file)
- [Large structures](#large-structures)

## Opening something

**A file** (O): the system's own file dialog, listing what gizmol reads; several can be chosen. Files
can also be given on the command line.

**An entry of an archive** (F): type its identifier into the field beside the menus and press Enter.
`4HHB` is that entry of the Protein Data Bank; `P69905`, a UniProt accession, is the structure
AlphaFold's database has of that protein. What was fetched is kept in the system's cache folder,
under `gizmol`, and read from there the next time. Its map is fetched [likewise](#the-map-of-an-entry).
With an entry of the Protein Data Bank, PDBe is asked [which proteins its chains are](#which-protein-a-chain-is),
once, and UniProt for [what it says of them](#what-uniprot-says-of-a-protein), PDBe for [their
domains](#domains) and the wwPDB for [its validation report](#what-the-archive-s-validation-says) when those are
asked for. gizmol uses the network for nothing else, but to fetch an entry that a [session](#sessions) names.

A file that is open is watched, and read again when it changes. If the last frame is shown, new ones
are followed as they come, so gizmol can be pointed at the output of a running simulation. A file
that cannot be read, or that is half written, is refused with the number of the line that is wrong,
and what was there before stays.

## Moving about

| | with the mouse | with keys |
|---|---|---|
| turn | drag | Shift and an arrow, held |
| move sideways | drag with the right or the middle button, or with Shift | Ctrl (Cmd on a Mac) and an arrow, held |
| zoom | wheel | + and −, held |
| centre on an atom | double click on it, or on a letter of the sequence | `centre #120`, [typed](#typed-in-the-window) |
| come near to what is selected | | Z |
| put the view back | | R |

### Without a mouse

**F10** opens the menus: ← and → go from one to the next, ↑ and ↓ to their items, Enter does one, and Escape
closes them. All that a key does is in them, with the key beside it.

What is pointed at with a mouse is named with words instead. **W** goes to the field for a
[selection](#selecting), such as `#120` for an atom or `chain A and 57` for a residue, and **Enter** opens the
line for [commands](#typed-in-the-window): `measure #120 to #431` is a distance, `draw ligand as surface` what
the list on the right has a row for, `frame 120` a place on the timeline, `level 2` and `scale 5` what is
dragged there.

A letter is the one the keyboard writes, whatever its layout: the keys named here are where they are printed.

### Larger text

**Ctrl +** has what is written in the window larger, menus and panels with it, **Ctrl −** smaller, and
**Ctrl+0** as it was: from 75 to 300 per cent, as far as the window has room for it. It is so again the next
time; `--text-size 150` is for one time alone. The letters in pictures have [a size of their
own](#a-size-in-print).

**Ctrl+I** takes away what the corner says of the molecule. What was asked for last, what is picked and
measured, and what is amiss are still said there.

## Picking and measuring

A click picks the atom under the pointer. The text in the corner names it as the file does: element,
atom, residue, the authors' residue number, chain, its number in the file and its position.

Two picked atoms give a distance, three the angle at the second, four a dihedral angle (with IUPAC's
sign). They are measured in the frame shown, so a measurement can be followed while a trajectory
plays. A click on a picked atom lets it go; a click on nothing, or Esc, lets them all go. K
[keeps](#names-and-measurements-that-stay) what is measured.

## Selecting

Styles, colours, N, H and Z are for what is selected, and for everything when nothing is. Esc
selects nothing. What is selected has green dots, in the molecule and under the letters of its
sequence; the field at the top right says what it is.

- **A click** picks an atom, which selects its residue.
- **Ctrl and a click** (Command on a Mac) adds a residue to what is selected, or takes it out; on a
  letter of the sequence too.
- **A drag along the sequence** selects the residues under it. With Ctrl it adds them.
- **In words**: W, or a click in the field. What a click selected is there to go on from.
- **From the Select menu**: the ligands, the protein, the water; or what is around the selection,
  its whole chains, everything but it.

The words:

| | |
|---|---|
| `all`, `none` | |
| `protein`, `dna`, `rna`, `nucleic`, `polymer` | the chains a cartoon is drawn along |
| `water`, `ion` | an ion is a residue of one atom |
| `ligand` | everything else: cofactors, drugs, sugars, lipids |
| `sugar` | of those, the sugars that [have a symbol](#sugars-as-symbols) |
| `metal` | the atoms that are metals: of the alkali and alkaline earth metals to the transition metals, the lanthanides, and aluminium to bismuth |
| `uniprot P69905`, `uniprot 58-87` | the residues of that protein of UniProt's, and those at these of a protein's own numbers: [which protein a chain is](#which-protein-a-chain-is) |
| `domain PF00186`, `domain pfam`, `domain cath` | the residues in that [domain](#domains), by its accession or its name, or in any of Pfam's or of CATH's |
| `variant` | the residues where UniProt knows a [variant](#what-uniprot-says-of-a-protein) of the protein |
| `feature active-site`, `feature binding-site, site` | the residues that UniProt has such a feature for: [what UniProt says of a protein](#what-uniprot-says-of-a-protein) |
| `paired`, `unpaired` | of DNA and RNA, the nucleotides whose bases [pair with another's](#base-pairs), and those whose do not |
| `neighbours` | what [the crystal has beside it](#what-a-crystal-has-beside-it), where that is shown |
| `backbone`, `sidechain` | of proteins; of DNA and RNA, the sugars and phosphates, and the bases |
| `helix`, `strand`, `coil` | of proteins, as drawn in the frame |
| `chain A`, `chain A, B` | |
| `structure 1hho`, `structure 2` | one of [several](#several-structures), by its name or its place |
| `40`, `40-60`, `52A`, `-5--1` | residues by number |
| `HEM`, `ALA, GLY` | residues by name |
| `atom CA`, `atom H*` | atoms by name, `*` standing for any ending |
| `element Fe` | |
| `#120`, `#1-100` | atoms by their number in the file |
| `alt B`, `alt none` | atoms of one [conformation](#residues-in-several-conformations), by its letter; those in one place alone |
| `occupancy < 1` | by how much of the crystal has the atom there |
| `b > 50`, `confidence < 70` | by B factor, or what the file has in its place |
| `charge < 0` | by the charge the file gives, e |
| `within 5 of X` | atoms within 5 Å of one of `X`, and `X` itself |
| `residues X`, `chains X` | every residue, every chain, with an atom in `X` |
| `not X`, `X and Y`, `X or Y`, `(X)` | `not` binds closest, then `and`, then `or` |

Words are read in any case, names of chains as they are written. What is in double quotes is a name
and not a word. Other programs' words for these are read too: `resi`, `resid`, `resn`, `resname`,
`name`, `elem`, `altloc`, `byres`, `same residue as`, `sheet`, `solvent`.

Distances are measured in the frame shown when the words were typed, and what they found stays
selected while a trajectory plays.

## Styles

Ball and stick, space filling, licorice, cartoon, surface and see-through surface, on keys 1 to 6, and sugar symbols,
on Ctrl+4.

Double and triple bonds are drawn as two or three thin sticks in ball and stick, and for the ligands
of a cartoon or a surface. Aromatic rings are in the Kekulé form the wwPDB's dictionary writes them
in. A PDB file states no bond orders, so its amino acids and nucleotides take theirs from a table of
that dictionary's; its ligands' bonds are drawn single. So are an XYZ file's.

### Cartoon

What a protein, DNA or RNA is first shown as. Each protein chain is a band through its alpha
carbons: coiled along a helix, broad and ending in an arrow along a strand, a thin tube between.
Ligands, ions and cofactors are in ball and stick, and water is left out.

Helices and strands are the ones the file states. If it states none they are worked out from the
backbone's hydrogen bonds, by the rules of DSSP (Kabsch and Sander, 1983), in each frame. On
GroEL–GroES (1AON) 95 % of residues come out as deposited. The text in the corner says which it is.

DNA and RNA are a tube through their sugars with a rung to each base, so that the rungs of a base
pair meet. DNA is violet and RNA magenta.

### Sugars as symbols

Ctrl+4, *Sugar symbols* in the Style menu, is the cartoon with each sugar as the symbol that papers draw it by, the
[Symbol Nomenclature for Glycans](https://www.ncbi.nlm.nih.gov/glycans/snfg.html) (SNFG): glucose a blue ball, mannose
a green one, *N*-acetylglucosamine a blue cube, fucose a red cone, sialic acid (Neu5Ac) a purple diamond. Sticks join those
that are bonded, and the first to the protein it is on. Which symbols there are, the key to the colours says (Ctrl+K), and
the text in the corner how many of each.

```bash
gizmol 6vxx --style sugar-symbols --key --image spike.png
gizmol 3d11 --draw "sugar as sugar symbols, chain"
```

The colours are always the nomenclature's, since in another colour a symbol is another sugar; the sticks have the
part's. Where half of a symbol is white, as of an acid, the outlines (7) keep it apart from a white background. A click takes
a sugar whole, and `sugar` selects all that have a symbol. Narrowed to a site, with N, its sugars are atoms.

A sulphate or a phosphate on a sugar is drawn as atoms beside the symbol, as a paper writes 6S there; a methyl or an
acetyl on one of its oxygens is not seen. A sugar is known by its name: the PDB's, 276 of them, or those that CHARMM36
and GLYCAM06 give them in simulations. One that has no symbol, or whose ring is not whole, stays in ball and
stick, as does a residue that is a sugar and more, such as sucrose or a detergent.

### Surface

The molecular surface of the proteins, DNA and RNA (solvent-excluded, after Richards and Connolly):
what a ball of 1.4 Å, a water molecule, can touch as it rolls over them. Ligands stay in ball and
stick in their pockets. Where there is no protein, DNA or RNA, it is the surface of everything but
water.

Radii are Bondi's, and hydrogens count only if the file has them. Distances are exact, on a grid
0.3 Å apart for a small protein and wider for a large one, to keep to about half a million
triangles: 0.44 Å for haemoglobin, 1.4 Å for GroEL–GroES. The window goes on with what it showed
while the surface is made, 0.2 s for haemoglobin.

The see-through surface has the cartoon and the ligands inside it. A click goes to what is inside,
and to the surface where nothing is.

## Colours

C steps through them.

- **Standard**: atoms by element (Jmol's palette), [beads](#coarse-grained-systems) by kind, the cartoon by
  structure.
- **Chain**: the cartoon and each chain's carbons and beads in one of ten colours; other elements as before.
- **Rainbow**: each chain from dark blue at its first residue, through yellow, to dark red at its last, to see
  how it folds.
- **B factor**: from blue at the lowest, through grey, to red at the highest. The column may hold a
  crystal's B factors or whatever a program wrote there, such as `gmx rmsf -oq`.
- **Structure**: of [several](#several-structures), each one's carbons and cartoon in a colour of its
  own.
- **Confidence**: AlphaFold's pLDDT in the colours of its database, for a file that says it is a
  prediction.
- **Charge**: every atom from red, the most negative, through grey to blue, as far on one side as on
  the other, where the file gives charges: MOL2, and SDF's whole ones.
- **Hydrophobicity**: each amino acid from teal, the least hydrophobic, through grey to ochre, the most, by Kyte
  and Doolittle's numbers (1982): −4.5 for arginine, +4.5 for isoleucine. The cartoon has it, a surface all
  over, and of balls and sticks the carbons and beads. Ligands, modified amino acids and DNA are as in the
  standard colours. Where a ligand lies in a greasy pocket is seen on the surface round it:
  `gizmol 1iep --style surface --colour hydrophobicity`.
- **Pfam**, **CATH**: each [domain](#domains) in a colour of its own, once the domains were fetched; what is in
  none is white.
- **Values**: each residue by [a number of your own](#values-of-your-own), out of a table.
- **Q-score**: each residue by [how well it fits](#how-well-a-model-fits) the density that is open, blue where it
  does and red where it does not.
- **Displacement**: each residue by [how far it lies from its like](#what-moved) in the first of several structures,
  blue where it does not and red from 5 Å on.
- **Potential**: a surface by an electrostatic potential whose [map](#the-potential-on-a-surface) is
  open, red under zero and blue over it. Atoms and the cartoon are as in the standard colours.

The text in the corner says what the ends of a scale are.

The colours of chains, the rainbow, values, Q-scores, displacements, structures, contacts, confidence, hydrophobicity and of maps can be told apart by someone who
does not see red or green as others do: their least difference is checked as it looks to eyes without the cones
for either, not only to all three. Where a figure has few chains, the first four are the farthest apart.

### Values of your own

How conserved each residue is, what its mutations do, how fast it exchanges: whatever a table has a number
of for each residue is drawn on the cartoon and on surfaces. The Colour menu's last item asks for the
table's file; as a command and an option it is

```text
values conservation.csv
values scores.csv column "grade" from 1 to 9
gizmol 4hhb --values "scores.csv column grade from 9 to 1" --style surface --key --image grades.png
```

A table is text with a line for each residue, its columns apart by commas, semicolons, tabs or blanks:

```text
chain,number,grade
A,45,8.2
A,46,3.1
```

- The residue's number is as its file's authors have it, with the insertion code if it has one (`52A`). Its
  column is called `number`, `residue number`, `resi`, `position` or the like; the chain's `chain`. Where the
  first line names no columns, the first of whole numbers is the residues', and one before it the chains'.
  `A:45` in one column is read too.
- Without a chain, a line is of that residue in every chain. A column `structure` says which of
  [several](#several-structures) it is of. The copies a chain has in an assembly have its values.
- The value is the last column of numbers, or the one named after `column`. Of several lines for one
  residue, such as each of its mutations, it is the mean.
- The colours go from blue at the lowest, through grey, to red at the highest; where some values are under
  zero and others over it, as far on both sides, so that grey is zero. `from 1 to 9` has them end there, and
  `from 9 to 1` has them the other way round.
- **A residue that the table has no value for is yellow**, not grey, so that it is not taken for a middling
  one; the key says `no value`. Of balls and sticks the carbons have the colour. Ligands and water without
  a value are as in the standard colours.

The tables gizmol writes are read too: `rmsf all into moves.csv` and then `values moves.csv` draws how much
each residue moves on the structure, and `areas all into open.csv` how open each is. The values are for what
is shown, whatever is coloured by them: `draw chain B as surface, values`. `values off` takes them away. A
session and a script name the table's file and do not hold it, so keep it beside them.

### A colour of your own

**Ctrl+Shift+C** (Cmd+Shift+C on a Mac), or the Colour menu, asks for one: one of
[the names CSS has](https://www.w3.org/TR/css-color-4/#named-colors), as `orange` or `dark green`, or its
numbers, as `#ff8c00`. With something selected it is for that alone, so chain A in orange and its
ligand in green are two selections and two colours. As commands:

```
draw chain A as cartoon, orange
draw ligand as licorice, #2e8b57
```

The cartoon has it, a surface has it all over, and of balls and sticks the carbons and beads; oxygens,
nitrogens and the rest keep their element's colour, so that they are still seen for what they are. Where
there is no carbon in what it is for, as in `water`, `ion` or `element S`, every atom has it. Whether two you choose are told apart by every eye is not checked.

## One part another way

With something selected, the keys and menus of styles and colours are for it alone, over whatever
the rest is drawn as: click a residue of the cartoon and press 3 for its sticks, or select `ligand`
and press 2. Esc, and the keys are for everything again; what was drawn another way stays so.

**The list** of what is drawn comes up on the right once there is more than one part to it; L hides
it and brings it back. A click on a row selects that part, and styles and colours are then for it
alone, where it is in the list. The mark before it turns it off and on, the arrows move it, and ×
takes it away.

Where two parts have the same atom, the later one decides. Sticks over a cartoon leave the ribbon as
it is.

A surface of some residues is their patch of the surface of the whole chains they are in, so a
pocket is open on the side its ligand is on.

## Names and measurements that stay

**I** writes the names of what is selected beside it: the residues', as `His87`, `dA5` or `HEM`; with
I again its atoms', as `NE2`; and again, none. Only what is drawn is named. If the residues are of
several chains, each says which: `Asp25(B)`. I with nothing selected takes every name away.

**K** keeps what is measured between the atoms picked: a dashed line and the value on the molecule,
and a row in the list on the right, where it can be turned off, selected or taken away. There can be
as many as you like, and each follows the frames of a trajectory.

Names move aside for one another, and are drawn over everything. At most 500 are written. Names,
measurements and contacts are in pictures too, as large beside the molecule as in the window; in a transparent
picture they are dark with a white edge, to be read on any background.

## Hydrogen bonds and contacts

**X** draws what holds what is selected to everything else, dashed: its hydrogen bonds and salt
bridges; X again, every other kind of contact too; and again, none. With nothing selected it is the
ligands' or, where there are none, everything's, such as the bonds between a protein's strands.
Everything's are within a chain too; a selection's are only with what is not selected, so that
`chain A` shows what holds it to chain B. They are found again in every frame of a run, and a row in
the list turns them off. What is hidden has none.

| | drawn | when |
|---|---|---|
| hydrogen bond | blue | the hydrogen is within 2.5 Å of the nitrogen or oxygen that takes it, and the angle at it is over 120° (Baker & Hubbard 1984, as MDTraj applies it) |
| salt bridge | orange | the nitrogen of a positive group is within 4 Å of the oxygen of a negative one (Barlow & Thornton 1983) |
| hydrophobic contact | pink | two carbons, bonded to nothing but carbon and hydrogen, are within 4 Å (as in PLIP, Salentin et al. 2015) |
| π stack | green | the middles of two flat rings are within 5.5 Å, one less than 2 Å off the other's axis, and the rings within 30° of flat on one another or of upright (PLIP) |
| cation–π contact | yellow | a positive group is within 6 Å of a flat ring's middle, and less than 2 Å off its axis (PLIP) |
| halogen bond | violet | a chlorine, a bromine or an iodine is within 4 Å of an oxygen, a nitrogen or a sulphur, 165 ± 30° from its carbon and 120 ± 30° from what the other is bonded to (PLIP) |
| water bridge | turquoise | a water has a hydrogen bond to what is selected, in blue, and to something else, 71 to 140° from it |

A line of the middle two is from a ring's middle. The rings are those of five or six atoms that all share in
double bonds: those of phenylalanine, tyrosine, histidine and tryptophan, the bases, a ligand's. A histidine
stacked on a ring is not also a charge over it. Fluorine makes no halogen bonds, as it has no side without
electrons; PLIP counts it. With everything asked for, a water's bonds are hydrogen bonds like any other. A metal's
bonds are drawn as bonds. [What PLIP finds, beside this](CHECKED.md#contacts).

The corner counts each kind, says by whose criterion, and which there are none of. Other programs use
others, often wider ones, and count more.

To see the residues too, narrow the view to them with N, or name them with I:

```bash
gizmol 1iep --around STI --contacts STI --label 'residues within 4 of STI'
```

**Hydrogens** are used where the file has them. Where it has none of a residue's, as in most crystal
structures, they are put 1 Å from their atoms as the other bonds leave room, and one that can turn, a
hydroxyl's or a water's, turns to the bond; the corner then says `hydrogens placed`. Such a residue is
taken to be as in water at pH 7: acids without their proton, aliphatic amines with one more, and
histidine either way. If that matters to what you look at, open a file with the hydrogens added. Of a
ligand whose file gives no bond orders, as a PDB file does not, what a nitrogen can do is guessed from
its shape; SDF, MOL2 and mmCIF say.

Of a salt bridge's two groups the two nearest atoms are joined, and a carbon is in one hydrophobic
contact with a residue, its nearest. Contacts through the faces of a simulation's box are not looked
for. Of two structures laid over one another none are between the two; of a ligand or a protein docked
to another, they are. Where the file of the protein has a ligand of its own in the same place, hide that.

### Through a run

**Ctrl+X** writes beside each contact that is drawn in how many of the run's frames it is there, in percent: of
the polar ones first where none are drawn, and again, no more. They are counted while the window goes on, all
over the run first, so that the numbers soon change little; the corner says how far that is. `--contacts-percent`
and `--polar-contacts-percent SELECTION` draw them so in a picture, which waits for them:

```bash
gizmol md.gro md.xtc --contacts-percent ligand --around ligand --image held.png
```

A contact is the same in another frame if it is of the same kind and between the same two residues: an acid that
turns holds on with its other oxygen. Any water is the same, so that `water` has the percentage of the frames in
which some water is there. What is not there in the frame shown is not drawn, but it is in the table, which has
them all, with their mean length, of the shortest in each frame:

```bash
echo 'follow-contacts ligand into held.csv' | gizmol md.gro md.xtc --no-window --run -
```

The table says how each contact lasts, too. One that is there in half of the frames may hold through the first
half of the run, or let go and form again a hundred times: *times formed* is how many stretches of frames, one
after another, it is there in, *lasts* how long such a stretch is on average, and *longest* the longest of them,
in the run's own time where its frames are evenly apart in it, else in frames. A stretch of one frame lasts as
long as from one frame to the next, so a run written more often has shorter ones: say how often with the numbers.

## Pockets and cavities

Where could something bind? *Pockets: the room between its atoms*, in the Show menu, finds the room there is
between the atoms of what is selected or, with nothing selected, of the proteins, DNA and RNA: the groove a
ligand lies in, a channel, a hole inside. Each pocket is filled with balls in a colour of its own, the largest
in the first, and the corner says how many there are and how large the largest is. A click on one selects the
residues it is between, to narrow to them (N) or to write them down; the menu's item again, and they are gone.
`pockets protein` does it in a script, and `--pockets protein` from the command line:

```bash
gizmol 1iep --pockets "protein and chain A" --image pockets.png
echo 'pocket-list protein into pockets.csv' | gizmol 1iep --no-window --run -
```

They are between the atoms that are said and no others: of `protein`, where a ligand is bound is a pocket; of
`all`, what the ligand leaves of it. Hydrogens do not count, and the beads of a coarse-grained system have none.
`pocket-list SELECTION` has each pocket as a row of a table: how large it is, in Å³, how many alpha spheres it
is of, whether it is open, where its middle is, and the residues it is between, as a selection.

They are found as fpocket finds them (Le Guilloux, Schmidtke & Tufféry, 2009; its version 4.2). A sphere that
touches the middles of four atoms and holds none is an alpha sphere, and those with a radius from 3.4 to 6.2 Å
are neither the gaps of a well packed inside nor the open water. Spheres whose middles are 2.4 Å apart or less
are one pocket, one after another, and fewer than fifteen are none. A pocket's volume is that of its spheres,
each taken 1.6 Å smaller than it is: about what is left beside the atoms. As in fpocket, a sphere between four
atoms that move far more than most, and not alike, by their B factors, is left out; not where those are a
prediction's confidence. There is no score here of how well a drug would bind: the largest pocket is first.

A pocket is **closed**, a cavity, where a water in it has no way out: no path on which a ball stays 3 Å from
the middle of every atom, which is a water beside a carbon. fpocket does not say this.

### Pockets through a run

Pockets open and close as a molecule moves. While they are drawn, each frame of a run has its own. *Pockets
through the run*, in the Frames menu, finds them in every frame and shows where they were as a
[map](#densities-orbitals-and-potentials): at each place, in how many of the frames there was room in a pocket,
in percent. It is first drawn where that is half of them, and the wheel, or `level 20`, sets it.
`pocket-density protein into open.dx` writes the map, in cells of 1 Å or `with cells of 2`. As for
[where water stays](#where-water-and-ions-stay), lay the frames over one another first (G).

## Densities, orbitals and potentials

A map gives a number at every point of a grid: a crystal's electron density, what an electron
microscope saw, an orbital, an electrostatic potential. gizmol draws it where that number is at one
level, and reads CCP4 and MRC files, Gaussian cubes and OpenDX. Open a map (O) over a structure and
it is laid on it; open it with none, and it is shown by itself. A cube brings its own molecule.

```bash
gizmol 1iep 1iep-density 1iep-differences --around STI
```

### The map of an entry

*Fetch the map of the entry shown*, in the File menu, or `fetch maps` in a script, has the map that goes with
the structure and lays it on it: what was measured, to see the model against. Of several structures it is
for the one selected in the list, or the first.

- **Of an X-ray structure** there are two, which the [PDBe](https://www.ebi.ac.uk/pdbe/) works out from the
  data deposited with it: the density (2mFo−DFc), and how what was measured differs from the model (mFo−DFc):
  green where there is something that the model lacks, red where it has too much. They are also entries of
  their own, `1iep-density` and `1iep-differences`, wherever an identifier is typed or given. Many older
  structures have none, as their data were not deposited.
- **Of one by cryo-EM** it is the reconstruction in the [EMDB](https://www.ebi.ac.uk/emdb/) that the
  structure's file names, such as `EMD-11638`, first drawn at the level its authors recommend.

Cryo-EM maps can be hundreds of megabytes. How large a map is, is asked first, and one of more than 30 MB is
fetched only once you have seen that and ask again; the corner says how much of it has come. A script fetches
what it names. A map that was fetched is kept, as a structure is.

| | |
|---|---|
| the level higher and lower | PgUp and PgDn, Ctrl+wheel, or its line in the list on the right |
| lines, a see-through surface, a surface | Y |
| only near what is selected, or all of it again | the Map menu |
| under the level's negative too | the Map menu |
| one of several maps for these | a click on its row |

The corner says what each map is and where it is drawn. A crystal's level is in σ, how far the
numbers are spread about their mean, as crystallographers give it. Any other's is in the file's own
unit, and σ is added for a microscope's density.

| | first drawn at | as |
|---|---|---|
| a crystal's electron density | 1.5 σ, blue | lines |
| differences, where the file's name has `diff` or `fofc` in it | 3 σ, green, and −3 σ, a darker red | lines |
| a microscope's density | what 1 in 100 of its points are over | a surface, seen through over a structure |
| an orbital | 0.02, blue, and −0.02, orange | a see-through surface |
| an electron density of quantum chemistry | 0.002, about a molecule's size | a see-through surface |
| an electrostatic potential | 1 kT/e, blue, and −1 kT/e, red; a cube's, 0.02 | a see-through surface |

These are where to begin, not what is right: a microscope's density has a level its authors
recommend, in its entry of the EMDB, which is where one fetched from there begins. A file does not say whether it is of differences. If a name
misleads, turn on the level's negative.

**What is near atoms.** A crystal's density goes on without end. It is drawn within 2 Å of the atoms
that are drawn, so that what lies further off does not cover them, and in a site within 2 Å of the
site's. Density that no atom explains is therefore out of sight beyond that: to look for it, open the
map by itself, which draws the whole unit cell. Any other map is drawn whole, though a microscope's
density in a site is only what is within 3 Å of it, as is any of them near what is selected.

Of a cube with several orbitals the first is on and the others are in the list. A map too large to be
drawn as it is has every second or third of its points taken, and the corner says so: narrow it to
what is selected to see it all. Where a structure is laid over another, its map stays as the file has
it.

### How well a model fits

Open a structure and its density, and colour it by the Q-score (C, or the Colour menu): each residue from blue, where the
density has its atoms as clearly as they can be, through grey to red, where it does not show them.

```bash
gizmol 7bv2 EMD-30210 --colour q-score --key
echo 'q-scores chain A into q.csv' | gizmol 7bv2 EMD-30210 --no-window --run -
```

A Q-score (Pintilie and others, 2020) is how well the density round an atom correlates with what there is round one
that is seen well: 1 where it is so, 0 where the density says nothing of it, under 0 where there is less at the atom than
round it. A residue has the mean of its atoms, without hydrogens. The EMDB and the wwPDB's validation reports give the
same numbers, [to the thousandth](CHECKED.md#how-well-a-model-fits-its-map) for nearly every residue. The colours go
from 0.8 to 0.2 in every entry, so that two can be held side by side; the corner has the mean of all atoms.

What is good depends on the resolution, as a worse map has fewer details to fit. By the line its authors drew through
the entries of the EMDB, a protein has on average

| resolution, Å | 2 | 2.5 | 3 | 3.5 | 4 | 5 |
|---|---|---|---|---|---|---|
| Q-score | 0.75 | 0.66 | 0.56 | 0.47 | 0.38 | 0.19 |

so at 4 Å a model that is right is mostly grey to red. Look for what is redder than the rest of its entry: an end or a
loop that is not seen, a side chain the wrong way, a stretch moved along by one.

It is of the atoms where they are drawn, in the frame shown, so a model laid over another is held to the map where it
lies then. Of several maps it is the first density in the list, but for one drawn under its negative too, which is of
differences. A crystal's density is fitted the same way, though Q-scores are seldom given for one: it was worked out
with the model's own phases, and so it looks like the model more than a microscope's does.

### The potential on a surface

Open a structure and the potential that [APBS](https://www.poissonboltzmann.org) worked out for it,
draw a surface (5) and colour it by the potential (C, or the Colour menu):

```bash
gizmol 1crn.pdb 1crn_pot.dx --style surface --colour potential --image potential.png
```

Red is negative, blue positive, light grey zero. The colours go to ±5 kT/e, and what is beyond has
the colour of the end; the map's line in the list on the right says how far they go and is dragged
for more or less, as is `--scale 10`. Figures that are to be compared need the same. Each place has
the potential 1.4 Å off the surface, where the middle of an atom lying on it would be, as in ChimeraX.
Dark grey is where the map does not reach.

A cube of the potential does the same for a small molecule, in atomic units and to ±0.05, where its
title or its name says what it is: `electrostatic potential`, or `esp`. Of several potentials the
first in the list is the one. The surface is the molecule's own, not one of its electron density.

## Sites and hidden parts

**N** narrows the view to the residues within 5 Å of what is selected: click one atom of a ligand to
see its binding pocket, with the waters that bridge it. With nothing selected it is what surrounds the
ligands. The site is in ball and stick over
the cartoon, and ribbons in front of it are cut away. In the surface style it is the pocket's part
of the surface with the ligand in it. N again, or R, shows everything.

**H** hides what is selected, to see past it; where that is picked atoms, their whole chains. On a
surface, the face the hidden chain was bound to is closed over and shows. H with nothing selected
brings everything back.

## Undo

**Ctrl+Z** (Cmd+Z on a Mac) undoes the last change to what is drawn: a style or a colour, a part
hidden, moved or taken away, names, measurements, the background, the light, a view kept, a structure
added, closed or opened in place of another. What was selected then is selected again. **Ctrl+Shift+Z** or Ctrl+Y does
it again. The last 200 changes are kept.

Turning, moving and selecting are not changes to undo. The camera goes back only where undoing a
site or a structure would leave it looking at nothing.

## The sequence

Along the bottom, the residues of a chain as one-letter codes in tens, coloured as the cartoon is,
with a gap where the model misses some. Each chain has a tab. A click on a letter picks its residue,
a double click centres on it, and a drag selects what it passes over; what is selected in the
molecule is marked here. S hides the panel.

## Several structures

D adds files to what is shown, and an identifier typed after a `+` (`+ 1hho`) adds an entry. Several
identifiers with spaces between them open together. Each structure is listed at the top of the panel
on the right: a click on it selects it, and × closes it. Styles, colours, the sequence and
measurements work across all of them, and no bond or surface joins two. Where two files have the
same name, the second is called `run-2`.

**M** lays the others over the first, and M again puts them back where their files have them. The
two chains whose sequences align best are found (Needleman–Wunsch, BLOSUM62), and the alpha carbons
of aligned residues, or C4′ in DNA and RNA, are fitted in the least squares. Pairs that stay more
than 2 Å apart are then left out a few at a time and the rest fitted again, as ChimeraX's
*matchmaker* does, so a part that moved does not pull the rest away from where it agrees. The text in
the corner gives the RMSD over the pairs kept and over all of them. Structures with no chain alike
are laid over each other atom on atom, if they have the same atoms in the same order.

With something selected, **M** goes by that alone: a pocket on a pocket, a domain on a domain, and the rest
goes along. `superpose by chain A and 40-60` in a script and `--superpose-by "chain A and 40-60"` do the
same. The selection is looked for in the first structure, the one that stays, and what is paired with each
residue is the one its sequence is aligned with, however that is numbered. If it has none of them, it is
looked for in the one that moves. Where it is in several chains, like a pocket between the two of a dimer,
each goes on the chain alike that lies nearest, since files do not name them in one order. Of a ligand, or of
fewer than three residues, the atoms with the same names are paired: `superpose by HEM`. The corner says which
chains or residues were paired.

The fit is of the first frames, and a trajectory moves as a whole with it. A structure with fewer
frames than another stays in its last while that plays.

### What moved

With one laid over the other, colour them by displacement (C, or the Colour menu): each residue by how far its alpha carbon,
or its C4′ in DNA and RNA, lies from that of its like in the first structure. Blue is where the two agree,
red is 5 Å and more.

```bash
gizmol 1ake 4ake --superpose --colour displacement --key
```

Adenylate kinase with its inhibitor and without: the core is blue, and the two parts that close over the inhibitor are red.
`displacements all into moved.csv` has the numbers, a line for each residue with its like; `displacements chain A
and 40-60` a few of them.

- Chains go together by their sequences, and of several that are alike the nearest two; residues as those are
  aligned, however they are numbered. What has no like in the other, such as a loop that one of them lacks, is yellow.
- In the first structure each residue has the farthest of all that are like it.
- It is of the structures as they lie. Laid by everything, what moved is what does not agree with the rest; laid by a
  domain (select it, then M), it is how the others stand to that. Chains that two crystals have arranged otherwise
  are far apart all along: that is how they are arranged, and not a change in any. Not laid over one another, the
  corner says so.
- Through a run it is of the frame shown. With [several frames at once](#several-frames-at-once) each is held to the
  first of them.

### What touches what

*Contact map: which residues touch*, in the Show menu, or `contact-map` in a script, shows every two residues of the
first structure as a square at the foot of the window, with a dot where they touch: where two of their atoms,
hydrogens aside, are within 4.5 Å. A helix is a line beside the diagonal, two strands side by side a line along it
or across it, and what holds two domains or two chains together is away from it.

With a second structure that is alike, it is what differs in the two:

```bash
gizmol 1ake 4ake --superpose --contact-map
```

**Grey** is what touches in both, **blue** in the first alone, and **orange** in the second alone, with how many there
are of each under the square. *Select what differs* selects the residues of those on the models.

- The **pointer** says how far apart the two residues it is over are; a **drag** marks a rectangle, says how many touch
  in it and selects the residues along both its sides; a **click** selects the two. What is **selected** is marked
  along the top and the left.
- Two that touch in one structure alone are more than 5.5 Å apart in the other. Between that and 4.5 Å they count as
  touching in both, as a hair's breadth is no difference.
- Residues next to one another in a chain, or next but one, always touch, and are left out.
- Residues are [alike](#what-moved) as for the displacement, and what has no like in the other is not in the square.
  Of several chains that are alike the nearest is taken, as of the two of 4AKE, so lay the structures over one another
  first (M). Otherwise how they lie makes no difference.
- Of more than two structures it is the second against the first, or the one chosen in the list; with the first
  chosen, that alone.
- Through a run it is of the frame shown, and follows it.

`touching all into touching.csv` has them as a table, with how far apart they are in either structure;
`touching chain A and 13` those that one residue touches. For what holds them, as hydrogen bonds, see
[contacts](#hydrogen-bonds-and-contacts).

### From one to another

*A morph of the structures*, in the Show menu, has the first become the second, and that the third if there is
one, as a run of 60 steps from each to the next. Lay them over one another first (M): it goes from where the
one lies to where the other does. Space plays it, and *film of every frame* in the Frames menu makes a film
of it. It is written as a file beside where pictures go (`4ake-to-1ake-1.cif`), and shown in place of the structures.

```bash
echo 'superpose on
morph into adk.pdb with 90 steps' | gizmol 4ake 1ake --no-window --run -
gizmol adk.pdb --film adk.mp4
```

It is a drawing of what differs, and **not how the molecule moves**: nothing in it knows of energies, and what
happens halfway is made up. For that there are simulations.

- What is near each atom turns with it, so that a domain swings as a whole, and then the distances are brought to
  what lies between the two structures'. Bonds stay [within a hundredth of an Å](CHECKED.md#from-one-structure-to-another) of that, root mean square.
- It has the atoms that are in all of the structures: of residues that are [alike](#what-moved) those with the same names, and
  ligands and ions of one name that lie beside each other. What only one has, water among it, is left out. The names are
  the first structure's, so that of a mutation it has the side chain as far as the two have it in common.
- Chains that the two have arranged otherwise may pass through each other on the way. Show an assembly of one chain (A), where the
  file has one.
- An end of a chain that lies elsewhere altogether, and now and then the end of a side chain that turns half round,
  may go there in a jump halfway.

## What holds a complex together

Two chains that lie against one another keep water from part of each: that is their interface.
`interface chain A with chain B`, in the command line (Enter) or a script, says how large it is and selects the
residues at it, of both chains, to narrow to them (N), draw their contacts (X) or write them down:

```text
interface protein and chain A with protein and chain D
```

For barnase and barstar (1BRS) it answers `interface: 778.1 Å²`, and what is buried of each, in how many residues.
What one part buries of the other is the area water can touch of it by itself, less what it can still touch with
the other beside it; the interface's area is half of what the two bury of one another, as PISA has it, and a
residue is at the interface if any of it is buried. Water is of neither part, whatever chain its file gives it:
say `protein and chain A` where a chain's ligands and ions are not to count either.
`interface-residues chain A with chain B into interface.csv` has each residue at it, with how much of it water can
touch in its own part alone and how much of that is buried.

The answer goes on with what crosses the interface: how many hydrogen bonds, salt bridges and other
[contacts](#hydrogen-bonds-and-contacts) there are between an atom of the one part and an atom of the other, by the
rules those are drawn by. `interface-contacts chain A with chain B into held.csv` lists them, each with its two
atoms and its length. PISA counts otherwise: a hydrogen bond there is an acceptor within 3.9 Å or so of a donor,
whichever way its hydrogen points, and a salt bridge two charged atoms within 4 Å, each pair of atoms once; here a
hydrogen bond has its hydrogen within 2.5 Å and pointing, and a salt bridge is two groups, once.

*Interfaces: which chains lie against which*, in the Show menu, `interfaces on` or `--interfaces`, has all of
them at once, as a square at the foot of the window: the chains along it and down it, in the file's order, a place
the lighter the larger the interface of its two chains, and dark where they do not touch. Under it are the five
largest, each with its area and the hydrogen bonds and salt bridges that cross it. The pointer says the two chains
under it; a click there, or on one of the list, selects the residues at that interface. A chain is the amino acids
or nucleotides of one, without what is bound to it. `interface-list all into interfaces.csv` has every one as a
row of a table.

The two parts are whatever is said: two chains, a protein and its DNA, a ligand and all else (`ligand with
protein`). Areas depend on how wide atoms are taken to be; gizmol's are the elements' own, and PISA's are within a
few percent of them.

## Which protein a chain is

The numbers a structure's authors gave its residues are often not the protein's own: a construct begins in the
middle of it, a crystallographer counts as an older structure did, a protease is numbered from its own first
residue and not its polyprotein's. What is known of a protein, in UniProt and in papers, is known by the protein's
numbers. An entry of the Protein Data Bank says which protein of UniProt's each chain is, and which stretch of
it: `proteins all` says so for what is shown, and a click on an atom has the protein and the residue's number in it
after the atom's own.

```
proteins all
chains A, B: P03367, 501 to 599 of it (as SIFTS has them)
```

`uniprot 58-87` selects the residues at those numbers of their proteins, `uniprot P69905` those of that protein,
and `uniprot P69905, 58-87` both; `protein-numbers all into numbers.csv` has each residue with its protein and its
number there.

A file's own word for it is as old as the file: UniProt has since taken a first methionine into a sequence, made
one protein of two, or renumbered a polyprotein, and of 105 well-known entries the files of 50 are behind in
some residue. So with an entry opened by its identifier gizmol asks PDBe once for what SIFTS has, which is kept
up with UniProt, and keeps the answer beside the entry; the numbers are then those, and `proteins` says whose
they are. A file of your own has what it says itself, and so has a prediction of AlphaFold's, which is numbered
as its protein. A PDB file's `DBREF` records are not read yet: open the entry as mmCIF for its proteins.

## What UniProt says of a protein

Where a protein's active site is, what binds where, which residues are modified, where its domains begin and end
and which residues vary between people is written in its entry of UniProt's, each as a feature: a kind, and a
stretch of the protein in its own numbers. *What UniProt says of its proteins*, in the Show menu, or `features`,
fetches the entries of the proteins shown, once, and says what each has:

```
features
P00374 DYR_HUMAN, Dihydrofolate reductase: 1 domain, 8 binding sites, 1 alternative sequence, 2 natural variants, 8 mutagenesis, 1 sequence conflict
```

From then on `feature binding-site` selects the residues that have such a feature, by the kind's name in
UniProt with dashes for its spaces: `active-site`, `binding-site`, `site`, `modified-residue`, `domain`, `region`,
`disulfide-bond`, `natural-variant`, `mutagenesis` and the rest, several with commas between; a kind the proteins
have none of is answered with those they have. A click on an atom says what its residue is, after its number in
the protein. `feature-list all into known.csv` has every feature of the proteins: where it is, what UniProt says of
it, for a variant what is changed into what, and how many of its residues are among those asked for, since a
structure seldom has all of a protein.

```bash
gizmol 1dhf --run - <<'END'
features
draw feature binding-site as licorice
label feature natural-variant
picture bound.png
END
```

The variants UniProt knows, those that people or strains have and what each does, are features too: `variant`
selects the residues that have one, a click on such a residue says what is changed into what, and `variant-list all
into variants.csv` has each with the residue of every chain that lies there, by the number its authors gave it,
and whether the structure has there what the protein has, what the variant has, or another amino acid:

```
protein,from,to,was,is,what,chain,residue,number,structure,here it is
P68871,7,7,E,V,in SKCA; Hb S; at heterozygosity confers resistance to malaria; dbSNP:rs334,B,GLU,6,4hhb,E as the protein
```

What was fetched is kept beside the entries and is there the next time without being asked for. `features
P00374.json` reads an entry from a file of your own, as `rest.uniprot.org/uniprotkb/P00374.json` gives it. An
isoform has no entry of its own, and a protein that UniProt has since made others of is refused with their names.

## Domains

A protein is made of domains, stretches that fold by themselves and are found again in other proteins. Pfam
names them by families of sequences, CATH by the folds of structures. *Domains: Pfam's and CATH's*, in the Show
menu, or `domains`, fetches those of the entries shown from PDBe, once, and says what they are:

```
domains
Pfam: PF07714 PK_Tyr_Ser-Thr (P00520 242-493) · CATH: 3.30.200.20 Phosphorylase Kinase; domain 1 (P00520 230-317), 1.10.510.10 Transferase(Phosphotransferase); domain 1 (P00520 318-498)
```

*Pfam's domains* and *CATH's domains* in the Colour menu, `colour cath` or `--colour cath`, then have each
domain in a colour of its own, the same in every chain of the protein, and what is in none white; the key names
them. `domain PF07714` selects one by its accession or its name, `domain cath` all that CATH has, and so
`draw domain 3.30.200.20 as surface` draws one. `domain-list all into domains.csv` has each with where it is in
its protein and how many of its residues are here.

```bash
gizmol 1iep --run - <<'END'
domains
colour cath
key on
picture lobes.png
END
```

A domain is kept by where it lies in its protein, in UniProt's numbers, so that copies of a chain in an assembly
and the same protein in another structure have it too; two chains whose domains end a residue apart have one
domain, as far as either goes. A few residues of a domain that are of no protein of UniProt's, a tag's, are left
out for that reason. A domain that is mostly of none, as the variable domains of an antibody are, is kept by
its chain instead, `chain H 1-107` by the chain's own sequence from its first residue: it is that chain's
alone, in a colour of its own, and the key tells several of one family apart by where each is. `domains FILE.json` reads them from a file of your
own, as `www.ebi.ac.uk/pdbe/api/mappings/1iep` gives it. A prediction of AlphaFold's is no entry of the PDB's and
has none here; UniProt's own domains of it are [features](#what-uniprot-says-of-a-protein): `feature domain`.

## What the archive's validation says

Every entry of the Protein Data Bank has a validation report, the archive's own judgement of it: how well each
residue fits the density that was measured, which atoms are too near to others, which bonds, angles, backbones
and side chains are as hardly any are. *The wwPDB's validation report of it*, in the Show menu, or `validation`,
fetches the report of the entry shown, once, and says what it has:

```
validation
1IEP: 728 residues: 43 fit the density badly, 183 have clashes, 9 odd bonds or angles, 7 are Ramachandran outliers, 13 rotamer outliers · its table: …/1iep.validation.csv
```

`validation RSRZ` then colours the residues by a number of it, as [values of your own](#values-of-your-own) are
coloured, with the key and all:

| | |
|---|---|
| `RSRZ` | the fit to the density, in standard deviations from what residues of the kind have at that resolution: over 2 is an outlier; the colours run from −4 to 4 in every entry |
| `RSCC` | how well the density of the model agrees with the measured about the residue: 1 is all |
| `clashes` | how many of its atoms are too near to another's |
| `geometry` | how many of its bonds, angles, chiral centres and planes are odd |
| `outliers` | in how many of the five ways it is an outlier: fit, clashes, geometry, backbone, side chain |

`validation-list all into report.csv` has what the report says of each residue, the backbone's and the side
chain's verdicts too; the whole table is kept beside the entry, where `validation` says. `validation
mine_validation.xml` reads a report of your own instead, as the wwPDB's deposition gives it for a structure that
is not out yet, gzipped or not.

The report is of the entry as it was deposited: the first model, each residue in its first conformation. A
structure without measured data has no fit. Of several structures, it is the first entry's. The
[Ramachandran plot and the rotamers](#which-residues-are-doubtful) are gizmol's own verdicts on whatever is shown; this
is the archive's on its entry, and the two mostly agree. A page in a browser cannot ask for a report, as the
wwPDB's server does not answer pages.

## Base pairs

Which base of a DNA or an RNA holds which is its base pairs: the rungs of a double helix, and the pairs that fold
an RNA. *Base pairs: which base holds which*, in the Show menu, `base-pairs nucleic` or `--base-pairs nucleic`,
finds them among what is selected, or all the DNA and RNA, and draws the hydrogen bonds that hold each pair, between
the two bases alone; the corner says how many there are, and of which kinds. Again, and they are gone.

Two bases are a pair if they lie in about one plane, neither over the other, with two or more of their nitrogens
and oxygens within 3.6 Å of one another. A pair is **Watson–Crick** where it is held as theirs are, A with U or
T, G with C; a **wobble** where G holds U a step along; and of some **other** kind else, as those of Hoogsteen and
the pairs in the corners of a folded RNA. What a base is goes by its atoms, so a modified base is what it was made
of. `paired` selects the nucleotides that are in a pair and `unpaired` the others, the loops and bulges of an
RNA: `draw unpaired as licorice`. `base-pair-list nucleic into pairs.csv` has each pair as a row.

```bash
gizmol 1ehz --base-pairs nucleic --draw "unpaired as licorice" --image trna.png
```

## How far to trust a prediction

AlphaFold says two things about what it predicts. How sure it is of each residue's surroundings is its pLDDT, which
the *confidence* colours show. How sure it is of where the parts lie to one another is its **predicted aligned
error**: two domains may each be right, and how they are drawn together mean nothing.

*Predicted aligned error (PAE)*, in the Show menu, or `pae` in a script, shows that as a square at the foot of
the window, as AlphaFold's database does. For every two residues it is how far, in Å, the one along the square
may be off once the prediction is laid on the truth by the one down its side: dark is sure. Dark squares along
the diagonal are domains; where it is dark away from it too, two domains, or two chains, lie as drawn.

- The **pointer** says it of the two residues it is over.
- A **drag** marks a rectangle, selects the residues along both its sides on the model, and has their mean.
  From corner to corner of a dark square it selects a domain; with **Ctrl** it adds to what is selected.
- A **click** selects the two residues.
- What is **selected**, there or anywhere else, is marked in yellow along the top and the left.

A prediction fetched from AlphaFold's database has its error fetched too. Of your own, gizmol looks for the file
beside the structure's, as ColabFold (`…_scores_rank_001_….json`), AlphaFold 3 (`…_confidences.json`), its
server (`…_full_data_0.json`) and the database name it; elsewhere the menu asks for the file, or a script names
it: `pae scores.json`. One of another structure, with more residues or fewer, is refused. `--pae FILE` opens it
from the command line, `--pae P69905` the database's.

## Which residues are doubtful

Between two peptide bonds an amino acid turns about two bonds only, by the angles φ and ψ, and most pairs of those
have its atoms run into one another. Where a model has a pair that is hardly ever seen, it is mostly wrong
there; a few are right, and those mostly matter, so look at the map.

*Ramachandran plot*, in the Show menu, or `ramachandran on` in a script, has a dot for each amino acid of the
frame shown, φ along and ψ up. Behind the dots, the lighter blue is where 98 in 100 of good structures' residues
are, *favoured*; the darker where nearly all the others are, *allowed*; and where there is none, a dot is an
*outlier*, red. These are the regions that [MolProbity](https://molprobity.biochem.duke.edu) and the wwPDB's
validation reports judge by. Over the square stand the shares of each: of a good model, about 98 % are favoured and
not more than 1 in 2000 an outlier.

- The **buttons** under it show one kind of residue at a time, as glycine, proline, what is before a proline, and
  isoleucine and valine each bend in their own way. One with outliers is red and says how many.
- The **arrows** go from one outlier to the next, of every kind, select it and turn the view about it. *select all*
  selects them all, to be drawn as sticks, say.
- A **click** on a dot picks its residue; with **Ctrl** it adds to what is selected. What is selected, there or
  anywhere else, is ringed in green.

The first and last residue of a chain, and those beside a gap, have only one of the two angles, and no dot. Of
residues in several conformations it is the first. `backbone SELECTION into FILE.csv` writes the angles, the kind,
how many in 100 of that kind are bent still more rarely, and the verdict. `--ramachandran` shows the plot
from the command line. It shows in the same corner as the aligned error of a prediction, one of them at a time.

### And their side chains

A side chain turns about its bonds too, by the angles χ1, χ2 and so on, outwards from the backbone, and about most it
keeps to one of three places: near 60° (*p*, for plus), 180° (*t*, trans) and −60° (*m*, minus). A leucine is mostly
*mt* or *tp*. Such a way of being bent is a **rotamer**. One that is hardly ever seen was mostly drawn where the map
shows nothing, or with its end the wrong way round; where it is right, something near it holds it so.

*Rotamers of the side chains*, in the Show menu, or `rotamers on` in a script, shows them in the same square and with the
same buttons, arrows and clicks, χ1 along and χ2 up, a kind of residue at a time. At least 2 in 100 of good
structures' side chains are bent more rarely than a *favoured* one, at least 3 in 1000 than an *allowed* one; of a
good model at most 3 in 1000 are *outliers*. These are MolProbity's limits too.

- Of those with **three or four** angles, as lysine, the blue is as it would be if the others were at their best. A
  red dot on blue has its third or fourth angle where it hardly ever is.
- Those with **one**, as serine and valine, have only the places along; up the square they are in the order of the chain.
- The **pointer** says the angles and the rotamer's name; over a button, how many of its kind are outliers.

`side-chains SELECTION into FILE.csv` writes the name, how many in 100 of its kind are bent still more rarely, the verdict
and the angles. `--rotamers` shows the square from the command line. Glycine and alanine have nothing to turn, and one
whose atoms are not all in the file is left out.

## Biological assemblies

A crystal's file lists only what is different in it, which can be half of the molecule, or two of
it. If the file says how the whole is made (`REMARK 350`, `_pdbx_struct_assembly`), the first
assembly it states is what opens: a virus's shell from one protein, say. A goes to the next one, and
after the last to the atoms as the file lists them. Of several structures it is for the one selected.

Copies of chain `A` are called `A-2`, `A-3` and so on. A picked atom keeps its number in the file.

## Crystals of chemistry and materials

A mineral, a salt or a framework comes as [a CIF with its atoms in fractions of the cell, or as a
POSCAR](#what-is-read-from-a-file), and opens as the contents of one unit cell; **U** draws the cell. Two metals
that lie near are not bonded in such a crystal, as they would be by their sizes: in an oxide each is held by
the oxygens between.

The cell's faces cut what the crystal holds together: an atom on a corner is there once and its like on the
other corners is not, and a titanium at the cell's edge has two of its six oxygens. **Ctrl+B**, or `neighbours
within 2.2 of all`, puts beside the cell the atoms of the next cells that are so near to it, as [what a crystal
has beside it](#what-a-crystal-has-beside-it) is shown of a protein, atom by atom here: with the reach of a bond,
every atom of the cell has all its bonds. `neighbours` selects them, to be drawn in another way or hidden.

`cells 2 2 2 into larger.vasp` writes the cell so many times along each of its edges, as a POSCAR, and shows
that: a larger cell of the same crystal, for a figure, or to go on with elsewhere.

**Polyhedra.** A crystal is drawn by the solids its atoms make: the octahedron of six oxygens about each
titanium, the tetrahedron about a silicon. *Polyhedra: an atom's neighbours as a solid*, in the Show menu, or
`polyhedra metal`, draws about each of the atoms asked for the solid whose corners are the atoms bonded to it,
where it has four or more that do not lie in one plane; each is seen through, in its atom's colour. With
nothing selected the menu takes the metals, which `metal` selects; `polyhedra element Si` is of the silicons.
An atom whose neighbours a cell's face cut off has none, as a solid of four of its six would be a shape the
crystal has not: bring them in first (`neighbours within 2.2 of all`), or look at a larger cell. What was
brought in is the corner of a solid and the middle of none. `polyhedron-list into solids.csv` has each: its
atom, how many corners and of which elements, how far they are on average, and how much room it has.

A zinc in a protein has its four ligands so too: `polyhedra element Zn`.

```bash
gizmol rutile.cif --run - <<'END'
neighbours within 2.2 of all
polyhedra metal
box on
picture rutile.png
END
```

## Vibrations

A program of quantum chemistry that has found how a molecule vibrates writes its normal modes: for each a
wavenumber and which way every atom goes. gizmol reads them from [a Molden file, or an XYZ file of modes as
ASE writes it](#what-is-read-from-a-file), and `vibrations` says what there is:

```
vibrations
3 vibrations, 1383.7 cm⁻¹ to 3009.2 cm⁻¹
```

`vibration 8` draws that mode as arrows on the atoms, the one that goes furthest 1.2 Å long, in the direction
that shows most of them outside their bonds, since a mode is as much the one way as the other; it is a part of
what is drawn, so a picture, a session and a script have it, and `vibration off` takes it away. `vibration 8 into
stretch.xyz` writes the mode as a run of 24 frames that swings out, back and as far the other way, the atom that
goes furthest by 0.4 Å, and shows it: to be played, or made a film of. `vibration-list into modes.csv` has every
mode's wavenumber, how strongly it absorbs where the file says, and which atom goes furthest. An imaginary mode,
the way down from a saddle, has an `i` after its wavenumber and a number under zero in the table; a translation
or a rotation that a program writes with every atom still is counted in the numbering and not otherwise.

```bash
gizmol water.molden --run - <<'END'
vibration 8
picture stretch.png
vibration 8 into stretch.xyz
film stretch.mp4
END
```

## What a crystal has beside it

A loop can be as it is because another molecule of the crystal leans on it, and a pocket can be closed
by one. **Ctrl+B** (Cmd+B on a Mac) shows those that the crystal's symmetry puts within 5 Å of what is
selected, or of everything where nothing is; again, it takes them away. The distance is yours with
`neighbours within 8 of ligand`, and `--neighbours "within 8 of ligand"` has them in a picture:

```bash
gizmol 1iep --neighbours "within 5 of chain A" --draw "neighbours as cartoon, lightgrey" --image packing.png
```

A chain with an atom that near is shown whole, with its ligands and its water, and is called as an
assembly's copies are: `A-2`, `A-3`. They are atoms like the others, to be drawn, measured and saved, and
[contacts](#hydrogen-bonds-and-contacts) reach them; `neighbours` selects them. What a picked atom is says
which operation put it there, `-x,y+1/2,-z+1`. One on an axis of the symmetry, which the crystal has once, is
not shown twice, and neither is what an assembly has there already.

It takes a file that states its crystal's cell and space group, as PDB and mmCIF files do. Where a virus's
file lists a part of what its crystal repeats (`MTRIX`, `_struct_ncs_oper`), the copies are of that part.

## Residues in several conformations

A crystal holds a molecule many times over, and where its copies are not all alike, the file has a
residue's atoms once for each way it is found, with how much of the crystal is so. The first it lists
is what opens, and the corner says how many residues have more. **0**, or `--all-conformations`, shows
them all, and 0 again the first.

An atom picked then says which conformation it is of and its occupancy, `alt B` and `occupancy 0.35`,
and one conformation is seen alone by hiding the others: `--hide "alt B, C"`. To judge whether a second
one is there, look at the [density](#densities-orbitals-and-potentials) near it:

```bash
gizmol 2vb1 2vb1.ccp4 --all-conformations --style licorice --around 21 --level '1 around 21'
```

Two atoms under different letters are never there together, so neither a bond nor a contact joins them,
and a contact is found in each conformation as if it were alone. The cartoon, a surface and what is
found from a chain's shape are of the first. So is a run's structure: its frames have one place for
each atom.

## Trajectories

A run has a timeline along the bottom of the window: click on it to go to a frame, or drag through
them. Space plays the frames and pauses them, ← and → step, Home and End go to the first and the last.

They are played at 30 a second. ↑ and ↓, or the buttons beside the timeline, go from 1 a second to
5000; faster than the window draws, frames are passed over, so a run of 100,000 is gone through in
twenty seconds.

**A simulation's run** is in two files: one says who the atoms are, such as GROMACS' `md.gro` or
`md.tpr`, a PDB file, Amber's topology, CHARMM's and NAMD's PSF or LAMMPS's data file, and the
trajectory says where they are: XTC, TRR, DCD, Amber's NetCDF or LAMMPS's dump. Open them together,
in the dialog (O) or on the command line:

```bash
gizmol md.gro md.xtc
gizmol md.gro md.xtc md.part0002.xtc     # the parts of one run, one after another
gizmol md.tpr md.xtc                     # with the bonds the simulation had
gizmol system.prmtop md1.nc md2.nc       # Amber's
gizmol system.psf system.pdb md.dcd      # NAMD's: where the run began, then the run
gizmol system.data dump.lammpstrj        # LAMMPS's
```

GROMACS' run input (`.tpr`) has the bonds of the run's topology, which a GRO file has not, so they are
not worked out from distances: those of a [coarse-grained](#coarse-grained-systems) system too, whose
beads are farther apart than atoms are.

Amber's topology (`.prmtop`, `.parm7`) says who is bonded to whom and nothing of where anyone is, so it
is opened with coordinates: a trajectory, or a restart (`.rst7`, `.ncrst`, `.inpcrd`), which is a frame.
So is a PSF: with a DCD file, NAMD's binary coordinates (`.coor`), or a PDB file of the same atoms,
each a frame before the run's. A PDB or GRO file named right after a topology is where its atoms are,
and not a structure of its own.

Or open the trajectory alone, with O, over a structure that is there already: the last one whose
number of atoms it has, or the one selected. What is drawn stays drawn so. D puts it after the run
that is open instead of in its place. The atoms are where the run has them; the structure's own frame
is not among its frames. The text in the corner says when each frame is, as the file has it.

Frames are read from the file as they are shown, so a run may be larger than memory. A run that is
still being written is followed, and a last frame that is not whole is left out until it is.

A trajectory in one file with its atoms, such as XYZ or a PDB or GRO file of several models, is held
in memory whole.

### Docked ligands, and libraries

Docking writes a ligand's poses one after another into an SDF or MOL2 file. Open it beside the protein,
with D or on the command line, and ← and → go from pose to pose while the protein stays:

```bash
gizmol receptor.pdb poses.sdf --around 'structure poses'
```

The text in the corner has each one's name and its score, as the file gives it: smina's
`minimizedAffinity`, Vina's `VINA RESULT`, DOCK's `Grid_Score`.

A file of different molecules, such as a library or several ligands docked in one run, is gone through
in the same way, each molecule alone in its frames. Its name is what its residue is called and its place
among them its number, so that `residue 12` is the twelfth. An atom that was picked stays picked, and is
marked in the frames that have it. Such frames are no run: they are not laid over one another, smoothed
or plotted.

### Whole molecules, and the box

A simulation's box repeats in every direction, and its program writes each atom where the box has it.
So a protein that has drifted over a face of the box is in two pieces at opposite sides, and two
chains of one complex may be boxes apart. gizmol puts them together in every frame:

- Every molecule is whole. What is one molecule is found once, in the first frame, from the bonds,
  those across the box included.
- Proteins, DNA and RNA that touch, nearer than 5 Å in the first frame, stay beside one another and at
  the middle of the box. In a system of neither, that is the one molecule larger than any other.
- Everything else, water and ions, lies around them, each molecule where it is nearest to the middle.

Distances within a molecule are the file's: atoms move by whole steps of the box, and all the atoms of
a frame by the same way to the middle. The coordinates are then not the file's. **J** shows them as the
file has them, and whole again; the text in the corner says which. `--as-filed` does the same on the
command line.

Molecules stay as the file has them where the frames were turned over one another afterwards and the
box was not, as `gmx trjconv -fit rot+trans` does: the box's steps no longer fit the atoms. The text
says so. What goes on from one face of the box to the other, such as graphene, stays too, and
everything else is then made whole where it is.

**U** draws the box, and a crystal's unit cell; the text gives its sides and angles. It is in pictures
and sessions, and `--box` draws it from the command line. With whole molecules in a slanted box, such
as a dodecahedron, what is drawn is the space they fill, which is the same box cut another way.

### How a run moves

A protein drifts and tumbles through a run, which hides how its shape changes. **G** lays every frame
over the one shown, as near as its alpha carbons go, and DNA or RNA by its C4′s; again, and the frames
move as they did. With something selected they are laid by that instead: by the domain that keeps still,
to see the other move, or by the residues around a ligand. Of a selection with fewer than three of
those atoms, such as a ligand, all its atoms but hydrogens lay it. The box turns with its frame.
`--fit "chain A"`, or `--fit all`, lays every frame over the first from the command line, and sessions
keep it.

**V** plots the run along the bottom of the window:

- **RMSD**, on the left: how far each frame is from the one the others are laid over. The line marks
  the frame shown; click to go to a frame, or drag along it. Time is along the foot where the frames
  are evenly apart, and the frames' numbers where they are not. Where a run has many more frames than
  the plot has columns, the line is their mean and the paler band what they reach.
- **RMSF**, on the right: how much each residue moves about its mean place. A click picks the residue,
  on the molecule and in the sequence, and one picked there is marked here.

They are of the alpha carbons and C4′s of what is selected when you press V, or of everything, and a
button measures what is selected then instead. Frames are laid over one another as G has it; if it does
not, over the first frame by the very atoms that are measured. So the RMSD of a ligand in its pocket is
three steps: select the protein, G; select the ligand, V. Atoms count alike, whatever their mass.

*Radius of gyration*, the button beside the first plot, has it of how compact each frame is instead: the root
of the mean square of how far the atoms are from their middle, each counted by its mass. It is of every atom
of the residues measured, hydrogens too, and the plot shows how it changes, not how far it is from nothing: a
protein that unfolds grows by ångströms, one that breathes by tenths. The button again, and the plot is of the
RMSD. `follow-gyration protein into compact.csv` writes it of whatever is said, as GROMACS's `gyrate` does of
a group.

A long run is measured while the window goes on, all over it first and then in between, so its course
shows at once. CSV, by each plot, writes its numbers beside the file: `md-rmsd.csv`, `md-rmsf.csv`, `md-gyration.csv`.
`--plot all` opens the plots from the command line, and with `--interface` draws them into a picture.
A [script](#scripts) writes the same tables, and those of a distance or an angle in every frame.

### What a run comes down to

A long run goes back and forth between a few shapes. *Clusters: the frames that are alike*, in the Frames menu, or
`clusters all` in a script, finds them: which frames belong together, how much of the run each cluster has, and
the one frame that stands for it. They are by the alpha carbons and C4′s of what is selected, or of everything: by a
loop, say, or a ligand, of which it is all atoms but hydrogens.

In the **square** every frame is against every other, the first at the upper left. Above the diagonal it is the
darker the more alike two are, so a run that stays in one shape is a dark block and one that comes back to it
another dark block away from the diagonal. Below it, two frames in one cluster have its colour. The pointer says how
far two are apart; a click, or a drag, goes to the frame along the square.

Under it are the five largest clusters, with the share of the run that each has; a click goes to the frame that stands
for it. *draw them at once* draws those frames over one another, as [`frames`](#several-frames-at-once) does, laid by
what the clusters are by if the run is not laid already; again, the run goes on one frame at a time.

How near the frames of a cluster are to one of them decides how many there are: − and + change it, and
`clusters chain A within 2` says it. Without one, gizmol takes the smallest at which five clusters have nine frames
in ten. Any number is a choice, so give it with the clusters, as you would for a paper.

The method is the one of Daura *et al.* (1999), `gromos` in GROMACS's `cluster`: the frame with the most others within
the distance makes a cluster with them, they are set aside, and so on. The one that stands for a cluster is
the nearest on average to the others in it. Of a run of more than 4000 frames, as many evenly apart are
compared, and of very large systems fewer; the panel says so. `follow-clusters all within 2 into clusters.csv`
writes the cluster of each frame, and `--clusters "all within 2"` shows them from the command line.

### Where water and ions stay

Water goes everywhere in a run, and is in some places far more often than in others: the waters a protein
holds, an ion's site, the pocket that a ligand finds. *Density: where what is selected, or water, is through the
run*, in the Frames menu, counts it. Space is cut into cells of 1 Å, and each has how many of the atoms were in
it on average over the frames, per Å³. That is written as a map, an OpenDX file beside where pictures go, and
shown on the structure like any other [map](#densities-orbitals-and-potentials): the wheel sets its level, and
*near what is selected* keeps it to a pocket. Of water the level has beside it how many times bulk water's that
is, 0.0333 molecules per Å³: a place at 5 × bulk held a water five times as often as a place far from everything
does. `level 0.2` sets it, in atoms per Å³, which is what other programs call the isovalue of such a file.

The cells stand still, so of a protein that drifts and tumbles nothing stays anywhere: lay the frames over one
another first (G), by the protein or by the part of it that you look at, with the molecules whole (J), as they
are unless you said otherwise. gizmol says so where they are not. Of water the oxygens are counted; of anything
else every atom but its hydrogens, and of a coarse-grained system the beads. A selection by distance, such as
`water within 5 of protein`, is of the atoms it has in the frame shown, wherever they go.

```bash
echo 'fit protein
density water into water.dx
density ions into ions.dx with cells of 0.5' | gizmol md.gro md.xtc --no-window --run -
gizmol md.gro md.xtc water.dx --fit protein --hide water --image water.png
```

The file says in its first lines what it is of: which atoms of which run, how its frames were laid, and how
many were counted. VMD, PyMOL and ChimeraX read it, and gizmol reads the densities that MDAnalysis writes. A
short run says little: of ten frames in cells of 1 Å, a cell that held a water twice is at six times bulk
already. Wider cells, `with cells of 2`, need fewer frames and show less.

### Which parts keep their fold

A helix frays at its ends, a strand lets go of its sheet, a loop folds for a while. *Helices and strands through
the run*, in the Frames menu, `secondary protein` or `--secondary protein`, finds which amino acid is in a helix
or a strand in every frame and shows it as a square at the foot of the window: the frames along it, the first at
the left, and the amino acids down it, the first at the top. A place is in the colour of a helix or of a strand,
and dark where it is neither; where the run has more frames than the square has columns, a column has as much of
each colour as its frames do. The pointer says the frame and the amino acid under it, and a press, or a drag
along, goes to that frame. Over the square is how much of the amino acids is in each on average.

They are found from where the atoms are in each frame, by DSSP's rules as [a cartoon](#cartoon)'s are, whatever a
file states of the one structure in it. `follow-secondary protein into folds.csv` writes a row for each frame:
how many amino acids are in a helix, how many in a strand, and each as a letter, `H`, `E` or `-`.

### The motions it mostly makes

A protein's thousands of atoms do not move each on its own: a domain closes over another, a loop swings, and a
few such motions are most of what a run does. *Motions: the ways the run mostly moves*, in the Frames menu,
`pca protein` or `--pca protein`, finds them: the principal components of the alpha carbons and C4′s of what is
selected, or of everything, every frame laid over one as G has it, or over the first.

In the **square** each frame is a dot: across, how far it is along the first motion, Å, and up, along the second,
to the same scale; early frames are blue and late ones yellow, so a run that goes from one state to another is two
clouds of two colours, and one that comes back is one. The pointer says the frame under it, and a press goes to
it. Under the square each of the first five says how much of all the motion it is. A click on one draws it on the
molecule as **arrows**, each atom's the way it goes, the longest 7 Å whatever the motion's size, which is in the
percentage; `pca protein with mode 1` does it in a script. *Play it* shows the frames of the run that lie along
that motion, from one end of it to the other and back, as a run of its own: they are frames of the run itself,
chosen and put in order, so nothing in them is made up. `mode 1 of protein into swing.pdb with 20 steps` writes
them.

`modes protein into modes.csv` has the first ten as a table, and `follow-modes protein` where each frame is along
the first five. How much the atoms move along a motion is its variance, Å², over the frames less one, as numpy
and MDAnalysis count; GROMACS's `covar` divides by the frames, and has all smaller by that. Of a run of more
frames than fit, frames evenly apart are gone through, and the panel says how many.

### Smoothing

Atoms shake faster than a protein moves. **E**, or the last button beside the timeline, draws each
atom at its mean over the frame shown and its neighbours, as many before as after: over 3 frames, then
5, 7, 11, 21 and 31. **Q** goes back, at last to each frame alone. `--smooth 5` does it from the command
line, pictures too, and sessions keep it.

Lay the frames over one another first (G): what turns is smaller in the mean of its frames. And look at
a smoothed run for how its parts move, not for its details: a methyl's hydrogens that go round all have
their mean on its axis, and water that wanders is drawn between the places it was at. So what is
measured is not smoothed. Distances and angles, helices and strands, selections by distance, RMSD and RMSF are of each frame as it is.

### Several frames at once

**Ctrl+G** (Cmd+G on a Mac) draws the models of an NMR entry over one another, or the frames of a run: all
of them or, of more than fifty, fifty at most, evenly apart. Again, it has them one at a time. Which ones is
yours with `frames 1, 5, 12` or `frames 1-1000 by 50`, and `--frames` has them in a picture:

```bash
gizmol 2k39 --frames all --image models.png
gizmol md.gro md.xtc --fit protein --frames "all by 100" --colour structure --image run.png
```

The models of an entry mostly lie over one another in its file; a run's frames do once G has laid them so,
which comes first.

Each frame is a structure by itself, like those of [several files](#several-structures): no bond, contact or
surface joins two. `colour structure` gives each a colour, `structure "2k39 frame 3"` is one of them and
`structure 2k39` all. `write all into models.cif` writes them, with a chain's name for each. While they are
shown there is no run: nothing plays, and the plots and percentages are of one whose frames are seen one at
a time. Frames that would have more than three million atoms between them are refused.

### Coarse-grained systems

A coarse-grained system, as Martini's, is drawn bead by bead. A bead stands for about four heavy atoms
and their hydrogens, has no element, and is as large as it is: Martini 3's regular beads 2.35 Å across
in space filling, its small ones 2.05 and its tiny ones 1.70, half the distance two of them come to.
Its colour is its kind's: apolar grey, intermediate yellow, polar orange, positive blue, negative red,
halogenated teal, water light blue; the key names those drawn. Its sticks are thicker than atoms', as
beads are farther apart.

The run input (`.tpr`) says each bead's type, so its size and kind are its type's: `SN4a` is a small
intermediate bead, `TQ5` with a charge of +1 a tiny positive one. It has the bonds too, which distances
would not find; the elastic network that martinize2 writes as bonds among a protein's backbone beads
holds its shape and is not drawn. A GRO file, or a PDB file as martinize2 and insane write them, says
neither: it is told to be coarse-grained by how far apart its atoms are, or by their names, and each
bead is regular and of the kind its name says as Martini names them — water (`W`), ions, an amino acid's
backbone (`BB`) and side chain (`SC1`), a lipid's head, glycerol and tails (`NC3`, `PO4`, `GL1`, `C1A`),
cholesterol's — or of none, dark brown. martinize2's PDB file states the bonds; a GRO file has none, so
open the run input with the run:

```bash
gizmol md.tpr md.xtc
```

A protein's backbone beads are the cartoon's amino acids, and it passes through them. Its helices and
strands are worked out from the beads' trace, as there are no hydrogen bonds to find: on ubiquitin as
martinize2 maps it they are those DSSP finds in its atoms, but for a 3₁₀ helix drawn as a helix and three
strands an amino acid longer, and through 5 ns of a run its helix and strands stay. `backbone` selects
the backbone beads, `sidechain` the rest.

## Sessions

**Ctrl+S** (Cmd+S on a Mac) saves what is shown as a session: the structures, every part and how it
is drawn, names, measurements, maps, what is selected, the background and the light, a picture's size in
print and its key, the frame, the camera and the views kept.
**Ctrl+Shift+S** saves it under another name. O, or `gizmol pocket.gizmol`, opens it as it was, and
`gizmol pocket.gizmol --image pocket.png` draws the same figure again without a window, so a figure
can be kept as the few lines that make it.

A session holds no atoms, only where they are. An entry of an archive is named by its identifier and
fetched again where it is not kept. A file in the session's folder, or in one in it, is named from
there: move or send the folder whole. Any other is named by its full path, and looked for beside the
session if it is not there.

**What was not saved** is not lost with the window: what it shows is kept every three seconds, and *As it was the
last time* in the File menu opens that when gizmol is started again. One time is kept, the last in which
something was open.

It is a text file, in [TOML](https://toml.io), to read, change or write from a script:

```toml
gizmol = 1 # this format's version

background = "white"
# light = "soft" # or "flat"
# outlines = true
# depth-cue = true
# picture = "85 × 60 mm, 300 dpi" # a picture's size in print
# key = true # the key to the colours

[view]
turned = [0.6, 0.25] # about the vertical and over the horizon, radians
distance = 42.0 # Å, to the point looked at
centre = [12.8, 22.6, 5.6]

[[structure]]
entry = "1HSG" # or file = "run/protein.pdb"
called = "1hsg"
assembly = 1 # left out, the atoms as the file lists them
# conformations = "all" # not the first alone of the residues that have several
# run = ["run/md.xtc"] # the files of a simulation's run over it
# whole = false # its molecules as the file has them
# fit = 1 # every frame laid over this one...
# fit_by = "chain A" # ...by this, not by everything
# smooth = 5 # each frame drawn as the mean of five

[[part]]
of = "all"
as = "cartoon, standard" # a style and a colouring, as --draw has them

[[part]]
of = "ligand"
as = "licorice, standard"

[[part]]
of = "water"
as = "hidden" # or alone, residue names, atom names
on = false # in the list, but turned off

[[measurement]]
between = ["chain A and 25 and atom OD1", "chain B and 25 and atom OD1"]

[[map]]
file = "1hsg_diff.ccp4" # or entry = "1HSG-differences"
# number = 2 # the second map of its file
level = 3.0 # σ of a crystal's, else the file's own unit
both = true # under the level's negative too
as = "lines" # or surface, or see-through surface
near = "ligand" # left out, all that is usual for it
# scale = 5.0 # how far a surface's colours by a potential go

[[kept]] # a view kept, as often as there are any, in their order
called = "the pocket"
way = 2.0 # seconds, to it from the one before
stay = 1.0 # seconds, at it
# frame = 120 # and any of background, light, outlines, depth-cue, key and box

[kept.view]
turned = [0.1, 0.2]
distance = 25.0
centre = [13.0, 22.5, 5.5]

[[kept.part]] # and [[kept.map]] and [[kept.measurement]]
of = "ligand"
as = "ball and stick, standard"
```

A view kept has all it says like the session itself, and needs to say only what is not so there. With
parts of its own it has those and none of the session's; `part = []` before its tables is none at all.

Later parts lie over earlier ones. At the top, `superpose = true` lays the structures over the first, and
`superpose = "chain A and 40-60"` does by that;
`neighbours = "within 5 of ligand"` shows what their crystals have there, `frames = "1-1000 by 50"`
draws those of a run at once, a table `[values]` with a `file`, and a `column` and `ends = [1, 9]` if need
be, has the [values](#values-of-your-own) that residues are coloured by,
`box = true` draws the box, and `frame` is the one shown, counted from 1. A session of a later version of gizmol's format is refused
by an earlier gizmol, not half shown.

## Atoms for other programs

**Ctrl+E** (Cmd+E on a Mac), or *what is selected, or all, as PDB or mmCIF…* in the File menu, writes the atoms that are selected, or with
nothing selected all of them, into a PDB or an mmCIF file, by the name it is given: `.pdb` or `.cif`. As a
command it is

```text
write all into both.cif
write residues within 5 of ligand into pocket.pdb
```

They are written where gizmol draws them: a structure laid over another lies over it there too, an assembly
has all its copies, and of a run it is the frame shown. (Where a run is smoothed, it is that frame itself and
not the mean that is drawn.) With them go their names, numbers, B factors and charges, the helices and strands
the file states, and the bonds another program would not find by itself: a ligand's, a disulfide's, those of
coarse-grained beads. mmCIF has double and aromatic bonds as well; PDB has no place for those.

- Two chains of one name, of two structures, get two names. In mmCIF the second `A` is `A-2`; PDB has one
  letter for a chain, so it gets a free one, and so do an assembly's copies. What became of which is said when
  the file is written.
- Atoms of a file that names none, such as an SDF, are called `C1`, `C2` and so on, in a residue `UNL`.
- PDB has no room for more than 99,999 atoms, 62 chains, or places beyond 9,999 Å. gizmol says so and writes
  nothing; mmCIF has room for all of these.
- A simulation's box is written. A crystal's cell is not, as its symmetry is not kept.
- A file that is shown is not written over.

## A 3D model, for slides and printers

*What is drawn, as a 3D model…* in the File menu, or `export drawn.glb`, writes what is drawn as triangles that
other programs have on their own terms: turned in a slide, lit in Blender, printed. The name says which of two kinds:

| | |
| --- | --- |
| `.glb` | glTF, with the colours, what is seen through, and the lines of a map. PowerPoint, Blender and web pages open it. Each part of what is drawn is an object of its own, by its name: `chain A, ribbons`. |
| `.stl` | the shapes alone, which every printer's program reads. |

```text
style cartoon
draw ligand as ball-and-stick
export drawn.glb
```

- Everything is where it is drawn, and a unit is an Å. A printer's program takes a unit for a millimetre, so
  crambin comes out 3 cm long: enlarge it there. Programs that take a unit for a metre show a molecule as large
  as a house, and fit it to their window.
- Balls, sticks, cartoons and whole surfaces are closed, as a printer needs them. A patch of a surface, as a
  pocket's, is open at its rim, and so is the surface of a map where the map is cut off.
- What holds a model together on paper does not in a printer: a ball of water is a ball by itself, and a
  cartoon's thin strands break. The surface prints best.
- How round balls are goes by how many there are, 20 to 1280 triangles each. More than some 600,000 atoms as
  balls are refused: a cartoon or a surface of as many is written.
- Names, measurements, contacts and the box are not in it, nor is the light: that is the other program's.

## Pictures

**P** draws what the window shows into a PNG at twice its size, without the text. It goes beside the
file (`1crn-1.png`, then `1crn-2.png`), and for a fetched entry into your pictures folder, or the
folder gizmol was started from in a terminal. The text in the corner says where. The Picture menu has
this and what follows too.

**T** does the same with nothing behind the molecule: a transparent PNG.

**B** steps the background through dark grey, white and black. White is the paper's, 255 of 255, and
colours are the ones the palette names: no film curve, glow or vignette shifts them.

Three keys finish a figure; the Light menu has them too, and pictures and sessions keep them.

**9** steps the light:

- *standard*: a lamp just above the eye. Round things are round, and shine a little.
- *soft*: from all around, as on an overcast day. What stands out is light, and what lies deep is dark:
  clefts and pockets show in a surface or in space-filling atoms, and the shading stays as it is
  however the molecule is turned. Nothing shines.
- *flat*: none. Every place is exactly the colour its atom has, as a key beside the figure would show it.

**7** draws a thin black line round whatever ends in front of something at least 1.5 Å farther, as an
illustrator would. It grows with the picture, so a large one for print has the same line as the window.
With the flat light, that is a drawing.

**8** has what is far fade into the background, from near the front of what is in view to its back: depth
cueing. In a transparent picture the far parts are part transparent, and fade into any page. Around a
site (N) it runs from the front of the site to its back.

```bash
gizmol 4hhb --colour chain --light soft --outlines --depth-cue --background white --image 4hhb.png
```

### A size in print

**Ctrl+P** asks for the size a picture has on paper, such as `85x60mm`, about as wide as a journal's single column. Also
`3.5x2.5in`, and `85x60mm 600dpi` for another resolution than 300 dots per inch. A frame in the window then
shows what will be in the picture, and P and T draw that, in the pixels the size takes. The PNG states its
resolution, so a page layout or a word processor places it at that size. An empty size takes the frame
away.

On paper, names, measurements and the key are in letters of 7 points and the lines round things are half a
point thick, whatever the size and the resolution.

### A key to the colours

**Ctrl+K** lists the colours in the lower left corner, in the window and in pictures: the chains, the
elements, helices and strands, what has each colour of your own, the levels of a map; for a B factor, a charge or a potential, the scale with
its ends. Only what is drawn is in it, so it follows the style, the colouring and what is hidden. The
molecule makes room for it.

The shading makes most places darker or lighter than the key has them. With the flat light (9) they are
the same.

```bash
gizmol 4hhb --colour chain --background white --size 85x60mm --key --image figure-1.png
```

## Views and films

**Ctrl+D** keeps the view: where it is seen from, the frame, what is drawn and how. **Tab** goes to the
next of those kept, turning and zooming there from wherever it is; and the list on the right has a line
for each, which goes there with a click. Its **−** and **+** are how long the way to it takes, **↑** moves
it before the one before, **×** takes it away. **Ctrl+Shift+D** keeps what is shown in place of the one last
gone to. The Views menu has all of it, and *from view to view* goes through them as their film will. A drag,
the wheel or Space ends that. Sessions keep the views, and there they can be given names.

A **film** is an MP4, at 30 pictures a second, 1080 high in the window's shape, or of the size Ctrl+P gives.
It goes where pictures go, and is drawn while the window is used for something else; the text in the corner
says how far it is.

- *film of a full turn*, in the Picture menu: once round in 12 seconds. Its end meets its beginning.
- *film from view to view*, there too: along the views kept. What is drawn changes as the way to a view
  begins, and a run goes on from the frame of the one to that of the other.
- *film of every frame*, in the Frames menu: a run at the pace it is played at (↑ and ↓). At 30 a second or
  fewer that is every frame; faster, some are passed over.

Every picture is drawn whole, surfaces and soft light too, however long that takes. `--film` makes one
without a window, of the views of a session, else of a run, else of a turn:

```bash
gizmol 4hhb --colour chain --light soft --background white --film 4hhb.mp4
gizmol md.gro md.xtc --fit "chain A" --hide water --film run.mp4 --seconds 20
gizmol pocket.gizmol --film pocket.mp4 --size 1280x720
```

The films are H.264, which players, browsers and presentations show. A second at 1920 × 1080 takes 0.2 to
2 MB; where a journal sets a limit, a smaller `--size` is what helps most.

## Scripts

A figure that has to be made again, or a hundred alike, is a script: a text file of commands, one to a
line, done from the top. A line that begins with `#` is a remark, and so is what follows a command after a `#`
with a blank on either side.

```text
# haem.gzs: the iron of a haemoglobin, and what holds it
open 4hhb
style cartoon
colour chain
draw ligand as licorice
around ligand and chain A
measure chain A and 87 and atom NE2 to chain A and ligand and atom FE
light soft
background white
turn 30 10
picture haem.png 85x60mm
save haem.gizmol
```

```bash
gizmol --run haem.gzs --no-window                   # done, and nothing on the screen
gizmol --run haem.gzs                               # in a window, which stays
gizmol 1a3n --run look.gzs --image 1a3n.png         # of one entry after another
```

Each command waits until the one before it is done, a picture drawn or an entry fetched. The first that
cannot be done ends the script and is named with its file and its line; without a window gizmol then
exits with an error, as a script of the shell or a Makefile expects. What was asked for, such as the
distance `measure` finds, goes to standard output, and what was done to standard error.

Files are named as seen from the script's own folder, those it writes too, so a figure's folder can be
moved or sent with all that makes it; a name with blanks in it is in quotation marks. `--run -` reads
standard input, whose files are as seen from the folder gizmol was started in. O opens a script too, as
does `gizmol haem.gzs`.

**The words** are those of [the command line](#the-command-line)'s options, with the same after them.
`help` lists all, `help draw` says one. Every menu's item has its command too: a word with nothing after
it does what its key does, which depends on what there is (`light next` is 9, `hide` hides what is
selected), and with something after it exactly that, whatever there was. Scripts want the second.

| | |
|---|---|
| Files | `open FILE or IDENTIFIER...`, `add` the same beside what is shown, `close NAME`, `call NAME NEW`, `save FILE.gizmol` or `.gzs`, `run FILE`; `fetch maps` has [the maps](#the-map-of-an-entry) of the entry shown, `fetch` asks in the window, where `resume` opens what was shown the last time |
| Structures | `assembly 2` or `none`, `neighbours within 5 of SELECTION` or `off`, `cells 2 2 2 into FILE.vasp` for [a crystal's cell several times over](#crystals-of-chemistry-and-materials), `vibrations`, `vibration 7`, `vibration 7 into FILE.xyz` and `vibration off` for [how a molecule vibrates](#vibrations), `conformations all` or `first`, `superpose on`, `superpose by SELECTION` or `superpose off`; `displacements SELECTION into FILE.csv`, [how far each residue lies](#what-moved) from its like in the first; `morph into FILE.pdb with 60 steps`, [the way](#from-one-to-another) from each to the next; `contact-map on` or `off`, [what touches what](#what-touches-what), in the window, and `touching SELECTION`, the same as a table |
| A run | `frame 12`, `first`, `last`, `next` or `previous`, `play`, `pace 60`, `fit SELECTION` or `off`, `smooth 5` or `off`, `frames all`, `frames 1-1000 by 50` or `off`, `whole on` or `off`, `box on` or `off`, `plot SELECTION` and `clusters SELECTION within 2` or `off` in the window: [what it comes down to](#what-a-run-comes-down-to); `secondary SELECTION` or `off`, [which parts keep their fold](#which-parts-keep-their-fold); `pca SELECTION with mode 1` or `off`, [the motions it mostly makes](#the-motions-it-mostly-makes), and `mode 1 of SELECTION into FILE.pdb`, the frames along one; `density SELECTION into FILE.dx with cells of 1`, [where it is](#where-water-and-ions-stay) through the run, as a map; `pocket-density SELECTION into FILE.dx`, [where its pockets are](#pockets-through-a-run) |
| A prediction | `pae`, `pae FILE`, `pae P69905` or `pae off`: [how far to trust it](#how-far-to-trust-a-prediction), in the window |
| A protein | `ramachandran on` or `off`: [which residues are doubtful](#which-residues-are-doubtful), in the window; `rotamers on` or `off`, which [side chains](#and-their-side-chains) are; `backbone SELECTION` and `side-chains SELECTION`, the same as tables |
| All of it | `style cartoon`, `colour chain`, `colour orange`, `values FILE column NAME from LOW to HIGH` or `off`, `clear` |
| Some of it | `draw SELECTION as STYLE, COLOURING`, `hide`, `label`, `label-atoms`, `contacts` and `polar-contacts SELECTION`, `contacts-percent` and `polar-contacts-percent SELECTION` with [how much of a run each is there](#through-a-run), `pockets SELECTION` for [the room between its atoms](#pockets-and-cavities), `base-pairs SELECTION` for [which base holds which](#base-pairs), `polyhedra SELECTION` for [an atom's neighbours as a solid](#crystals-of-chemistry-and-materials), `proteins SELECTION` for [which proteins of UniProt's its chains are](#which-protein-a-chain-is), `features` or `features FILE.json` for [what UniProt says of them](#what-uniprot-says-of-a-protein), `domains` or `domains FILE.json` for [Pfam's and CATH's domains](#domains), `validation`, `validation RSRZ` or `validation FILE.xml` for [the wwPDB's validation report](#what-the-archive-s-validation-says), `around SELECTION` for the residues within 5 Å, `site SELECTION` for itself alone; `hide nothing`, and so on, takes those away |
| What is in the list | `part 2 off`, `on`, `up`, `down`, `remove` or `as licorice, chain`; `list` says what there is |
| Selected | `select SELECTION` or `nothing`, `extend around` or `chains`, `invert`; `style` and `colour` are then for that |
| Measured | `measure ATOM to ATOM`, of three an angle, of four a dihedral; `measurement 1 off`, `on` or `remove` |
| Area | `area SELECTION`, what water can touch of it in Å²; `areas` of each residue, `follow-area` in every frame; `interface SELECTION with SELECTION`, [how much two parts bury](#what-holds-a-complex-together) of one another, `interface-residues` the residues there, and `interface-contacts` what crosses between them; `interfaces on` or `off`, every two chains that touch, in the window, and `interface-list SELECTION` the same as a table |
| Tables | `follow ATOM to ATOM`, the distance or angle in every frame; `rmsd SELECTION`, `rmsf SELECTION`; `follow-gyration SELECTION`, [how compact](#how-a-run-moves) it is in every frame; `follow-secondary SELECTION`, its helices and strands in every frame; `modes SELECTION`, the motions it mostly makes, and `follow-modes SELECTION`, each frame along them; `follow-clusters SELECTION within 2`, the cluster each frame is in; `follow-contacts SELECTION`, each contact with the rest and in how much of the run it is there; `pocket-list SELECTION`, the pockets between its atoms; `base-pair-list SELECTION`, the base pairs of its DNA and RNA; `polyhedron-list`, the polyhedra drawn; `vibration-list`, the vibrations its file has; `protein-numbers SELECTION`, each residue's protein of UniProt's and its number there; `feature-list SELECTION`, what UniProt says of its proteins; `domain-list SELECTION`, the domains of its proteins; `variant-list SELECTION`, the variants UniProt knows of them, with the residues there; `validation-list SELECTION`, what the validation report says of its residues; `atoms SELECTION`, their names and places. As CSV: the answer, or with `into FILE.csv` after it a file |
| Atoms, for others | `write SELECTION into FILE.pdb` or `.cif`, [where they are shown](#atoms-for-other-programs) |
| What is drawn, for others | `export FILE.glb` or `.stl`, [a 3D model](#a-3d-model-for-slides-and-printers) |
| Maps | `q-scores SELECTION into FILE.csv`, [how well each residue fits](#how-well-a-model-fits) the density shown; `level ±3 as lines`, `both-sides on`, `near SELECTION` or `nothing`, `scale 5` or `usual`, `map 1 off`; with `of 2:` before the rest, the second map |
| The look | `background white`, `light soft`, `outlines on`, `depth-cue on`, `key on`, `size 85x60mm` |
| The camera | `reset`, `turn 90 10` in degrees about the vertical and up, `zoom 2`, `centre SELECTION`, `camera` as a session has it |
| Views | `keep NAME`, `view NAME`, `view NAME way 3`, `stay 2`, `called NAME`, `up`, `down` or `remove` |
| Drawn | `picture OUT.png`, then a size, `letters 1.5` for larger ones and `transparent`; `film OUT.mp4`, then `turn`, `run` or `views`, `20 s`, a size and `letters` |
| The window | `panel list`, `panel sequence`, `panel text` for what the corner says, `text larger`, `smaller` or `usual`, `command`, `undo`, `redo`, `help`; `save script` asks where |

A turn is from where the camera is: `reset` first has it the same each time. The distance of a ligand's
atom from a residue's through a run, with nothing drawn at all:

```bash
echo 'follow ASP and 25 and chain A and atom CG to ligand and atom O2' |
  gizmol md.gro md.xtc --no-window --run - > distance.csv
```

**The area water can touch**, or solvent-accessible surface area, is of the surface that the middle of a
water molecule, a ball of 1.4 Å, goes over when it is rolled round the atoms. `area SELECTION` is that of the
selection alone, as if nothing else were there; `area SELECTION beside ANOTHER` is what is left of it with
the other around it. So the area that two chains hide of each other is that of each less that of both:

```text
open 2ptc
area chain E and protein                         # 9286.7 Å²
area chain I and protein                         # 3906.8 Å²
area protein                                     # 11794.9 Å²: 1398.6 less
areas chain I beside protein into inhibitor.csv  # of each residue, in the complex
```

`follow-area protein into area.csv` has it for every frame of a run. The radii are the elements' van der
Waals radii, and hydrogens count where the file has them; [how near that is to
others](CHECKED.md#the-area-water-can-touch).

A script that stands for itself begins with `defaults`: every option as gizmol starts with it, and
nothing kept of what was shown or [done](#made-of-what-was-done) before.

### Typed in the window

**Enter** opens a line along the foot of the window for any of these commands. What it answers stands over
it, and so does why one was not done; ↑ and ↓ go through what was typed before, and Escape closes it.
Files are named there as seen from the folder gizmol was started in.

### Made of what was done

**Save as a script…** in the File menu, or `save haem.gzs`, writes the script that makes what the window
shows, and the pictures, films, tables and sessions saved on the way to it, each from what was shown then:

```text
# Made by gizmol 0.2.0.
defaults

open 4hhb
draw ligand as licorice
light soft
camera turned 1.1235988 0.5245329 distance 53.05194 centre 9.2525 13.309 39.838499999999996
picture haem.png
```

It is not a list of the keys that were pressed. What was tried and undone is not in it, the camera is
where it came to rest, and everything is said outright, so the script draws the same picture whatever was
done before it. All that was done since gizmol started is in it, or since `defaults`, typed or in a script,
began anew. What no command says is named in a remark at its top. It is there to be changed: another
identifier after `open`, and the same figure is of another entry.

### From Python

A [package](../python/README.md) for Python, `pip install gizmol`, has the program in it, every command as a
method, what is measured as numbers and tables, and in a notebook shows what a view shows:

```python
import gizmol

view = gizmol.open("4hhb")
view.style("cartoon").draw("ligand", "licorice").light("soft")
view.picture("haem.png", "85x60mm")
view.measure("chain A and 87 and atom NE2", "chain A and ligand and atom FE")      # 2.14
```

### For another program

`--pipe` is for a program that wants to drive gizmol: it reads commands from standard input until that
ends, draws no window, and answers each line with one line of JSON. The first line says which gizmol it
is. `answer` is what was asked for, `note` what was done, and `error` why not; after an error it goes on
with the next.

```text
                                  {"gizmol":"0.2.0"}
open 1crn                         {}
measure #1 to #2                  {"answer":"1.50 Å"}
picture crambin.png 800x600       {"note":"picture: crambin.png"}
stile cartoon                     {"error":"no command stile: is it style?"}
```

## The command line

```text
gizmol [FILE or IDENTIFIER [RUN]...]... [MAP]... [options]
                                                    RUN: the XTC, TRR or DCD of the one before it
                                                    MAP: a CCP4, MRC, Gaussian cube or OpenDX
gizmol SESSION.gizmol [--background BACKGROUND] [--light LIGHT] [--outlines] [--depth-cue]
                      [--key] [--size SIZE] [--run SCRIPT]
                      [--image OUT.png ... | --film OUT.mp4 ...]

--superpose                                         of several files, the others over the first
--superpose-by "SELECTION"                          the same, by this and what is like it in them
--box                                               the box of a simulation, or a unit cell
--as-filed                                          molecules as a box breaks them, not whole
--fit "SELECTION"                                   every frame of a run laid over the first by it
--smooth 5                                          each frame drawn as the mean of five
--plot "SELECTION"                                  the plots of how it moves, in the window
--clusters "SELECTION [within N]"                   which of its frames are alike, and what stands for them
--secondary "SELECTION"                             which amino acids are in a helix or a strand in every frame
--pca "SELECTION [with mode 1]"                     the motions a run mostly makes, and one of them as arrows
--pae FILE | P69905                                 how far a prediction trusts how its parts lie
--ramachandran                                      how each amino acid's backbone is bent, and which are doubtful
--rotamers                                          the same of its side chain
--contact-map                                       which residues touch which, and where two structures differ in it
--interfaces                                        which chains lie against which, how large each interface is

--style ball-and-stick | space-filling | licorice | cartoon | surface | see-through-surface | sugar-symbols
--colour standard | chain | rainbow | b-factor | confidence | charge |
         hydrophobicity | pfam | cath | values | q-score | displacement | potential | structure
--colour orange | ff8c00                            everything in a colour of your own
--values "TABLE column NAME from LOW to HIGH"       residues by the numbers a table has for them
--background grey | white | black | transparent     transparent with --image
--light standard | soft | flat                      a lamp's, from all around, none
--outlines                                          lines round what is in front of something else
--depth-cue                                         what is far fades into the background
--key                                               a key to the colours
--assembly 2 | none                                 the second the file states; the atoms as listed
--frames all | "1-1000 by 50"                        these frames of a run, or models of an entry, at once
--neighbours "within 5 of SELECTION"                 what the crystal has there, beside the file's own
--all-conformations                                 of the residues that have several, not the first alone
--draw "SELECTION as STYLE, COLOURING"              some of it another way, as often as you like;
                                                    the colouring may be left out
--hide "SELECTION"                                  some of it not at all
--label "SELECTION"                                 its residues' names beside them;
--label-atoms "SELECTION"                           its atoms'
--contacts "SELECTION"                              its contacts with the rest, all kinds
--pockets "SELECTION"                               the pockets between its atoms, each in a colour
--base-pairs "SELECTION"                            the hydrogen bonds between those of its bases that pair
--polyhedra "SELECTION"                             the neighbours of each of its atoms as the corners of a solid
--polar-contacts "SELECTION"                        its hydrogen bonds and salt bridges
--contacts-percent, --polar-contacts-percent        the same, with the percentage of a run's frames that
                                                    each is there in
--measure "#12 to #40"                              a distance drawn; between three atoms an angle,
                                                    between four a dihedral
--level "LEVEL as SHAPE around SELECTION"           where a map is drawn, as what and near what, one
                                                    for each in turn: 1.5, "±3 as lines",
                                                    "0.02 as see-through surface", "2 around ligand"
--scale 5                                           how far the colours of a potential go
--around "SELECTION"                                only the residues within 5 Å of it
--select "SELECTION"                                selected as the window opens

--image OUT.png                                     no window: draw the first view and exit
--size 1600x1000                                    its size in pixels
--size 85x60mm | "3.5x2.5in 600dpi"                 its size in print, at 300 dots per inch unless
                                                    given; without --image, of the window's pictures
--interface                                         with the window's text, menus and panels
--text-size 150                                     what is written in the window half as large again,
                                                    this time

--film OUT.mp4                                      no window: draw a film and exit, 1920x1080 unless
                                                    --size says otherwise
--film-of turn | run | views                        once round, every frame, the views kept; left out,
                                                    the last of these there is
--seconds 20                                        how long it is

--run SCRIPT                                        then do what its lines say; - for standard input
--no-window                                         with --run: no window, and exit when it is done
--pipe                                              no window: do what standard input says, line by
                                                    line, and answer each in JSON

--test                                              gizmol's own checks
--version                                           which gizmol it is
```

`--image` needs no screen, so it runs over SSH and in a script:

```bash
for f in *.cif; do gizmol "$f" --image "${f%.cif}.png" --background white; done
```

What opening and closing looks like in adenylate kinase, without its ligand and with it:

```bash
gizmol 1ake 4ake --superpose --colour structure --hide "chain B" --image kinase.png
```

Nor does it need a graphics card: on a server or a cluster's node Mesa's software driver
(`mesa-vulkan-drivers` on Debian and Ubuntu) draws the same picture with the processor, in seconds
instead of a moment.

A drug in its pocket, a surface round it and the residues it touches in sticks, named. The order
counts: the sticks come after the surface that would cover them.

```bash
gizmol 1hsg --background white --image pocket.png \
  --draw "polymer and residues within 6 of ligand as see-through surface, chain" \
  --draw "polymer and residues within 4 of ligand as licorice, chain" \
  --draw "ligand as licorice" \
  --label "polymer and residues within 3.5 of ligand"
```

## In a browser

[gizmol's page](https://bdrtr.github.io/gizmol/) is the same program, with nothing to install, in a browser that
has WebGPU: a recent Chrome, Edge or Safari, or Firefox from version 141 on Windows. What the window
does it does, but for this:

- **Opening.** Drop files on the page, or choose them with O; a topology and its run are dropped
  together. An entry is fetched with F, or asked for by the page's address, so that a link opens it:
  `https://bdrtr.github.io/gizmol/?open=4hhb`, and several, `?open=4ake&open=1ake`. The files stay on your
  computer: the page reads them, and sends them nowhere.
- **Saving.** A session, a table, a picture or a film is downloaded, and goes where the browser puts
  downloads.
- **Nothing is kept** from one visit to the next: not the settings, not what was fetched, and not what was
  shown when the page was closed. Save a session to go on from it.
- **Long runs.** A trajectory's file larger than 256 MiB is read a frame at a time, as it is shown, from the
  file you gave. Plots, tables and films are made between the page's frames, and take longer than in
  the window.

There is no [command line](#the-command-line) there, and no Python.

If the page says that the browser gave it no graphics card: Chrome on Linux may draw WebGPU in software, which
gizmol is too much for, until `chrome://flags/#enable-vulkan` is turned on and Chrome started again.

## What is read from a file

A file gzipped as the archives serve them (`1aon.cif.gz`, `1aon.bcif.gz`, `pdb1crn.ent.gz`) is read as it
is.

- **XYZ**, with one frame or many, as quantum chemistry and simulation programs write it. An atom
  may be a symbol, an atomic number or a label such as `C12`. Further columns are ignored. The
  `Lattice` of an extended XYZ is its box.
- **PDB**: atoms, with the element from columns 77–78 or, in an older file, from the atom's name;
  models as frames; `CONECT` bonds; helices and strands; assemblies; `CRYST1`. That is a crystal's
  unit cell if the file says how the structure was found or its space group is not `P 1`, and else a
  simulation's box. A [coarse-grained](#coarse-grained-systems) system's beads, as martinize2 and
  insane write them.
- **mmCIF** (PDBx): the same, with the bonds of each kind of residue and their orders, which the
  wwPDB's files carry, links between residues, and the unit cell.
- **BinaryCIF** (`.bcif`): an mmCIF file in fewer bytes, read in less time. An entry asked for by its
  identifier is fetched as one, from the RCSB PDB or AlphaFold's database, and as mmCIF where there is no
  other. The RCSB's hold three decimals of a position, also of the few entries whose mmCIF file has more:
  what is drawn and measured is then within 0.001 Å of it. The PDBe's state helices and strands of their own.
- **GRO**, GROMACS' structures, of one frame or many: atoms, the box and the time. It names no
  elements, so they are worked out from the atoms' names: `CA` is a carbon in an amino acid, and
  calcium in a residue `CA`. The massless site of a water model, such as TIP4P's `MW`, is not drawn. A
  [coarse-grained](#coarse-grained-systems) system is of beads, of the kinds their names say.
- **GROMACS' run input** (`.tpr`), as grompp writes it for mdrun, of GROMACS 4.0 and later and in
  either precision (its files from GROMACS 4.6 to 2026 are among gizmol's tests): the atoms' names,
  residues, elements and charges, every bond of the topology, constraints and the waters SETTLE holds
  among them, and where the atoms are, in their box. An element is the one the force field gives, by
  atomic number; a [coarse-grained](#coarse-grained-systems) bead has none, and is of the size and kind
  its type says. Velocities and the run's settings are passed
  over. A file of a generation newer than gizmol knows, which a newer GROMACS wrote, is refused with
  the reason; a newer version of the same generation is read, as GROMACS keeps them readable.
- **SDF**, and the molfile (`.mol`), V2000 and V3000: atoms, all of their bonds with their orders,
  charges, and of what each record says besides as much as the corner has room for. Where every `z` is
  0 the corner says so: the molecule was drawn as on paper, and its shape is not known.
- **MOL2**, of small molecules and of proteins: atoms, all of their bonds with their orders, charges,
  residues and chains, the unit cell. A type of Amber's force fields is read for its element too.
- **CCP4** and **MRC** (`.ccp4`, `.mrc`, `.map`): a [density](#densities-orbitals-and-potentials), of
  either byte order and any order of its axes. A crystal's that covers a part of the unit cell is
  filled to the whole by the symmetry the file states. It is taken for a crystal's where its space
  group is not `P 1` or its cell's angles are not all right, and else for a microscope's.
- **Gaussian cube** (`.cube`, `.cub`): the molecule, and its density, orbitals or potential.
- **OpenDX** (`.dx`), as APBS writes it: an electrostatic potential, in kT/e. One that gizmol wrote, or MDAnalysis,
  is [where atoms are](#where-water-and-ions-stay) through a run, or where [pockets](#pockets-through-a-run) are.
- **XTC**, **TRR** and **DCD**, over any of these: the positions of a [run](#trajectories), its box
  and its times. Velocities and forces are passed over.
- **Amber's topology** (`.prmtop`, `.parm7`): the atoms' names and residues, their elements and charges,
  and every bond, but for the one TIP3P keeps between a water's hydrogens to hold its shape. Not where
  the atoms are: it is opened with Amber's coordinates after it. One older than Amber 7, without
  `%FLAG`s, is not read; ParmEd writes it anew.
- **Amber's coordinates**: trajectories in NetCDF (`.nc`), as sander and pmemd write them, with each
  frame's time and box; restarts (`.rst7`, `.ncrst`, `.inpcrd`, `.restrt`, `.rst`), a frame with its box,
  in text or NetCDF, whatever the name. Velocities and forces are passed over. NetCDF-4, which is HDF5's
  format, is not read: Amber writes NetCDF-3.
- **PSF**, CHARMM's and NAMD's, as psfgen, CHARMM and ParmEd write it, in its standard and wider
  (`EXT`) columns: the atoms' names, residues and segments, each segment a chain, their charges, and
  every bond but the one CHARMM's water keeps between its hydrogens. An element is the one the atom's
  name says, where its mass agrees, or of a united atom (CHARMM19's `CH2E`); else the one its mass is.
  A system of Martini's types is of [beads](#coarse-grained-systems). Not where the atoms are: it is
  opened with a DCD file, NAMD's binary coordinates or a PDB file after it.
- **NAMD's binary coordinates** (`.coor`), as NAMD and psfgen write them: a frame, over a PSF. The box
  is in another file (`.xsc`), which is not read.
- **Molden's format** (`.molden`), as ORCA, Gaussian, PySCF, Psi4, Molpro and xtb write a molecule and [how it
  vibrates](#vibrations): the atoms (`[Atoms]`, in ångström or bohr, or `[FR-COORD]`), each mode's wavenumber
  (`[FREQ]`), which way each atom goes (`[FR-NORM-COORD]`) and how strongly it absorbs (`[INT]`). Orbitals and
  basis sets are passed over. An XYZ file of modes as ASE and Jmol write it, each mode a frame with three more
  numbers an atom and `Mode #3, f = 1595.2 cm^-1.` for a comment, is one frame and its vibrations.
- **A crystal's CIF**, as chemistry and materials write it (the Crystallography Open Database, the CSD, a
  refinement program): atoms in fractions of the cell, of which the file lists one of each kind that the crystal's
  symmetry repeats. What is shown is the contents of the unit cell: every atom the symmetry makes, by the
  operations the file lists or, with none, those of the space group it names; an atom on an axis or a plane is
  there once. The first data block that has atoms is read.
- **VASP's POSCAR and CONTCAR**, by those names (`POSCAR`, `CONTCAR.relaxed`) or as `.vasp` and `.poscar`: the
  cell and the atoms, in fractions of it or in ångström, with a scale or the cell's volume. A file of VASP 4,
  without the line that says what its atoms are, is read where its comment says so.
- **LAMMPS's data file** (`.data`, `.lmp`, or `data.` and a name, as LAMMPS's examples are named): the
  atoms of the styles `full`, `molecular`, `bond`, `angle`, `charge`, `atomic` and `sphere`, as the
  section `Atoms` says after a `#` or as many columns as it has, in the order of their numbers; their
  charges and molecules, each molecule a residue; their bonds; the box, tilted or not. A type's mass
  is its atoms' element, or the name the file gives the type (`Atom Type Labels`, or after a `#` beside
  its mass), which names its atoms. Lengths are in ångström, or in the units the title says, as LAMMPS
  writes them there.
- **LAMMPS's dump**, as text (`.lammpstrj`, `.lammpsdump`, or `dump.` and a name), over a data file:
  each frame's atoms in the order of their numbers, wherever the columns `x y z`, `xu yu zu` or the
  scaled `xs ys zs` put them; the step, and the box, tilted or not, where each side is periodic. A
  frame of more or fewer atoms than the first is refused.

In a PDB file without elements whose names all begin in column 13, as some programs write them, an
element is worked out from the name in the same way, and ions are known by the force fields' names
(`SOD`, `CLA`, `POT`).

Of a disordered residue the first conformation is read, or [all of
them](#residues-in-several-conformations).

Bonds are the ones the file states and the ones distances show: atoms closer than the sum of their
covalent radii and 0.45 Å, as in Jmol and Open Babel. They are found in the first frame and kept. SDF,
MOL2, Amber's topology, GROMACS' run input, a PSF and a LAMMPS data file with bonds state every
bond, and there distances add none. In a simulation's box, water and ions are
bonded by distance to nothing but themselves: they come closer to one another there than in a crystal.

Covalent radii are from Cordero et al. (2008). Van der Waals radii are Bondi's (1964), then
Mantina's (2009), then Alvarez's (2013) for elements the former lack. An element with no value is
drawn with a stand-in, magenta if it is the colour, and named in the corner.

A double bond is two thin sticks and a triple bond three. One of a ring the file calls aromatic is two,
the inner one broken in the middle; most files write such a ring as double and single bonds instead.

Hydrogens that a program wrote after all other atoms, as Open Babel does where it adds them, belong to
the residue whose name and number they have.

The readers are checked against a thousand entries of the Protein Data Bank picked at random, as PDB,
mmCIF and BinaryCIF files.

## Large structures

On a laptop with an RTX 3050, in a window of 1920 × 1080, GroEL–GroES (1AON, 59,000 atoms) opens in under
2 s and turns at 55 frames a second or more in every style.

The HIV-1 capsid (3J3Q, 2.4 million atoms) opens as a cartoon in 6 s and uses 1.2 GB of memory, and 1 GB of the
graphics card's; as balls and sticks in 8 s, 1.4 GB and 1 GB. Its surface takes 45 s to make, 4.4 GB while it
is made, and 1.3 GB of the card's. It turns at 62 frames a second space-filling, at 59 as a cartoon, at
53 in licorice and at 51 in balls and sticks. Every ball and stick is round, however near: each is drawn as
the sphere or the cylinder it stands for, not as triangles; space-filling, the graphics card draws only the
atoms that show, of the 2.4 million.
