# First steps

Three things people open a molecular viewer for, each from an empty window to something to keep: the place
where a drug sits, two shapes of one protein, and which parts of a protein move. A quarter of an hour for all
three. The structures come from the Protein Data Bank by themselves, so there is nothing to prepare.

(This is written for the version after 0.1.0, which is not out yet: until it is, [build
it](../README.md#install).)

Keys are named in bold. Each is in the menus too, with its name beside it, and [the guide](GUIDE.md) says what
every one of them does.

## Where a drug sits

Imatinib, a drug against leukaemia, in the kinase it blocks.

1. Start gizmol, press **F**, type `1iep` and press Enter. The protein is a cartoon, its helices pink and its
   strands yellow; the drug is in balls and sticks.
2. Drag to turn it, and come nearer with the wheel. **R** puts the view back.
3. Press **N**. What is left beside the cartoon are the residues within 5 Å of the drug, and the camera goes to
   them.
4. Press **X**. Blue dashes are the hydrogen bonds that hold the drug, and the text in the corner says what
   counts as one.
5. Click one atom, then another: the corner gives the distance between them. **K** keeps it on the molecule.
   **Esc** lets go of both.
6. Press **N** again for the whole of it. Now only the residues that matter: press **W**, type
   `286, 315, 318, 381` and press Enter. They are selected. **3** draws them as sticks, and **I** writes their
   names.
7. For a figure: **B** until the background is white, **9** for a soft light, **7** for outlines. **Ctrl+P**
   and `85x75mm` is its size in print; what is in the frame is in the picture. **P** saves it.

Nothing has to be done twice. *File → Save as a script…* writes what you did as a text file, which draws the
figure again, or that of another entry once its name is changed. This one was written by hand:

```text
# pocket.gzs: imatinib in the Abl kinase, and the hydrogen bonds that hold it
defaults
open 1iep
hide ion
site STI or 286, 315, 318, 381
draw STI as ball and stick
draw 286, 315, 318, 381 as licorice
polar-contacts STI
label 286, 315, 318, 381
background white
light soft
outlines on
turn 60 15
picture pocket.png 85x75mm
measure 318 and atom N to STI and atom N3        # 2.90 Å
```

```bash
gizmol --run pocket.gzs --no-window
```

![Imatinib among four residues of the Abl kinase, with its hydrogen bonds](pictures/pocket.png)

## Two shapes of one protein

Adenylate kinase closes over what it works on. 4AKE is the enzyme empty, 1AKE the same one with an inhibitor
in it.

1. Press **F** and type `4ake 1ake`, both at once. They are where their files have them, which is nowhere near
   each other.
2. Press **M**. The second is laid over the first: the parts that agree are found by themselves and lie on one
   another, and the corner says how well. `RMSD 1.08 Å over 112 of 214 residues … 8.24 Å over all`: half of the
   protein is the same, and the rest has moved far.
3. In the Colour menu take *Each structure*. The two lids that close are plain to see.
4. 4AKE has two copies of the protein. **W**, `chain B or water`, Enter, and **H** hides the other and the
   water.

```text
# domains.gzs: adenylate kinase, open and closed over an inhibitor
defaults
open 4ake 1ake
hide chain B or water
superpose on
colour structure
background white
light soft
outlines on
key on
zoom 1.4
picture domains.png 85x75mm
```

![Adenylate kinase, open in blue and closed in orange](pictures/domains.png)

## Which parts move

2K39 is ubiquitin in 116 conformations, as NMR found it to be in solution. Your own simulation goes the same way:
`gizmol md.gro md.xtc` instead of the entry.

1. Press **F** and type `2k39`. Press the space bar: it plays.
2. Its tail, residues 71 to 76, is loose and swings about. **W**, `1-70`, Enter selects the rest, and **G** lays
   every frame over the first by that. Here it changes little, as the entry has them so already; in a simulation
   the protein drifts and tumbles, and this is what holds it still.
3. Press **V**. On the left is how far each frame is from the first one, on the right how much each residue
   moves about its mean place. Two loops stand out, about residues 8 and 47. Between them is the patch by which
   most other proteins take hold of ubiquitin.
4. Click a peak and the residue is picked, on the molecule and in the sequence. Click on the left plot and that
   frame is shown.
5. The CSV buttons write the numbers, for a plot of your own.

![Ubiquitin with the two plots under it](pictures/moves.png)

The same numbers without a window, and the distance between the two loops in each frame, which goes from 13.8 to
20.1 Å:

```text
# moves.gzs: which parts of ubiquitin move, over 116 conformations
defaults
open 2k39
fit 1-70
rmsf 1-70 into rmsf.csv
follow 8 and atom CA to 48 and atom CA into gap.csv
```

## From here

- [Selecting](GUIDE.md#selecting) has the words for which atoms, and [styles](GUIDE.md#styles) and
  [colours](GUIDE.md#colours) what to do with them.
- [Pictures](GUIDE.md#pictures) and [films](GUIDE.md#views-and-films) for papers and talks.
- [Scripts](GUIDE.md#scripts), and [Python](../python/README.md), for a hundred at once.
- [Densities, orbitals and potentials](GUIDE.md#densities-orbitals-and-potentials), and
  [simulations](GUIDE.md#trajectories) larger than memory.
- What it works out has been [held against other programs](CHECKED.md).

Something looks wrong, or cannot be found? [Say so](https://github.com/bdrtr/gizmol/issues): that is worth as
much as code.
