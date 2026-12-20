# Held against others

What gizmol works out, beside what other programs say of the same entries of the PDB, and why they differ
where they do. Anyone can repeat it; how is said under each.

Last done on 11 December 2026; contacts, atoms written, maps, the fit to them and what is selected laid over another, on 16 December;
sugars, on 17 December; where atoms are through a run, pockets, the radius of gyration, helices and strands, how long hydrogen bonds last, the motions of a run, interfaces, base pairs, the proteins of chains, UniProt's features, variants, domains and the validation report, on 20 December.

| | Against | On | The same |
|---|---|---|---|
| Helices and strands | DSSP 4.6.1 | 47,162 amino acids of 93 entries | 99.98 %: all but 9 |
| The area water can touch | DSSP 4.6.1 | the same | 0.70 Å² from it on average, 13 amino acids by more than 5 Å²; a whole entry by 0.33 % at most |
| What holds ligands: π stacks, cation–π contacts, halogen bonds | PLIP 3.0.1 | the ligands of 61 entries | every one of PLIP's 25, 16 and 26, but for one charge and three fluorines |
| RMSD | CE, as the RCSB PDB runs it | 41 pairs of chains | all, to the hundredth of an Å it gives |
| Laid by what is selected | numpy; PyMOL 3.2 | 25 pockets, domains and ligands; 9 of them | all, to 10⁻⁶ Å, with as many pairs kept |
| How far each residue lies from its like | numpy, of places gemmi read | 3093 residues of 9 pairs of entries | all, to the thousandth of an Å it gives |
| Which residues touch, and where two structures differ in it | scipy, of places gemmi read | 61,767 pairs of residues in 25 entries; 10,400 in 9 pairs of entries | all, and how far apart to the hundredth of an Å it gives |
| Sugars as symbols: which, where and what joins them | Mol* 5.14.0 | 490 sugars of 31 entries | every one that Mol* knows, 441, and where each is; the links between them but one, which the file states |
| The bonds on the way from one structure to another | what lies between the two, by numpy of what gemmi reads | 6 pairs of entries, 61 frames each | within 0.01 Å, root mean square in every frame; 0.17 Å at most |
| What a map is at an atom | gemmi 0.7.5 | 22 maps of 13 entries | all, to 7·10⁻⁵ σ |
| How well residues fit a map: the Q-score | the EMDB | 6028 residues of 3 entries | all but 11, to the thousandth it gives |
| The predicted aligned error | numpy | a dimer by ColabFold, five models, and p53 of AlphaFold's database | all, to 6·10⁻⁷ Å |
| Where atoms are through a run | MDAnalysis 2.11.0; numpy, of what MDAnalysis reads | 553,185 atoms counted in 171 frames, and 127,440 in 10; 494,190 with the frames laid over one another | every one in the same cell; all but 3 |
| Pockets: which, between which atoms, how large | fpocket 4.2.5 | 517 pockets of 17 entries | all found; 514 of the very same spheres and atoms; volumes 0.8 % apart, as far as its Monte Carlo goes |
| The contents of a crystal's unit cell | gemmi's operations and cell | 2,396 atoms of 23 entries of the Crystallography Open Database | all, within 0.01 Å |
| A POSCAR's atoms | ASE, which wrote the files | 4,780 atoms of 46 files | all, within 10⁻⁴ Å |
| A crystal's cell several times over | ASE's `repeat` | 2,028 atoms of 10 crystals, 2 × 3 × 2 cells | all, within 10⁻⁶ Å |
| Vibrations: each mode's wavenumber, and the run that swings along it | ASE, which worked them out, and Molden files of ORCA, Gaussian and PySCF read with Python | 76 modes of 9 molecules | all wavenumbers; all 70 runs as the mode says, within 10⁻⁴ Å |
| Polyhedra: which atoms have one, its corners, their distance, its volume | ASE's neighbours and scipy's convex hulls | 376 polyhedra of 10 crystals | all |
| Which of a protein's amino acids a residue is | SIFTS, from PDBe | 357,981 residues of 105 entries | all, once SIFTS's own stretches are had; the files' own words alone, 342,546 |
| What UniProt says of a protein, on its residues | UniProt's entries read with Python, SIFTS and gemmi | 3,198 features of 25 entries | all: the same place, the same words, as many residues of each in the structure |
| What the wwPDB's validation report says of each residue | the same reports read with Python's XML reader | 6,873 residues of 12 entries | all: the same fit, agreement, clashes, geometry and verdicts |
| The variants UniProt knows, with the residues there | UniProt's entries read with Python, SIFTS and gemmi | 1,203 lines of 25 entries | all: the same variant with the same residue of the same chain |
| The domains of Pfam and CATH | PDBe's answer read with Python and gemmi | 82 families of 25 entries | 78 with as many residues; 41,162 residues where PDBe has 41,150 |
| The base pairs of DNA and RNA | what the wwPDB's own files state (`_ndb_struct_na_base_pair`) | 564 pairs of 12 entries | 534, and of the 470 whose kind is stated every one of the same kind; 25 more that the files have not |
| The interface of two chains: its area, its residues | PDBePISA | 18 interfaces of 8 entries, 1074 residues | areas 0.6 % smaller on average, 4.2 % apart at most; the residues the same but 28 of which hardly anything is buried |
| The motions a run mostly makes | numpy, of what MDAnalysis reads; GROMACS 2026.3's `covar` | the first ten of two runs, 2172 frames | all: how much the atoms move along each, and where each frame is along the first five, to the 10⁻⁴ of the tables |
| How long hydrogen bonds last through a run | numpy, of what MDAnalysis reads | 52 pairs of residues in 2172 frames of two runs | all: in how many frames, how many times formed, how long |
| Helices and strands through a run | GROMACS 2026.3's `dssp` | 99,912 amino acids in 2172 frames of two runs | all but 10 |
| The radius of gyration | GROMACS 2026.3, MDAnalysis 2.11.0 | 2172 frames of two runs | all, to the 10⁻⁴ Å the table has |
| The clusters of a run | GROMACS 2026.3 | a run of 2001 frames and an NMR entry of 116 models, within 14 distances | each cluster, but for which of several as large comes first |
| What is drawn as a 3D model | glTF's validator, trimesh, Blender 5.3 | twelve drawings: balls, sticks, cartoons, surfaces and maps | no fault found; every ball where the file has its atom |
| Whether a backbone is bent as others are | MolProbity, in the wwPDB's validation reports | 193,575 amino acids of 273 entries | 99.97 %: all but 62 |
| Whether a side chain is, and its rotamer's name | the same | 166,047 amino acids of 275 entries | 99.97 % of the verdicts: all but 57; 99.7 % of the names |
| Atoms written as PDB and mmCIF | gemmi, Biopython, PyMOL | 109 files, each written as both | every atom, its name and its place |

## Helices and strands

gizmol works these out from the backbone's hydrogen bonds where a file states none, as a simulation's does
not, by [DSSP](https://pdb-redo.eu/dssp)'s rules. A cartoon has three kinds of backbone where DSSP has
eight: its α helices (`H`) are helices here, its strands (`E`) strands, and the rest is neither, a bridge
alone (`B`) and 3₁₀ helices (`G`) among it. Counted so, nine amino acids differ:

- Eight in 1GFL, on two turns next to the chromophore. The file has no carbonyl oxygen for serine 65, and
  DSSP leaves out an amino acid without its whole backbone. Here its N–H holds the turn.
- One in 1BRS, for the same reason: the last residue of chain F has no such oxygen, so that DSSP has the
  strand end one sooner.

Since its version 4 DSSP has an amino acid that is in an α helix and in a π helix (`I`) be in the latter.
Here it is a helix either way, 155 of them; the 67 that are in a π helix alone are in none here, as those
of a 3₁₀ helix are not.

## The area water can touch

`area` finds it by points on each atom's sphere, as DSSP does, 1000 of them where DSSP has 401. With the radii
and the atoms DSSP takes, the two are the same but for the points and for DSSP's rounding to a whole Å².

gizmol's own answers are with other radii, and for other atoms:

- The radii are the elements' van der Waals radii, the ones it draws. DSSP's are those of a carbon with its
  hydrogens. Ubiquitin (1UBQ) has 4,871 Å² here and 4,913 in DSSP; trypsin with its inhibitor (2PTC) 11,795
  and 11,798.
- Hydrogens count where the file has them.
- Of a residue in several conformations, one counts. DSSP has the atoms of them all there at once, which
  may change such a residue and its neighbours by tens of Å².

```bash
mkdir dssp && curl -o dssp/1ubq.dssp https://pdb-redo.eu/dssp/db/1ubq/legacy      # and so on
gizmol 1ubq --no-window --run /dev/null                                           # fetched, and kept
cargo run --release -p gizmol-core --example dssp -- ~/.cache/gizmol dssp each
```

The entries:

```text
12e8 1a0s 1acj 1ake 1aoi 1aon 1atp 1bl8 1brs 1bxw 1ca2 1cbs 1cdk 1cfc 1cho 1cll 1crn 1ctr 1d66 
1dhf 1ema 1eve 1f88 1fbi 1fin 1fkb 1fkj 1fqy 1gfl 1gnr 1got 1gua 1gzm 1hck 1hho 1hpv 1hsg 1hvr 
1hzh 1iep 1igd 1igt 1igy 1j4n 1k4c 1lyz 1m17 1mbn 1mbo 1okc 1opj 1osa 1pga 1pgb 1pw4 1qjp 1rbp 
1rev 1rtd 1rzl 1shg 1stm 1stp 1tim 1tup 1u19 1ubq 1ypi 2ace 2bn2 2cba 2gb1 2hyy 2itx 2lyz 2por 
2ptc 2rh1 2src 3cln 3dfr 3eml 3og7 3oxc 3ptb 3sn6 4ake 4cha 4dfr 4hhb 4q21 5p21 7tim 
```

## Atoms written

`write` makes PDB and mmCIF files for other programs, so it is they who say whether those are right. 109 files
were read and written as both: entries of the PDB, from crambin to GroEL–GroES, a prediction
of AlphaFold's, two proteins of a simulation, one in its water, and two of Martini's beads. [gemmi](https://gemmi.readthedocs.io) 0.7.5 reads the same atoms from the two, with the same names, numbers, letters,
elements and places, as many as gizmol wrote; Biopython 1.88 and PyMOL read as many too. Read again by gizmol,
every bond is there, and in mmCIF every order.

PyMOL has fewer bonds than the files state: it does not take a metal's coordination for one. ChimeraX was not
tried.

```bash
cargo run --release -p gizmol-core --example rewritten -- --into written ~/.cache/gizmol/*.cif.gz
```

## Contacts

π stacks, cation–π contacts and halogen bonds are found by [PLIP](https://github.com/pharmai/plip)'s criteria.
61 entries were given to both, and the residues that a ligand is held by compared:

| | both | PLIP alone | gizmol alone |
|---|---|---|---|
| π stacks | 25 | 0 | 4 |
| cation–π contacts | 15 | 1 | 13 |
| halogen bonds | 23 | 3 | 4 |

- The four stacks more are within PLIP's limits, worked out again with numpy; why PLIP has none was not looked into.
- PLIP has the nitrogen of an N-oxide (1OKC) for a charge over a tryptophan. Here it is none, as the oxygen
  beside it has the opposite one.
- PLIP asks more of a ligand's tertiary amine, how its three bonds lie to the ring, and so has none of nicotine's
  contacts in the acetylcholine-binding protein (1UW6) with tryptophan 143, which its authors describe.
- PLIP's three halogen bonds more are fluorine's. Those more here are to other ligands.

PLIP has an eighth kind, what holds a metal. In gizmol those are bonds, as files state them or as the distances
say. In the PDB files of 59 entries where PLIP finds some, 549 of its 552 are drawn: to zinc, calcium,
magnesium, iron, potassium, manganese, cobalt, nickel and copper. The three others are 2.77 to 2.90 Å long.

In how much of a run a contact is there was counted again with numpy, the files read by MDAnalysis 2: the
hydrogen bonds of 40 residues of adenylate kinase with the rest, in water (`adk_oplsaa`, 10 frames) and without
(`adk_dims`, 98 frames). All 123 pairs of residues are there in as many frames.

Hydrogen bonds and salt bridges go by narrower limits here than in PLIP, by [others' criteria](GUIDE.md#hydrogen-bonds-and-contacts),
and water bridges by these hydrogen bonds. So they are not the same, nor meant to be. Of PLIP's hydrophobic
contacts one was not found; here there are more, as PLIP leaves some out where a ring is stacked.

```bash
cargo run --release -p gizmol-core --example contacts -- FILE...
```

## A crystal's neighbours

What `neighbours within 5 of all` puts beside a molecule, against what gemmi 0.7.5 does: its space groups'
operations, each moved by every number of the cell's edges that could bring a copy near, and its cell's
axes. Of 1000 entries of the PDB taken by lot, the 776 crystals among the smallest 920 were read from their
mmCIF files, and 407 from their PDB files: in 54 space groups, 31 million atoms. In every file the same
chains are there, every atom within 0.0001 Å of its place by gemmi, none missing and none twice.

The space groups' operations are from gemmi's table too; that they are right was not checked otherwise. None
of the entries has its atoms on other axes than its cell's usual ones, as a few old ones do: for those gizmol
says so and shows none.

```bash
cargo run --release -p gizmol-core --example neighbours -- 5 all FILE...
```

## RMSD

The least root-mean-square distance between atoms in pairs, which `rmsd`, `superpose on` and G go by.
For each pair of chains the RCSB PDB's [alignment service](https://www.rcsb.org/alignment) was asked for
CE's alignment, and gizmol laid the alpha carbons of the pairs it lists over one another. From 0.17 to
5.86 Å, every RMSD is the one CE says; and numpy's singular value decomposition, another way to the same
number, agrees to a millionth of an Å. TM-align's RMSDs are not for this: they count pairs that it then
leaves out of its list.

This is of the fit. Which atoms gizmol pairs is its own choice, by the two sequences, and the number it says is for those.

`superpose by SELECTION` was held against others on 25 pairs of entries: the pockets of HIV proteases and of
kinases, domains of adenylate kinase, trypsin, Ras and dihydrofolate reductase, the haems of haemoglobin and
myoglobin. `cargo run --release -p gizmol-core --example laid -- "within 5 of ligand" 1hsg.cif.gz 1hvr.cif.gz`
lists which atom goes on which. From their places in the files, numpy has the same RMSD over the pairs kept and
over all, to a millionth of an Å, and keeps as many. Of the nine where the residues of both have the same
numbers, so that PyMOL can pair them by those, it has the same pairs and the same RMSD to 10⁻⁵ Å. (The RMSD over
all that gizmol says is with the structures as they lie, by the pairs kept; PyMOL's is of a fit to all.)

`--example displaced -- 1ake.cif.gz 4ake.cif.gz` lists how far each residue then lies from its like. Nine pairs were
held against numpy, which laid them by the same rule out of the places gemmi reads: 1AKE – 4AKE both ways, 4HHB – 1HHO, 1HSG – 1HVR, 1IEP –
2HYY, 1IEP – 1M17, 2LAO – 1LST, 1LFG – 1LFH and 1BNA – itself. All 3093 distances are the same, to the 0.001 Å that the table has.
In all but 1IEP – 1M17, which are numbered otherwise, each residue goes with the one of its own number.

The chains:

```text
1ake:A – 4ake:A, 1bxw:A – 1qjp:A, 1cll:A – 1cfc:A, 1cll:A – 1osa:A, 1ema:A – 1gfl:A, 1eve:A – 
1acj:A, 1eve:A – 2ace:A, 1f88:A – 1gzm:A, 1f88:A – 1u19:A, 1f88:A – 2rh1:A, 1fkb:A – 1fkj:A, 
1fqy:A – 1j4n:A, 1hck:A – 1fin:A, 1hsg:A – 1hpv:A, 1hsg:A – 1hvr:A, 1hsg:A – 3oxc:A, 1iep:A – 
1opj:A, 1iep:A – 2hyy:A, 1iep:A – 2src:A, 1lyz:A – 2lyz:A, 1m17:A – 2itx:A, 1m17:A – 3og7:A, 
1mbn:A – 1mbo:A, 1pga:A – 1igd:A, 1pga:A – 1pgb:A, 1pga:A – 2gb1:A, 1rbp:A – 1cbs:A, 1tim:A – 
1ypi:A, 1tim:A – 7tim:A, 2cba:A – 1ca2:A, 2rh1:A – 3eml:A, 3cln:A – 1cll:A, 3ptb:A – 4cha:B, 
4dfr:A – 1dhf:A, 4dfr:A – 3dfr:A, 4hhb:A – 1hho:A, 4hhb:A – 1mbn:A, 4hhb:B – 1hho:B, 5p21:A – 
1gnr:A, 5p21:A – 1gua:A, 5p21:A – 4q21:A

```

## Which residues touch

`cargo run --release -p gizmol-core --example touching -- 1ake.cif.gz` lists every two residues that touch, and with a
second file those that do in either. scipy's tree, with the places that gemmi reads, has the same 61,767 pairs in 25
entries, from crambin to GroEL (1AON, 8015 residues), each as far apart to the 0.01 Å that the table has. Of 1AKE –
4AKE both ways, 4HHB – 1HHO, 1HSG – 1HVR, 1IEP – 2HYY, 1IEP – 1M17, 2LAO – 1LST, 1LFG – 1LFH and 1HCK – 1FIN, 10,400 pairs in all, it has
the same for what touches in both, in the one and in the other; which residue is whose like was taken from gizmol, as
checked above.

## From one structure to another

There is no right way between two structures to hold a morph against, as what happens halfway is made up. What can be
looked at is whether it stays a molecule. `cargo run --release -p gizmol-core --example morphed -- way.cif 60 1ake.cif.gz 4ake.cif.gz`
writes one; in each frame the length of each bond, and the distance of each two atoms bonded to the same one, were held
against what lies as far between the two ends'.

| | Atoms | Farthest moved, Å | Bonds off, Å: root mean square, most | Over an angle | Residues that jump |
|---|---|---|---|---|---|
| 1AKE – 4AKE | 3312 | 62.1 | 0.005, 0.17 | 0.013, 0.30 | 0 |
| 1LFG – 1LFH | 5322 | 30.6 | 0.004, 0.13 | 0.011, 0.28 | 0 |
| 2LAO – 1LST | 1797 | 25.9 | 0.003, 0.13 | 0.009, 0.35 | 0 |
| 4HHB – 1HHO | 2278 | 11.2 | 0.005, 0.17 | 0.012, 0.31 | 1 |
| 1HSG – 1HVR | 1510 | 10.2 | 0.005, 0.16 | 0.012, 0.26 | 0 |
| 1IEP – 1M17 | 1809 | 39.8 | 0.006, 0.11 | 0.016, 0.25 | 3 |

With atoms that go straight from the one place to the other, bonds are off by 0.16 to 0.20 Å halfway, root mean square, and
some by more than 1.2. A residue jumps if an atom of it goes three times as far in one step as it does in the mean, and
half an Å more: an oxygen of an aspartate of 4HHB, and three residues at a break in a chain of 1IEP that lie
28 Å elsewhere in 1M17, another kinase. Pairs of atoms less than 2.6 Å apart that are neither
bonded nor over an angle are never more than at the one end in three of the six, and two more in 2LAO – 1LST. In 1IEP –
1M17 there are 241 where the ends have 39 and 46; in 1AKE – 4AKE 741, where the ends have 14 and 28, as the second
chains go through the first: the two crystals have them in other places.

## The predicted aligned error

`cargo run --release -p gizmol-core --example aligned -- STRUCTURE ERROR.json` has the mean error of each residue,
laid by all, and of each chain by each. numpy has the same of the file for the five models that ColabFold made of
[8R7A](https://www.rbvi.ucsf.edu/chimerax/data/wynton-colabfold-feb2024/colabfold_wynton.html), two chains of 151
and 145 residues, and for AlphaFold's P04637, and gemmi has the same residues in the same order. The square
drawn is the one that ColabFold drew of it, the same way up. AlphaFold 3's files are read as their description
says they are; no real one was at hand.

## Crystals

`--example filled` prints where each atom of a crystal's cell is, in fractions of the edges
(`~/.cache/gizmol-try/filled_check.py`, `poscar_check.py`).

- A CIF's cell filled by its symmetry, against gemmi 0.7.5: each site moved by each operation the file lists, with
  gemmi's own reading of the operations and of the cell, and an atom within 0.05 Å of one that the same site made
  already left out, as gizmol does. 23 entries of the Crystallography Open Database, minerals and compounds of up
  to 500 atoms a cell: all 2,396 atoms within 0.01 Å.
- VASP's POSCAR, against ASE 3.30.0: ASE read the same 23 CIFs and wrote each as a POSCAR twice, in fractions and
  in ångström; gizmol's atoms are ASE's own of those 46 files, all 4,780 within 10⁻⁴ Å.
- `cells 2 3 2 into FILE`, against ASE's `repeat` of the cell gizmol wrote once (`cells_check.py`): 10 crystals,
  2,028 atoms, each within 10⁻⁶ Å of its like.
- `polyhedra metal` on each of those crystals 3 × 3 × 3 cells large (`polyhedra_check.py`): ASE's neighbour list
  with gizmol's rule for a bond, once within the file and once with the cell repeated for ever, says which metals
  have all their neighbours there, and scipy's convex hull how much room they enclose. The same 376 atoms have a
  polyhedron, each with as many corners, the same mean distance and the same volume, to the table's three decimals.

## Vibrations

`vibration-list` has each mode's wavenumber, and `vibration N into FILE.xyz` the run that swings along it
(`~/.cache/gizmol-try/vibrations_check.py`).

- ASE 3.30.0 worked out the modes of water, carbon dioxide, ammonia, methane and acetylene with its EMT, and
  wrote them as Jmol reads them. gizmol's wavenumbers of those files are ASE's own (`get_frequencies`), the
  imaginary ones under zero, and in each run the atoms a quarter turn along have gone the way ASE's mode says
  (`get_mode`), the one that goes furthest 0.4 Å.
- Four Molden files that ORCA, Gaussian and PySCF wrote, from public repositories, read here with a few lines of
  Python: the same wavenumbers, and runs that go as `[FR-NORM-COORD]` says.

In all 76 modes with the same wavenumber, and 70 runs, those of the modes in which something moves, each atom
within 10⁻⁴ Å of where the mode puts it: ASE writes a mode to five decimals.

## Which protein a chain is

`--example referred` writes each residue's protein of UniProt's and its number there. Held against SIFTS, as PDBe's
`mappings/uniprot_segments` answers for the entry, with gemmi reading the same files for each residue's place in
its chain (`~/.cache/gizmol-try/sifts_check.py`), on 105 entries:

- By what the files say themselves (`_struct_ref_seq`), 342,546 residues are where SIFTS has them. 11,095 are at
  another number, most by one, where UniProt's sequence has a first methionine that the file's has not, and the
  HIV proteases by 432, their polyprotein's numbers; 3,166 are of another protein, one that UniProt has since
  made of the file's; 1,174 SIFTS has and the file has not, 861 the other way. The files of 50 entries differ in
  some residue.
- With the stretches SIFTS has, as gizmol asks for them with an entry, all 357,981 residues are where SIFTS has
  them. That is the same answer read twice, by gizmol and by gemmi with Python, so it holds the reading and the
  counting along a chain, not SIFTS.

## What UniProt says of a protein

`feature-list all` has every feature of an entry's proteins with how many of its residues the structure has. The
same out of UniProt's JSON, with SIFTS's stretches and the residues gemmi finds in the file
(`~/.cache/gizmol-try/features_check.py`), for 25 entries, from dihydrofolate reductase and haemoglobin to GroEL,
an antibody, HIV's reverse transcriptase and a receptor fused to lysozyme: 3,198 features, each at the same
place, with the same words and the same count.

## Domains

`domain-list all` has how many residues of the file are in each domain. The same out of PDBe's
`mappings/` answer, laid along the chains with gemmi (`~/.cache/gizmol-try/domains_check.py`), for the 25 entries
above, per family of Pfam's and superfamily of CATH's: 78 of 82 have as many residues. gizmol keeps a domain by
where it lies in its protein, so that two chains whose domains end a residue apart have one, as far as either
goes: the immunoglobulin folds of two antibodies (1IGY, 1HZH) have 6 and 10 residues more than CATH's 1,288 and
1,270 for that. Two domains of 1TIM lack two residues each, which are of no protein of UniProt's. In all 41,162
residues where PDBe has 41,150. The variable domains of the antibodies, which are of no protein there, lie along
their chains.

## The validation report

`validation-list all` has what gizmol reads of an entry's report. The same 12 reports read with Python's own XML
reader (`~/.cache/gizmol-try/validation_check.py`): all 6,873 residues with the same RSRZ and RSCC, as many
clashes and odd bonds, angles, planes and chiral centres, and the same verdicts on backbone and side chain. That
holds the reading, which is gizmol's own of the XML, and not the reports.

PDBe's list of each entry's outliers (`validation/residuewise_outlier_summary`) was tried as another source and
is of an older run of the validation than the reports the wwPDB has now: the Ramachandran outliers are the same,
130 of 130, and the rest are not, a residue it lists as fitting badly having an RSRZ of 0.7 in today's report. It
lists no waters or ligands either, which have clashes in the reports.

## Base pairs

`base-pair-list nucleic into pairs.csv` has which bases pair. The mmCIF files of the archive state the same
(`_ndb_struct_na_base_pair`, with Saenger's class of each where it is known: 19 and 20 are Watson and Crick's, 28
the wobble of G and U). Of 1BNA, 1D66, 1AOI, 1EHZ, 4TNA, 6TNA, 1EVV, 1GID, 1HMH, 1MME, 1RTD and 1TUP, a double helix
of twelve, a nucleosome, transfer RNAs and ribozymes among them, the files state 564 pairs: gizmol has 534 of them,
and of the 470 whose class is stated, every one as the same kind. The 30 it has not it leaves out by its own
rule, two nitrogens or oxygens within 3.6 Å of one another and the bases in about one plane; which of the two it
was in each was not looked into. It has 25 that the files have not, 13 of them in 1GID, all of some other kind. With a reach of 4 Å in place of 3.6, 16 more of
the stated ones are found, and 10 more that are not stated; four are then of another kind than is stated.

## Interfaces

`interface protein and chain A with protein and chain D` says how large the interface of two chains is, and
`interface-residues` has what is buried of each residue. PDBePISA has both for the first assembly of an entry
(`https://www.ebi.ac.uk/pdbe/api/pisa/interfaces/1brs/1`). Of 1BRS, 4HHB, 1HSG, 1CHO, 1ATP, 1CDK, 12E8 and 1A0S, the
18 interfaces between two protein chains as the files have them are 0.6 % smaller in gizmol on average, from 4.2 %
smaller to 3.3 % larger; barnase and barstar's is 778.1 Å² here and 778.5 there. 1074 residues are at an interface in
both. 17 are in PISA alone and 11 in gizmol alone: none of them has more than 1.6 Å² buried. What is buried of a
residue differs by 2 Å² on average, and by 21 Å² at most.

The two do not take atoms to be equally wide, which is all that the area of a surface depends on: gizmol's radii
are the elements' own, and it counts hydrogens where a file has them. Which PISA's are, its numbers do not say.

`interface-list protein` has every two chains that touch. Of 4HHB, 1CHO and 1A0S they are the very pairs PISA has
between proteins, five, five and three; haemoglobin's two β chains touch in neither.

`interface-contacts` lists what crosses an interface. PISA lists hydrogen bonds and salt bridges by pairs of atoms
and by distance alone; gizmol by Baker and Hubbard's rule, with the hydrogens placed, and salt bridges by groups.
Counted as pairs of residues that either joins, the same 18 interfaces have 142 in both, 36 in PISA alone, of which
20 are farther than 3.5 Å from donor to acceptor, and 18 in gizmol alone. Of salt bridges alone, 26 pairs of
residues are in both, 2 in PISA alone and 5 in gizmol alone, which takes two charged groups up to 5.5 Å apart
(PLIP's measure) where PISA takes two atoms within 4 Å.

## The motions a run mostly makes

`modes protein into modes.csv` has how much the alpha carbons move along each of the first ten motions, Å², and
`follow-modes protein into along.csv` where each frame is along the first five. numpy worked them out of the places
MDAnalysis reads: every frame laid over the first by its alpha carbons, their covariance over the frames less one,
and its eigenvectors. Of crambin in water, 171 frames, and in a vacuum, 2001, the ten variances are the same to
5·10⁻⁵ Å², the shares of all the motion to 0.005 %, and where the frames are along the first five to 6·10⁻⁵ Å:
the last digits of the tables. GROMACS's `covar`, fitted and analysed by `C-alpha`, has the same ten variances once
they are counted over the frames less one, as it divides by the frames.

## How long hydrogen bonds last

`follow-contacts protein and 1-40 into held.csv` has, of each hydrogen bond between two residues, in how many frames
it is there, how many times it formed, and how long it lasts on average and at the longest. numpy found the bonds
of every frame by itself, of the places MDAnalysis reads and by the same rule, a hydrogen within 2.5 Å of the atom
that takes it and more than 120° from the one that gives it, across the box where that is nearer, and counted the
stretches: of crambin in water, 171 frames, all 39 pairs of residues have the same four numbers, water as one
residue among them, and of crambin in a vacuum, 2001 frames, all 13.

## Helices and strands through a run

`follow-secondary protein into folds.csv` has each amino acid of each frame as `H`, `E` or `-`. GROMACS's
`dssp -hmode dssp`, which places the hydrogens as DSSP does, has eight kinds; counted as [above](#helices-and-strands),
its `H` a helix, its `E` a strand and the rest neither, it has the same of every amino acid in the 171 frames of
crambin in water, 7,866, and of 92,036 of the 92,046 in the 2001 frames of crambin in a vacuum. The ten are in four
frames: a turn at the end of a helix, or the two pairs of a short ladder, that the one has and the other has not.
Why was not looked into.

## The radius of gyration

`follow-gyration protein into compact.csv` has the protein's in every frame. GROMACS's `gyrate -sel Protein` has the
same of 2 ns of crambin in a vacuum, 2001 frames, and of crambin in water and salt in a dodecahedron, 171 frames, of
which MDAnalysis's `radius_of_gyration`, the protein made whole first, has the same too: none is more than 6·10⁻⁵ Å
off, which is the last digit of the table. The masses are the elements' standard atomic weights, not the force
field's, which are other from the fourth digit on.

## The clusters of a run

`cargo run --release -p gizmol-core --example clustered -- STRUCTURE RUN WITHIN...` has the size, the middle and the
members of each cluster. GROMACS's `cluster -method gromos` was given the same: 2 ns of crambin in a vacuum at 400 K,
2001 frames, by its alpha carbons within nine distances from 0.5 to 2 Å, and the 116 models of 2K39 within
five from 0.4 to 1.5 Å. Every two frames are as far apart at most as GROMACS says, 3.326 Å. The largest three
clusters of crambin and their middles are the same at each distance, and at 1 Å and from 1.2 Å on all are.

Where they differ, several frames had as many others near them, and the two programs take another of
those first: gizmol the earliest, GROMACS whichever its sorting leaves in front. That this is all there is to it was
tried with numpy, which worked out the distances by itself: at each step, of every run and distance, the cluster
GROMACS made is one of the largest there were then. As in GROMACS, and unlike a strict reading of Daura *et al.*,
a frame that is in a cluster already can still be the one that the next is gathered round.

GROMACS weighs atoms by their mass and gizmol counts them alike, which is the same for alpha carbons.

## Where atoms are through a run

`cargo run --release -p gizmol-core --example dense -- em.gro md.xtc water 1 water.dx` writes how many of the atoms
are in each cell on average, per Å³. MDAnalysis's `DensityAnalysis` was given gizmol's grid (`gridcenter`, `xdim` and
so on, with no padding) and counts the same in every cell: of crambin in water and salt, a dodecahedron from GROMACS,
171 frames, its 2890 waters in cells of 1 Å, its 18 ions, and its 327 atoms but hydrogens in cells of 0.5 Å; and of
MDAnalysis's own `adk_oplsaa`, 10 frames, 11,084 waters, 4 ions and 1656 atoms. The numbers differ by 2·10⁻⁸ at
most, which is how many digits the map keeps. `density water into water.dx` in a window, with `whole off`, writes the
same file.

A window counts the frames as it draws them: molecules whole, about the protein, and laid over one another. That was
worked out again for the first run, `fit protein` and then `density water into water.dx`: MDAnalysis read the frames
and made the protein whole, numpy took for each water the image whose middle is nearest to the protein's, laid the
frame over the alpha carbons of gizmol's first (`atoms name CA into ca.csv`) and counted on gizmol's grid. Of 494,190
oxygens, 3 are in a cell beside gizmol's, and all 3078 ions are in the same. (By the oxygen's own nearest image and
not its molecule's, 1 % differ, all of them more than 8 Å from the protein, where the box ends.)

## Pockets

`cargo run --release -p gizmol-core --example pocketed -- 1iep.pdb all atoms.csv spheres.csv` has the pockets as a
table, the atoms they were looked for among, and every alpha sphere with its pocket. fpocket 4.2.5, built from its
source, was given the same files, the proteins of 1IEP, 4HHB, 3PTB, 1HSG, 1AKE, 1CBS, 1CA2, 1ATP, 1BRS, 12E8, 1A0S,
1A2K, 1ACJ, 1BL8, 1CDK, 1CLL and 1CHO as gizmol writes them (`write protein into 1iep.pdb`): 65,209 atoms but
hydrogens. Both find 517 pockets. 514 are of the very same alpha spheres, in place and in radius to the digits
fpocket writes, and between the very same atoms; of 15,679 spheres in gizmol's pockets and 15,678 in fpocket's,
15,677 are the same. The three pockets that differ do by one sphere each, of 1ATP and 1A0S; why those are in the
one and not in the other was not looked into.

fpocket takes a pocket's volume by Monte Carlo and gizmol sums it over columns. Over the 514 pockets gizmol's is
0.01 % smaller on average, and they are 0.8 % apart, standard deviation: 3.2 % at most, of a small pocket. fpocket
lists pockets by its score, which gizmol has not, and gizmol by their volume.

The spheres that are in no pocket fpocket does not write. Those were held against qhull, the library fpocket
itself calls, as scipy 1.18.1 has it, with fpocket's rules worked out again in numpy: of 33,724 alpha spheres in
the same entries, read from their mmCIF files, 33,720 are the same.

Whether a pocket is closed is no number of fpocket's. It was held against a grid: the points 3 Å or more from every
atom, and which of them are joined to those outside (scipy's `ndimage.label`). Every sphere that gizmol has closed,
1,181 in these entries, is closed on the grid too. A grid of 0.4 Å closes 124 more, where the way out is hardly
wider than a water needs: 27 of them are 1ATP's, of which a grid of 0.25 Å closes 18, and the fewer the finer it is.

## How well a model fits its map

`cargo run --release -p gizmol-core --example fitted -- STRUCTURE MAP` has the Q-score of each residue. The EMDB works
the same out of its entries, with the program of the method's authors, and gives it to three decimals, residue by
residue, in the validation analysis of each. Three entries were held against it: 5IRX in EMD-8117 (2.95 Å), 6XLU in EMD-22251 (2.4 Å) and 7BV2, with its RNA, in
EMD-30210 (2.5 Å).

| | Residues | Differ by more than 0.001 | Farthest |
|---|---|---|---|
| 5IRX | 1746 | 0 | – |
| 6XLU | 3240 | 6 | 0.017 |
| 7BV2 | 1042 | 5 | 0.029 |

The six of 6XLU are the two residues in each of its three chains that the entry has in two conformations: gizmol
reads the first, and the EMDB has the mean over the atoms of both. Why five of 7BV2 differ is not known: nothing about
them is unusual, and one sphere of places laid out otherwise round one of their atoms would do it.

The wwPDB's validation reports have the Q-scores of the same entries, worked out again. They differ from the EMDB's
own, and from gizmol's, at 15 residues of 5IRX, by 0.054 at most. Its four chains are copies of one another, and what the
report has for alanine 539, 0.542 in chain C and 0.595 to 0.613 in the other three, is 0.596 in the EMDB and here.

The paper that the Q-score is from has a bell 0.6 Å wide; the authors' program and the EMDB have 0.4 since, and so
has gizmol. Numbers worked out with the first are about 0.1 higher.

## A 3D model of what is drawn

`export` was given crambin as balls and sticks, space filling, cartoon and both surfaces, B-DNA's cartoon, 1EJG with its difference map as lines and as surfaces, and
GroEL–GroES and the HIV-1 capsid (3J3Q) for their size. The Khronos Group's glTF validator has no error, warning or
hint on any of the GLB files, the largest of 317 MB.

Space-filling crambin was read back with trimesh: 327 balls, the centre of each within 10⁻⁶ Å of its atom in the PDB
file, as large as Bondi's radii. The STL files of balls and sticks and of cartoons are closed: every edge is between two
triangles, one on each side. So is the surface's, but for nine edges of its 137,817 that four triangles
share. Its volume is 4658 Å³; 4689 ± 5 Å³ is what numpy has for it by itself, from six million random places and
whether a water molecule reaches them: 0.7 % more, as flat triangles cut across what is round.

Blender opens them, with the objects' names, their colours as gizmol has them, the see-through surface seen
through, and the same bounds as trimesh. A slide program and a printer's have not been tried.

## The Ramachandran plot

`cargo run --release -p gizmol-core --example bent -- FILE` has φ, ψ and the verdict of each amino acid. The wwPDB's
validation reports have MolProbity's of the same, and were read for 273 entries: 150 drawn at random and others at
hand. Of 193,575 amino acids gizmol calls all but 62 what the reports do: favoured, allowed, or outlier. At 60 of those
the angles differ, all beside or in a residue with several conformations: gizmol measures the first, all its atoms
from that one, and the reports another, or one mixed with it. Two differ at the same angles. One is a proline
0.00002 of the way over the line between favoured and allowed. The other is a proline of 6ZRY whose peptide bond is
twisted by 42°: MolProbity today takes every one under 90° for *cis*, and so does gizmol; the report was made when
it was 30°. One residue of the reports is not in gizmol's: of 6S7S, where conformation
A has no alpha carbon. 841 of gizmol's are not in the reports: 464 are modified amino acids, such as the 270
methyllysines of 1MVW, which gizmol judges as the general kind, and 373 are ordinary ones of 1AIQ, 7BHD, 1FKJ and
2BOK, whose reports leave out some stretches without saying why.

The regions are the Top8000 reference data of the [Richardson Lab](https://github.com/rlabduke/reference_data),
CC BY 4.0: Williams C. J. et al. (2018), *Protein Sci.* 27, 293–315.

## The rotamers of side chains

`cargo run --release -p gizmol-core --example turned -- FILE` has the angles of each side chain, the verdict and the
rotamer's name. The same reports have whether MolProbity calls one an outlier, or else its name. Of 166,047 amino acids
gizmol says what they do of all but 526:

- 347 are of 6ZRY, 6XTJ and 6SUJ, whose reports have the names of an older library, as *m-20* for what is *m-30* in
  the others; 9 of them are an outlier by one library and not by the other.
- 145 have an insertion code, as 82A, 82B and 82C of an antibody. The reports give all that have one number what the
  first of them is; gizmol has each by itself.
- 34 are at the limit: 3 in 1000 are bent more rarely, to within 2 in 10,000.

Two that the reports judge are not in gizmol's, of 2XU4 and 6S7S, both in several conformations. 644 of gizmol's are
not judged in the reports, which leave out some stretches of 1FBI, 1QNC, 4MWZ, 9J8P and 1BM2.

The shares are the Top8000's too: Hintze B. J. et al. (2016), *Proteins* 84, 1177–1189. The names are
[cctbx](https://github.com/cctbx/cctbx_project)'s.

## Sugars as symbols

`cargo run --release -p gizmol-core --example sugared -- FILE` has which residues are drawn as which symbol, where, and what is
joined to what. [Mol*](https://molstar.org) works the same out to draw them, and was asked for it outside its window, from the same
mmCIF files: 31 entries with glycans, among them antibodies, a spike, heparin and blood group antigens. Both
draw 490 sugars, in the same places to 0.002 Å.

- 441 are the same sugar in both. The other 49 Mol* draws as a white hexagon, which stands for any it does not know:
  modified ones, as heparin's sulphated glucosamine (SGN) and iduronic acid (IDS). gizmol goes by the base of their names in
  the wwPDB's Chemical Component Dictionary.
- Five more Mol* draws so, of 4Y9V, 1CAP and 1HV6: the nomenclature has no symbol for them, and gizmol draws
  their atoms. The five links to those are missing between symbols here, and go to the atoms.
- Of the other 309 links one is here alone: between the two sialic acids of 1FV2, which the file states (`LINK`).
  All 150 to a protein or a ligand are the same.

The same entries read from PDB files give the same symbols and links.

## Maps

`cargo run --release -p gizmol-core --example mapped -- 1iep.cif.gz 1iep-density.ccp4` has what a map is at each atom,
between its points. gemmi, which reads the file and places it by itself, has the same at every atom of these: the
densities and differences of nine crystals as PDBe has them, 1IEP, 1AKE, 2HYY, 1EJG, 3PTB, 2CBA, 1M17, 7RSA and
1UBQ, and the reconstructions of 7A4M, 6XLU, 5IRX and 7BV2 from the EMDB. The largest difference is 7·10⁻⁵ of
the map's standard deviation. It was this that found 1AKE's, whose space group is along other axes than is usual,
taken for a microscope's.
