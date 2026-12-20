# gizmol

A molecular viewer for researchers: proteins, nucleic acids, small molecules and simulations. Free,
for Linux, Windows and macOS, and [in a browser](https://bdrtr.github.io/gizmol/?open=4hhb) with nothing to
install.

![gizmol's window with haemoglobin as a cartoon, coloured by chain](docs/pictures/window.png)

| | | |
|:-:|:-:|:-:|
| ![](docs/pictures/haemoglobin.png) | ![](docs/pictures/protease.png) | ![](docs/pictures/chaperonin.png) |
| haemoglobin (4HHB) | HIV-1 protease and its inhibitor (1HSG) | GroEL–GroES (1AON) |
| ![](docs/pictures/pocket.png) | ![](docs/pictures/density.png) | ![](docs/pictures/domains.png) |
| what holds imatinib in the Abl kinase (1IEP) | its electron density | adenylate kinase, open (4AKE) and closed (1AKE) |

- **Type an identifier and look at it.** `4HHB` comes from the Protein Data Bank, `P69905` from
  AlphaFold's database. Or open a file of your own: PDB, mmCIF, BinaryCIF, GRO, GROMACS' run input, SDF, MOL2, XYZ, a crystal's CIF,
  VASP's POSCAR or a Molden file with a molecule's vibrations.
- **Say what to show**: `chain A and 40-60`, `residues within 5 of ligand`, each part in a style and
  colours of its own. Several structures at once, one laid over another, how far each residue moved between
  them and what it touches in each, and a film from the one to the other.
- **Judge a ligand**: its hydrogen bonds, salt bridges, hydrophobic contacts, π stacks, cation–π contacts and halogen bonds, its fit to the electron
  density, a docking's poses one after another, the electrostatic potential on the surface, what its crystal
  has beside it.
- **See what holds a complex together**: the interface of two chains, how large it is and what crosses it, every
  interface of an assembly at once, and which base of a DNA or an RNA pairs with which.
- **Know what to believe**: the predicted aligned error of an AlphaFold model, how well each residue fits a cryo-EM
  map (the Q-score), the Ramachandran plot and the rotamers of any protein, and a click from a plot to the residues in question.
- **See an NMR entry whole**: its models over one another, or frames of a run.
- **Follow a simulation**: GROMACS', NAMD's, Amber's and LAMMPS's trajectories larger than memory, molecules made whole across the
  box, every frame laid over one, RMSD and RMSF as plots, the few frames that stand for all, the motions it mostly makes, which
  helices keep their fold, where water and ions stay and where pockets open as maps, distances and areas as tables. Martini's coarse-grained
  systems bead by bead, a protein's backbone beads as a cartoon.
- **Figures and films** for papers: a size in millimetres, soft light, outlines, transparent backgrounds, a key
  to the colours, glycans as the symbols that papers draw sugars by; MP4 films of a turn, a run, or from view to view.
- **On to other programs**: what is selected, or all of it as it lies, saved as PDB or mmCIF; what is drawn, as a 3D
  model for slides and printers.
- **Once, and then by itself**: what was done in the window saves as a script that does it again, without a
  window if you like, or drive it all [from Python](python/README.md).
- **Large structures**: a virus capsid of 2.4 million atoms opens in 7 seconds and turns at 60 frames a second
  on a laptop.

What it works out is [held against](docs/CHECKED.md) the programs it is usually taken from. It is young:
[the roadmap](ROADMAP.md) says what is to come.

## Install

To look at something once, [the page](https://bdrtr.github.io/gizmol/) will do, in a browser with WebGPU: drop a
file on it, or link to an entry, `https://bdrtr.github.io/gizmol/?open=4hhb`.
[The guide](docs/GUIDE.md#in-a-browser) says what differs there.

Take the file for your system from the [latest release](https://github.com/bdrtr/gizmol/releases/latest)
and unpack it. There is nothing else to install. The graphics driver has to know Vulkan, DirectX 12 or
Metal, as those of the last ten years do. Linux and Windows have two each: `x86_64`, which most computers
are, and `aarch64`, which ARM's are — Snapdragon laptops, and servers such as NVIDIA Grace and AWS
Graviton.

- **Windows**: start `gizmol.exe`. Windows may say it does not know the program: *More info*, then
  *Run anyway*. Where the graphics driver knows DirectX 12 but not Vulkan, it takes a minute to
  start.
- **macOS**: move `gizmol.app` to Applications and open it. It is not registered with Apple, so the
  first time macOS refuses: allow it in *System Settings → Privacy & Security → Open Anyway*.
- **Linux** (Ubuntu 22.04, Debian 12, Fedora 35, RHEL 9 or later): start `gizmol`. To have it among your
  applications:

  ```bash
  install -Dm755 gizmol -t ~/.local/bin
  install -Dm644 gizmol.desktop -t ~/.local/share/applications
  install -Dm644 gizmol.png -t ~/.local/share/icons/hicolor/256x256/apps
  ```

With Python, `pip install gizmol` installs the program too, and [a module](python/README.md) that drives it.
Or build it, with [Rust](https://rustup.rs) 1.96 or later:

```bash
cargo install --locked --git https://github.com/bdrtr/gizmol gizmol
```

## Use

```bash
gizmol structure.pdb                           # a file
gizmol 4hhb                                    # an entry of the PDB
gizmol P69905                                  # AlphaFold's model of a protein
gizmol 1iep 1iep-density --around STI          # a drug in the density that was measured
gizmol 4hhb --colour chain --image figure.png  # a picture, without a window
```

Drag to turn, wheel to zoom, click to pick. [First steps](docs/FIRST-STEPS.md) goes from an empty window to a
figure, two structures compared and a run measured. The menus list everything else with its key, and
[the guide](docs/GUIDE.md) explains it: what each style shows, how helices, surfaces and bonds are
worked out, and what is read from a file.

## Take part

Reports of a file that looks wrong are as welcome as code.
[CONTRIBUTING.md](CONTRIBUTING.md) shows how to add a file format, a style or a key: usually one
module and one line in a list. [ARCHITECTURE.md](ARCHITECTURE.md) is the map of the code, with the
words it uses. The roadmap marks good first ones.

gizmol is two crates: `core/` (`gizmol-core`), the molecular model, with no graphics in it, and
`app/`, the viewer, on the [Gizmo](https://github.com/bdrtr/Gizmo) engine.

## Cite

If gizmol was of use in your research, please cite it, by its DOI:
[10.5281/zenodo.25254216](https://doi.org/10.5281/zenodo.25254216). That is every version's; the page it leads to
has one of each, from 0.4.0 on. *Cite this repository* on [GitHub](https://github.com/bdrtr/gizmol), or
[CITATION.cff](CITATION.cff), has the rest.

## Licence

MIT or Apache-2.0, at your option. The structures in the pictures are from the Protein Data Bank, the
electron density from the PDBe. What the Ramachandran plot and the rotamers hold a protein to is the Top8000 of the
[Richardson Lab](https://github.com/rlabduke/reference_data), CC BY 4.0.
