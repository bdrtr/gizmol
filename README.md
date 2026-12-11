# gizmol

A molecular viewer for researchers: proteins, nucleic acids, small molecules and simulations. Free,
for Linux, Windows and macOS.

![gizmol's window with haemoglobin as a cartoon, coloured by chain](docs/pictures/window.png)

| | | |
|:-:|:-:|:-:|
| ![](docs/pictures/haemoglobin.png) | ![](docs/pictures/protease.png) | ![](docs/pictures/chaperonin.png) |
| haemoglobin (4HHB) | HIV-1 protease and its inhibitor (1HSG) | GroEL–GroES (1AON) |

- **Type an identifier and look at it.** `4HHB` comes from the Protein Data Bank, `P69905` from
  AlphaFold's database. Or open a file of your own: PDB, mmCIF or XYZ, gzipped or not.
- **Six styles**: ball and stick, space filling, licorice, cartoon, molecular surface, and a
  see-through surface with the cartoon inside.
- **Pick atoms** to measure distances, angles and dihedrals; press N for the binding site around a
  ligand.
- **Figures**: P saves what you see at twice the window's size, on grey, white or black; T with a
  transparent background. `--image` does it from a script, without a window.
- **Simulations**: play a trajectory, or open the output of one that is still running and follow it.
- **Large structures** stay smooth: 59,000 atoms at 75 frames a second on a laptop.

It is young. [The roadmap](ROADMAP.md) says what is missing, selections and XTC/DCD trajectories
first.

## Install

Take the file for your system from the [latest release](https://github.com/bdrtr/gizmol/releases/latest)
and unpack it. There is nothing else to install. The graphics driver has to know Vulkan, DirectX 12 or
Metal, as those of the last ten years do.

- **Windows**: start `gizmol.exe`. Windows may say it does not know the program: *More info*, then
  *Run anyway*. Where the graphics driver knows DirectX 12 but not Vulkan, it takes a minute to
  start.
- **macOS**: move `gizmol.app` to Applications and open it. It is not registered with Apple, so the
  first time macOS refuses: allow it in *System Settings → Privacy & Security → Open Anyway*.
- **Linux** (Ubuntu 22.04, Debian 12, Fedora 36 or later): start `gizmol`. To have it among your
  applications:

  ```bash
  install -Dm755 gizmol -t ~/.local/bin
  install -Dm644 gizmol.desktop -t ~/.local/share/applications
  install -Dm644 gizmol.png -t ~/.local/share/icons/hicolor/256x256/apps
  ```

Or build it, with [Rust](https://rustup.rs) 1.96 or later:

```bash
cargo install --locked --git https://github.com/bdrtr/gizmol gizmol
```

## Use

```bash
gizmol structure.pdb                           # a file
gizmol 4hhb                                    # an entry of the PDB
gizmol P69905                                  # AlphaFold's model of a protein
gizmol 4hhb --colour chain --image figure.png  # a picture, without a window
```

Drag to turn, wheel to zoom, click to pick. [First steps](docs/FIRST-STEPS.md) goes from an empty window to a
figure, two structures compared and a run measured. The menus list everything else with its key, and
[the guide](docs/GUIDE.md) explains it: what each style shows, how helices, surfaces and bonds are
worked out, and what is read from a file.

## Take part

Reports of a file that looks wrong are as welcome as code.
[CONTRIBUTING.md](CONTRIBUTING.md) shows where things are and how to add a file format, a style or a
key: usually one module and one line in a list. The roadmap marks good first ones.

gizmol is two crates: `core/` (`gizmol-core`), the molecular model, with no graphics in it, and
`app/`, the viewer, on the [Gizmo](https://github.com/bdrtr/Gizmo) engine.

## Cite

If gizmol was of use in your research, please cite it: *Cite this repository* on
[its page](https://github.com/bdrtr/gizmol), or [CITATION.cff](CITATION.cff), has how.

## Licence

MIT or Apache-2.0, at your option. The structures in the pictures are from the Protein Data Bank.
