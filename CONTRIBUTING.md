# Contributing to gizmol

Thank you for helping. gizmol is meant to be easy to extend: most contributions — a file format,
a drawing style, element data — touch one module and one list. What is wanted, and in what order,
is in [ROADMAP.md](ROADMAP.md); the items marked *(first)* there are good ones to start with.

## Building

```bash
git clone https://github.com/bdrtr/gizmol && cd gizmol
cargo run --release -- path/to/file.pdb
```

The engine, [Gizmo](https://github.com/bdrtr/Gizmo), comes from GitHub, at the commit `Cargo.toml`
names; nothing else needs to be checked out or installed but a C and C++ compiler.

Changing the engine at the same time? Clone Gizmo beside this repository and build with
`cargo build --config .cargo/local-gizmo.toml`; leave the resulting `Cargo.lock` change out of
your commit.

## Before a pull request

```bash
cargo fmt --all
cargo clippy --workspace --all-targets -- -D warnings
cargo test --release --workspace
cargo run --release -p gizmol -- --test
GIZMOL=target/release/gizmol python3 -m unittest discover -s python/tests
```

CI runs the same on Linux, macOS and Windows. Formatting is rustfmt's default (100 columns);
every public item in `gizmol-core` has a doc comment (`missing_docs` warns, CI refuses warnings).

## Where things are

| | |
|---|---|
| `core/` (`gizmol-core`) | the model, no engine: `model.rs` (trajectories), `name.rs` (the texts atoms share, each kept once: their names, residues and chains), `frames.rs` (their frames, held in memory or read as they are asked for), `unit_cell.rs` (the box a simulation or a crystal repeats, its nearest images and its outline), `whole.rs` (the molecules it breaks, made whole), `assembly.rs` (the biological assemblies a file states, made), `element.rs` (radii, colours), `formats/` (readers; `mmcif.rs` is what an entry's categories mean, whichever way they are written, `rows.rs`: as text in `cif.rs`, as columns of bytes in `bcif.rs`, over `msgpack.rs`; `common.rs` what readers share, `molecules.rs` what SDF and MOL2 do, `stored.rs` what those of binary files do, `ccp4.rs`, `cube.rs` and `dx.rs` maps), `bonds.rs` (by distance or as stated, and their orders), `dictionary.rs` (the standard residues' double bonds), `polymer.rs` (amino acids, nucleotides and unbroken chains), `secondary.rs` (helices and strands: stated or by DSSP's rules), `sequence.rs` (each chain's one-letter codes), `style.rs` (what to draw), `cartoon.rs` (ribbons, tubes and rungs as triangles), `surface.rs` (the molecular surface), `net.rs` (the triangles where the numbers on a grid reach a level), `map.rs` (densities, orbitals and potentials, and their surface at a level), `contour.rs` (how one is shown), `borders.rs` (its triangles cut where one colour meets another), `mesh.rs` (the triangles they are), `vector.rs` and `cells.rs` (the vector sums and the search for near points that modules share), `parallel.rs` (work shared among threads), `colour.rs` (colourings; `sight.rs` holds them to being told apart by those who do not see red from green), `key.rs` (the key to the colours drawn), `paper.rs` (a picture's size in print), `sky.rs` (how much light from all around reaches each place), `pick.rs` (the ball a ray meets, what a click picks), `measure.rs` (distance, angle, dihedral; an atom described), `select.rs` (which atoms, said in words: `chain A and 40-60`; its grammar in `select/language.rs`), `scene.rs` (the list of what is drawn, and which of its parts draws each atom), `site.rs` (the residues around picked ones), `conformations.rs` (residues in several places, and what is there at the same time), `contacts.rs` (hydrogen bonds, salt bridges, hydrophobic contacts) and `chemistry.rs` (which atoms can have them), `notes.rs` (the names written on a drawing, the measurements that stay, and where each goes beside another), `together.rs` (several structures as one system), `superpose.rs` (one laid over another, and the RMSD), `motion.rs` (a run's frames laid over one of them, its RMSD and RMSF), `smooth.rs` (each frame as the mean of those around it), `area.rs` (what water can touch), `tables.rs` (what is measured in each frame and the atoms, as CSV), `plot.rs` (the numbers along a plot's axes, and the pixels its line passes), `samples.rs` |
| `app/` (`gizmol`) | the viewer on Gizmo: `view.rs` (state, the frame loop), `models.rs` (the structures shown: their files, watched, and where each lies), `draw.rs` (shapes → balls and sticks, ribbons or the surface → a mesh), `copies.rs` (the balls, or the sticks, as instance sets drawn as impostors: one, or one a part of a very large structure), `selected.rs` (what is selected, and where its dots are), `history.rs` (undo and redo: the state of the view, looked at once a frame), `session.rs` (that state as a text file), `last.rs` (the same, kept by itself for the next time), `marks.rs` (the picked atoms' halos and numbers, the dots), `notes.rs` (names and measurements on the molecule), `controls.rs` (what can be done, its keys and menus), `command.rs` (the same and more in words: the language of scripts), `view/commands.rs` (doing those), `script.rs` (one after another: `--run` and `--pipe`), `prompt.rs` (typed in the window: its panel), `record.rs` (the script that makes what was shown, from what was shown), `tabling.rs` (the tables they ask for, made on a thread of their own), `menu.rs` (the bar along the top, on Gizmo's UI), `fetch.rs` (entries by identifier), `parts.rs` (the list of the structures, of what is drawn and, in `parts/maps.rs` and `parts/views.rs`, of the maps and the views kept), `maps.rs` (the maps' files, read and watched), `view/maps.rs` (which are shown, and what the menu does to them), `contours.rs` (what draws them, made on threads of its own), `slider.rs` (a line with a knob to drag), `widgets.rs` (what the bar and the list are made of), `settings.rs` (how large the window's text is, and what else is kept from one time to the next), `hud.rs` (text), `orbit.rs` (camera), `background.rs` (what is behind the molecule, colours shown as given, cut-out pictures), `finish.rs` (its light, the lines round it, and how what is far fades), `page.rs` (where in the window the picture is, and the drawing in that), `key.rs` (the key's lines), `still.rs` (pictures without a window: `--image`, and P's and T's on a thread of its own), `tour.rs` and `view/tour.rs` (views kept, and the ways between them), `film.rs` (films of those, of a run or of a turn), `video.rs` and `mp4.rs` (their pictures coded, and the file), `open.rs` (O: the platform's file dialog, on a thread of its own), `sequence.rs` (the sequence panel, on Gizmo's UI), `plots.rs` (how a run moves, plotted there too), `measuring.rs` (what they show, measured on a thread of its own), `timeline.rs` (the run along the window's foot, to drag), `pace.rs` (which of its frames is next, and at what speed), `skin.rs` (the molecular surface, made and coloured on a thread of its own), `console.rs` (the terminal it was started from), `selftest.rs` (`--test`) |
| `app/formats/` | scripts and sessions as each version of their format had them, which every later gizmol has to open the same; its README says when to add to them |
| `python/` | the Python package, one module with no dependencies that drives `gizmol --pipe`; a new command is there by itself, and needs a method of its own only where Python says it better (files, numbers, tables) |

The line between them: anything that can be decided without a window — what a file says, which
atoms bond, how big a ball is — belongs in `gizmol-core` and is tested there. The app turns those
decisions into entities and input into actions.

## Common changes

- **A file format.** Add `core/src/formats/<name>.rs` with
  `pub fn parse(text: &str) -> Result<Trajectory, ParseError>`, and a line in `FORMATS` in
  `core/src/formats/mod.rs`. Report bad input with the line number (`error(line, "…")`): a
  researcher has to be able to find what to fix. Test the format with small files written in
  the test itself, including the errors. Check it against real files with
  `cargo run --release -p gizmol-core --example inspect -- FILE...`, which prints what was read
  without opening a window, and against many with
  `cargo run --release -p gizmol-core --example archive -- FOLDER...`, which reads every file there,
  makes what would be drawn, and compares an entry that is there in two formats. Spoil some with
  `core/examples/spoiled.rs`, which changes a real file thousands of ways, reads and draws each as the
  viewer does, and says which panic, hang, ask for more memory than there is, or would draw a place that
  is no number: a damaged file is to be refused, and say why. A real entry worth keeping as a test goes
  in `core/tests/data/`, with its source and licence in that folder's README.
- **Something worked out from a structure**, such as helices or an area. Hold it against a program that
  people trust, on many entries, and find out why they differ where they do: what there is so far is in
  [docs/CHECKED.md](docs/CHECKED.md), and `core/examples/dssp.rs` is one to copy.
- **A trajectory format**, of frames alone over a structure. Add `core/src/formats/<name>.rs` with
  `fn open(stored: Stored) -> Result<Run, String>`, which finds where each frame is and reads none but
  the first, and a line in `MOTIONS` in `core/src/formats/mod.rs`. `stored.rs` reads numbers of
  either order of bytes and finds frames that say how long they are. A last frame that is not whole is
  left out, as it is being written; damage before it is an error that says where. `inspect` takes the
  structure and the run: `-- md.gro md.xtc`.
- **A drawing style.** Add a variant to `Style` in `core/src/style.rs`, its line in `Style::ALL`,
  and its sizes in `ball_radius` and `stick_radius`; `draws_atom` says which atoms it leaves to
  something else (the cartoon its proteins), `has_ribbons` and `has_surface` whether it draws those, `shows_orders` whether it draws a
  double bond as two sticks. Which atoms are in the style at all is not its concern: `Plan` in
  `core/src/scene.rs` works that out from the list of parts, for every style. Give it a key in `app/src/controls.rs`.
- **The cartoon's look.** The ring shapes (`COIL`, `HELIX`, `SHEET`, `ARROW`) are at the top of
  `core/src/cartoon.rs`, the colours in `Secondary::colour` and `core/src/colour.rs`; its tests
  check that the band stays
  a closed surface through every alpha carbon. To see a change without a window:
  `cargo run --release -- FILE --image out.png`, with `--interface` for the menus, text and panels.
- **A word for selections.** A case beside its like in `word` in
  `core/src/select/language.rs`, what it means in `core/src/select.rs`, and a row in the table at
  the top of that file and in `docs/GUIDE.md`. To try one on a file:
  `cargo run --release -p gizmol-core --example select -- FILE 'within 5 of ligand'`.
- **Element data.** `core/src/element.rs` lists its sources; a new value needs one too.
- **A key.** One line in `BINDINGS` in `app/src/controls.rs`; the help text follows from it. A new action
  needs its command too, in `Action::command`.
- **A command.** A line in `WORDS` in `app/src/command.rs`, how it is written again in its `Display`, what it
  does in `View::run_it` in `app/src/view/commands.rs`, and its word in the table in `docs/GUIDE.md`. A test
  has a line of each kind read, written and read again: add yours. What it changes of the view, `record.rs`
  has to say when a script is saved; add a line of it to `LINES` in `app/src/selftest/record.rs`, whose
  scripts by lot are done, saved, done again and compared: `GIZMOL_SCRIPTS=10000 gizmol --test` does that
  many, in some minutes.
- **A measurement.** `Measure` in `core/src/measure.rs`: the geometry is there, tested against
  cases worked by hand; the HUD shows whatever `Measure::of` returns for the atoms picked.

## A release

`packaging/pack.sh` builds and packs gizmol for the system it runs on; `.github/workflows/release.yml`
runs it on the three. To release: set the version in `Cargo.toml`, `CITATION.cff` (with the date) and
`python/src/gizmol/__init__.py`, write its part of `CHANGELOG.md` (what changed for someone who uses
gizmol) and what the README says of the program, and push the tag, `v0.2.0`. That makes a draft of the
release, with a picture of the window on each system among the run's artifacts to look at before it
is published. The icon is `packaging/icon.xyz`, drawn by gizmol.

## Style of the code

Names and comments say what a thing is for, in full words. A comment explains why, when the code
cannot. Tests describe behaviour in their names (`a_duplicate_atom_is_not_a_bond`). Prefer a
clear error to a guess when the input is ambiguous.

## Licence

By contributing you agree that your work is dual-licensed under MIT OR Apache-2.0, as the
project is.
