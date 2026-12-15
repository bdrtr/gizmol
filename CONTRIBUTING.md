# Contributing to gizmol

Thank you for helping. gizmol is meant to be easy to extend: most contributions — a file format,
a drawing style, element data — touch one module and one list. What is wanted, and in what order,
is in [ROADMAP.md](ROADMAP.md); the items marked *(first)* there are good ones to start with.

## Building

```bash
git clone https://github.com/bdrtr/gizmol && cd gizmol
cargo run --release -- path/to/file.pdb
```

The engine, [Gizmo](https://github.com/bdrtr/Gizmo), comes from GitHub, at the release `Cargo.toml`
names; nothing else needs to be checked out or installed but a C and C++ compiler.

gizmol in a browser: `web/build.sh` builds `web/pkg` beside `web/index.html` (it needs Rust's
`wasm32-unknown-unknown` target and `wasm-bindgen-cli` of the version in `Cargo.lock`, and says how to get
it). Serve `web/` and open it in a browser with WebGPU: `python3 -m http.server -d web 8096`, then
`http://localhost:8096/?open=4hhb`. What differs there from a computer is in `app/src/host.rs`; a run's file
larger than 256 MiB dropped on the page is read by one of its workers (`web/worker.js`), a frame at a time, and
surfaces and a film's coding are made by the other. A browser starts no threads: work shared among them goes
through `core/src/parallel.rs`, which does it on the one there is.

Changing the engine at the same time? Clone Gizmo beside this repository and build with
`cargo build --config .cargo/local-gizmo.toml`; leave the resulting `Cargo.lock` change out of
your commit. A change to how the engine draws, once it is on GitHub, can be tried on a Mac and on
Windows by GitHub's machines: run the workflow *A Gizmo commit on a Mac and on Windows* with the
commit, and it says whether every picture is the same and, on the Mac, how fast.

## Before a pull request

```bash
cargo fmt --all
cargo clippy --workspace --all-targets -- -D warnings
cargo test --release --workspace
cargo run --release -p gizmol -- --test
GIZMOL=target/release/gizmol python3 -m unittest discover -s python/tests
```

CI runs the same on Linux, macOS and Windows, and on Linux and Windows for ARM. Formatting is
rustfmt's default (100 columns); every public item in `gizmol-core` has a doc comment
(`missing_docs` warns, CI refuses warnings).

## Where things are

[ARCHITECTURE.md](ARCHITECTURE.md) is the map: the two crates, how a file becomes a picture, where
each module is, what gizmol uses of the engine, and what the code's words mean where they are not
the field's.

The line between the crates: anything that can be decided without a window — what a file says,
which atoms bond, how big a ball is — belongs in `gizmol-core` and is tested there. The app turns
those decisions into entities and input into actions.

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
  is no number: a damaged file is to be refused, and say why. CI spoils the files in this repository in
  twenty thousand new ways each every week (`.github/workflows/spoiled.yml`). A real entry worth
  keeping as a test goes in `core/tests/data/`, with its source and licence in that folder's README.
- **Something more in the files written** (`core/src/writing.rs`). It has to be read again as it was:
  `cargo run --release -p gizmol-core --example rewritten -- FILE...` writes each file as PDB and as
  mmCIF, reads that, and says which atom, bond or order is not the same; with `--into FOLDER` it keeps
  the files, to be read by other programs too.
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
- **A command.** A line in `WORDS` in `app/src/command/table.rs`, how it is written again in its `Display`
  (`app/src/command/writing.rs`), what it does in `View::run_it` in `app/src/view/commands.rs`, and its word
  in the table in `docs/GUIDE.md`. A test has a line of each kind read, written and read again: add yours.
  What it changes of the view, `record.rs` has to say when a script is saved; add a line of it to `LINES` in
  `app/src/selftest/record.rs`, whose scripts by lot are done, saved, done again and compared:
  `GIZMOL_SCRIPTS=10000 gizmol --test` does that many, in some minutes.
- **A measurement.** `Measure` in `core/src/measure.rs`: the geometry is there, tested against
  cases worked by hand; the HUD shows whatever `Measure::of` returns for the atoms picked.

## A release

`packaging/pack.sh` builds and packs gizmol for the system it runs on;
`.github/workflows/release.yml` runs it on the three, Linux and Windows on x86-64 and on ARM. To
release: set the version in `Cargo.toml`, `CITATION.cff` (with the date) and
`python/src/gizmol/__init__.py`, write its part of `CHANGELOG.md` (what changed for someone who uses
gizmol) and what the README says of the program, and push the tag, `v0.4.0`. The engine must be at a
release of Gizmo then (`tag`, in all three places in `Cargo.toml`), not at a commit of its main: if
gizmol needs what is not released yet, Gizmo is released first. That makes a draft of the release,
with a picture of the window on each system among the run's artifacts to look at before it is
published. Try the page too (`web/build.sh`, above) in a browser with a graphics card: a machine of CI's
has none to show it with. Published, the release puts its page up (`.github/workflows/page.yml`) and its
Python packages on PyPI. The icon is `packaging/icon.xyz`, drawn by gizmol.
`packaging/symbols.py` draws `app/src/symbols.ttf`, the signs a font may lack; a test names any that
is written and has no shape there.

## Style of the code

Names and comments say what a thing is for, in full words. A comment explains why, when the code
cannot. Tests describe behaviour in their names (`a_duplicate_atom_is_not_a_bond`). Prefer a
clear error to a guess when the input is ambiguous.

## Licence

By contributing you agree that your work is dual-licensed under MIT OR Apache-2.0, as the
project is.
