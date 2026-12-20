# Architecture

A map of gizmol's code for someone about to change it: where each thing is, how a file becomes a picture, and
what the less obvious names mean. [CONTRIBUTING.md](CONTRIBUTING.md) says how to add the usual things (a file
format, a style, a measurement) and how a change is checked; [docs/CHECKED.md](docs/CHECKED.md) says what the
computations are held against.

## Two crates and a Python module

| | What it is | Depends on |
|---|---|---|
| `core/` (`gizmol-core`) | The model of a molecular system and everything that can be decided without a window: reading files, bonds, secondary structure, selections, what is drawn and in which shapes, surfaces, measurements, simulations. | No engine. `unsafe` is forbidden. |
| `app/` (`gizmol`) | The viewer: the window, drawing with the engine, input, menus and panels, commands and scripts, pictures and films, sessions, and its own test (`gizmol --test`). | `gizmol-core`, the [Gizmo](https://github.com/bdrtr/Gizmo) engine |
| `python/` | A module that drives the program (`gizmol --pipe`), one command a line. A new command is a method by itself (they are read from `help`), and needs one of its own only where Python says it better: files, numbers, tables. On PyPI with the program in it. | Python 3.10, nothing else |

The line between the two crates is the most important rule: what can be tested without a graphics card goes in
`core`, and is tested there. `app` turns `core`'s answers into the engine's entities and the user's input into
`core`'s questions.

## From a file to a picture

```text
file ──formats::read──▶ Trajectory ──▶ Polymer, secondary structure, bonds        (core)
                            │
            Scene (Parts: a Selection, a Role) ──▶ Plan: which part draws each atom
                            │
            style::shapes ─ cartoon::ribbons ─ surface ─ map contours             (core)
                            │
            draw.rs, copies.rs, skin.rs, contours.rs ──▶ Gizmo entities           (app)
```

1. **Reading.** `formats::read` picks a reader by the file's extension (`FORMATS` in `core/src/formats/mod.rs`),
   unpacks `.gz`, and gives a `Trajectory`. A trajectory of positions alone (XTC, TRR, DCD, Amber's; `MOTIONS`) is
   read over a structure with `formats::read_over`, and so is a topology, which has no positions (`places`). Files are refused with a reason and a line number; one with an
   atom farther than a millimetre from the origin (`FARTHEST`) is refused, and so is a frame of a run with such a
   place or one that is no number (`Reached`).
2. **The system.** A `Trajectory` is a list of atoms (elements, labels, bonds the file states) and its `Frames`:
   a structure is a trajectory of one frame. Frames of a large run are read when they are asked for
   (`Frames::at`), and the next one ahead while a run plays.
3. **What is drawn.** A `Scene` is a list of `Part`s, each a selection and what is done with it (`Role`: drawn in
   a style and a colouring, hidden, the site, named, joined by contacts). From it a `Plan` says which part draws
   each atom and residue: the last part that names an atom draws it.
4. **Shapes.** `style.rs` turns the plan into balls and sticks; `cartoon.rs` makes the ribbons, `surface.rs` the
   molecular surface, `net.rs` the surfaces of maps, all as `TriMesh`es whose vertices know the atom or residue
   they are of (for colouring and picking).
5. **Drawing.** In `app`, `draw.rs` hands the shapes to the engine: balls and sticks as instance sets
   (`copies.rs`), drawn as impostors (each pixel worked out from the sphere or cylinder), ribbons and surfaces as
   compact meshes. Surfaces (`skin.rs`) and map contours (`contours.rs`) are made on threads of their own; until a
   new one is ready, the old drawing stays.

## The viewer's state

`View` (`app/src/view.rs`) is the state of a window and its frame loop: the models shown, the scene, the frame,
the camera, the panels. Three things keep it manageable:

- **Undo, sessions and scripts look at the state, not at what was pressed.** `History::follow` compares what is
  shown with the frame before; a session (`session.rs`) writes the same state as TOML; the script recorder
  (`record.rs`) writes the commands that lead to it. A new feature that changes what is drawn gets undo for
  free, and has to be added to the session format and the command table to be saved and scripted.
- **Everything is a command.** `command.rs` is the language, its words in one table (`WORDS` in
  `command/table.rs`, and `Action`): keys, menus, scripts, the command line in the window and Python all end in
  `View::run` (`view/commands.rs`). A command's written form reads back as the same command, which the script
  recorder relies on (it has a test).
- **What is on the screen is not always what is asked for.** While a surface is being made, the last drawing
  stays (`Placed`, `View::is_behind`); the camera, the marks of picked atoms and a click go by what is on the
  screen, so that all of it is of one frame and one scene.

Slow work never holds the window: surfaces, map contours, the measuring of a run for its plots
and contacts, tables, pictures and films run
on threads of their own, and a script's next line waits for them (`View::is_busy`, `view/errands.rs`). Each is a
`host::Pending` (`host.rs`): what gizmol asks of what it runs on, a computer or a browser, is there, so that the
rest is the same in both (ROADMAP 1.3).

In a browser (`web/`, built by `web/build.sh`) the window is the same program: `main` opens it with the molecule
built in, and `host/browser.rs` does what the page needs. A file dropped on the page, chosen with O or fetched
by the browser is given to `gizmol_core::files` under its name, and opened as a file of that name is; what is
saved is downloaded (`host::write`); the address's `?open=4hhb` is fetched as F would fetch it
(`view::in_browser`). The page has two workers, the same program started again (`web/worker.js`,
`host/browser/worker.rs`). The reader reads a run larger than a page should keep a piece at a time, as only
a worker can, and sends each frame the page asks for: `gizmol_core::files::give_run` has gizmol open it so,
and a frame not sent yet is not ready (`Frames::is_ready`), which `Playback` and a film wait for and the
measuring of plots and tables asks for (`measuring::each_frame`). The maker makes what a computer makes on
threads of its own: surfaces (`host::surface`), maps' surfaces and lines, and a film's coding (`host::code`),
each sent there and back as arrays that are handed over, not copied. A picture or film is drawn on the
window's GPU between the page's frames, its pixels awaited (`still::draw`, `film::draw`); `view::ready`
awaits its surfaces, which `make_ready` waits for on a computer. The command line's jobs (pictures and
films without a window, scripts run without one, the self-test) are not reached.

`View` has the most state, and changes there collide most. Its methods are in modules of what they are about,
under `view/`: `sessions.rs` (undo, sessions, what is kept for the next time), `system.rs` (the trajectory
shown), `files.rs`, `selection.rs`, `lists.rs` (the panels' rows), `actions.rs` (keys and menus), `pose.rs` (how
it shows it), `drawn.rs` (what is drawn, and the drawing made again) and `commands.rs`; `view.rs` keeps the
struct, how it is made and the frame (`update`). Parts of its state are types of their own, each with what
changes it: `Eye` (the camera, `view/eye.rs`), `Playback` (the frame shown and playing, `pace.rs`), `Selected`
(the atoms picked and what is selected, `selected.rs`), `Gesture` (the mouse over the molecule,
`view/pointer.rs`), `Errands` (what it waits for on threads of its own: the file dialog, entries fetched, a
picture, a film, a table; `view/errands.rs`) and `Documents` (what was opened in place of what was shown, each
with its session file; `view/documents.rs`). Add a feature to the module it is about (`view/maps.rs`,
`view/tour.rs`) rather than to `view.rs`, and give state that belongs together a type.

## Where things are

### core

| Area | Modules |
|---|---|
| The system | `model.rs` (`Trajectory`, `Frame`, `AtomLabel`), `frames.rs`, `name.rs`, `element.rs`, `bead.rs` (coarse-grained beads: their sizes, kinds and colours, and how a file without types is told to be of them), `together.rs` (several structures as one system), `ensemble.rs` (an `Ensemble`: frames of one run drawn at once, each a structure of such a system), `assembly.rs` (biological assemblies), `crystal.rs` (space groups, and the `Neighbour`s a crystal's symmetry puts `Around` something; `crystal/groups.txt` is written by gemmi), `conformations.rs` (alternate locations), `unit_cell.rs` |
| Files | `formats/`: one reader a format; `common.rs` what they share, `rows.rs` the categories of CIF files however they are written (`cif.rs` text, `bcif.rs` + `msgpack.rs` BinaryCIF), `molecules.rs` what SDF and MOL2 share, `prmtop.rs` and `psf.rs` topologies, which are opened with a file of where their atoms are, `stored.rs` binary trajectories read a piece at a time; `writing.rs` + `writing/` atoms written as PDB and mmCIF, `solid.rs` what is drawn as a 3D model (GLB, STL); `files.rs` where every reader's bytes come from: the disk, or what a page gave (a browser has no files) |
| Chemistry and structure | `bonds.rs`, `dictionary.rs` (bond orders of the standard residues, from the wwPDB's Chemical Component Dictionary), `chemistry.rs` (donors, acceptors, hydrogens) + `chemistry/rings.rs` (flat rings), `polymer.rs`, `sugars.rs` (which residues are sugars, and the solids that are their symbols, by `packaging/sugars.py`'s table), `ramachandran.rs` (how each amino acid's backbone is bent, over how others are), `rotamers.rs` (and its side chain), `secondary.rs`, `sequence.rs`, `contacts.rs` + `contacts/` (rings, water, the middle of a `Group`, `Shares` of a run), `area.rs` (SASA), `interface.rs` (what two parts bury of one another, and the residues there), `base_pairs.rs` (which bases of DNA and RNA pair, and how), `proteins.rs` (which protein of UniProt's a chain is, and each residue's number in it), `features.rs` (what UniProt says of a protein: its sites, regions and variants, on the residues), `domains.rs` (Pfam's and CATH's domains, along the protein), `validation.rs` (the wwPDB's validation report, residue by residue), `measure.rs`, `superpose.rs`, `displaced.rs` (how far each residue lies from its like in the first structure), `contact_map.rs` (which residues touch which, and where two structures differ in it), `morph.rs` (the way from one structure to another), `pockets.rs` (the room between atoms, as fpocket finds it: alpha spheres from `delaunay.rs`, gathered into `Pocket`s, and whether each is closed) |
| Simulations | `whole.rs`, `motion.rs` (fitting, RMSD, RMSF), `gyration.rs` (how compact: the radius of gyration, by the atoms' masses), `modes.rs` (the motions a run mostly makes: the principal components of some of its atoms, `Gathering` the frames and `Modes` what comes of them, their arrows as a mesh), `clusters.rs` (`Comparing` every two frames, the `Distances` between them, the `Clusters` of those that are alike), `density.rs` (`Counts` of where atoms are through a run, cell by cell, and the map of them, which `formats/dx.rs` writes), `smooth.rs`, `tables.rs`, `plot.rs` |
| Maps | `map.rs`, `contour.rs`, `net.rs`, `map_fit.rs` (how well a model fits one: the Q-score) |
| What is drawn | `select.rs` + `select/` (the selection language: read, which atoms, atoms named), `scene.rs` + `scene/plan.rs` (which part draws what), `site.rs`, `style.rs`, `colour.rs`, `values.rs` (numbers of someone's own for the residues, out of a table: `Given` says which, `Table` is it read, `Values` are the atoms'), `cartoon.rs`, `surface.rs`, `borders.rs`, `mesh.rs`, `sky.rs`, `notes.rs`, `aligned_error.rs` (how far a prediction trusts where its parts lie), `key.rs`, `paper.rs`, `sight.rs`, `pick.rs` |
| Helpers | `cells.rs` (neighbour search), `delaunay.rs` (the tetrahedra of points whose spheres hold no other, made with exact whole numbers), `vector.rs`, `parallel.rs` (on one thread where there is one, as in a browser), `samples.rs` |

`core/examples/` are tools run against real files: `inspect` (what a file is read as), `archive` (every file of
a folder read and made into shapes), `spoiled` (real files damaged thousands of ways), `rewritten` (files written as PDB and mmCIF and read again), `contacts` (what holds ligands, to be held against PLIP), `neighbours` (what a crystal has beside its file's atoms, to be held against gemmi), `bent` and `turned` (how each amino acid's backbone and its side chain are bent, to be held against the wwPDB's validation reports), `clustered` (the clusters of a run, to be held against GROMACS's), `dense` (where atoms are through a run, to be held against MDAnalysis's), `pocketed` (the pockets of a structure and their alpha spheres, to be held against fpocket's), `fitted` (how well each residue fits a map, to be held against the EMDB's Q-scores), `displaced` (how far residues lie from their like, to be held against numpy), `touching` (which residues touch which, to be held against scipy), `sugared` (which residues are which sugars and what joins them, to be held against Mol*), `morphed` (the way from one structure to another as a file), `dssp`, `select`, `motion`.

### app

| Area | Modules |
|---|---|
| The state | `view.rs` + `view/`, `models.rs`, `history.rs`, `session.rs` + `session/` (the file read, the file written), `last.rs` (what is shown, kept every few seconds), `settings.rs` |
| Commands | `command.rs` + `command/` (the table, reading, writing), `script.rs`, `prompt.rs`, `record.rs`, `controls.rs` (every action, its key and its menu, in one table), `menu.rs` |
| Drawing | `draw.rs`, `copies.rs`, `skin.rs`, `contours.rs`, `maps.rs` + `view/maps.rs`, `view/fit.rs` (the Q-scores that something is coloured by), `view/displaced.rs` (the displacements), `outline.rs`, `background.rs`, `finish.rs` (light, outlines, depth cueing), `marks.rs`, `notes.rs`, `hud.rs`, `key.rs`, `page.rs` |
| Panels | `parts.rs` + `parts/`, `sequence.rs`, `timeline.rs`, `slider.rs`, `plots.rs`, `square.rs` (what those that show a square have in common), `pairs.rs` (what the squares of every two residues have in common), `trust.rs` (the predicted aligned error), `touching.rs` + `view/touching.rs` (the contact map), `bends.rs` (the Ramachandran plot and the rotamers: one panel, of which `Angles`), `clusters.rs` + `view/clusters.rs` (the clusters of a run), `folds.rs` (the helices and strands of a run, amino acid by frame), `motions.rs` + `view/modes.rs` (the motions a run mostly makes: the frames along the first two, and one as arrows), `interfaces.rs` (which chains lie against which, chain by chain), `measuring.rs`, `tabling.rs`, `widgets.rs` |
| Camera and time | `view/eye.rs` (`Eye`: the camera, what it turns about, what the whole view frames), `view/pointer.rs` (the mouse over the molecule: a drag, a click, the wheel), `orbit.rs`, `pace.rs` (`Playback`), `tour.rs` + `view/tour.rs` |
| Out and in | `still.rs` (pictures), `film.rs`, `video.rs`, `mp4.rs`, `writing.rs` (atoms, 3D models, and where atoms are through a run: a `Writing` each), `modelling.rs` (what is drawn made into one, by itself); `open.rs`, `fetch.rs`, `console.rs` |
| Its own test | `selftest.rs` + `selftest/`: the viewer driven without a window, a check at a time |
| Kept formats | `app/formats/`: scripts and sessions as each version of their format had them, which every later gizmol has to open the same; its README says when to add to them |

## The engine

gizmol draws with [Gizmo](https://github.com/bdrtr/Gizmo), an engine by the same author, on wgpu (Vulkan,
DirectX 12, Metal). `Cargo.toml` names one of its releases, in two places that move together; Gizmo's copy
of `wgpu-hal`, which keeps framebuffers for the whole device, is patched in the same way, as a dependency's
patch only takes effect in the root workspace. Between gizmol's releases the engine may be a commit of Gizmo's
main instead, when gizmol needs a change to it that is not released yet; a release of gizmol names a release
of Gizmo. To change the engine and gizmol together, build against a checkout of
Gizmo beside this one: `cargo build --config .cargo/local-gizmo.toml` (and leave the change to `Cargo.lock` out
of a commit).

What gizmol uses of it:

| | |
|---|---|
| The world | Gizmo's ECS (`World`, entities, `Transform`, `Camera`, `IsHidden`) |
| Drawing | `MeshData::compact` (ribbons, surfaces), `MeshInstances::compact` with `with_impostor` and `with_occlusion_culling` (balls and sticks), `Material`, the renderer's settings (SSAO, outlines, tone curve) |
| Without a window | `GpuFrames` and `HeadlessFrames`: pictures, films and the self-test |
| Text and panels | `gizmo::renderer::text` (`Text`, `FontId`), `gizmo::ui` (`UiPlugin`, boxes, buttons, `Scroll`, `ClipContent`) |
| Input | `gizmo::core::input`, `gizmo::pointer` (`screen_ray`, `world_to_screen`) |

Nothing in `core` knows the engine; the engine's types appear only in `app`.

## Words the code uses

The code names things in plain words. Where those are not the words of the field, here is what they mean:

| In the code | What it is |
|---|---|
| `Trajectory` | A molecular system: its atoms and their frames. A structure is a trajectory of one frame. |
| `Frame::has`, `NOWHERE` | Whether an atom is in a frame. In a file of several molecules (an SDF of docking poses), each frame holds one molecule's atoms and the others are nowhere; `Trajectory::is_of_several`. |
| `MOTIONS`, `read_over` | Trajectory formats of positions alone, read over a structure that says who the atoms are. |
| `whole`, `Trajectory::whole` | Molecules made whole across periodic boundaries (unwrapping, as `gmx trjconv -pbc mol`), and what they are about put in the middle of the box. |
| `Unmade` | Why a run's molecules were left as the file has them: `NoBox`; `Turned` (the frames were fitted by rotation without their box, so the box no longer describes them); `Narrow` (a box narrower than any simulation's). |
| `Filling::Box`, `Crystal`, `Compact` | A simulation's box; a crystal's unit cell; the Wigner–Seitz cell molecules fill once made whole (`-ur compact`). |
| `Lattice::nearest` | The minimum image. |
| `By`, `Laid` | What structures are laid over the first by, whole chains or a selection; how one lies there. |
| `Fit`, `Measuring` | Frames superposed on a reference; RMSD and RMSF gathered over a run. |
| `smooth`, `Frame::exact` | A run drawn as a running mean over neighbouring frames; the frame as it is, which is what is measured. |
| `Scene`, `Part`, `Role`, `Plan` | The list of representations, each a selection and what is done with it; which part draws each atom. |
| `Style` | A representation: ball and stick, space filling, licorice, cartoon, surface, `SeeThrough` (cartoon with a transparent surface). |
| `Colouring`, `Colouring::Own` | A colour scheme; or one colour that someone chose (`Rgb`), as a scheme of its own. |
| `Site`, `Role::Site` | A binding site: the residues within 5 Å of what is selected, found once, in the frame it was asked in. |
| `Role::Joined` | Contacts drawn: hydrogen bonds, salt bridges, hydrophobic contacts, π stacks and so on. |
| `Role::Named`, `Naming` | Labels. |
| `Polymer`, `Backbone`, `NucleicBackbone`, `monomers` | Chains of amino acids and of nucleotides, broken where a peptide or phosphodiester bond is missing. |
| `Secondary` | Secondary structure, from the file or from a simplified DSSP. |
| `Order`, `states_bonds` | Bond orders; whether the file states every bond (SDF, MOL2), so that none is added from distances. |
| `Together::are` | Whether two atoms can be in the same conformation: alternate locations of different letters never are. |
| `Operation::is_rigid`, `assembled` | Biological assemblies: the copies' operations, which must be rotations and shifts. |
| `Map`, `Kind`, `Contour` | Volumetric data (density, orbital, potential), what its numbers are, and how it is shown (isosurface or mesh, at a level). |
| `Kind::Presence`, `Counts`, `Dense` | A number density, or occupancy, of atoms through a trajectory: how many are in each cell of a grid on average, per Å³ (VMD's volmap, MDAnalysis's `DensityAnalysis`); the histogram it comes of; and what the app counts for one. |
| `Role::Pockets`, `Scene::hollow`, `Plan::hollowed`, `Rooms`, `Kind::Room` | Pocket detection: the part of the scene that asks for the pockets between its atoms; the app's cache of those found and the balls that fill them (`view/rooms.rs`); and the map of a pocket's occupancy through a trajectory, in percent of the frames. |
| `Pocket::is_closed`, `WAY` | A buried cavity: no alpha sphere of it is reachable from outside by a probe that keeps 3 Å from every atom centre. |
| `Modes`, `Mode::way`, `Mode::along`, `Modes::swing`, `Swayed` | Principal component analysis of a trajectory (essential dynamics): the eigenvectors, the projections of the frames on them, real frames ordered along one for its animation, and which the window shows. |
| `validation::Report`, `Residue::fit`, `agreement`, `outliers` | The wwPDB validation report (XML): per-residue RSRZ, RSCC, clashes, geometry outliers, Ramachandran and rotamer outliers. |
| `formats::crystals`, `UnitCell::fractions`, `formats::vasp`, `Trajectory::cells_beside`, `is_of_atoms_alone` | Small-molecule CIF (fractional coordinates, symmetry operations filling the unit cell) and VASP POSCAR/CONTCAR; a supercell; whether a system is such a crystal (no residues), in which periodic images are added atom by atom and metal–metal contacts are not bonds. |
| `vibrations::Vibration`, `Trajectory::vibrations`, `Trajectory::swung`, `Role::Vibration`, `formats::molden` | Normal modes of vibration from a quantum chemistry program (Molden's `[FREQ]`/`[FR-NORM-COORD]`, ASE/Jmol mode XYZ): wavenumber and displacement per atom; a mode animated as frames; the scene part that draws one as arrows. |
| `polyhedra::Polyhedron`, `Role::Polyhedra`, `Scene::enclose`, `Plan::enclosed`, `Element::is_metal` | Coordination polyhedra: the convex hull of an atom's bonded neighbours, drawn only where the coordination shell is complete across the periodic cell; the scene part that asks for them. |
| `domains::Classified`, `Domain`, `Trajectory::domains`, `Colouring::Pfam`/`Cath`, `colour::OUTSIDE` | Domain annotation from Pfam and CATH (via SIFTS), kept in UniProt numbering; the colourings by domain, and the colour of residues in no domain. |
| `features::Known`, `Feature`, `Trajectory::known`, `Trajectory::featured` | UniProt's annotation of a protein: its feature table (active site, binding site, domain, natural variant…), and the residues a kind of feature is of. |
| `Stretch`, `Reference`, `Trajectory::in_sequence`, `proteins::stated` | The UniProt cross-reference of a chain (mmCIF's `_struct_ref_seq`, PDBe's SIFTS segments): a stretch of the chain's sequence (`label_seq_id`) along a stretch of the protein's; a residue's accession and position. |
| `base_pairs::Kind`, `Role::Paired`, `Scene::pair` | Base pairing: Watson–Crick (canonical), wobble, and other (non-canonical) pairs; the part of the scene that asks for them. |
| `net` | Surface nets: an isosurface as triangles. |
| `sky` | Ambient occlusion: how much light from all around reaches each place, for soft light. |
| `Room` | A picture's layout: its frame, the key, and the room left for the molecule. |
| `Pose` | All a picture shows: what is drawn and how, the frame, the camera. |
| `Placed` | What is on the screen, which can be behind what is asked for while a surface is made. |
| `Said::Answer`, `Said::Note` | What a command answers (to standard output) and what it reports doing (to standard error). |
| `Archived` | What a file says it is in the public archives: its PDB entry, and the EMDB's maps of it. |
| `ContactMap`, `Row`, `Touch`, `Where`, `Touching` | The residues that touch; one of them, with its like where the map is of two structures; two that touch, how far apart in each, and in which; and which structure the map shown is of. |
| `AlignedError`, `Trust` | AlphaFold's predicted aligned error (PAE), as its file has it; and it shown, with the atom that stands for each of its residues. |
| `Bend`, `bends` | How an amino acid is bent about its two bonds that turn, φ and ψ, and whether others of its `Kind` are so; the Ramachandran plot is of these. |
| `SideChain`, `KINDS`, `Plane` | How an amino acid's side chain is bent; the kinds that have any angle, each with its atoms and its grid; and such a grid over the first two angles alone, for the square to show. |
| `Fitting`, `Fitted` | The Q-scores that residues are coloured by, as the view has them worked out; and the atoms, the frame and the map they are of. (`Fit` is how the frames of a run are laid over one.) |
| `Way`, `Morph` | The way through several structures as frames; and of it what goes from one of them to the next. |
| `Like`, `Displacing` | A residue with the one it is aligned with in the first structure; and how far apart those are, as the view has it to colour by. |
| `Piece`, `Net` | Of a 3D model, what is an object of its own in another program; what is made of a map, a surface or lines. |
| `Grouping`, `Clustered`, `Alike`, `Likeness` | What the clusters of a run are by, as a command says it and as the view has it; its frames being compared, and how alike they are. |
| `Sizing` | How large entries are being asked, before they are fetched. |
| `Errands`, `Then` | What the view waits for, each on a thread of its own (the file dialog, entries fetched, a picture, a film, a table), and what is done with files once they are chosen or fetched. |
| `Gesture` | A press of the mouse's buttons over the molecule, to its release: a drag or a click. |
| `Documents` | What was opened in place of what was shown before, each numbered, with the session file it is in: undo goes back to one, and saving must not write it over the next one's. |
| `Moment`, `Replay` | The state a recorded script must reach, and the copy of the viewer that replays it to check. |
| `Stop`, `Tour` | A saved view, and the camera's way from one to the next (for films). |
| `Orbit` | The camera, circling a point. |
| `Eye` | The viewpoint: the camera on its orbit, the point it turns about, what the whole view frames, the clipping planes. |
| `Playback` | Where a run is: the frame shown, whether it plays, how fast. |
| `Picks`, `Selected`, `Chosen` | The atoms picked with the pointer; what is selected (the picked atoms' residues, or a selection said in words or taken from the sequence or the list), which styles, colours and labels act on; the same as saved. |
| `Frames::at`, `made`, `ahead` | A frame asked for (where it cannot be read, the first, and `fault` says why); frames made from frames (made whole, fitted, smoothed), each one they are made from read without being kept; the next frame read meanwhile. |
| `Name` | A text many atoms share, kept once (`name.rs`). |
| `Stored` | A binary trajectory file, read a piece at a time. |
