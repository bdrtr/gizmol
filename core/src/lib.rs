//! gizmol's model of a molecular system, with no engine in it, so all of it is tested without a
//! window. The viewer (the `gizmol` crate) draws what this crate describes.
//!
//! - [`model`]: a [`Trajectory`] of [`Frame`]s, and who its atoms are — what a file holds once
//!   read.
//! - [`element`]: the elements and their radii and colours, with sources.
//! - [`formats`]: the readers and writers, chosen by extension; [`read`] opens a file.
//! - [`frames`]: a trajectory's frames, held or read as they are asked for.
//! - [`unit_cell`]: the box a simulation or a crystal repeats.
//! - [`whole`]: a simulation's molecules put together again that its box broke in two.
//! - [`assembly`]: the biological assemblies a file states, and their making.
//! - [`together`]: several structures as one system, and none of them joined to another.
//! - [`superpose`]: one structure laid over another, and how near they come.
//! - [`density`]: where atoms are found through a run, as a map.
//! - [`displaced`]: how far each residue then lies from its like.
//! - [`morph`]: the way from one structure to another, as frames.
//! - [`motion`]: a run's frames laid over one of them, and how far and how much it moves.
//! - [`clusters`]: a run's frames in clusters that are alike, and what stands for each.
//! - [`tables`]: what is measured in each frame, and the atoms, as CSV.
//! - [`plot`]: the numbers along a plot's axes, and the pixels its line passes.
//! - [`bonds`]: bonds from distances, and the file's own.
//! - [`dictionary`]: the standard residues' double bonds, for a file that states none.
//! - [`polymer`]: proteins as chains of amino acids, and where each chain runs unbroken.
//! - [`secondary`]: helices and strands, as the file states them or as hydrogen bonds show them.
//! - [`select`]: which atoms, said in words: `chain A and 40-60`, `residues within 5 of ligand`.
//! - [`sequence`]: each chain's amino acids and nucleotides as one-letter codes.
//! - [`scene`]: what is drawn, as a list of selections, each in a style and a colouring.
//! - [`style`]: how atoms and bonds become balls and sticks to draw.
//! - [`cartoon`]: proteins drawn as ribbons, helices and arrows through their alpha carbons.
//! - [`surface`]: the molecular surface, what water rolled over the atoms can touch.
//! - [`mesh`]: the triangles a cartoon or a surface is drawn as.
//! - [`colour`]: colourings — by element and structure, by chain, or a rainbow along each chain.
//! - [`conformations`]: residues in several places, and what is there at the same time.
//! - [`crystal`]: a crystal's symmetry, and the molecules it puts beside others.
//! - [`ensemble`]: several frames of a run drawn at once.
//! - [`contour`]: how a map is shown: at which level, as lines or a surface.
//! - [`map`]: densities, orbitals and potentials on a grid, and their surfaces at a level.
//! - [`map_fit`]: how well a model fits its map, residue by residue: the Q-score.
//! - [`pick`]: which ball the pointer is on, and the atoms a click picks.
//! - [`measure`]: who a picked atom is, and the distance, angle or dihedral angle between them.
//! - [`notes`]: the names written beside residues and atoms, and the measurements that stay.
//! - [`contacts`]: hydrogen bonds, salt bridges, hydrophobic contacts, π stacks, cation–π contacts, halogen
//!   bonds and water bridges, by published criteria.
//! - [`contact_map`]: which residues touch which, and what of that differs in two structures.
//! - [`key`]: what the colours of a drawing mean, for the key beside a figure.
//! - [`ramachandran`]: whether a protein's backbone is bent as backbones are.
//! - [`aligned_error`]: how far a prediction trusts where its parts lie to one another.
//! - [`sugars`]: which residues are which sugars, and the symbols papers draw them by.
//! - [`paper`]: a picture's size in print: millimetres, and dots an inch.
//! - [`site`]: the residues within reach of picked ones — a ligand's binding pocket.
//! - [`sky`]: how much of the light from all around reaches each place of a drawing.
//! - [`solid`]: what is drawn as a 3D model for other programs, GLB or STL.
//! - [`samples`]: small molecules built from textbook geometry.
//!
//! Coordinates are Cartesian, in ångström, as `f64`: a trajectory's numbers are kept as the
//! solver wrote them, and only the drawing rounds them to `f32`.

#![forbid(unsafe_code)]

pub mod aligned_error;
pub mod area;
pub mod assembly;
pub mod base_pairs;
pub mod bead;
pub mod bonds;
pub mod borders;
pub mod cartoon;
mod cells;
mod chemistry;
pub mod clusters;
pub mod colour;
pub mod conformations;
pub mod contact_map;
pub mod contacts;
pub mod contour;
pub mod crystal;
pub mod delaunay;
pub mod density;
pub mod dictionary;
pub mod displaced;
pub mod domains;
pub mod element;
pub mod ensemble;
pub mod features;
pub mod files;
pub mod formats;
pub mod frames;
pub mod gyration;
pub mod interface;
pub mod key;
pub mod map;
pub mod map_fit;
pub mod measure;
pub mod mesh;
pub mod model;
pub mod modes;
pub mod morph;
pub mod motion;
pub mod name;
mod net;
pub mod notes;
pub mod paper;
mod parallel;
pub mod pick;
pub mod plot;
pub mod pockets;
pub mod polyhedra;
pub mod polymer;
pub mod proteins;
pub mod ramachandran;
pub mod rotamers;
pub mod samples;
pub mod scene;
pub mod secondary;
pub mod select;
pub mod sequence;
#[cfg(test)]
mod sight;
pub mod site;
pub mod sky;
pub mod smooth;
pub mod solid;
pub mod style;
pub mod sugars;
pub mod superpose;
pub mod surface;
pub mod tables;
pub mod together;
pub mod unit_cell;
pub mod validation;
pub mod values;
mod vector;
pub mod vibrations;
pub mod whole;
pub mod writing;

pub use bead::{Bead, Particle};
pub use element::Element;
pub use formats::{read, ParseError, ReadError};
pub use model::{AtomLabel, Frame, Reference, Stretch, Trajectory, FARTHEST};
pub use name::Name;
pub use unit_cell::{Filling, UnitCell};
