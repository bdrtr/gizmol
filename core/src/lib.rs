//! gizmol's model of a molecular system, with no engine in it, so all of it is tested without a
//! window. The viewer (the `gizmol` crate) draws what this crate describes.
//!
//! - [`model`]: a [`Trajectory`] of [`Frame`]s — what a file holds once read.
//! - [`element`]: the elements and their radii and colours, with sources.
//! - [`formats`]: the readers and writers, chosen by extension; [`read`] opens a file.
//! - [`bonds`]: bonds from distances, and the file's own.
//! - [`style`]: how atoms and bonds become balls and sticks to draw.
//! - [`samples`]: small molecules built from textbook geometry.
//!
//! Coordinates are Cartesian, in ångström, as `f64`: a trajectory's numbers are kept as the
//! solver wrote them, and only the drawing rounds them to `f32`.

pub mod bonds;
pub mod element;
pub mod formats;
pub mod model;
pub mod samples;
pub mod style;

pub use element::Element;
pub use formats::{read, ParseError, ReadError};
pub use model::{Frame, Trajectory};
