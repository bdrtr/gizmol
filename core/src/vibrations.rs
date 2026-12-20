//! How a molecule vibrates, as a program worked it out: each normal mode a wavenumber and, for every atom,
//! which way it goes. A file of quantum chemistry's has them ([`crate::formats::molden`], and XYZ as ASE and
//! Jmol write modes); here one is arrows on the atoms, or frames that swing along it.

use crate::frames::Frames;
use crate::vector::{add, length, scale};
use crate::{Frame, Trajectory};

/// One normal mode.
#[doc(alias("normal mode"))]
#[derive(Clone, Debug, PartialEq)]
pub struct Vibration {
    /// Its wavenumber, cm⁻¹; under zero for one that is imaginary, the way down from a saddle.
    pub wavenumber: f64,
    /// How strongly it absorbs infrared light, in the file's units, where the file says.
    pub intensity: Option<f64>,
    /// Which way each atom goes, in the order of the atoms, of any length: a mode's size is not in it.
    pub ways: Vec<[f64; 3]>,
}

impl Vibration {
    /// How far the atom that goes furthest goes, in the file's lengths.
    pub fn longest(&self) -> f64 {
        self.ways.iter().map(|way| length(*way)).fold(0.0, f64::max)
    }

    /// Whether no atom moves in it: a translation or a rotation that a program writes as nothing.
    pub fn is_still(&self) -> bool {
        self.longest() < 1e-9
    }

    /// Which way each atom goes, the one that goes furthest `far` Å.
    pub fn arrows(&self, far: f64) -> Vec<[f64; 3]> {
        let by = far / self.longest().max(1e-12);
        self.ways.iter().map(|way| scale(*way, by)).collect()
    }

    /// Its wavenumber in words: `1595.2 cm⁻¹`, `432.0i cm⁻¹` for an imaginary one.
    pub fn said(&self) -> String {
        match self.wavenumber < 0.0 {
            true => format!("{:.1}i cm⁻¹", -self.wavenumber),
            false => format!("{:.1} cm⁻¹", self.wavenumber),
        }
    }
}

impl Trajectory {
    /// A run that swings along its vibration `k`, from 0: `steps` frames of one turn, from where the atoms
    /// are, out to `far` Å for the atom that goes furthest, back, as far the other way and back. Or why
    /// there is none.
    pub fn swung(
        &self,
        k: usize,
        steps: usize,
        far: f64,
        frame: usize,
    ) -> Result<Trajectory, String> {
        let vibration = self
            .vibrations
            .get(k)
            .ok_or_else(|| match self.vibrations.len() {
                0 => "its file has no vibrations".to_string(),
                count => format!("it has {count} vibrations: 1 to {count}"),
            })?;
        if vibration.ways.len() != self.elements.len() || vibration.is_still() {
            return Err("no atom moves in that one".into());
        }
        let now = self.frames.at(frame);
        let ways = vibration.arrows(far);
        let steps = steps.max(4);
        let frames = (0..steps).map(|step| {
            let turn = std::f64::consts::TAU * step as f64 / steps as f64;
            let moved = now.exact().iter().zip(&ways);
            Frame {
                comment: format!("vibration {} at {}", k + 1, vibration.said()),
                positions: moved
                    .map(|(at, way)| add(*at, scale(*way, turn.sin())))
                    .collect(),
                cell: now.cell,
                ..Frame::default()
            }
        });
        Ok(Trajectory {
            frames: Frames::held(frames.collect()),
            vibrations: Vec::new(),
            ..self.clone()
        })
    }
}

/// What is said of `vibrations` in a line: how many, and from which wavenumber to which; those in which no
/// atom moves are not counted.
pub fn said(vibrations: &[Vibration]) -> String {
    let moving: Vec<&Vibration> = vibrations.iter().filter(|v| !v.is_still()).collect();
    let (Some(first), Some(last)) = (moving.first(), moving.last()) else {
        return "its file has no vibrations".into();
    };
    let imaginary = moving.iter().filter(|v| v.wavenumber < 0.0).count();
    let word = match moving.len() {
        1 => "vibration",
        _ => "vibrations",
    };
    let mut line = format!(
        "{} {word}, {} to {}",
        moving.len(),
        first.said(),
        last.said()
    );
    if imaginary > 0 {
        line += &format!(", {imaginary} imaginary");
    }
    line
}

/// A table of `vibrations`: the number of each, from 1, its wavenumber, how strongly it absorbs where that
/// is known, and which atom goes furthest in it.
pub fn table(trajectory: &Trajectory) -> String {
    let mut table = String::from("vibration,wavenumber (cm⁻¹),intensity,moves most\n");
    for (k, vibration) in trajectory.vibrations.iter().enumerate() {
        // (of two that go as far, the first)
        let further = |best: Option<usize>, atom: usize| match best {
            Some(best) if length(vibration.ways[best]) >= length(vibration.ways[atom]) => {
                Some(best)
            }
            _ => Some(atom),
        };
        let most = (0..vibration.ways.len()).fold(None, further);
        let most = most.filter(|_| !vibration.is_still()).map(|atom| {
            format!(
                "{}{}",
                trajectory.elements[atom].symbol(),
                trajectory.number_of(atom)
            )
        });
        let intensity = vibration
            .intensity
            .map_or(String::new(), |value| value.to_string());
        table += &format!(
            "{},{},{intensity},{}\n",
            k + 1,
            vibration.wavenumber,
            most.unwrap_or_default()
        );
    }
    table
}
