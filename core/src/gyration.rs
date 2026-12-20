//! How compact something is: its radius of gyration, the root of the mean square of how far its atoms are
//! from their middle, each atom counted by its mass. Of a protein that unfolds it grows; of one that only
//! tumbles and drifts it stays.
//!
//! The masses are the elements' standard atomic weights, and a coarse-grained bead's that of its size; a force
//! field's own differ from those in the fourth digit, and the radius by less. What crosses the box has to be
//! whole first ([`crate::whole`]), as it is drawn.

use crate::bead::Size;
use crate::parallel::{in_parallel_on, threads};
use crate::vector::{add, dot, scale, sub};
use crate::Trajectory;

/// The atoms of `trajectory` that are `marked` and have a mass, each with it, u.
pub fn weighed(trajectory: &Trajectory, marked: &[bool]) -> Vec<(u32, f64)> {
    let mass = |i: usize| match trajectory.bead(i) {
        Some(bead) => match bead.size {
            Size::Regular => 72.0,
            Size::Small => 54.0,
            Size::Tiny => 36.0,
        },
        None => trajectory.elements[i].weight(),
    };
    let atoms = (0..marked.len()).filter(|&i| marked[i]);
    let weighed = atoms.map(|i| (i as u32, mass(i)));
    weighed.filter(|(_, mass)| *mass > 0.0).collect()
}

/// The radius of gyration of `weighed` atoms where they are `at`, Å; not a number where one of them is
/// nowhere, or there are none.
#[doc(alias("Rg", "gyrate"))]
pub fn radius(at: &[[f64; 3]], weighed: &[(u32, f64)]) -> f64 {
    let mut all = 0.0;
    let mut sum = [0.0; 3];
    for &(atom, mass) in weighed {
        sum = add(sum, scale(at[atom as usize], mass));
        all += mass;
    }
    let middle = scale(sum, 1.0 / all);
    let squares = weighed.iter().map(|&(atom, mass)| {
        let from = sub(at[atom as usize], middle);
        mass * dot(from, from)
    });
    (squares.sum::<f64>() / all).sqrt()
}

/// That in each of `frames` of `trajectory`, in their order, and when each frame is where its file says; on a
/// `share` of the machine's threads. Not a number of a frame that cannot be read.
pub fn followed_in(
    trajectory: &Trajectory,
    weighed: &[(u32, f64)],
    frames: &[usize],
    share: f64,
) -> Vec<(f64, Option<f64>)> {
    let measured = |i: usize| match trajectory.frames.once(frames[i]) {
        Ok(frame) => (radius(frame.exact(), weighed), frame.time),
        Err(_) => (f64::NAN, None),
    };
    let threads = (threads() as f64 * share).round() as usize;
    in_parallel_on(threads, frames.len(), measured)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::gro;

    /// Two carbons `apart` Å from one another, a hydrogen on the first, and a site of a water model with no
    /// mass, in two frames: in the second the carbons are twice as far apart.
    fn run(apart: f64) -> Trajectory {
        let frame = |apart: f64| {
            let atoms = [
                ("    1LIG     C1    1", [0.0, 0.0, 0.0]),
                ("    1LIG     C2    2", [apart, 0.0, 0.0]),
                ("    1LIG     H1    3", [0.0, 1.0, 0.0]),
                ("    2SOL     MW    4", [50.0, 0.0, 0.0]),
            ];
            let lines = atoms.map(|(name, place)| {
                let [x, y, z] = place.map(|v| v / 10.0);
                format!("{name}{x:8.3}{y:8.3}{z:8.3}\n")
            });
            format!("made\n    4\n{}   9.0   9.0   9.0\n", lines.concat())
        };
        gro::parse(&[frame(apart), frame(2.0 * apart)].concat()).expect("it reads")
    }

    #[test]
    fn each_atom_counts_by_its_mass_and_what_has_none_not_at_all() {
        let run = run(4.0);
        let carbons = weighed(&run, &[true, true, false, true]);
        assert_eq!(carbons.len(), 2, "the site has no mass");
        assert!((carbons[0].1 - 12.011).abs() < 1e-3);
        let at = run.frames.at(0);
        // Two of one mass are each half their distance from their middle.
        assert!((radius(at.exact(), &carbons) - 2.0).abs() < 1e-9);
        // With the hydrogen: 12.011 at 0 and at 4 along x, 1.008 at 1 along y.
        let all = weighed(&run, &[true; 4]);
        let (c, h): (f64, f64) = (12.011, 1.008);
        let sum = 2.0 * c + h;
        let (x, y) = (4.0 * c / sum, h / sum);
        let squares =
            c * (x * x + y * y) + c * ((4.0 - x).powi(2) + y * y) + h * (x * x + (1.0 - y).powi(2));
        assert!((radius(at.exact(), &all) - (squares / sum).sqrt()).abs() < 1e-9);
        assert!(radius(at.exact(), &[]).is_nan());
    }

    #[test]
    fn it_is_followed_through_the_frames_in_the_order_asked() {
        let run = run(4.0);
        let carbons = weighed(&run, &[true, true, false, false]);
        let found = followed_in(&run, &carbons, &[1, 0], 1.0);
        let radii: Vec<f64> = found.iter().map(|found| found.0).collect();
        assert!((radii[0] - 4.0).abs() < 1e-9 && (radii[1] - 2.0).abs() < 1e-9);
    }
}
