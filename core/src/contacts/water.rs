//! Hydrogen bonds that go by way of a water: from what the contacts are of to it, and on to the rest.

use std::collections::HashMap;

use super::{pair, Chemistry, Contact, Kind, Which, REACH};
use crate::cells::Cells;
use crate::vector::{dot, normalised, sub};

/// The angle at the water between the two, degrees: its own two hydrogens and two lone pairs are
/// 105 to 115 apart.
const ANGLE: std::ops::RangeInclusive<f64> = 71.0..=140.0;

/// The hydrogen bonds to the rest of those waters that `found` has bonded to `of`.
pub(super) fn bridges(
    chemistry: &Chemistry,
    positions: &[[f64; 3]],
    (of, hidden): (&[bool], &[bool]),
    found: &[Contact],
) -> Vec<Contact> {
    let is_water = |atom: u32| chemistry.water[atom as usize];
    // Each water, and which atoms of `of` it holds.
    let mut waters: Vec<u32> = Vec::new();
    let mut holds: HashMap<u32, Vec<u32>> = HashMap::new();
    for bond in found.iter().filter(|c| c.kind == Kind::Hydrogen) {
        let [a, b] = bond.atoms;
        let (own, other) = if of[a as usize] { (a, b) } else { (b, a) };
        if is_water(other) && !is_water(own) {
            let held = holds.entry(other).or_insert_with(|| {
                waters.push(other);
                Vec::new()
            });
            held.push(own);
        }
    }
    if waters.is_empty() {
        return Vec::new();
    }
    let cells = Cells::new(waters.iter().map(|&w| positions[w as usize]), REACH);
    let takes_part = |&i: &u32| {
        let atom = i as usize;
        let is_polar = chemistry.gives[atom].is_some() || chemistry.takes[atom];
        is_polar && !of[atom] && !hidden[atom] && !is_water(i)
    };
    let is_aside = |water: u32, held: u32, other: u32| {
        let way = |to: u32| normalised(sub(positions[to as usize], positions[water as usize]));
        let cosine = dot(way(held), way(other)).clamp(-1.0, 1.0);
        ANGLE.contains(&cosine.acos().to_degrees())
    };
    let mut bridges = Vec::new();
    let mut bonds = Vec::new();
    for other in (0..positions.len() as u32).filter(takes_part) {
        for near in cells.near(positions[other as usize]) {
            let water = waters[near as usize];
            bonds.clear();
            pair(
                chemistry,
                positions,
                [water, other],
                Which::Polar,
                &mut bonds,
            );
            let bonded = bonds.iter().filter(|c| c.kind == Kind::Hydrogen);
            let mut held = holds[&water].iter();
            if held.any(|&own| is_aside(water, own, other)) {
                bridges.extend(bonded.map(|bond| Contact {
                    kind: Kind::Water,
                    ..*bond
                }));
            }
        }
    }
    bridges
}
