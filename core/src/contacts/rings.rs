//! What a flat ring is held by on its two faces and its edge: another ring, or a positive charge.

use super::{Chemistry, Contact, Group, Kind};
use crate::cells::Cells;
use crate::vector::{across, dot, length, sub};

/// The furthest the middles of two stacked rings are apart, Å, and that of a charge from a ring's.
const STACKED: f64 = 5.5;
const CATION: f64 = 6.0;
/// How far off a ring's axis the other's middle may be, or the charge, Å.
const OFF_AXIS: f64 = 2.0;
/// How far two rings may be from lying flat on one another, or from standing on one another, degrees.
const TILTED: f64 = 30.0;

/// A ring or a charge where it is.
struct Placed {
    group: Group,
    at: [f64; 3],
    normal: [f64; 3],
    /// Whether it is of what the contacts are of.
    is_of: bool,
}

/// The stacked rings, and the charges over a ring, between `of` and the rest.
pub(super) fn found(
    chemistry: &Chemistry,
    positions: &[[f64; 3]],
    of: &[bool],
    hidden: &[bool],
) -> Vec<Contact> {
    let placed = |group: &Group| {
        let any = |marked: &[bool]| group.atoms().iter().any(|&atom| marked[atom as usize]);
        let at = group.middle(positions);
        let is_there = !any(hidden) && at.iter().all(|v| v.is_finite());
        is_there.then(|| Placed {
            group: *group,
            at,
            normal: group.normal(positions),
            is_of: any(of),
        })
    };
    let place = |groups: &[Group]| groups.iter().filter_map(placed).collect::<Vec<Placed>>();
    let rings = place(&chemistry.rings);
    if rings.is_empty() {
        return Vec::new();
    }
    let charges = place(&chemistry.positive);
    let is_all = !of.contains(&false);
    let may_meet = |a: &Placed, b: &Placed| {
        let [i, j] = [a, b].map(|of| of.group.atoms()[0]);
        (is_all || a.is_of != b.is_of)
            && chemistry.unit[i as usize] != chemistry.unit[j as usize]
            && chemistry.can_meet(i, j)
    };
    let contact = |kind: Kind, a: &Placed, b: &Placed| Contact {
        kind,
        atoms: [a, b].map(|of| of.group.atoms()[0]),
        hydrogen: None,
        groups: [Some(a.group), Some(b.group)],
        length: length(sub(b.at, a.at)),
    };
    let cells = Cells::new(rings.iter().map(|ring| ring.at), CATION);
    let stacked = crate::parallel::in_parallel(rings.len(), |k| {
        let ring = &rings[k];
        let before = cells.near(ring.at).filter(|&j| (j as usize) < k);
        let others = before.map(|j| &rings[j as usize]);
        let others = others.filter(|other| may_meet(other, ring) && are_stacked(other, ring));
        let each = others.map(|other| contact(Kind::Stacking, other, ring));
        each.collect::<Vec<Contact>>()
    });
    let mut all: Vec<Contact> = stacked.into_iter().flatten().collect();
    // A charge that is in a ring, histidine's, is no other contact where that ring is stacked.
    let in_stacked = |charge: &Placed, ring: &Placed| {
        all.iter().any(|stack| {
            let [Some(a), Some(b)] = stack.groups else {
                return false;
            };
            let has_charge = |one: Group| one.atoms().contains(&charge.group.atoms()[0]);
            (a == ring.group && has_charge(b)) || (b == ring.group && has_charge(a))
        })
    };
    let charged = charges.iter().flat_map(|charge| {
        let near = cells.near(charge.at).map(|j| &rings[j as usize]);
        let near = near.filter(|ring| may_meet(charge, ring) && is_over(charge.at, ring));
        let near = near.filter(|ring| !in_stacked(charge, ring));
        near.map(|ring| contact(Kind::Cation, charge, ring))
            .collect::<Vec<Contact>>()
    });
    let charged: Vec<Contact> = charged.collect();
    all.extend(charged);
    all
}

/// How far `at` is from the axis of `ring`.
fn off_axis(at: [f64; 3], ring: &Placed) -> f64 {
    length(across(sub(at, ring.at), ring.normal))
}

fn are_stacked(a: &Placed, b: &Placed) -> bool {
    let tilt = dot(a.normal, b.normal).abs().min(1.0).acos().to_degrees();
    let is_flat_or_upright = !(TILTED..=90.0 - TILTED).contains(&tilt);
    length(sub(b.at, a.at)) < STACKED
        && is_flat_or_upright
        && off_axis(a.at, b).min(off_axis(b.at, a)) < OFF_AXIS
}

fn is_over(charge: [f64; 3], ring: &Placed) -> bool {
    length(sub(charge, ring.at)) < CATION && off_axis(charge, ring) < OFF_AXIS
}
