//! Polyhedra: an atom's neighbours as the corners of a solid, as crystals are drawn: the octahedron of six
//! oxygens about a titanium, the tetrahedron about a silicon. The solid is the convex hull of the atoms
//! bonded to the one at its middle.
//!
//! In a crystal, a cell's faces cut some atoms off from their neighbours. A solid of the four that are left
//! of six would be a shape the crystal has not, so an atom gets one only where all its neighbours are there:
//! as many as it has in the crystal, counted across the cell's faces.

use crate::bonds;
use crate::mesh::TriMesh;
use crate::tables::field;
use crate::unit_cell::Lattice;
use crate::vector::{add, cross, dot, length, scale, sub};
use crate::{Filling, Trajectory};

/// The fewest neighbours that are the corners of a solid.
const FEWEST: usize = 4;
/// How far from a plane a point is on it, Å: the faces of a cube are four corners each.
const FLAT: f64 = 0.05;

/// One atom's neighbours as a solid.
#[doc(alias("coordination polyhedron"))]
#[derive(Clone, Debug, PartialEq)]
pub struct Polyhedron {
    /// The atom at its middle.
    pub centre: u32,
    /// Its corners: the atoms bonded to that one.
    pub corners: Vec<u32>,
    /// Its faces as triangles of those corners, by their places among them, counter-clockwise from
    /// outside.
    pub faces: Vec<[u32; 3]>,
}

/// The faces of the convex hull of `points`, as triangles counter-clockwise from outside; none where they
/// lie in a plane.
fn hull(points: &[[f64; 3]]) -> Vec<[u32; 3]> {
    let count = points.len();
    let middle = scale(
        points.iter().fold([0.0; 3], |sum, p| add(sum, *p)),
        1.0 / count as f64,
    );
    let mut planes: Vec<Vec<usize>> = Vec::new();
    let mut faces = Vec::new();
    for i in 0..count {
        for j in i + 1..count {
            for k in j + 1..count {
                let normal = cross(sub(points[j], points[i]), sub(points[k], points[i]));
                let size = length(normal);
                if size < 1e-9 {
                    continue;
                }
                let normal = scale(normal, 1.0 / size);
                let off = |p: [f64; 3]| dot(normal, sub(p, points[i]));
                let (mut over, mut under, mut on) = (false, false, Vec::new());
                for (at, point) in points.iter().enumerate() {
                    match off(*point) {
                        d if d > FLAT => over = true,
                        d if d < -FLAT => under = true,
                        _ => on.push(at),
                    }
                }
                // A face has every other point on one side; one of four corners is met by each three of
                // them, and is taken once.
                if on.len() == count {
                    // (they all lie in it: no solid)
                    return Vec::new();
                }
                if (over && under) || planes.contains(&on) {
                    continue;
                }
                let outward = match off(middle) > 0.0 {
                    true => scale(normal, -1.0),
                    false => normal,
                };
                // Its corners in their order round it, seen from outside.
                let centre = scale(
                    on.iter().fold([0.0; 3], |sum, &p| add(sum, points[p])),
                    1.0 / on.len() as f64,
                );
                let across = sub(points[on[0]], centre);
                let across = scale(across, 1.0 / length(across).max(1e-12));
                let up = cross(outward, across);
                let turn = |p: usize| {
                    let from = sub(points[p], centre);
                    dot(from, up).atan2(dot(from, across))
                };
                let mut round = on.clone();
                round.sort_by(|&a, &b| turn(a).total_cmp(&turn(b)));
                for pair in round[1..].windows(2) {
                    faces.push([round[0] as u32, pair[0] as u32, pair[1] as u32]);
                }
                planes.push(on);
            }
        }
    }
    faces
}

/// How many neighbours each of the atoms `asked` has in the crystal, across its cell's faces: of the atoms
/// that are `of_cell` and their images. As many as each has here, in what is no crystal.
fn in_crystal(
    trajectory: &Trajectory,
    positions: &[[f64; 3]],
    of_cell: &[bool],
    asked: &[u32],
    here: &[usize],
    frame: usize,
) -> Vec<usize> {
    let cell = trajectory.frames.at(frame).cell;
    let Some(cell) = cell.filter(|cell| cell.filling == Filling::Crystal) else {
        return here.to_vec();
    };
    if !trajectory.is_of_atoms_alone() {
        return here.to_vec();
    }
    let atoms: Vec<usize> = (0..positions.len()).filter(|&atom| of_cell[atom]).collect();
    let points: Vec<[f64; 3]> = atoms.iter().map(|&atom| positions[atom]).collect();
    let longest = 2.0
        * trajectory
            .elements
            .iter()
            .map(|e| e.covalent_radius())
            .fold(0.0, f64::max)
        + bonds::TOLERANCE;
    let lattice = Lattice::of(&cell);
    let (images, of) = lattice.with_images(&points, longest);
    let inside = |p: [f64; 3]| {
        let along = cell.fractions(p);
        let mut at = cell.corner;
        for (edge, part) in cell.edges.iter().zip(along) {
            at = add(at, scale(*edge, part - part.floor()));
        }
        at
    };
    let counted = asked.iter().map(|&centre| {
        let kind = trajectory.elements[centre as usize];
        let from = inside(positions[centre as usize]);
        let near = images.iter().zip(&of).filter(|(image, &which)| {
            let other = trajectory.elements[atoms[which as usize]];
            let apart = length(sub(**image, from));
            let reach = kind.covalent_radius() + other.covalent_radius() + bonds::TOLERANCE;
            apart > bonds::MIN_DISTANCE && apart < reach && !(kind.is_metal() && other.is_metal())
        });
        near.count()
    });
    counted.collect()
}

/// The polyhedra about the atoms `marked`, by the `bonds` of the system and where its atoms are in frame
/// `frame`: of each that has four neighbours or more which do not lie in a plane, and all of those it has
/// in the crystal. What a crystal's symmetry put beside the cell is the corner of one, and the middle of
/// none.
pub fn of(
    trajectory: &Trajectory,
    bonds: &[(u32, u32)],
    marked: &[bool],
    frame: usize,
) -> Vec<Polyhedron> {
    let now = trajectory.frames.at(frame);
    let positions = now.exact();
    let mut of_cell = vec![true; positions.len()];
    for beside in &trajectory.neighbours {
        of_cell[beside.atoms.start as usize..beside.atoms.end as usize].fill(false);
    }
    let mut corners: Vec<Vec<u32>> = vec![Vec::new(); positions.len()];
    for &(i, j) in bonds {
        for (centre, corner) in [(i, j), (j, i)] {
            if marked[centre as usize] && of_cell[centre as usize] {
                corners[centre as usize].push(corner);
            }
        }
    }
    let asked: Vec<u32> = (0..positions.len() as u32)
        .filter(|&atom| corners[atom as usize].len() >= FEWEST)
        .collect();
    let here: Vec<usize> = asked
        .iter()
        .map(|&atom| corners[atom as usize].len())
        .collect();
    let whole = in_crystal(trajectory, positions, &of_cell, &asked, &here, frame);
    let mut found = Vec::new();
    for ((&centre, &has), &should) in asked.iter().zip(&here).zip(&whole) {
        if has != should {
            continue;
        }
        let corners = std::mem::take(&mut corners[centre as usize]);
        let points: Vec<[f64; 3]> = corners
            .iter()
            .map(|&atom| positions[atom as usize])
            .collect();
        let faces = hull(&points);
        if !faces.is_empty() {
            found.push(Polyhedron {
                centre,
                corners,
                faces,
            });
        }
    }
    found
}

/// The faces of `polyhedra` as a mesh about `about`, each face flat: a vertex's owner is its solid's
/// place among them.
pub fn mesh(polyhedra: &[Polyhedron], positions: &[[f64; 3]], about: [f64; 3]) -> TriMesh {
    let mut mesh = TriMesh::default();
    for (owner, solid) in polyhedra.iter().enumerate() {
        for face in &solid.faces {
            let at =
                face.map(|corner| sub(positions[solid.corners[corner as usize] as usize], about));
            let normal = cross(sub(at[1], at[0]), sub(at[2], at[0]));
            let normal = scale(normal, 1.0 / length(normal).max(1e-12));
            let first = mesh.positions.len() as u32;
            for point in at {
                mesh.positions.push(point.map(|v| v as f32));
                mesh.normals.push(normal.map(|v| v as f32));
                mesh.owner.push(owner as u32);
            }
            mesh.triangles.push([first, first + 1, first + 2]);
        }
    }
    mesh
}

impl Polyhedron {
    /// How much room it has, Å³.
    pub fn volume(&self, positions: &[[f64; 3]]) -> f64 {
        let at = |corner: u32| positions[self.corners[corner as usize] as usize];
        let from = at(0);
        let parts = self.faces.iter().map(|face| {
            let [a, b, c] = face.map(|corner| sub(at(corner), from));
            dot(a, cross(b, c)) / 6.0
        });
        parts.sum::<f64>().abs()
    }

    /// How far its corners are from its middle on average, Å.
    pub fn reach(&self, positions: &[[f64; 3]]) -> f64 {
        let centre = positions[self.centre as usize];
        let far = self
            .corners
            .iter()
            .map(|&corner| length(sub(positions[corner as usize], centre)));
        far.sum::<f64>() / self.corners.len() as f64
    }
}

/// What a solid of so many corners is called, where that says which: four are a tetrahedron, six an
/// octahedron.
fn called(corners: usize) -> String {
    match corners {
        4 => "tetrahedra".into(),
        6 => "octahedra".into(),
        8 => "of 8 corners".into(),
        12 => "of 12 corners".into(),
        count => format!("of {count} corners"),
    }
}

/// What is said of `polyhedra` in a line: how many, and of how many corners.
pub fn said(polyhedra: &[Polyhedron]) -> String {
    if polyhedra.is_empty() {
        return "no polyhedra: none of them has four neighbours or more, all that it has in the crystal".into();
    }
    let mut counts: Vec<(usize, usize)> = Vec::new();
    for solid in polyhedra {
        match counts
            .iter_mut()
            .find(|(corners, _)| *corners == solid.corners.len())
        {
            Some((_, count)) => *count += 1,
            None => counts.push((solid.corners.len(), 1)),
        }
    }
    counts.sort_unstable();
    let each: Vec<String> = counts
        .iter()
        .map(|&(corners, count)| format!("{count} {}", called(corners)))
        .collect();
    let word = match polyhedra.len() {
        1 => "polyhedron",
        _ => "polyhedra",
    };
    format!("{} {word}: {}", polyhedra.len(), each.join(", "))
}

/// A table of `polyhedra`: the atom at the middle of each, how many corners it has and of which elements,
/// how far they are from the middle on average, and how much room it has.
pub fn table(trajectory: &Trajectory, polyhedra: &[Polyhedron], frame: usize) -> String {
    let now = trajectory.frames.at(frame);
    let positions = now.exact();
    let mut table = String::from("atom,element,number,corners,of,mean distance (Å),volume (Å³)\n");
    for solid in polyhedra {
        let centre = solid.centre as usize;
        let name = trajectory
            .labels
            .get(centre)
            .map_or("", |label| label.name.as_str());
        let mut kinds: Vec<(&str, usize)> = Vec::new();
        for &corner in &solid.corners {
            let symbol = trajectory.elements[corner as usize].symbol();
            match kinds.iter_mut().find(|(kind, _)| *kind == symbol) {
                Some((_, count)) => *count += 1,
                None => kinds.push((symbol, 1)),
            }
        }
        let of: Vec<String> = kinds
            .iter()
            .map(|(kind, count)| format!("{count} {kind}"))
            .collect();
        table += &format!(
            "{},{},{},{},{},{:.3},{:.3}\n",
            field(name),
            trajectory.elements[centre].symbol(),
            trajectory.number_of(centre),
            solid.corners.len(),
            of.join(" "),
            solid.reach(positions),
            solid.volume(positions),
        );
    }
    table
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats::crystals;

    fn rutile() -> Trajectory {
        crystals::parse(include_str!("../tests/data/crystals/rutile.cif")).expect("it reads")
    }

    #[test]
    fn a_hull_has_its_faces_once_and_turned_outward() {
        // An octahedron: eight faces of three corners.
        let octahedron = [
            [1.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.0, 0.0, -1.0],
        ];
        let faces = hull(&octahedron);
        assert_eq!(faces.len(), 8);
        for face in &faces {
            let [a, b, c] = face.map(|corner| octahedron[corner as usize]);
            let outward = cross(sub(b, a), sub(c, a));
            assert!(dot(outward, a) > 0.0, "{face:?} is seen from inside");
        }
        // A cube: six faces of four corners, two triangles each; and four points in a plane, none.
        let cube: Vec<[f64; 3]> = (0..8)
            .map(|k| [k & 1, k >> 1 & 1, k >> 2].map(f64::from))
            .collect();
        assert_eq!(hull(&cube).len(), 12);
        assert!(hull(&cube[..4]).is_empty());
        let solid = Polyhedron {
            centre: 0,
            corners: (0..8).collect(),
            faces: hull(&cube),
        };
        assert!((solid.volume(&cube) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn a_titanium_has_its_octahedron_where_all_six_oxygens_are() {
        // In the cell alone, each titanium has some of its six oxygens: no solid of those.
        let t = rutile();
        let all = vec![true; t.elements.len()];
        assert!(of(&t, &bonds::of(&t), &all, 0).is_empty());
        assert!(said(&[]).starts_with("no polyhedra"));
        // The cell three times each way: the titaniums within have all six.
        let larger = t
            .cells_beside([3, 3, 3], &all, 0, 10_000)
            .expect("it has a cell");
        let all = vec![true; larger.elements.len()];
        let bonded = bonds::of(&larger);
        let found = of(&larger, &bonded, &all, 0);
        assert!(!found.is_empty() && found.iter().all(|solid| solid.corners.len() == 6));
        let is_titanium =
            |solid: &Polyhedron| larger.elements[solid.centre as usize].symbol() == "Ti";
        assert!(found.iter().all(is_titanium));
        assert!(found.iter().all(|solid| solid.faces.len() == 8));
        assert_eq!(
            said(&found),
            format!("{} polyhedra: {} octahedra", found.len(), found.len())
        );
        let positions = larger.frames.at(0).positions.clone();
        let reach = found[0].reach(&positions);
        assert!((reach - 1.96).abs() < 0.02, "{reach}");
        let table = table(&larger, &found, 0);
        assert!(table
            .lines()
            .nth(1)
            .is_some_and(|row| row.contains(",Ti,") && row.contains(",6,6 O,")));
        // Of the oxygens alone, none: three titaniums lie in a plane.
        let oxygens: Vec<bool> = larger.elements.iter().map(|e| e.symbol() == "O").collect();
        assert!(of(&larger, &bonded, &oxygens, 0).is_empty());
        let drawn = mesh(&found, &positions, [0.0; 3]);
        assert_eq!(drawn.triangles.len(), 8 * found.len());
        assert_eq!(drawn.owner.last(), Some(&(found.len() as u32 - 1)));
    }
}
