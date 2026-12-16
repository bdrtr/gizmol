//! What is drawn as a 3D model for other programs, to be put in a slide or printed: balls and sticks,
//! ribbons, surfaces and maps as triangles, written as GLB (glTF 2.0 in one file), which has their
//! colours, or as STL, which has their shapes alone.
//!
//! A unit of either is an Å, and everything is where it is drawn.

use std::collections::HashMap;
use std::path::Path;

use serde_json::{json, Value};

use crate::colour::linear;
use crate::mesh::TriMesh;
use crate::polymer::Polymer;
use crate::scene::Plan;
use crate::style::{Ball, Shapes, Stick};
use crate::vector::{add, cross, dot, length, normalised, scale, sub};

/// What a 3D model is written as.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    /// glTF 2.0 in one file: shapes, colours, what is seen through, and names.
    Glb,
    /// Triangles alone, as printers' programs read them.
    Stl,
}

impl Format {
    /// What `path` says by its name.
    pub fn of(path: &Path) -> Option<Format> {
        let extension = path.extension()?.to_str()?;
        let mut all = [Format::Glb, Format::Stl].into_iter();
        all.find(|format| format.extension().eq_ignore_ascii_case(extension))
    }

    /// How its files' names end.
    pub fn extension(self) -> &'static str {
        match self {
            Format::Glb => "glb",
            Format::Stl => "stl",
        }
    }
}

/// Something drawn in one way: what another program has as an object of its own.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Piece {
    /// What it is of, and as what: `chain A, ribbons`.
    pub name: String,
    /// Its triangles.
    pub mesh: TriMesh,
    /// Each vertex's colour, sRGB.
    pub colours: Vec<[f32; 3]>,
    /// How much of what is behind it it hides, up to 1.
    pub opacity: f32,
}

/// Lines drawn, of a map.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Lines {
    /// What they are of.
    pub name: String,
    /// The two ends of each.
    pub lines: Vec<[[f32; 3]; 2]>,
    /// Their colour, sRGB.
    pub colour: [f32; 3],
}

/// All that is drawn, its positions in Å from `centre`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Model {
    /// What has triangles.
    pub pieces: Vec<Piece>,
    /// What is lines.
    pub lines: Vec<Lines>,
    /// What the positions are from.
    pub centre: [f64; 3],
}

/// How round balls and sticks are made, the roundest first: how many times an icosahedron's triangles
/// are each made four, and how many sides a stick has.
const ROUNDNESS: [(u32, usize); 4] = [(3, 24), (2, 16), (1, 12), (0, 8)];

/// The roundest are taken whose triangles are no more than this.
const BUDGET: usize = 5_000_000;

/// The most triangles a model has: more than another program opens.
const MOST: usize = 12_000_000;

/// How many triangles a ball and half a bond are, so round: the half at most, with both its ends closed.
fn triangles_of((times, sides): (u32, usize)) -> (usize, usize) {
    (20 * 4usize.pow(times), 4 * sides - 4)
}

/// The balls and sticks of `shapes`, each part of `plan` that draws some a piece, every atom in its
/// colour of `colours` (sRGB); or why they are none.
pub fn balls_and_sticks(
    plan: &Plan,
    polymer: &Polymer,
    shapes: &Shapes,
    colours: &[[f32; 3]],
) -> Result<Vec<Piece>, String> {
    let count = |round| {
        let (ball, stick) = triangles_of(round);
        ball * shapes.balls.len() + stick * shapes.sticks.len()
    };
    let round = ROUNDNESS.into_iter().find(|&round| count(round) <= BUDGET);
    let round = round.unwrap_or(ROUNDNESS[ROUNDNESS.len() - 1]);
    if count(round) > MOST {
        let balls = shapes.balls.len();
        return Err(format!(
            "{balls} atoms as balls are more than a 3D model can have: draw them as cartoon or surface"
        ));
    }
    let unit = Unit::ball(round.0);
    let mut meshes = vec![TriMesh::default(); plan.found.len()];
    // (a link between symbols is of the carbon that one stands at)
    let at_symbol: HashMap<u32, usize> = (polymer.sugars.iter().zip(&plan.symbols))
        .filter_map(|(sugar, part)| Some((sugar.trace(), (*part)?)))
        .collect();
    let part_of = |atom: u32| plan.balls[atom as usize].or(at_symbol.get(&atom).copied());
    for (ball, part) in shapes
        .balls
        .iter()
        .filter_map(|b| Some((b, part_of(b.atom)?)))
    {
        unit.put(ball, &mut meshes[part]);
    }
    // The two halves of a bond come one after the other, and meet; two bonds may too, at an atom that is
    // both's. Both halves are put with the first.
    let meet = |near: &Stick, far: &Stick| {
        near.to == far.from && near.radius == far.radius && near.atom != far.atom
    };
    for halves in shapes.sticks.chunk_by(meet) {
        if let Some(part) = part_of(halves[0].atom) {
            put_stick(halves, round.1, &mut meshes[part]);
        }
    }
    let meshes = meshes.into_iter().enumerate();
    let pieces = meshes
        .filter(|(_, mesh)| !mesh.is_empty())
        .map(|(part, mesh)| Piece {
            name: format!("{}, atoms", plan.said(part)),
            colours: by_owner(&mesh, colours),
            mesh,
            opacity: 1.0,
        });
    Ok(pieces.collect())
}

/// The cartoon's `ribbons` and symbols ([`Plan::cartoon`]), each part of `plan` that draws some a piece of either,
/// every residue in its colour of `colours` (sRGB).
pub fn ribbons(plan: &Plan, ribbons: &TriMesh, colours: &[[f32; 3]]) -> Vec<Piece> {
    // (the ribbons or the symbols of a part, and where each vertex went)
    type Its = ((usize, bool), TriMesh, HashMap<u32, u32>);
    let mut parts: Vec<Its> = Vec::new();
    for tri in &ribbons.triangles {
        // (where one part's ribbon goes on in another's, the triangles between are the first's)
        let owner = ribbons.owner[tri[0] as usize];
        let Some(part) = plan.part_of(owner) else {
            continue;
        };
        let part = (part, owner as usize >= plan.ribbons.len());
        let at = parts.iter().position(|(of, ..)| *of == part);
        let at = at.unwrap_or_else(|| {
            parts.push((part, TriMesh::default(), HashMap::new()));
            parts.len() - 1
        });
        let (_, mesh, places) = &mut parts[at];
        let tri = tri.map(|v| {
            *places.entry(v).or_insert_with(|| {
                let from = v as usize;
                mesh.positions.push(ribbons.positions[from]);
                mesh.normals.push(ribbons.normals[from]);
                mesh.owner.push(ribbons.owner[from]);
                mesh.positions.len() as u32 - 1
            })
        });
        mesh.triangles.push(tri);
    }
    parts.sort_by_key(|(part, ..)| *part);
    let pieces = parts
        .into_iter()
        .map(|((part, is_symbols), mesh, _)| Piece {
            name: match is_symbols {
                true => format!("{}, sugars", plan.said(part)),
                false => format!("{}, ribbons", plan.said(part)),
            },
            colours: by_owner(&mesh, colours),
            mesh,
            opacity: 1.0,
        });
    pieces.collect()
}

/// The colour of each vertex: its owner's.
pub fn by_owner(mesh: &TriMesh, colours: &[[f32; 3]]) -> Vec<[f32; 3]> {
    let owners = mesh.owner.iter();
    owners.map(|&owner| colours[owner as usize]).collect()
}

/// A ball of radius 1 about the origin: an icosahedron whose triangles were each made four, as often
/// as asked, every corner on the ball.
struct Unit {
    corners: Vec<[f64; 3]>,
    triangles: Vec<[u32; 3]>,
}

impl Unit {
    fn ball(times: u32) -> Unit {
        // The corners of three golden rectangles, one across each axis.
        let golden = (1.0 + 5f64.sqrt()) / 2.0;
        let mut corners = Vec::new();
        for axis in 0..3 {
            for (long, short) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
                let mut corner = [0.0; 3];
                corner[axis] = long * golden;
                corner[(axis + 1) % 3] = short;
                corners.push(normalised(corner));
            }
        }
        // Its edges are the pairs that are nearest, its faces the threes of those, turned outward.
        let edge = 2.0 / (golden * golden + 1.0).sqrt() + 1e-6;
        let near = |a: usize, b: usize| length(sub(corners[a], corners[b])) < edge;
        let mut triangles = Vec::new();
        for a in 0..12 {
            for b in a + 1..12 {
                for c in (b + 1..12).filter(|&c| near(a, b) && near(b, c) && near(a, c)) {
                    let [p, q, r] = [a, b, c].map(|k| corners[k]);
                    let is_out = dot(cross(sub(q, p), sub(r, p)), p) > 0.0;
                    let face = if is_out { [a, b, c] } else { [a, c, b] };
                    triangles.push(face.map(|k| k as u32));
                }
            }
        }
        for _ in 0..times {
            let mut middles: HashMap<(u32, u32), u32> = HashMap::new();
            let mut middle = |a: u32, b: u32| {
                *middles.entry((a.min(b), a.max(b))).or_insert_with(|| {
                    let between = add(corners[a as usize], corners[b as usize]);
                    corners.push(normalised(between));
                    corners.len() as u32 - 1
                })
            };
            let four = triangles.iter().flat_map(|&[a, b, c]| {
                let (ab, bc, ca) = (middle(a, b), middle(b, c), middle(c, a));
                [[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]]
            });
            triangles = four.collect();
        }
        Unit { corners, triangles }
    }

    /// Puts `ball` in `mesh`.
    fn put(&self, ball: &Ball, mesh: &mut TriMesh) {
        let first = mesh.positions.len() as u32;
        let radius = f64::from(ball.radius);
        for &corner in &self.corners {
            let place = add(ball.centre.map(f64::from), scale(corner, radius));
            mesh.positions.push(place.map(|v| v as f32));
            mesh.normals.push(corner.map(|v| v as f32));
            mesh.owner.push(ball.atom);
        }
        let triangles = self.triangles.iter();
        mesh.triangles
            .extend(triangles.map(|tri| tri.map(|corner| first + corner)));
    }
}

/// Puts `halves` in `mesh` as one stick with so many sides, closed at both ends: the two halves of a bond,
/// each its own atom's, or one that is alone.
///
/// Were each half closed, two faces would be back to back inside the bond, and a printer's program would
/// take that for a fault.
fn put_stick(halves: &[Stick], sides: usize, mesh: &mut TriMesh) {
    let (Some(near), Some(far)) = (halves.first(), halves.last()) else {
        return;
    };
    let along = sub(far.to.map(f64::from), near.from.map(f64::from));
    if length(along) == 0.0 {
        return;
    }
    let along = normalised(along);
    let least = (0..3).min_by(|&i, &j| along[i].abs().total_cmp(&along[j].abs()));
    let mut aside = [0.0; 3];
    aside[least.unwrap_or(0)] = 1.0;
    let across = normalised(cross(along, aside));
    let other = cross(along, across);
    let out = |side: usize| {
        let (sin, cos) = (std::f64::consts::TAU * side as f64 / sides as f64).sin_cos();
        add(scale(across, cos), scale(other, sin))
    };
    // Puts a ring round `centre`, facing out, or along the stick. Where it begins.
    let mut ring = |half: &Stick, centre: [f32; 3], facing: Option<[f64; 3]>| {
        let first = mesh.positions.len() as u32;
        for side in 0..sides {
            let out = out(side);
            let place = add(centre.map(f64::from), scale(out, f64::from(half.radius)));
            mesh.positions.push(place.map(|v| v as f32));
            mesh.normals.push(facing.unwrap_or(out).map(|v| v as f32));
            mesh.owner.push(half.atom);
        }
        first
    };
    let walls = halves
        .iter()
        .map(|half| [half.from, half.to].map(|end| ring(half, end, None)));
    let walls: Vec<[u32; 2]> = walls.collect();
    let back = ring(near, near.from, Some(scale(along, -1.0)));
    let front = ring(far, far.to, Some(along));
    let sides = sides as u32;
    for [from, to] in walls {
        for side in 0..sides {
            let next = (side + 1) % sides;
            let [a, b, c, d] = [from + side, from + next, to + next, to + side];
            mesh.triangles.extend([[a, b, c], [a, c, d]]);
        }
    }
    for side in 1..sides - 1 {
        let (a, b) = (side, side + 1);
        mesh.triangles
            .extend([[back, back + b, back + a], [front, front + a, front + b]]);
    }
}

impl Model {
    /// How many triangles it has.
    pub fn triangles(&self) -> usize {
        self.pieces.iter().map(|p| p.mesh.triangles.len()).sum()
    }

    /// It written as `format`, or why it cannot be.
    pub fn write(&self, format: Format) -> Result<Vec<u8>, String> {
        let lines: usize = self.lines.iter().map(|l| l.lines.len()).sum();
        match (self.triangles(), format) {
            (0, Format::Glb) if lines == 0 => Err("nothing is drawn".into()),
            (0, Format::Stl) if lines > 0 => Err("an STL file has no lines: draw a surface".into()),
            (0, Format::Stl) => Err("nothing is drawn".into()),
            (count, _) if count > MOST => Err(format!(
                "its {count} triangles are more than other programs open"
            )),
            (_, Format::Glb) => Ok(self.glb()),
            (_, Format::Stl) => Ok(self.stl()),
        }
    }

    fn stl(&self) -> Vec<u8> {
        // (one that begins with "solid" is taken for the format's other form, which is text)
        let mut bytes = b"3D model by gizmol, 1 unit = 1 angstrom".to_vec();
        bytes.reserve(84 + 50 * self.triangles());
        bytes.resize(80, b' ');
        bytes.extend([0; 4]);
        let mut count = 0u32;
        for piece in &self.pieces {
            for tri in &piece.mesh.triangles {
                let corners = tri.map(|v| {
                    let position = piece.mesh.positions[v as usize].map(f64::from);
                    add(position, self.centre).map(|v| v as f32)
                });
                let [a, b, c] = corners;
                // (a surface cut close to a corner has some with two corners in one place)
                if a == b || b == c || c == a {
                    continue;
                }
                let [a, b, c] = corners.map(|corner| corner.map(f64::from));
                let facing = cross(sub(b, a), sub(c, a));
                let size = length(facing).max(f64::MIN_POSITIVE);
                put_all(&mut bytes, scale(facing, 1.0 / size).map(|v| v as f32));
                for corner in corners {
                    put_all(&mut bytes, corner);
                }
                bytes.extend([0; 2]);
                count += 1;
            }
        }
        bytes[80..84].copy_from_slice(&count.to_le_bytes());
        bytes
    }

    fn glb(&self) -> Vec<u8> {
        let mut file = Gltf::default();
        for piece in self.pieces.iter().filter(|p| !p.mesh.is_empty()) {
            let mesh = &piece.mesh;
            let normals = mesh.normals.iter().map(|normal| {
                // (one between two others, in a surface that was cut, is a little short)
                let normal = normal.map(f64::from);
                let size = length(normal);
                match size > 1e-6 && size.is_finite() {
                    true => scale(normal, 1.0 / size).map(|v| v as f32),
                    false => [0.0, 0.0, 1.0],
                }
            });
            let colours = piece.colours.iter().map(|colour| {
                let [r, g, b] = colour.map(|c| (linear(c) * 65535.0).round() as u16);
                [r, g, b, u16::MAX]
            });
            let attributes = json!({
                "POSITION": file.positions(&mesh.positions),
                "NORMAL": file.add(normals, VERTICES, json!({"componentType": FLOAT, "type": "VEC3"})),
                "COLOR_0": file.add(
                    colours,
                    VERTICES,
                    json!({"componentType": UNSIGNED_SHORT, "type": "VEC4", "normalized": true}),
                ),
            });
            let corners = mesh.triangles.iter().flatten().map(|&corner| [corner]);
            let kind = json!({"componentType": UNSIGNED_INT, "type": "SCALAR"});
            let corners = file.add(corners, CORNERS, kind);
            let drawn = json!({"attributes": attributes, "indices": corners, "mode": TRIANGLES});
            file.object(&piece.name, drawn, [1.0; 3], piece.opacity, self.centre);
        }
        for lines in self.lines.iter().filter(|l| !l.lines.is_empty()) {
            let ends: Vec<[f32; 3]> = lines.lines.iter().flatten().copied().collect();
            let drawn = json!({"attributes": {"POSITION": file.positions(&ends)}, "mode": LINES});
            file.object(&lines.name, drawn, lines.colour, 1.0, self.centre);
        }
        file.finish()
    }
}

/// glTF's numbers for what a value is,
const FLOAT: u32 = 5126;
const UNSIGNED_SHORT: u32 = 5123;
const UNSIGNED_INT: u32 = 5125;
/// for what a stretch of the file is for,
const VERTICES: u32 = 34962;
const CORNERS: u32 = 34963;
/// and for what is made of the corners.
const LINES: u32 = 1;
const TRIANGLES: u32 = 4;

/// A number as a file has it.
trait Number: Copy {
    fn put(self, bytes: &mut Vec<u8>);
}

impl Number for f32 {
    fn put(self, bytes: &mut Vec<u8>) {
        bytes.extend(self.to_le_bytes());
    }
}

impl Number for u16 {
    fn put(self, bytes: &mut Vec<u8>) {
        bytes.extend(self.to_le_bytes());
    }
}

impl Number for u32 {
    fn put(self, bytes: &mut Vec<u8>) {
        bytes.extend(self.to_le_bytes());
    }
}

fn put_all<T: Number, const N: usize>(bytes: &mut Vec<u8>, values: [T; N]) {
    values.into_iter().for_each(|value| value.put(bytes));
}

/// A glTF file as it is made: its numbers, and the lists that say what they are.
#[derive(Default)]
struct Gltf {
    bytes: Vec<u8>,
    views: Vec<Value>,
    accessors: Vec<Value>,
    materials: Vec<Value>,
    meshes: Vec<Value>,
    nodes: Vec<Value>,
}

impl Gltf {
    /// Adds `values` for `target`, each of the `kind` said. Which of the accessors they are.
    fn add<T: Number, const N: usize>(
        &mut self,
        values: impl Iterator<Item = [T; N]>,
        target: u32,
        mut kind: Value,
    ) -> usize {
        let start = self.bytes.len();
        let mut count = 0;
        for value in values {
            put_all(&mut self.bytes, value);
            count += 1;
        }
        kind["bufferView"] = self.views.len().into();
        kind["count"] = count.into();
        self.views.push(json!({
            "buffer": 0,
            "byteOffset": start,
            "byteLength": self.bytes.len() - start,
            "target": target,
        }));
        self.accessors.push(kind);
        self.accessors.len() - 1
    }

    fn positions(&mut self, positions: &[[f32; 3]]) -> usize {
        let (mut least, mut most) = ([f32::INFINITY; 3], [f32::NEG_INFINITY; 3]);
        for position in positions {
            for (k, &v) in position.iter().enumerate() {
                (least[k], most[k]) = (least[k].min(v), most[k].max(v));
            }
        }
        // (as 64 bits, so that every digit is written: they are to be the least and the greatest there are)
        let [least, most] = [least, most].map(|end| end.map(f64::from));
        let kind = json!({"componentType": FLOAT, "type": "VEC3", "min": least, "max": most});
        self.add(positions.iter().copied(), VERTICES, kind)
    }

    /// Adds the object `name` at `centre`, which is `drawn`, in a material of its own: of `colour`
    /// (sRGB), which the vertices' colours multiply.
    fn object(
        &mut self,
        name: &str,
        mut drawn: Value,
        colour: [f32; 3],
        opacity: f32,
        centre: [f64; 3],
    ) {
        let [r, g, b] = colour.map(linear);
        let mut material = json!({
            "name": name,
            "pbrMetallicRoughness": {
                "baseColorFactor": [r, g, b, opacity],
                "metallicFactor": 0,
                "roughnessFactor": 0.5,
            },
        });
        if opacity < 1.0 {
            material["alphaMode"] = "BLEND".into();
        }
        drawn["material"] = self.materials.len().into();
        self.materials.push(material);
        let mesh = self.meshes.len();
        self.meshes
            .push(json!({"name": name, "primitives": [drawn]}));
        self.nodes
            .push(json!({"name": name, "mesh": mesh, "translation": centre}));
    }

    fn finish(mut self) -> Vec<u8> {
        let nodes: Vec<usize> = (0..self.nodes.len()).collect();
        let said = json!({
            "asset": {
                "version": "2.0",
                "generator": concat!("gizmol ", env!("CARGO_PKG_VERSION")),
                "extras": {"unit": "angstrom"},
            },
            "scene": 0,
            "scenes": [{"nodes": nodes}],
            "nodes": self.nodes,
            "meshes": self.meshes,
            "materials": self.materials,
            "accessors": self.accessors,
            "bufferViews": self.views,
            "buffers": [{"byteLength": self.bytes.len()}],
        });
        // Each of its two chunks is so many fours of bytes.
        let mut said = said.to_string().into_bytes();
        said.resize(said.len().next_multiple_of(4), b' ');
        self.bytes.resize(self.bytes.len().next_multiple_of(4), 0);
        let size = 12 + 8 + said.len() + 8 + self.bytes.len();
        let mut file = Vec::with_capacity(size);
        file.extend(b"glTF");
        put_all(&mut file, [2, size as u32, said.len() as u32]);
        file.extend(b"JSON");
        file.extend(said);
        put_all(&mut file, [self.bytes.len() as u32]);
        file.extend(b"BIN\0");
        file.extend(self.bytes);
        file
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::colour::Colouring;
    use crate::scene::{Part, Role, Scene};
    use crate::select::Selection;
    use crate::style::Style;
    use crate::{bonds, cartoon, formats, polymer, secondary};

    const RED: [f32; 3] = [1.0, 0.0, 0.0];

    fn ball(radius: f32) -> Ball {
        Ball {
            atom: 0,
            centre: [1.0, 2.0, 3.0],
            radius,
        }
    }

    /// Whether every edge is between two triangles, one on each side: nothing leaks out of it, and no two
    /// faces are back to back.
    fn is_closed(mesh: &TriMesh) -> bool {
        let edges = mesh.edges();
        let is_between =
            |(&(a, b), &n): (&(usize, usize), &usize)| n == 1 && edges.get(&(b, a)) == Some(&1);
        edges.iter().all(is_between)
    }

    #[test]
    fn a_ball_is_closed_and_as_large_as_it_is() {
        for (times, least) in [(0, 0.6), (1, 0.87), (2, 0.96), (3, 0.99)] {
            let mut mesh = TriMesh::default();
            Unit::ball(times).put(&ball(2.0), &mut mesh);
            let (triangles, _) = triangles_of((times, 3));
            assert_eq!(mesh.triangles.len(), triangles);
            assert!(is_closed(&mesh));
            let full = 4.0 / 3.0 * std::f64::consts::PI * 8.0;
            let share = mesh.volume() / full;
            assert!((least..1.0).contains(&share), "{times}: {share}");
            for (p, n) in mesh.positions.iter().zip(&mesh.normals) {
                let out = [0, 1, 2].map(|k| f64::from(p[k] - [1.0, 2.0, 3.0][k]));
                assert!((length(out) - 2.0).abs() < 1e-5);
                assert!((0..3).all(|k| (out[k] / 2.0 - f64::from(n[k])).abs() < 1e-5));
            }
        }
    }

    #[test]
    fn a_stick_is_closed_at_both_ends_whichever_way_it_goes() {
        for to in [
            [3.0, 2.0, 3.0],
            [1.0, 0.0, 3.0],
            [1.0, 2.0, 5.0],
            [2.5, 1.0, 2.0],
        ] {
            let stick = Stick {
                atom: 0,
                from: [1.0, 2.0, 3.0],
                to,
                radius: 0.5,
            };
            let mut mesh = TriMesh::default();
            put_stick(&[stick], 24, &mut mesh);
            assert_eq!(mesh.triangles.len(), triangles_of((0, 24)).1);
            assert!(is_closed(&mesh), "{to:?}");
            // A regular 24-gon's area, not the circle's.
            let area = 12.0 * 0.25 * (std::f64::consts::TAU / 24.0).sin();
            let volume = area * f64::from(stick.length());
            assert!((mesh.volume() - volume).abs() < 1e-4, "{to:?}");
            // In two halves it is the same, and each has its atom.
            let middle = stick.middle().centre;
            let near = Stick {
                to: middle,
                ..stick
            };
            let far = Stick {
                atom: 1,
                from: middle,
                ..stick
            };
            let mut mesh = TriMesh::default();
            put_stick(&[near, far], 24, &mut mesh);
            assert!(is_closed(&mesh), "{to:?}");
            assert!((mesh.volume() - volume).abs() < 1e-4, "{to:?}");
            assert_eq!(mesh.owner.iter().sum::<u32>() as usize, 3 * 24);
        }
        let mut mesh = TriMesh::default();
        let nowhere = Stick {
            atom: 0,
            from: [1.0; 3],
            to: [1.0; 3],
            radius: 0.5,
        };
        put_stick(&[nowhere], 24, &mut mesh);
        assert!(mesh.is_empty());
    }

    /// The chunks of a GLB file: what is said, and the numbers.
    fn read(glb: &[u8]) -> (Value, &[u8]) {
        let number = |at: usize| u32::from_le_bytes(glb[at..at + 4].try_into().expect("four"));
        assert_eq!((&glb[..4], number(4)), (&b"glTF"[..], 2));
        assert_eq!(number(8) as usize, glb.len());
        let said = 20 + number(12) as usize;
        assert_eq!(
            (&glb[16..20], &glb[said + 4..said + 8]),
            (&b"JSON"[..], &b"BIN\0"[..])
        );
        assert_eq!(said + 8 + number(said) as usize, glb.len());
        let json = serde_json::from_slice(&glb[20..said]).expect("it is JSON");
        (json, &glb[said + 8..])
    }

    fn one_ball() -> Model {
        let mut mesh = TriMesh::default();
        Unit::ball(0).put(&ball(2.0), &mut mesh);
        Model {
            pieces: vec![Piece {
                name: "a \"ball\"".into(),
                colours: by_owner(&mesh, &[RED]),
                mesh,
                opacity: 0.4,
            }],
            lines: Vec::new(),
            centre: [10.0, 0.0, 0.1],
        }
    }

    #[test]
    fn a_glb_file_says_where_its_numbers_are() {
        let mut model = one_ball();
        let line = Lines {
            name: "map".into(),
            lines: vec![[[0.0; 3], [1.5; 3]]],
            colour: RED,
        };
        model.lines.push(line);
        let file = model.write(Format::Glb).expect("it is written");
        let (said, numbers) = read(&file);
        assert_eq!(said["nodes"][0]["name"], "a \"ball\"");
        assert_eq!(said["nodes"][0]["translation"], json!([10.0, 0.0, 0.1]));
        assert_eq!(said["materials"][0]["alphaMode"], "BLEND");
        assert_eq!(said["meshes"][1]["primitives"][0]["mode"], 1);
        let of = |accessor: &Value| {
            let accessor = &said["accessors"][accessor.as_u64().expect("a number") as usize];
            let view = &said["bufferViews"][accessor["bufferView"].as_u64().expect("one") as usize];
            let [start, size] =
                ["byteOffset", "byteLength"].map(|k| view[k].as_u64().expect("one"));
            (accessor, &numbers[start as usize..(start + size) as usize])
        };
        let drawn = &said["meshes"][0]["primitives"][0];
        let (places, bytes) = of(&drawn["attributes"]["POSITION"]);
        assert_eq!((places["count"].as_u64(), bytes.len()), (Some(12), 12 * 12));
        assert_eq!(
            bytes[..4],
            model.pieces[0].mesh.positions[0][0].to_le_bytes()
        );
        let golden = (1.0 + 5f64.sqrt()) / 2.0;
        let reach = 2.0 * golden / (golden * golden + 1.0).sqrt();
        let most = places["max"][0].as_f64().expect("a number");
        assert!((most - 1.0 - reach).abs() < 1e-6, "{most}");
        // Red, as light adds up: the whole of it and none of the others.
        let (_, bytes) = of(&drawn["attributes"]["COLOR_0"]);
        assert_eq!(bytes[..8], [255, 255, 0, 0, 0, 0, 255, 255]);
        let (corners, bytes) = of(&drawn["indices"]);
        assert_eq!((corners["count"].as_u64(), bytes.len()), (Some(60), 240));
    }

    #[test]
    fn an_stl_file_is_its_triangles_where_they_are_drawn() {
        let model = one_ball();
        let file = model.write(Format::Stl).expect("it is written");
        assert_eq!(file.len(), 84 + 50 * 20);
        assert!(!file.starts_with(b"solid"));
        assert_eq!(file[80..84], 20u32.to_le_bytes());
        let number = |at: usize| f32::from_le_bytes(file[at..at + 4].try_into().expect("four"));
        let mesh = &model.pieces[0].mesh;
        let first = mesh.positions[mesh.triangles[0][0] as usize];
        assert!((number(84 + 12) - first[0] - 10.0).abs() < 1e-5);
    }

    #[test]
    fn what_cannot_be_a_model_is_said() {
        let none = Model::default();
        assert!(none
            .write(Format::Glb)
            .expect_err("nothing")
            .contains("nothing is drawn"));
        let lines = Lines {
            lines: vec![[[0.0; 3], [1.0; 3]]],
            ..Lines::default()
        };
        let map = Model {
            lines: vec![lines],
            ..Model::default()
        };
        assert!(map.write(Format::Glb).is_ok());
        assert!(map
            .write(Format::Stl)
            .expect_err("no triangles")
            .contains("no lines"));
        assert_eq!(Format::of(Path::new("a/B.GLB")), Some(Format::Glb));
        assert_eq!(Format::of(Path::new("a.obj")), None);
    }

    #[test]
    fn each_part_drawn_is_a_piece_in_its_colours_and_nothing_is_lost_between_two() {
        let t = formats::pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("it reads");
        let polymer = polymer::Polymer::of(&t);
        let of = |text: &str| Selection::parse(text).expect("it is one");
        let role = |style| Role::Drawn(style, Colouring::Standard);
        let mut scene = Scene::of_all(Style::Cartoon, Colouring::Standard);
        scene
            .parts
            .push(Part::new(of("residue 20-30"), role(Style::Cartoon), 0));
        scene
            .parts
            .push(Part::new(of("residue 40-42"), role(Style::BallAndStick), 0));
        let plan = scene.plan(&t, &polymer);
        let structure = secondary::assign(&t, &polymer, 0);
        let drawn: Vec<bool> = plan.ribbons.iter().map(Option::is_some).collect();
        let whole = cartoon::ribbons(
            &t,
            &polymer,
            &structure,
            &drawn,
            0,
            [0.0; 3],
            cartoon::Resolution {
                sections: 4,
                sides: 8,
            },
        );
        let colours = plan.residue_colours(&t, &polymer, &structure);
        let pieces = ribbons(&plan, &whole, &colours);
        let names: Vec<&str> = pieces.iter().map(|p| p.name.as_str()).collect();
        assert_eq!(names, ["the rest, ribbons", "residue 20-30, ribbons"]);
        let count: usize = pieces.iter().map(|p| p.mesh.triangles.len()).sum();
        assert_eq!(count, whole.triangles.len());
        let bonds = bonds::of(&t);
        let shapes = plan.shapes(&t, &bonds, &polymer, 0, [0.0; 3]);
        let atoms = balls_and_sticks(&plan, &polymer, &shapes, &plan.atom_colours(&t, &polymer));
        let atoms = atoms.expect("they are few");
        assert_eq!(atoms.len(), 1);
        assert_eq!(atoms[0].name, "residue 40-42, atoms");
        assert_eq!(atoms[0].colours.len(), atoms[0].mesh.positions.len());
        assert!(
            is_closed(&atoms[0].mesh),
            "{}",
            atoms[0].mesh.triangles.len()
        );
    }
}
