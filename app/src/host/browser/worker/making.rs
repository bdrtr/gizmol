//! What takes long to make, made by the page's maker, a worker, while the page goes on drawing: what a
//! computer makes on threads of its own, a molecule's surface, a map's, and a film's coding.
//!
//! - `around` (`id`, `spheres`, `origin`, `spacing`): the maker makes the surface round the spheres
//!   (`gizmol_core::surface::around`) and says `made` (`id`, `positions`, `normals`, `owner`,
//!   `triangles`);
//! - `map` (`id`, `name`, `what`, `size`, `origin`, `steps`, `values`, `repeats`): it keeps the map,
//!   as number `id`, until it is told to `forget` (`id`) it. The page sends each map once, and has it
//!   forgotten once the page no longer has it;
//! - `contour` (`id`, `map`, `shape`, `level`, `near`, `reach`, `origin`, `most`): it makes what is
//!   wanted of the map at that level (`Map::surface`, `Map::lines`) and says `made` (`id`, `every`,
//!   and the surface's arrays as above, or `lines`);
//! - `code` (`id`, `wide`, `high`, `y`, `u`, `v`): it codes the pictures whose planes are one after
//!   another in `y`, `u` and `v` (`video::code`), and says `coded` (`id`, `units`, `lengths`): each
//!   picture's units, one after another, and how many bytes each picture's are.

use std::cell::RefCell;
use std::collections::HashMap;
use std::sync::{Arc, Weak};

use gizmol_core::map::{Cut, Grid, Kind, Map, Near, Shown, Unit};
use gizmol_core::mesh::TriMesh;
use gizmol_core::surface::{self, Sphere};
use js_sys::{Float32Array, Float64Array, Uint32Array, Uint8Array};
use rusty_h264_common::YuvFrame;
use wasm_bindgen::prelude::*;
use wasm_bindgen::JsCast;

use super::{ask, get, message, number, tell, Answer, Which};

/// What a sphere is sent as: its atom, centre and radius.
const SPHERE: usize = 5;

/// The surface round `spheres` (`gizmol_core::surface::around`), made by the maker; or why it was not.
pub async fn around(spheres: &[Sphere], origin: [f64; 3], spacing: f64) -> Result<TriMesh, String> {
    let sent = |s: &Sphere| {
        [
            f64::from(s.atom),
            s.centre[0],
            s.centre[1],
            s.centre[2],
            s.radius,
        ]
    };
    let numbers: Vec<f64> = spheres.iter().flat_map(sent).collect();
    let more = [
        ("spheres", Float64Array::from(&numbers[..]).into()),
        ("origin", Float64Array::from(&origin[..]).into()),
        ("spacing", spacing.into()),
    ];
    let answer = ask(Which::Maker, number(), "around", &more).await?;
    mesh_of(&answer).ok_or_else(|| "the worker sent no surface".into())
}

/// Makes the surface the page asked for as `id`, in the maker.
pub(super) fn make_around(id: u32, asked: &JsValue) -> Answer {
    let numbers = |key| floats64(asked, key).ok_or_else(|| format!("no {key}"));
    let sphere = |&[atom, x, y, z, radius]: &[f64; SPHERE]| Sphere {
        atom: atom as u32,
        centre: [x, y, z],
        radius,
    };
    let spheres: Vec<Sphere> = numbers("spheres")?
        .as_chunks()
        .0
        .iter()
        .map(sphere)
        .collect();
    let origin: [f64; 3] = numbers("origin")?.try_into().map_err(|_| "no origin")?;
    let spacing = get(asked, "spacing").as_f64().ok_or("no spacing")?;
    let mesh = surface::around(&spheres, origin, spacing);
    Ok(message("made", id, &mesh_js(&mesh)))
}

/// `mesh`'s arrays, as they are sent.
fn mesh_js(mesh: &TriMesh) -> [(&'static str, JsValue); 4] {
    let floats = |numbers: &[f32]| Float32Array::from(numbers).into();
    let whole = |numbers: &[u32]| Uint32Array::from(numbers).into();
    [
        ("positions", floats(mesh.positions.as_flattened())),
        ("normals", floats(mesh.normals.as_flattened())),
        ("owner", whole(&mesh.owner)),
        ("triangles", whole(mesh.triangles.as_flattened())),
    ]
}

/// The surface the maker `said` it made.
fn mesh_of(said: &JsValue) -> Option<TriMesh> {
    let floats = |key| {
        get(said, key)
            .dyn_into::<Float32Array>()
            .ok()
            .map(|n| n.to_vec())
    };
    let whole = |key| {
        get(said, key)
            .dyn_into::<Uint32Array>()
            .ok()
            .map(|n| n.to_vec())
    };
    let mesh = TriMesh {
        positions: floats("positions")?.as_chunks().0.to_vec(),
        normals: floats("normals")?.as_chunks().0.to_vec(),
        owner: whole("owner")?,
        triangles: whole("triangles")?.as_chunks().0.to_vec(),
    };
    let vertices = mesh.positions.len();
    let is_there = |v: &u32| (*v as usize) < vertices;
    let is_whole = mesh.normals.len() == vertices
        && mesh.owner.len() == vertices
        && mesh.triangles.iter().flatten().all(is_there);
    is_whole.then_some(mesh)
}

fn floats64(of: &JsValue, key: &str) -> Option<Vec<f64>> {
    get(of, key)
        .dyn_into::<Float64Array>()
        .ok()
        .map(|n| n.to_vec())
}

thread_local! {
    /// The maps the page sent the maker, by their number there: until the page no longer has them.
    static SENT_MAPS: RefCell<Vec<(Weak<Map>, u32)>> = const { RefCell::new(Vec::new()) };
    /// The maps the maker keeps, by their number; or why one sent is none.
    static MAPS: RefCell<HashMap<u32, Result<Map, String>>> = RefCell::new(HashMap::new());
}

/// The surface of `map` at `cut` (`Map::surface`), made by the maker; or why it was not.
pub async fn map_surface(map: &Arc<Map>, cut: &Cut<'_>) -> Result<Shown<TriMesh>, String> {
    let made = contour(map, cut, "surface").await?;
    let every = every_of(&made)?;
    let drawn = mesh_of(&made).ok_or("the worker sent no surface")?;
    Ok(Shown { drawn, every })
}

/// The lines of `map` at `cut` (`Map::lines`), made by the maker; or why they were not.
pub async fn map_lines(map: &Arc<Map>, cut: &Cut<'_>) -> Result<Shown<Vec<[[f32; 3]; 2]>>, String> {
    let made = contour(map, cut, "lines").await?;
    let every = every_of(&made)?;
    let lines = get(&made, "lines").dyn_into::<Float32Array>();
    let ends = lines.map_err(|_| "the worker sent no lines")?.to_vec();
    let line = |&[a, b, c, d, e, f]: &[f32; 6]| [[a, b, c], [d, e, f]];
    let drawn = ends.as_chunks().0.iter().map(line).collect();
    Ok(Shown { drawn, every })
}

/// What the maker said it made of `map` at `cut`, as `shape`.
async fn contour(map: &Arc<Map>, cut: &Cut<'_>, shape: &str) -> Result<JsValue, String> {
    let at = sent_map(map)?;
    let mut more = vec![
        ("map", f64::from(at).into()),
        ("shape", shape.into()),
        ("level", cut.level.into()),
        ("origin", Float64Array::from(&cut.origin[..]).into()),
        ("most", (cut.most as f64).into()),
    ];
    if let Some(near) = &cut.near {
        more.push((
            "near",
            Float64Array::from(near.points.as_flattened()).into(),
        ));
        more.push(("reach", near.reach.into()));
    }
    ask(Which::Maker, number(), "contour", &more).await
}

fn every_of(made: &JsValue) -> Result<usize, String> {
    let every = get(made, "every")
        .as_f64()
        .ok_or("the worker said nothing")?;
    Ok((every as usize).max(1))
}

/// The number `map` has at the maker, which it is sent first if it has none; those the page no
/// longer has are forgotten there.
fn sent_map(map: &Arc<Map>) -> Result<u32, String> {
    SENT_MAPS.with(|sent| {
        let mut sent = sent.borrow_mut();
        sent.retain(|(of, at)| {
            let is_kept = of.strong_count() > 0;
            if !is_kept {
                tell(Which::Maker, &message("forget", *at, &[])).ok();
            }
            is_kept
        });
        let is_it = |(of, _): &&(Weak<Map>, u32)| std::ptr::eq(of.as_ptr(), Arc::as_ptr(map));
        if let Some((_, at)) = sent.iter().find(is_it) {
            return Ok(*at);
        }
        let at = number();
        let grid = map.grid();
        let size: Vec<f64> = grid.size.iter().map(|&n| n as f64).collect();
        let more = [
            ("name", map.name.as_str().into()),
            ("what", kind_name(map.kind).into()),
            ("size", Float64Array::from(&size[..]).into()),
            ("origin", Float64Array::from(&grid.origin[..]).into()),
            (
                "steps",
                Float64Array::from(grid.steps.as_flattened()).into(),
            ),
            ("values", Float32Array::from(map.values()).into()),
            ("repeats", map.repeats().into()),
        ];
        tell(Which::Maker, &message("map", at, &more))?;
        sent.push((Arc::downgrade(map), at));
        Ok(at)
    })
}

/// The maker broke, and has none of the maps it was sent: each is sent again when it is wanted.
pub(super) fn broke() {
    SENT_MAPS.with(|sent| sent.borrow_mut().clear());
}

fn kind_name(kind: Kind) -> &'static str {
    match kind {
        Kind::Crystal => "crystal",
        Kind::Volume => "volume",
        Kind::Orbital => "orbital",
        Kind::Electrons => "electrons",
        Kind::Potential(Unit::Thermal) => "potential kT/e",
        Kind::Potential(Unit::Atomic) => "potential a.u.",
        Kind::Presence { is_water: true } => "water",
        Kind::Presence { is_water: false } => "presence",
        Kind::Room => "room",
    }
}

fn kind_of(name: &str) -> Option<Kind> {
    Some(match name {
        "crystal" => Kind::Crystal,
        "volume" => Kind::Volume,
        "orbital" => Kind::Orbital,
        "electrons" => Kind::Electrons,
        "potential kT/e" => Kind::Potential(Unit::Thermal),
        "potential a.u." => Kind::Potential(Unit::Atomic),
        "water" => Kind::Presence { is_water: true },
        "presence" => Kind::Presence { is_water: false },
        "room" => Kind::Room,
        _ => return None,
    })
}

/// Keeps the map the page sent as `id`, in the maker; or why it is none, which what is asked of it
/// says.
pub(super) fn keep_map(id: u32, sent: &JsValue) {
    let map = map_of(sent).map_err(|why| format!("the worker has no map: {why}"));
    MAPS.with(|maps| maps.borrow_mut().insert(id, map));
}

/// The map the page `sent`.
fn map_of(sent: &JsValue) -> Result<Map, String> {
    let numbers = |key, count| {
        let numbers = floats64(sent, key).filter(|n: &Vec<f64>| n.len() == count);
        numbers.ok_or(format!("no {key}"))
    };
    let (size, steps) = (numbers("size", 3)?, numbers("steps", 9)?);
    let grid = Grid {
        size: [0, 1, 2].map(|k| size[k] as usize),
        origin: numbers("origin", 3)?.try_into().expect("three"),
        steps: [0, 1, 2].map(|k| [steps[3 * k], steps[3 * k + 1], steps[3 * k + 2]]),
    };
    let values = get(sent, "values").dyn_into::<Float32Array>();
    let values = values.map_err(|_| "no values")?.to_vec();
    let what = get(sent, "what").as_string();
    let kind = what.as_deref().and_then(kind_of).ok_or("no kind")?;
    let repeats = get(sent, "repeats").as_bool().ok_or("no repeats")?;
    let mut map = Map::new(kind, grid, values, repeats)?;
    map.name = get(sent, "name").as_string().unwrap_or_default();
    Ok(map)
}

/// Forgets map `id`, in the maker.
pub(super) fn forget_map(id: u32) {
    MAPS.with(|maps| maps.borrow_mut().remove(&id));
}

/// Makes what the page asked for of a map as `id`, in the maker.
pub(super) fn make_contour(id: u32, asked: &JsValue) -> Answer {
    let number = |key| get(asked, key).as_f64().ok_or_else(|| format!("no {key}"));
    let at = number("map")? as u32;
    let near: Option<Vec<[f64; 3]>> = floats64(asked, "near").map(|n| n.as_chunks().0.to_vec());
    let origin = floats64(asked, "origin").and_then(|n| n.try_into().ok());
    let cut = Cut {
        level: number("level")?,
        near: match &near {
            Some(points) => Some(Near {
                points,
                reach: number("reach")?,
            }),
            None => None,
        },
        origin: origin.ok_or("no origin")?,
        most: number("most")? as usize,
    };
    let lines = get(asked, "shape").as_string().as_deref() == Some("lines");
    MAPS.with(|maps| {
        let maps = maps.borrow();
        let map = maps
            .get(&at)
            .ok_or("the worker has no such map")?
            .as_ref()?;
        let every = |shown: usize| ("every", (shown as f64).into());
        Ok(match lines {
            true => {
                let shown = map.lines(&cut);
                let ends = Float32Array::from(shown.drawn.as_flattened().as_flattened());
                message("made", id, &[every(shown.every), ("lines", ends.into())])
            }
            false => {
                let shown = map.surface(&cut);
                let mut more = mesh_js(&shown.drawn).to_vec();
                more.push(every(shown.every));
                message("made", id, &more)
            }
        })
    })
}

/// `pictures` of `size` coded as H.264 by the maker (`video::code`): each picture's units; or why they
/// were not.
pub async fn code(pictures: &[YuvFrame], size: (u32, u32)) -> Result<Vec<Vec<u8>>, String> {
    let planes = |plane: fn(&YuvFrame) -> &[u8]| {
        let length: usize = pictures.iter().map(|p| plane(p).len()).sum();
        let all = Uint8Array::new_with_length(length as u32);
        let mut at = 0;
        for picture in pictures {
            let part = plane(picture);
            all.subarray(at, at + part.len() as u32).copy_from(part);
            at += part.len() as u32;
        }
        all.into()
    };
    let more = [
        ("wide", size.0.into()),
        ("high", size.1.into()),
        ("y", planes(|p| &p.y)),
        ("u", planes(|p| &p.u)),
        ("v", planes(|p| &p.v)),
    ];
    let coded = ask(Which::Maker, number(), "code", &more).await?;
    let units = get(&coded, "units").dyn_into::<Uint8Array>();
    let lengths = get(&coded, "lengths").dyn_into::<Uint32Array>();
    let (units, lengths) = units
        .ok()
        .zip(lengths.ok())
        .ok_or("the worker sent no film")?;
    let (units, mut at) = (units.to_vec(), 0);
    let mut each = Vec::new();
    for length in lengths.to_vec() {
        let picture = units
            .get(at..at + length as usize)
            .ok_or("the worker sent too little")?;
        each.push(picture.to_vec());
        at += length as usize;
    }
    Ok(each)
}

/// Codes the pictures the page sent as `id`, in the maker.
pub(super) fn make_code(id: u32, asked: &JsValue) -> Answer {
    let side = |key| {
        get(asked, key)
            .as_f64()
            .map(|n| n as usize)
            .ok_or(format!("no {key}"))
    };
    let (wide, high) = (side("wide")?, side("high")?);
    let plane = |key| {
        let plane = get(asked, key).dyn_into::<Uint8Array>();
        plane.map(|p| p.to_vec()).map_err(|_| format!("no {key}"))
    };
    let (y, u, v) = (plane("y")?, plane("u")?, plane("v")?);
    let (light, colour) = (wide * high, wide * high / 4);
    if light == 0 || y.len() % light != 0 || u.len() != y.len() / 4 || v.len() != u.len() {
        return Err("the pictures are not of the size said".into());
    }
    let picture = |k: usize| YuvFrame {
        width: wide,
        height: high,
        y: y[k * light..][..light].to_vec(),
        u: u[k * colour..][..colour].to_vec(),
        v: v[k * colour..][..colour].to_vec(),
    };
    let pictures: Vec<YuvFrame> = (0..y.len() / light).map(picture).collect();
    let coded = crate::video::code(&pictures, (wide as u32, high as u32))?;
    let lengths: Vec<u32> = coded.iter().map(|units| units.len() as u32).collect();
    let more = [
        ("units", Uint8Array::from(&coded.concat()[..]).into()),
        ("lengths", Uint32Array::from(&lengths[..]).into()),
    ];
    Ok(message("coded", id, &more))
}
