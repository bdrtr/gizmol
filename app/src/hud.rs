//! The text in the corner: what is shown, where in the trajectory, a picture's progress, the atoms
//! picked and what they measure, the residue under the pointer in the sequence panel, what went
//! wrong, what the mouse does.

use std::collections::BTreeMap;

use gizmo::prelude::*;
use gizmo::renderer::components::{Text, TextSpace};
use gizmol_core::colour::Colouring;
use gizmol_core::contacts::{self, Kind};
use gizmol_core::measure::{self, Measure};
use gizmol_core::scene::Role;
use gizmol_core::select::Selection;

use crate::background;
use crate::controls;
use crate::menu;
use crate::outline;
use crate::parts;
use crate::sequence;
use crate::square;
use crate::view::View;
use crate::widgets::{self, shortened};

/// The room left beside the text, pixels.
pub const MARGIN: f32 = 16.0;
/// The room between it and the menus.
const UNDER: f32 = 10.0;
/// Its size, pixels.
pub const LETTERS: f32 = 18.0;

/// A time in a simulation, ps, in the unit it is read best in: `250 ps`, `1.25 ns`.
pub fn when(ps: f64) -> String {
    let units = [(1e6, "µs"), (1e3, "ns"), (1.0, "ps"), (1e-3, "fs")];
    // To as many digits as the 32 bits files have it in are good for.
    let rounded = |v: f64| format!("{v:.5e}").parse::<f64>().unwrap_or(v);
    let ps = rounded(ps);
    let fits = |&&(size, _): &&(f64, &str)| ps.abs() >= size;
    let (size, unit) = *units.iter().find(fits).unwrap_or(&units[2]);
    format!("{} {unit}", rounded(ps / size))
}

/// The text for `view`: all there is to say of it; or, in `brief`, what was asked for last and what is
/// measured.
pub fn text(world: &World, view: &View, brief: bool) -> String {
    let mut lines = if brief { Vec::new() } else { shown(view) };
    lines.extend(asked(world, view));
    if !brief {
        lines.push(controls::MOUSE.to_string());
    }
    lines.join("\n")
}

/// What is shown, how, and what is hidden of it.
fn shown(view: &View) -> Vec<String> {
    let t = &view.trajectory;
    let n = t.frames.count();
    let mut lines = Vec::new();

    let (style, colouring) = view.scene.look();
    let now = t.frames.at(view.frame());
    // Of a library's molecules, one a frame, those of this one.
    let (atoms, bonds) = match view.is_of_several {
        true => (
            (0..t.elements.len()).filter(|&i| now.has(i)).count(),
            view.bonds
                .iter()
                .filter(|&&(i, _)| now.has(i as usize))
                .count(),
        ),
        false => (t.elements.len(), view.bonds.len()),
    };
    let mut head = view.models().names();
    // (a map opened by itself has none)
    if atoms > 0 || view.maps().shown().is_empty() {
        head += &format!(
            " · {atoms} atoms · {bonds} bonds · {}, {}",
            style.name(),
            in_words(colouring)
        );
    }
    if n > 1 {
        let playing = if view.playback.is_playing() {
            " (playing)"
        } else {
            ""
        };
        head += &format!(" · frame {}/{n}{playing}", view.frame() + 1);
    }
    lines.push(head);
    if let Some(paper) = view.page.paper {
        let (wide, tall) = paper.pixels();
        lines.push(format!(
            "pictures of {paper}, {wide} × {tall} pixels · Ctrl+P: another size"
        ));
    }

    // Of several structures the comment is each one's, one after another.
    let comment = match t.structures.len() {
        0 | 1 => now.comment.clone(),
        _ => shortened(&now.comment, (100, 40)),
    };
    let said = [now.time.map(when), Some(comment)].into_iter().flatten();
    let said: Vec<String> = said.filter(|part| !part.is_empty()).collect();
    if !said.is_empty() {
        lines.push(said.join(" · "));
    }
    let models = view.models().each();
    let several = models.len() > 1;
    let first = &models[0].called;
    if let Some(by) = view.models().superposed() {
        lines.extend(models.iter().filter_map(|model| model.laid_out(first, by)));
        lines.push("M: the structures where their files have them".into());
    }
    let goes_on = view.assembled();
    for (k, model) in models.iter().enumerate() {
        let of = |line: String| match several {
            true => format!("{}: {line}", model.called),
            false => line,
        };
        lines.extend(model.assembly_shown(k == goes_on).map(of));
        lines.extend(model.neighbours_shown().map(of));
        lines.extend(model.ensemble_shown().map(of));
        lines.extend(model.conformations_shown().map(of));
    }
    let said = models.iter().map(|model| model.whole_shown());
    let mut said: Vec<String> = said.flatten().collect();
    said.dedup();
    lines.extend(said);
    for model in models {
        lines.extend(model.fit_shown().map(|said| match several {
            true => format!("{}: {said}", model.called),
            false => said,
        }));
    }
    if let Some(beside) = Some(view.models().beside()).filter(|&b| b > 0 && n > 1) {
        let frames = 2 * beside + 1;
        lines.push(format!(
            "atoms drawn at their mean over {frames} frames, measured in this one · Q: fewer"
        ));
    }
    if let Some(cell) = now.cell.filter(|_| view.boxed) {
        lines.push(outline::said(&cell));
    }
    // What the cartoon shows, and where its helices and strands come from.
    let polymer = &view.polymer;
    if view.has_ribbons() && !polymer.is_empty() {
        let count = |n: usize, what: &str, stretches: usize| {
            let chains = if stretches == 1 { "chain" } else { "chains" };
            format!("{n} {what} in {stretches} {chains}")
        };
        let mut shown = Vec::new();
        if !polymer.backbones.is_empty() {
            shown.push(count(
                polymer.residue_count(),
                "amino acids",
                polymer.backbones.len(),
            ));
        }
        if !polymer.nucleic.is_empty() {
            shown.push(count(
                polymer.nucleotide_count(),
                "nucleotides",
                polymer.nucleic.len(),
            ));
        }
        let mut line = format!("cartoon: {}", shown.join(", "));
        if !polymer.backbones.is_empty() {
            line += if t.secondary.is_empty() {
                " · helices and strands from hydrogen bonds (DSSP)"
            } else {
                " · helices and strands as the file states"
            };
        }
        lines.push(line);
    }
    if view.has_symbols() {
        // Each kind once, in the order that the first of it has.
        let mut kinds: Vec<(&str, usize)> = Vec::new();
        for sugar in view.plan.symbols_drawn(polymer) {
            let name = sugar.symbol.name;
            match kinds.iter_mut().find(|(of, _)| *of == name) {
                Some((_, count)) => *count += 1,
                None => kinds.push((name, 1)),
            }
        }
        let said = kinds.iter().map(|(name, count)| format!("{count} {name}"));
        lines.push(format!("sugars: {}", said.collect::<Vec<_>>().join(", ")));
    }
    if !view.plan.surfaces.is_empty() {
        lines.push(if view.is_stale() {
            "surface: being made…".to_string()
        } else {
            format!(
                "surface: what water can touch (solvent-excluded, {} Å probe)",
                gizmol_core::surface::PROBE
            )
        });
    }
    lines.extend(view.legend.clone());
    // What the drawing is narrowed to.
    let said = |role: Role| {
        let of = view.scene.of_role(role).map(Selection::text);
        of.collect::<Vec<_>>().join("; ")
    };
    if let Some(site) = &view.plan.site {
        lines.push(format!(
            "site: {} {}, {} · N: everything again",
            site.residues,
            if site.residues == 1 {
                "residue"
            } else {
                "residues"
            },
            for_a_line(&said(Role::Site))
        ));
    }
    lines.extend(contacts_found(view));
    lines.extend(view.pockets_said());
    lines.extend(view.pairs_said());
    lines.extend(view.polyhedra_said());
    lines.extend(view.vibration_said());
    lines.extend(view.maps_said());
    // What is hidden of it.
    let hidden = said(Role::Hidden);
    if !hidden.is_empty() {
        let hidden = for_a_line(&hidden);
        lines.push(format!(
            "hidden: {hidden} · H with nothing selected: all shown"
        ));
    }
    let (written, count) = (view.plan.labels.len(), view.plan.label_count);
    if written < count {
        lines.push(format!(
            "names: the first {written} of {count}; select less to name"
        ));
    }
    lines
}

/// What was asked for last, what is picked, measured and selected, and what is amiss.
fn asked(world: &World, view: &View) -> Vec<String> {
    let t = &view.trajectory;
    let now = t.frames.at(view.frame());
    let models = view.models().each();
    let mut lines = Vec::new();
    if let Some(why) = t.frames.fault() {
        lines.push(format!("not read, the first is shown instead: {why}"));
    }
    // (a frame of a run a page's worker reads, not sent yet)
    if let Some(k) = view.playback.asked() {
        lines.push(format!("frame {} is being read", k + 1));
    }
    // A picture being drawn, or where the last one went.
    if let Some(notice) = view.notice() {
        lines.push(notice);
    }
    // The atoms picked, numbered as their marks are, and what is measured between them.
    let picked = view.picks().atoms();
    for (k, &atom) in picked.iter().enumerate() {
        lines.push(format!(
            "{}  {}",
            k + 1,
            measure::describe(t, view.frame(), atom)
        ));
    }
    let points: Vec<[f64; 3]> = picked.iter().map(|&a| now.exact()[a as usize]).collect();
    if let Some(measured) = Measure::of(&points) {
        lines.push(format!("{measured} · K: keep it"));
    }
    // What is selected, which the keys and menus of styles and colours are for.
    if let Some(found) = view.selected() {
        let (style, colouring) = view.look();
        let count = |n: usize, one: &str| match n {
            1 => format!("1 {one}"),
            n => format!("{n} {one}s"),
        };
        let atoms = found.set.atoms.iter().filter(|&&a| a).count();
        lines.push(format!(
            "selected: {} · {}, {} · {}, {} · Esc: nothing",
            for_a_line(found.of.text()),
            count(found.set.residues, "residue"),
            count(atoms, "atom"),
            style.name(),
            in_words(colouring)
        ));
    }
    // The residue under the pointer in the sequence panel.
    if let Some(residue) = sequence::hovered(world, view) {
        lines.push(format!("sequence: {residue} · click: pick · drag: select"));
    }
    if !view.unknown.is_empty() {
        lines.push(format!(
            "{}: a radius or colour is not in the element table; stand-ins are drawn",
            view.unknown.join(", ")
        ));
    }
    for model in models {
        if let Some(error) = model.error() {
            let what = if models.len() > 1 {
                model.name.as_str()
            } else {
                "the file"
            };
            lines.push(format!(
                "{what} was refused; showing what was last read:\n{error}"
            ));
        }
    }
    if !view.shows_a_file() {
        lines.push("an example · open a file: O · or type an identifier above: 4HHB".to_string());
    }
    lines
}

/// The contacts drawn, a line for each kind: how many, of what, in which colour, by whose criterion.
fn contacts_found(view: &View) -> Vec<String> {
    let parts = view.scene.parts.iter().filter(|part| part.on);
    let joined = parts.filter_map(|part| match part.role {
        Role::Joined(which, _) => Some((which, &part.of)),
        _ => None,
    });
    let joined: Vec<_> = joined.collect();
    let mut absent: BTreeMap<String, Vec<&str>> = BTreeMap::new();
    let of_kind = |kind: Kind| {
        let of = joined.iter().filter(|(which, _)| which.has(kind));
        let of = of.map(|(_, of)| if of.is_all() { "everything" } else { of.text() });
        let of = of.collect::<Vec<_>>().join("; ");
        if of.is_empty() {
            return None;
        }
        let found = view.contacts.iter().filter(|c| c.kind == kind);
        let count = found.clone().count();
        let (name, of) = (kind.name(count), for_a_line(&of));
        if count == 0 {
            absent.entry(of).or_default().push(name);
            return None;
        }
        let placed = kind == Kind::Hydrogen && found.clone().any(|c| c.hydrogen.is_none());
        let placed = if placed { ", hydrogens placed" } else { "" };
        let colour = kind.colour_name();
        Some(format!(
            "{count} {name} of {of}, {colour} · {}{placed}",
            kind.criterion()
        ))
    };
    let mut lines: Vec<String> = Kind::ALL.into_iter().filter_map(of_kind).collect();
    // What there is none of, in one line.
    let absent = absent.into_iter().map(|(of, names)| {
        let last = names.len() - 1;
        let names = match last {
            0 => names[0].to_string(),
            _ => format!("{} or {}", names[..last].join(", "), names[last]),
        };
        format!("no {names} of {of}")
    });
    lines.extend(absent);
    lines.extend(view.shares_said());
    if view.contacts.len() > contacts::MOST {
        lines.push(format!(
            "contacts: the first {} are drawn; hide the water, or select less",
            contacts::MOST
        ));
    }
    lines
}

/// What everything is coloured by: `chain colours`, or the one colour it has.
fn in_words(colouring: Colouring) -> String {
    match colouring {
        Colouring::Own(_) => colouring.name().into(),
        _ => format!("{} colours", colouring.name()),
    }
}

/// A selection's `text` as a line of this has room for it.
pub fn for_a_line(text: &str) -> String {
    shortened(text, (50, 20))
}

/// Whether `text` ends over the panel at the foot of the window on the left, if there is one.
pub fn fits(world: &World, text: &str) -> bool {
    let end = menu::height(world) + UNDER + text.lines().count() as f32 * (LETTERS + 0.5);
    square::top(world).is_none_or(|top| end <= top)
}

/// Writes `text` into the entity's [`Text`], in `ink`, under the menus and beside the list, if any of
/// that changed.
pub fn show(world: &mut World, hud: Entity, text: String, ink: Vec4) {
    let beside = if parts::is_shown(world) {
        parts::WIDTH
    } else {
        0.0
    };
    let [wide, _] = widgets::window(world);
    let top = menu::height(world) + UNDER;
    // (it is no panel's, so the engine makes it no larger than the screen's density has it)
    let zoom = widgets::zoom(world);
    let room = Some((wide - beside - 2.0 * MARGIN).max(MARGIN) * zoom);
    if let Some(mut t) = world.query_mut::<&mut Text>().get_mut(hud) {
        if t.content != text {
            t.content = text;
        }
        if t.max_width != room {
            t.max_width = room;
        }
        if t.size_px != LETTERS * zoom {
            t.size_px = LETTERS * zoom;
        }
        let (at, offset) = (Vec2::ZERO, zoom * Vec2::new(MARGIN, top));
        let space = TextSpace::Pinned { at, offset };
        if t.space != space {
            t.space = space;
        }
        if t.color != ink || t.shadows.is_empty() {
            t.color = ink;
            t.shadows = background::halo(ink);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::when;

    #[test]
    fn a_time_is_said_in_the_unit_it_is_read_best_in() {
        for (ps, said) in [
            (0.0, "0 ps"),
            (0.02, "20 fs"),
            (f64::from(0.001_f32) * 1000.0, "1 ps"),
            (f64::from(100.00001_f32), "100 ps"),
            (12_345.678, "12.3457 ns"),
            (2_500_000.0, "2.5 µs"),
            (-5.0, "-5 ps"),
        ] {
            assert_eq!(when(ps), said);
        }
    }
}
