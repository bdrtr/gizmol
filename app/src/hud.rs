//! The text in the corner: what is shown, where in the trajectory, a picture's progress, the atoms
//! picked and what they measure, the residue under the pointer in the sequence panel, what went
//! wrong, what the mouse does.

use gizmo::app::hot_data::HotData;
use gizmo::prelude::*;
use gizmo::renderer::components::Text;
use gizmol_core::measure::{self, Measure};
use gizmol_core::scene::Role;
use gizmol_core::select::Selection;
use gizmol_core::Trajectory;

use crate::background;
use crate::controls;
use crate::sequence;
use crate::view::View;

/// The text for `view`.
pub fn text(world: &World, view: &View) -> String {
    let t = &view.trajectory;
    let n = t.frames.len();
    let mut lines = Vec::new();

    let (style, colouring) = view.scene.look();
    let mut head = format!(
        "{} · {} atoms · {} bonds · {}, {} colours",
        view.name,
        t.elements.len(),
        view.bonds.len(),
        style.name(),
        colouring.name()
    );
    if n > 1 {
        let playing = if view.playing { " (playing)" } else { "" };
        head += &format!(" · frame {}/{n}{playing}", view.frame + 1);
    }
    lines.push(head);

    let comment = &t.frames[view.frame].comment;
    if !comment.is_empty() {
        lines.push(comment.clone());
    }
    lines.extend(view.assembly_shown());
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
    if !view.plan.surfaces.is_empty() {
        lines.push(if view.is_behind() {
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
            shortened(&said(Role::Site))
        ));
    }
    // What is hidden of it.
    let hidden = said(Role::Hidden);
    if !hidden.is_empty() {
        let hidden = shortened(&hidden);
        lines.push(format!(
            "hidden: {hidden} · H with nothing selected: all shown"
        ));
    }
    // A picture being drawn, or where the last one went.
    if let Some(notice) = view.notice() {
        lines.push(notice);
    }
    // The atoms picked, numbered as their marks are, and what is measured between them.
    let picked = view.picks.atoms();
    for (k, &atom) in picked.iter().enumerate() {
        lines.push(format!(
            "{}  {}",
            k + 1,
            measure::describe(t, view.frame, atom)
        ));
    }
    let points: Vec<[f64; 3]> = picked
        .iter()
        .map(|&a| t.frames[view.frame].positions[a as usize])
        .collect();
    if let Some(measured) = Measure::of(&points) {
        lines.push(measured.to_string());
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
            "selected: {} · {}, {} · {}, {} colours · Esc: nothing",
            shortened(found.of.text()),
            count(found.set.residues, "residue"),
            count(atoms, "atom"),
            style.name(),
            colouring.name()
        ));
    }
    // The residue under the pointer in the sequence panel.
    if let Some(residue) = sequence::hovered(world, view) {
        lines.push(format!("sequence: {residue} · click: pick · drag: select"));
    }
    let mut missing: Vec<&str> = t
        .elements
        .iter()
        .filter(|e| !e.has_data())
        .map(|e| e.symbol())
        .collect();
    missing.sort_unstable();
    missing.dedup();
    if !missing.is_empty() {
        lines.push(format!(
            "{}: a radius or colour is not in the element table; stand-ins are drawn",
            missing.join(", ")
        ));
    }
    let refused = world
        .get_resource::<HotData<Trajectory>>()
        .and_then(|d| d.error().map(str::to_owned));
    if let Some(error) = refused {
        lines.push(format!(
            "the file was refused; showing what was last read:\n{error}"
        ));
    }
    if !view.shows_a_file() {
        lines.push("an example · open a file: O · or type an identifier above: 4HHB".to_string());
    }
    lines.push(controls::MOUSE.to_string());
    lines.join("\n")
}

/// `text`, its middle left out where it is longer than a line has room for.
fn shortened(text: &str) -> String {
    const ENDS: (usize, usize) = (50, 20);
    let letters: Vec<char> = text.chars().collect();
    if letters.len() <= ENDS.0 + ENDS.1 {
        return text.into();
    }
    let first: String = letters[..ENDS.0].iter().collect();
    let last: String = letters[letters.len() - ENDS.1..].iter().collect();
    format!("{first} … {last}")
}

/// Writes `text` into the entity's [`Text`], in `ink`, if either changed.
pub fn show(world: &mut World, hud: Entity, text: String, ink: Vec4) {
    if let Some(mut t) = world.query_mut::<&mut Text>().get_mut(hud) {
        if t.content != text {
            t.content = text;
        }
        if t.color != ink || t.shadows.is_empty() {
            t.color = ink;
            t.shadows = background::halo(ink);
        }
    }
}
