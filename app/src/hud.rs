//! The text in the corner: what is shown, where in the trajectory, a picture's progress, the atoms
//! picked and what they measure, the residue under the pointer in the sequence panel, what went
//! wrong, what the mouse does.

use gizmo::prelude::*;
use gizmo::renderer::components::Text;
use gizmol_core::measure::{self, Measure};
use gizmol_core::scene::Role;
use gizmol_core::select::Selection;

use crate::background;
use crate::controls;
use crate::parts;
use crate::sequence;
use crate::view::View;
use crate::widgets::shortened;

/// The room left beside the text, pixels.
pub const MARGIN: f32 = 16.0;

/// The text for `view`.
pub fn text(world: &World, view: &View) -> String {
    let t = &view.trajectory;
    let n = t.frames.len();
    let mut lines = Vec::new();

    let (style, colouring) = view.scene.look();
    let mut head = format!(
        "{} · {} atoms · {} bonds · {}, {} colours",
        view.models().names(),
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
        // Of several structures it is each one's, one after another.
        lines.push(match t.structures.len() {
            0 | 1 => comment.clone(),
            _ => shortened(comment, (100, 40)),
        });
    }
    let models = view.models().each();
    let several = models.len() > 1;
    let first = &models[0].called;
    lines.extend(models.iter().filter_map(|model| model.laid_out(first)));
    if view.models().are_superposed() {
        lines.push("M: the structures where their files have them".into());
    }
    let goes_on = view.assembled();
    for (k, model) in models.iter().enumerate() {
        let of = |line: String| match several {
            true => format!("{}: {line}", model.called),
            false => line,
        };
        lines.extend(model.assembly_shown(k == goes_on).map(of));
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
            shortened_for_a_line(&said(Role::Site))
        ));
    }
    // What is hidden of it.
    let hidden = said(Role::Hidden);
    if !hidden.is_empty() {
        let hidden = shortened_for_a_line(&hidden);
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
            "selected: {} · {}, {} · {}, {} colours · Esc: nothing",
            shortened_for_a_line(found.of.text()),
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
    for model in models {
        if let Some(error) = model.error() {
            let what = if several {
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
    lines.push(controls::MOUSE.to_string());
    lines.join("\n")
}

/// A selection's `text` as a line of this has room for it.
fn shortened_for_a_line(text: &str) -> String {
    shortened(text, (50, 20))
}

/// Writes `text` into the entity's [`Text`], in `ink`, if either changed.
pub fn show(world: &mut World, hud: Entity, text: String, ink: Vec4) {
    let room = world.get_resource::<gizmo::core::window::WindowInfo>();
    let beside = if parts::is_shown(world) {
        parts::WIDTH
    } else {
        0.0
    };
    let room = room.map(|w| (w.width - beside - 2.0 * MARGIN).max(MARGIN));
    if let Some(mut t) = world.query_mut::<&mut Text>().get_mut(hud) {
        if t.content != text {
            t.content = text;
        }
        if t.max_width != room {
            t.max_width = room;
        }
        if t.color != ink || t.shadows.is_empty() {
            t.color = ink;
            t.shadows = background::halo(ink);
        }
    }
}
