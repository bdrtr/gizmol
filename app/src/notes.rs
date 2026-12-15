//! What is written on the molecule: the names of residues and atoms, and the measurements that
//! stay, each with its dashed line; and the contacts, dashed too. The names are over everything, upright and of one size however
//! far they are; the dashes are in the molecule, and go behind what is in front of them.

use gizmo::prelude::*;
use gizmo::renderer::components::{Text, TextAnchor, TextSpace};
use gizmo::renderer::text::FontId;
use gizmol_core::contacts::{self, Contact, Shares};
use gizmol_core::notes::{self, dashes, Drawn, Spread};
use gizmol_core::scene::Plan;
use gizmol_core::style::Stick;
use gizmol_core::Trajectory;

use crate::background;
use crate::draw::{opaque, stick_copy};
use crate::widgets;

/// The size of what is written, pixels in a window.
pub const LETTERS: f32 = 18.0;
/// The room a text takes, in that size: for each of its characters, and from a line to the next.
pub const ROOM: (f32, f32) = (0.58, 1.15);
/// A dash's thickness, Å: under half a stick's.
const DASH: f32 = 0.045;
/// A contact's, which is looked for among balls and sticks.
const CONTACT: f32 = 0.07;

/// What is written on the molecule: the dashes' set, and a text for each name and value.
pub struct Notes {
    font: FontId,
    dashes: Entity,
    texts: Vec<Entity>,
    /// What is written, and where, relative to what is drawn at the origin.
    written: Vec<(String, Vec3)>,
    /// Where each goes in the window, beside another.
    spread: Spread,
}

impl Notes {
    /// Nothing written.
    pub fn new(world: &mut World, font: FontId) -> Notes {
        let dashes = world.spawn_bundle((
            Transform::new(Vec3::ZERO),
            GlobalTransform::default(),
            MeshSource("cylinder".into()),
            // White: each dash's colour multiplies it.
            MaterialDesc::new().with_unlit(Vec4::ONE),
            MeshRenderer::new(),
            MeshInstances::default(),
        ));
        Notes {
            font,
            dashes,
            texts: Vec::new(),
            written: Vec::new(),
            spread: Spread::default(),
        }
    }

    /// The dashes' set, for the self-test.
    pub fn dashes(&self) -> Entity {
        self.dashes
    }

    /// What is written, and where, relative to what is drawn at the origin.
    pub fn written(&self) -> &[(String, Vec3)] {
        &self.written
    }

    /// Takes in what `plan` writes on `trajectory` in frame `frame`, with `origin` at the origin,
    /// and draws the dashes of the measurements that are `on`, in `ink`, and of `contacts`, each in
    /// its kind's colour; beside these, in how much of the run each is there, where `shares` says.
    pub fn take_in(
        &mut self,
        world: &mut World,
        (trajectory, plan): (&Trajectory, &Plan),
        (on, contacts, shares): (impl Iterator<Item = bool>, &[Contact], Option<&Shares>),
        (frame, origin): (usize, [f64; 3]),
        ink: Vec4,
    ) {
        let now = trajectory.frames.at(frame);
        let positions = &now.positions[..];
        let place = |p: [f64; 3]| [0, 1, 2].map(|k| (p[k] - origin[k]) as f32);
        self.written.clear();
        let line = |&[from, to]: &[[f64; 3]; 2], radius: f32, colour: Vec4| {
            let dash = Stick {
                atom: 0,
                from: place(from),
                to: place(to),
                radius,
            };
            stick_copy(&dash).with_color(colour.truncate())
        };
        let drawn = contacts.iter().take(contacts::MOST);
        let mut lines: Vec<CompactInstance> = drawn
            .flat_map(|contact| {
                let [from, to] = contact.ends(positions);
                let colour = opaque(contact.kind.colour());
                let dashes = dashes(from, to).into_iter();
                dashes.map(move |dash| line(&dash, CONTACT, colour))
            })
            .collect();
        let measures = plan.measures.iter().zip(on).filter(|(_, on)| *on);
        for atoms in measures.filter_map(|(atoms, _)| atoms.as_ref().ok()) {
            let [points, exactly] = [positions, now.exact()].map(|positions| {
                let points = atoms.iter().map(|&a| positions[a as usize]);
                points.collect::<Vec<[f64; 3]>>()
            });
            let Some(drawn) = Drawn::of(&points, &exactly) else {
                continue;
            };
            lines.extend(drawn.dashes.iter().map(|dash| line(dash, DASH, ink)));
            self.written.push((drawn.value, place(drawn.at).into()));
        }
        let seen = &contacts[..contacts.len().min(contacts::MOST)];
        let said = shares.map_or(Vec::new(), |shares| shares.said(seen));
        let said = said
            .into_iter()
            .take(notes::MOST)
            .map(|(k, text)| (text, place(seen[k].middle(positions)).into()));
        self.written.extend(said);
        // After the values, which have less room to move.
        let labels = plan.labels.iter().map(|label| {
            let at = Vec3::from(place(label.place(positions)));
            (label.text.clone(), at)
        });
        // (not that of a molecule that is in another frame)
        self.written.extend(labels.filter(|(_, at)| at.is_finite()));
        world.add_component(self.dashes, MeshInstances::compact(lines));
    }

    /// Writes it where it is in the window now, in `ink`, `scale` times as large as in a window whose
    /// other texts are as large as usual.
    pub fn show(&mut self, world: &mut World, ink: Vec4, scale: f32) {
        while self.texts.len() < self.written.len() {
            let text = Text::screen("", self.font, LETTERS, Vec2::ZERO);
            let text = text.with_anchor(TextAnchor::Center);
            self.texts.push(world.spawn_bundle((text,)));
        }
        // In the window's pixels, as the places are; and in the text's, which the engine makes as
        // much larger as the screen is dense.
        let letters = LETTERS * scale * widgets::scale(world);
        let size = LETTERS * scale * widgets::zoom(world);
        let written = self.written.iter().map(|(text, at)| {
            let place = gizmo::pointer::world_to_screen(world, *at);
            let width = ROOM.0 * text.chars().count() as f32;
            (place.map(Vec2::into), [width * letters, ROOM.1 * letters])
        });
        let places = self.spread.over(&written.collect::<Vec<_>>());
        let mut texts = world.query_mut::<&mut Text>();
        for (k, &entity) in self.texts.iter().enumerate() {
            let Some(mut text) = texts.get_mut(entity) else {
                continue;
            };
            let place = places.get(k).copied().flatten();
            let content = place.map_or("", |_| self.written[k].0.as_str());
            if text.content != content {
                text.content = content.into();
            }
            let Some(position) = place.map(Vec2::from) else {
                continue;
            };
            let space = TextSpace::Screen { position };
            if text.space != space {
                text.space = space;
            }
            if text.color != ink || text.size_px != size {
                (text.color, text.size_px) = (ink, size);
                text.shadows = background::halo(ink);
                (text.shadows.iter_mut()).for_each(|s| s.blur *= size / LETTERS);
            }
        }
    }
}
