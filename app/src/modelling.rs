//! What is drawn made into a 3D model for other programs ([`gizmol_core::solid`]), of what a view shows
//! but by itself: no window need have drawn it.

use std::sync::Arc;

use gizmol_core::cartoon;
use gizmol_core::polymer::Polymer;
use gizmol_core::scene::Plan;
use gizmol_core::secondary;
use gizmol_core::solid::{self, Lines, Model, Piece};
use gizmol_core::surface;
use gizmol_core::Trajectory;

use crate::contours::{self, Net};
use crate::draw;
use crate::measuring;
use crate::skin;

/// What is drawn, for a model to be made of it.
pub struct Drawn {
    pub trajectory: Arc<Trajectory>,
    pub polymer: Polymer,
    pub bonds: Vec<(u32, u32)>,
    pub plan: Arc<Plan>,
    pub frame: usize,
    /// What it is about: where its numbers are exact.
    pub centre: [f64; 3],
    /// The surfaces, and how much each hides.
    pub skins: Vec<(skin::Wanted, f32)>,
    /// What is drawn of the maps, and their names.
    pub maps: Vec<(contours::Wanted, String)>,
}

impl Drawn {
    /// Makes the model of it, or says why there is none.
    pub async fn model(&self) -> Result<Model, String> {
        let (t, polymer, plan) = (&*self.trajectory, &self.polymer, &*self.plan);
        measuring::have_frame(t, self.frame).await;
        let shapes = plan.shapes(t, &self.bonds, polymer, self.frame, self.centre);
        let colours = plan.atom_colours(t, polymer);
        let mut pieces = solid::balls_and_sticks(plan, &shapes, &colours)?;
        pieces.extend(self.ribbons());
        let wanted: Vec<_> = self.skins.iter().map(|(wanted, _)| wanted).collect();
        let surfaces = skin::bare(
            &wanted,
            |of| surface::spheres(t, &of.round, of.frame),
            |paint| paint.colouring.surface(t, polymer),
            draw::spacing_for(t.elements.len()),
        );
        let surfaces = surfaces.await.into_iter();
        for (((mesh, colours), skin), (_, opacity)) in surfaces.zip(&plan.surfaces).zip(&self.skins)
        {
            pieces.push(Piece {
                name: format!("{}, surface", plan.said(skin.part)),
                mesh,
                colours,
                opacity: *opacity,
            });
        }
        let mut lines = Vec::new();
        for (wanted, name) in &self.maps {
            let name = name.clone();
            match contours::net(wanted, self.centre).await.0 {
                Net::Surface(mesh) => pieces.push(Piece {
                    name,
                    colours: vec![wanted.colour; mesh.positions.len()],
                    mesh,
                    opacity: draw::opacity(wanted.is_seen_through()),
                }),
                Net::Lines(ends) => lines.push(Lines {
                    name,
                    lines: ends,
                    colour: wanted.colour,
                }),
            }
        }
        Ok(Model {
            pieces,
            lines,
            centre: self.centre,
        })
    }

    fn ribbons(&self) -> Vec<Piece> {
        let (t, polymer, plan) = (&*self.trajectory, &self.polymer, &*self.plan);
        let drawn: Vec<bool> = plan.ribbons.iter().map(Option::is_some).collect();
        if !drawn.contains(&true) {
            return Vec::new();
        }
        let structure = secondary::assign(t, polymer, self.frame);
        let resolution = draw::resolution_for(polymer.ribbon_size());
        let mesh = cartoon::ribbons(
            t,
            polymer,
            &structure,
            &drawn,
            self.frame,
            self.centre,
            resolution,
        );
        solid::ribbons(plan, &mesh, &plan.residue_colours(t, polymer, &structure))
    }
}
