//! How a drawing is finished: the light it is seen in, lines round what stands in front of something
//! else, and how what is far fades. A figure is often better for less light and more line than a screen.

use gizmo::prelude::*;
use gizmo::renderer::outline::Outline;
use gizmo::renderer::ssao::{SSAO_DEFAULT_BIAS, SSAO_DEFAULT_RADIUS};
use gizmo::renderer::{Fog, Renderer, Sky};

use crate::background::EXPOSURE;
use crate::view::View;

/// The light a molecule is seen in.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Light {
    /// A lamp just above and beside the eye: round things are round, and shine a little.
    #[default]
    Standard,
    /// From all around, as on an overcast day: what stands out is light, and what lies deep is dark
    /// ([`gizmol_core::sky`]).
    Soft,
    /// None: each colour as the colouring has it. With [outlines](Finish::outlined), a drawing.
    Flat,
}

impl Light {
    /// Every light, in the order 9 steps through them.
    pub const ALL: [Light; 3] = [Light::Standard, Light::Soft, Light::Flat];

    /// Its name, on the command line and in a session.
    pub fn name(self) -> &'static str {
        match self {
            Light::Standard => "standard",
            Light::Soft => "soft",
            Light::Flat => "flat",
        }
    }

    /// What it is, for the menu.
    pub fn describe(self) -> &'static str {
        match self {
            Light::Standard => "standard, a lamp's",
            Light::Soft => "soft, from all around",
            Light::Flat => "flat, the colours alone",
        }
    }

    /// The one called `name`.
    pub fn named(name: &str) -> Result<Light, String> {
        let light = Light::ALL.into_iter().find(|light| light.name() == name);
        light.ok_or_else(|| format!("no light {name}: standard, soft or flat"))
    }

    /// The one after it, the first after the last.
    pub fn next(self) -> Light {
        let at = Self::ALL.iter().position(|&l| l == self).unwrap_or(0);
        Self::ALL[(at + 1) % Self::ALL.len()]
    }

    /// How strong the lamp is.
    pub fn lamp(self) -> f32 {
        match self {
            Light::Standard => 3.0,
            Light::Soft => 0.9,
            Light::Flat => 0.0,
        }
    }
}

/// How a drawing is finished.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Finish {
    /// The light.
    pub light: Light,
    /// Whether there are lines round what stands in front of something else.
    pub outlined: bool,
    /// Whether what is far fades into the background.
    pub faded: bool,
}

/// A line's width, pixels of a window [`USUAL`] of them high; as much of any other.
const LINE: f32 = 1.5;
const USUAL: f32 = 800.0;

/// How much nearer than what is behind it something has to end to have a line there, Å: an atom's
/// radius. Two atoms side by side on a surface have none between them.
const STEP: f32 = 1.5;

/// Where what is far fades: from how far behind the front, of all there is from front to back, and how
/// much of the farthest is background.
const FADES: (f32, f32) = (0.15, 0.65);

/// How much of the light is left where none comes from outside.
const LEFT: f32 = 0.22;

/// How much of its colour a place of a surface or a ribbon has, with as much of the light from all
/// around as `open` says ([`gizmol_core::sky`]).
pub fn shade_of_place(open: f32) -> f32 {
    shade(open / 0.9)
}

/// The same of a ball or a stick, which is of one shade all round: one that is out among others has
/// half the light, the rest of its sides being theirs.
pub fn shade_of_ball(open: f32) -> f32 {
    shade(open / 0.6)
}

fn shade(open: f32) -> f32 {
    LEFT + (1.0 - LEFT) * open.min(1.0)
}

/// Sets `renderer` to finish the view in `world` as it says, before each frame.
pub fn set(world: &World, renderer: &mut Renderer) {
    let Some(view) = world.get_resource::<View>() else {
        return;
    };
    let Finish {
        light,
        outlined,
        faded,
    } = Finish {
        light: view.light_drawn(),
        ..view.finish
    };
    let width = LINE * renderer.size.height as f32 / USUAL;
    renderer.outline = outlined.then(|| Outline::new(width.max(1.0), STEP));
    let (front, back) = view.depths;
    renderer.fog = Some(match faded {
        true => {
            let (from, farthest) = FADES;
            let deep = (back - front).max(1.0);
            let from = front + from * deep;
            let gone = from + (back - from) / farthest;
            Fog::linear(
                view.background.clear().to_array(),
                from,
                gone.max(from + 1.0),
            )
        }
        // (none, and not the landscape's: `background::plain`)
        false => Fog::new([0.0; 3], 0.0),
    });
    // What the engine adds to the sky's light, which a colour is not to be brighter for.
    let added = [0.02, 0.02, 0.025];
    let sky = |light: f32| Sky::uniform(added.map(|a| light / EXPOSURE - a));
    renderer.sky = match light {
        Light::Standard => None,
        Light::Soft => Some(sky(0.8)),
        Light::Flat => Some(sky(1.0)),
    };
    if let Some(creases) = renderer.ssao.as_ref() {
        let (radius, bias, strength) = match light {
            Light::Standard => (SSAO_DEFAULT_RADIUS, SSAO_DEFAULT_BIAS, 0.8),
            Light::Soft => (2.0, 0.1, 0.8),
            Light::Flat => (SSAO_DEFAULT_RADIUS, SSAO_DEFAULT_BIAS, 0.0),
        };
        creases.set_shape(&renderer.queue, radius, bias);
        creases.set_strength(&renderer.queue, strength);
    }
}
