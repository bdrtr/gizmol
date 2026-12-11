//! What is behind the molecule, and the light it is seen in: a figure's white is the paper's, and
//! its colours are the ones the colouring says.
//!
//! So the engine's finish for a game's picture is off ([`plain`]): its film curve turned the orange
//! of a chain yellow and white grey, its glow spilled from whatever is pale, its corners were
//! darker and a haze of sunlight lay over it all.

use gizmo::prelude::*;
use gizmo::renderer::components::TextShadow;
use gizmo::renderer::gpu_types::TonemapCurve;
use gizmo::renderer::{Fog, Renderer};

/// The camera's exposure: an atom facing the light is seen in the colour it was given, where that
/// is neither black nor white.
pub const EXPOSURE: f32 = 1.2;

/// What is drawn behind the molecule.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Background {
    /// Dark grey: easy on the eye, and every colouring tells from it.
    #[default]
    Grey,
    /// White, for paper.
    White,
    /// Black, for a projector.
    Black,
}

impl Background {
    /// Every background, in the order B steps through them.
    pub const ALL: [Background; 3] = [Background::Grey, Background::White, Background::Black];

    /// Its name.
    pub fn name(self) -> &'static str {
        match self {
            Background::Grey => "grey",
            Background::White => "white",
            Background::Black => "black",
        }
    }

    /// The one after it, the first after the last.
    pub fn next(self) -> Background {
        let at = Self::ALL.iter().position(|&b| b == self).unwrap_or(0);
        Self::ALL[(at + 1) % Self::ALL.len()]
    }

    /// What the camera clears the frame to, for it to come out this colour.
    pub fn clear(self) -> Vec3 {
        let light: f32 = match self {
            Background::Grey => 0.05,
            Background::White => 1.0,
            Background::Black => 0.0,
        };
        Vec3::splat(light / EXPOSURE)
    }

    /// The colour of text written on it, linear.
    pub fn ink(self) -> Vec4 {
        match self {
            Background::White => Vec4::new(0.02, 0.02, 0.02, 1.0),
            Background::Grey | Background::Black => Vec4::ONE,
        }
    }
}

/// What is drawn around text in `ink`, so that it is read over a molecule of any colour: the other
/// end of the scale, close about each letter.
pub fn halo(ink: Vec4) -> Vec<TextShadow> {
    let dark_ink = ink.x < 0.5;
    let halo = Vec4::splat(if dark_ink { 1.0 } else { 0.0 });
    let halo = TextShadow::new(Vec2::ZERO, 3.0, Vec4::new(halo.x, halo.y, halo.z, 1.0));
    vec![halo; 3]
}

/// Has `renderer` show colours as they are given, and nothing between the molecule and the eye.
pub fn plain(renderer: &mut Renderer) {
    renderer.tonemap_curve = TonemapCurve::None;
    renderer.bloom_intensity = 0.0;
    renderer.vignette_intensity = 0.0;
    renderer.chromatic_aberration = 0.0;
    renderer.film_grain_intensity = 0.0;
    // The sun's shafts in the air.
    renderer.volumetric = None;
    // A landscape's fog, thicker the lower one is: from below it hid a molecule in a pale grey.
    renderer.fog = Some(Fog::new([0.0; 3], 0.0));
}

/// The picture with nothing behind it, from the same one drawn on black and on white: what shows
/// of the background in each pixel is how see-through it is, and the rest is its colour. Laid on
/// black or on white, it is the one drawn there.
pub fn cut_out(black: &image::RgbaImage, white: &image::RgbaImage) -> image::RgbaImage {
    let linear: Vec<f32> = (0..=255)
        .map(|c| crate::draw::linear(c as f32 / 255.0))
        .collect();
    image::RgbaImage::from_fn(black.width(), black.height(), |x, y| {
        let light = |picture: &image::RgbaImage| {
            let image::Rgba([r, g, b, _]) = *picture.get_pixel(x, y);
            [r, g, b].map(|c| linear[c as usize])
        };
        let (on_black, on_white) = (light(black), light(white));
        // What the three channels say differs only by rounding, and by light past white.
        let shown: f32 = (0..3).map(|k| on_white[k] - on_black[k]).sum::<f32>() / 3.0;
        let opacity = (1.0 - shown).clamp(0.0, 1.0);
        // Less than a step of the file's: nothing there.
        if opacity < 0.5 / 255.0 {
            return image::Rgba([0; 4]);
        }
        let [r, g, b] = on_black.map(|c| to_byte((c / opacity).min(1.0)));
        image::Rgba([r, g, b, (opacity * 255.0).round() as u8])
    })
}

/// Linear light as a PNG's sRGB byte.
fn to_byte(light: f32) -> u8 {
    let encoded = if light <= 0.003_130_8 {
        light * 12.92
    } else {
        1.055 * light.powf(1.0 / 2.4) - 0.055
    };
    (encoded * 255.0).round() as u8
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_backgrounds_go_round() {
        let mut seen = vec![Background::default()];
        for _ in 1..Background::ALL.len() {
            seen.push(seen[seen.len() - 1].next());
        }
        assert_eq!(seen, Background::ALL);
        assert_eq!(Background::Black.next(), Background::Grey);
    }

    /// A colour laid over a background in linear light, as the engine blends it and as a page that
    /// blends so shows the cut-out.
    fn over(colour: [f32; 3], opacity: f32, behind: f32) -> image::Rgba<u8> {
        let [r, g, b] = colour.map(|c| to_byte(c * opacity + behind * (1.0 - opacity)));
        image::Rgba([r, g, b, 255])
    }

    #[test]
    fn a_cut_out_has_the_colour_and_how_see_through_it_is() {
        // Solid, an edge, a surface seen through, nothing; a highlight; black.
        let drawn = [
            ([0.8, 0.1, 0.1], 1.0),
            ([0.8, 0.1, 0.1], 0.5),
            ([0.2, 0.5, 0.9], 0.4),
            ([0.0; 3], 0.0),
            ([1.0; 3], 1.0),
            ([0.0; 3], 1.0),
        ];
        let picture = |behind: f32| {
            image::RgbaImage::from_fn(drawn.len() as u32, 1, |x, _| {
                let (colour, opacity) = drawn[x as usize];
                over(colour, opacity, behind)
            })
        };
        let cut = cut_out(&picture(0.0), &picture(1.0));
        for (pixel, (colour, opacity)) in cut.pixels().zip(drawn) {
            let image::Rgba([r, g, b, a]) = *pixel;
            assert!((f32::from(a) - opacity * 255.0).abs() <= 2.0, "{pixel:?}");
            if opacity > 0.0 {
                for (got, want) in [r, g, b].into_iter().zip(colour.map(to_byte)) {
                    assert!(got.abs_diff(want) <= 4, "{pixel:?} for {colour:?}");
                }
            }
        }
        assert_eq!(cut.get_pixel(3, 0).0, [0; 4]);
    }
}
