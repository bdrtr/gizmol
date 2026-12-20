//! Whether the colours that say something are told apart, also by those who do not see red from green:
//! about one man in twelve. Tests alone: a colour changed by hand is held to this.
//!
//! What such an eye sees is worked out as G. M. Machado, M. M. Oliveira and L. A. F. Fernandes do ("A
//! physiologically-based model for simulation of color vision deficiency", IEEE Trans. Vis. Comput.
//! Graph. 15, 2009), for one without red's cones and one without green's; how far apart two colours
//! are, as the distance in OKLab (B. Ottosson, 2020), a hundredth of black to white being 1.

use crate::colour::{along_chain, hydrophobicity, on_scale, CHAINS, CONFIDENCES, DNA, RNA};
use crate::contacts::Kind as Contact;
use crate::contour::{Contour, Shape};
use crate::map::{Kind, Unit};
use crate::secondary::Secondary;
use crate::values::UNKNOWN;
use crate::Element;

type Colour = [f32; 3];
type Matrix = [[f32; 3]; 3];

/// Colours are told apart from this distance on: less, and two of them beside each other look alike.
const APART: f32 = 8.0;
/// For an eye that has all its cones it is more: it expects more of a colour.
const PLAINLY_APART: f32 = 12.0;

/// Every eye's: all three kinds of cones, without red's, and without green's.
const EYES: [(&str, Matrix); 3] = [
    ("whole", [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
    (
        "without red's cones",
        [
            [0.152286, 1.052583, -0.204868],
            [0.114503, 0.786281, 0.099216],
            [-0.003882, -0.048116, 1.051998],
        ],
    ),
    (
        "without green's cones",
        [
            [0.367322, 0.860646, -0.227968],
            [0.280085, 0.672501, 0.047413],
            [-0.011820, 0.042940, 0.968881],
        ],
    ),
];

const CONES: Matrix = [
    [0.412_221_46, 0.536_332_55, 0.051_445_995],
    [0.211_903_5, 0.680_699_5, 0.107_396_96],
    [0.088_302_46, 0.281_718_85, 0.629_978_7],
];
const LAB: Matrix = [
    [0.210_454_26, 0.793_617_8, -0.004_072_047],
    [1.977_998_5, -2.428_592_2, 0.450_593_7],
    [0.025_904_037, 0.782_771_77, -0.808_675_77],
];

fn times(matrix: &Matrix, v: Colour) -> Colour {
    matrix.map(|row| row[0] * v[0] + row[1] * v[1] + row[2] * v[2])
}

/// `colour` in OKLab, as `eye` sees it.
fn seen(colour: Colour, eye: &Matrix) -> Colour {
    let linear = colour.map(|c| match c <= 0.04045 {
        true => c / 12.92,
        false => ((c + 0.055) / 1.055).powf(2.4),
    });
    let shown = times(eye, linear).map(|c| c.clamp(0.0, 1.0));
    times(&LAB, times(&CONES, shown).map(f32::cbrt))
}

fn distance(a: Colour, b: Colour, eye: &Matrix) -> f32 {
    let (a, b) = (seen(a, eye), seen(b, eye));
    let squares = (0..3).map(|k| (a[k] - b[k]).powi(2));
    100.0 * squares.sum::<f32>().sqrt()
}

/// Every two of `colours`, which are of `what`, are told apart by every eye.
fn all_apart(what: &str, colours: &[Colour]) {
    for (i, &a) in colours.iter().enumerate() {
        for (j, &b) in colours.iter().enumerate().skip(i + 1) {
            for (k, (name, eye)) in EYES.iter().enumerate() {
                let least = if k == 0 { PLAINLY_APART } else { APART };
                let far = distance(a, b, eye);
                assert!(
                    far >= least,
                    "{what}: the {i}th and the {j}th are {far:.1} apart to an eye {name}"
                );
            }
        }
    }
}

#[test]
fn colours_that_say_something_are_told_apart_by_every_eye() {
    all_apart("chains", &CHAINS);
    // (and what is in no domain from every domain, which take the chains' colours)
    let mut domains = CHAINS.to_vec();
    domains.push(crate::colour::OUTSIDE);
    all_apart("domains", &domains);
    // (to other elements one looks closer, or has their names written)
    let sulphur = Element::from_number(16).expect("sulphur");
    let elements = [Element::C, Element::N, Element::O, sulphur, Element::P];
    all_apart("elements", &elements.map(Element::color));
    let [helix, sheet, coil] = [Secondary::Helix, Secondary::Sheet, Secondary::Coil];
    let structure = [helix, sheet, coil].map(Secondary::colour);
    all_apart("structure", &structure);
    all_apart("nucleic acids", &[DNA, RNA, Secondary::Coil.colour()]);
    all_apart("confidence", &CONFIDENCES.map(|(_, colour)| colour));
    all_apart("contacts", &Contact::ALL.map(Contact::colour));
    all_apart("a scale", &[0.0, 0.5, 1.0, 1.5, 2.0].map(on_scale));
    // (one that says there is no value is taken for none of them)
    for along in (0..=40).map(|k| k as f32 / 20.0) {
        all_apart("a value and none", &[UNKNOWN, on_scale(along)]);
    }
    let steps = [0.0, 0.25, 0.5, 0.75, 1.0].map(hydrophobicity::along);
    all_apart("hydrophobicity", &steps);
    use crate::bead::{Kind, Size};
    let kinds = [
        None,
        Some(Kind::Apolar),
        Some(Kind::Intermediate),
        Some(Kind::Polar),
        Some(Kind::Positive),
    ];
    let kinds =
        kinds
            .into_iter()
            .chain([Some(Kind::Negative), Some(Kind::Halogen), Some(Kind::Water)]);
    let bead = |kind| {
        crate::Bead {
            size: Size::Regular,
            kind,
        }
        .color()
    };
    all_apart("beads", &kinds.map(bead).collect::<Vec<_>>());
}

#[test]
fn a_maps_two_signs_are_told_apart_by_every_eye() {
    let kinds = [
        Kind::Crystal,
        Kind::Volume,
        Kind::Orbital,
        Kind::Electrons,
        Kind::Potential(Unit::Thermal),
        Kind::Presence { is_water: true },
        Kind::Room,
    ];
    for kind in kinds {
        for both in [false, true] {
            let contour = Contour {
                level: 1.0,
                both,
                shape: Shape::Surface,
                near: None,
                scale: None,
                on: true,
            };
            all_apart(contour.name(kind), &contour.colours(kind));
        }
    }
}

#[test]
fn a_quarter_of_a_chain_is_told_apart_by_every_eye() {
    const STEPS: usize = 40;
    let colours: Vec<Colour> = (0..=STEPS)
        .map(|k| along_chain(k as f32 / STEPS as f32))
        .collect();
    for k in STEPS / 4..=STEPS {
        for &near in &colours[..=k - STEPS / 4] {
            let far = EYES.map(|(_, eye)| distance(near, colours[k], &eye));
            assert!(
                far.iter().all(|&far| far >= APART),
                "up to step {k}: {far:?}"
            );
        }
    }
}

#[test]
fn what_is_worked_out_is_what_is_published() {
    // White and black are a hundred apart, a colour from itself is not, and the red and the green of
    // Tableau 10 are one colour without green's cones.
    let (white, black) = ([1.0; 3], [0.0; 3]);
    let without_green = &EYES[2].1;
    assert!((distance(white, black, &EYES[0].1) - 100.0).abs() < 0.01);
    assert_eq!(distance(white, white, without_green), 0.0);
    let [red, green] =
        [[0xE1, 0x57, 0x59], [0x59, 0xA1, 0x4F]].map(|c| c.map(|c| c as f32 / 255.0));
    assert!(distance(red, green, &EYES[0].1) > 25.0);
    assert!(distance(red, green, without_green) < 1.0);
}
