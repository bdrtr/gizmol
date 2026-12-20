//! Several structures as one system: their atoms one structure after another, each structure told
//! apart by [`Trajectory::structures`]. What draws, selects and measures one then does several, and
//! nothing that goes by distance — a bond, a hydrogen bond, a chain, a surface — joins two.

use std::sync::Arc;

use crate::assembly::Operation;
use crate::crystal::Neighbour;
use crate::frames::Frames;
use crate::model::{Stretch, Structure};
use crate::secondary::Span;
use crate::{AtomLabel, Frame, Trajectory};

impl Trajectory {
    /// Each of `several` moved by its operation, as one system. One with fewer frames than another
    /// stays in its last while that goes on. Two of one name are told apart by a number after it:
    /// `run`, `run-2`. An atom keeps the number its own file has it under
    /// ([`number_of`](Self::number_of)); the assemblies their files state are left out.
    ///
    /// # Panics
    ///
    /// If there are none.
    pub fn together(several: &[(&Trajectory, Operation)]) -> Trajectory {
        assert!(!several.is_empty(), "a system of no structures");
        let each = || several.iter().map(|(t, _)| *t);
        let mut structures: Vec<Structure> = Vec::new();
        let mut secondary: Vec<Span> = Vec::new();
        let mut proteins: Vec<Stretch> = Vec::new();
        let mut domains: Vec<crate::domains::Domain> = Vec::new();
        for domain in each().flat_map(|t| &t.domains) {
            if !domains.contains(domain) {
                domains.push(domain.clone());
            }
        }
        let mut known: Vec<std::sync::Arc<crate::features::Known>> = Vec::new();
        for of in each().flat_map(|t| &t.known) {
            if !known.iter().any(|k| k.accession == of.accession) {
                known.push(of.clone());
            }
        }
        let mut bonds = Vec::new();
        let mut orders = std::collections::BTreeMap::new();
        let mut start = 0u32;
        for t in each() {
            let moved = |(a, b): (u32, u32)| (start + a, start + b);
            bonds.extend(t.bonds.iter().copied().map(moved));
            orders.extend(t.orders.iter().map(|(&bond, &order)| (moved(bond), order)));
            let first = structures.len();
            proteins.extend(t.proteins.iter().map(|stretch| Stretch {
                structure: first + stretch.structure,
                ..stretch.clone()
            }));
            secondary.extend(t.secondary.iter().map(|span| Span {
                structure: first + span.structure,
                ..span.clone()
            }));
            let unnamed = || {
                vec![Structure {
                    name: String::new(),
                    atoms: 0..t.elements.len() as u32,
                    states_bonds: t.states_bonds,
                    confidence: t.confidence,
                    run: None,
                }]
            };
            let own = match t.structures.is_empty() {
                true => unnamed(),
                false => t.structures.clone(),
            };
            for structure in own {
                let others = || structures.iter().map(|s| &s.name);
                let taken = |name: &str| others().any(|other| other.eq_ignore_ascii_case(name));
                let name = free_name(&structure.name, taken);
                structures.push(Structure {
                    name,
                    atoms: start + structure.atoms.start..start + structure.atoms.end,
                    states_bonds: structure.states_bonds,
                    confidence: structure.confidence,
                    run: structure.run,
                });
            }
            start += t.elements.len() as u32;
        }
        let from: Vec<Frames> = each().map(|t| t.frames.clone()).collect();
        let count = from.iter().map(Frames::count).max().unwrap_or(1);
        let placed = several.iter().map(|(t, o)| (t.frames.clone(), *o));
        let placed: Vec<(Frames, Operation)> = placed.collect();
        let frames = Frames::made(&from, count, move |k| {
            let own = placed.iter().map(|(of, _)| of.once(k.min(of.count() - 1)));
            let own: Vec<Arc<Frame>> = own.collect::<Result<_, _>>()?;
            let comments = own.iter().map(|f| f.comment.as_str());
            let comments: Vec<&str> = comments.filter(|c| !c.is_empty()).collect();
            let all = |of: fn(&Frame) -> &[[f64; 3]]| {
                let each = own.iter().zip(&placed);
                let each = each.flat_map(|(frame, (_, operation))| {
                    of(frame).iter().map(|p| operation.apply(*p))
                });
                each.collect()
            };
            let smoothed = own.iter().any(|frame| frame.unsmoothed.is_some());
            Ok(Frame {
                comment: comments.join(" | "),
                positions: all(|frame| &frame.positions),
                unsmoothed: smoothed.then(|| all(Frame::exact)),
                time: own.iter().find_map(|frame| frame.time),
                // (one that was laid over another took its box's place with it)
                cell: own
                    .iter()
                    .zip(&placed)
                    .find_map(|(f, (_, o))| f.cell.filter(|_| *o == Operation::IDENTITY)),
            })
        });
        let some_have = |has: &dyn Fn(&Trajectory) -> bool| each().any(has);
        let labels = match some_have(&|t| !t.labels.is_empty()) {
            true => each()
                .flat_map(|t| filled(&t.labels, t, AtomLabel::default()))
                .collect(),
            false => Vec::new(),
        };
        let values =
            |of: fn(&Trajectory) -> &[f32], nothing: f32| match some_have(&|t| !of(t).is_empty()) {
                true => each().flat_map(|t| filled(of(t), t, nothing)).collect(),
                false => Vec::new(),
            };
        let mut start = 0;
        let mut neighbours = Vec::new();
        for t in each() {
            let moved = t.neighbours.iter().map(|n| Neighbour {
                atoms: start + n.atoms.start..start + n.atoms.end,
                symmetry: n.symmetry.clone(),
            });
            neighbours.extend(moved);
            start += t.elements.len() as u32;
        }
        let numbers = |t: &Trajectory| match t.copied.is_empty() {
            true => (0..t.elements.len() as u32).collect(),
            false => t.copied.clone(),
        };
        Trajectory {
            elements: each().flat_map(|t| t.elements.iter().copied()).collect(),
            labels,
            b_factors: values(|t| &t.b_factors, f32::NAN),
            confidence: each().all(|t| t.confidence),
            occupancies: values(|t| &t.occupancies, 1.0),
            alternates: each().map(|t| t.alternates).sum(),
            charges: values(|t| &t.charges, f32::NAN),
            beads: match some_have(&|t| !t.beads.is_empty()) {
                true => each().flat_map(|t| filled(&t.beads, t, None)).collect(),
                false => Vec::new(),
            },
            frames,
            bonds,
            states_bonds: each().all(|t| t.states_bonds),
            orders,
            secondary,
            assemblies: Vec::new(),
            copied: each().flat_map(numbers).collect(),
            structures,
            crystal: None,
            archived: None,
            in_sequence: match some_have(&|t| !t.in_sequence.is_empty()) {
                true => each().flat_map(|t| filled(&t.in_sequence, t, 0)).collect(),
                false => Vec::new(),
            },
            proteins,
            // (of one alone, as its file has its atoms)
            vibrations: match several {
                [(only, _)] => only.vibrations.clone(),
                _ => Vec::new(),
            },
            domains,
            known,
            neighbours,
            values: None,
            fit: None,
            displaced: None,
        }
    }
}

/// What `t`'s file says of each of its atoms, or `nothing` of each where it says none of it.
fn filled<T: Clone>(said: &[T], t: &Trajectory, nothing: T) -> Vec<T> {
    match said.len() == t.elements.len() {
        true => said.to_vec(),
        false => vec![nothing; t.elements.len()],
    }
}

/// `name`, or with the first number after it that is not `taken`: what a structure of several is
/// called, so a selection tells it from the others.
pub fn free_name(name: &str, taken: impl Fn(&str) -> bool) -> String {
    let name = if name.is_empty() { "structure" } else { name };
    if !taken(name) {
        return name.to_string();
    }
    let numbered = (2..).map(|k| format!("{name}-{k}"));
    let mut free = numbered.filter(|name| !taken(name));
    free.next().expect("a free number")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::colour::Colouring;
    use crate::formats::pdb;
    use crate::polymer::Polymer;
    use crate::scene::Scene;
    use crate::secondary;
    use crate::select::{self, Selection};
    use crate::style::Style;
    use crate::{bonds, samples, sequence};

    fn crambin() -> Trajectory {
        let t = pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("crambin reads");
        t.named("1crn")
    }

    /// Crambin twice, the second 0.6 Å aside: every atom of it near enough one of the first to be
    /// bonded, were they one structure.
    fn twice() -> Trajectory {
        let t = crambin();
        let aside = Operation {
            translation: [0.6, 0.0, 0.0],
            ..Operation::IDENTITY
        };
        Trajectory::together(&[(&t, Operation::IDENTITY), (&t, aside)])
    }

    #[test]
    fn two_structures_are_one_system_and_nothing_joins_them() {
        let (one, two) = (crambin(), twice());
        let n = one.elements.len();
        assert_eq!(two.elements.len(), 2 * n);
        let names: Vec<&str> = two.structures.iter().map(|s| s.name.as_str()).collect();
        assert_eq!(names, ["1crn", "1crn-2"]);
        assert_eq!((two.structure_of(n - 1), two.structure_of(n)), (0, 1));
        assert_eq!((two.number_of(0), two.number_of(n)), (1, 1));
        let (a, b) = (
            one.frames.at(0).positions[5],
            two.frames.at(0).positions[n + 5],
        );
        assert_eq!(b, [a[0] + 0.6, a[1], a[2]]);
        // Each one's bonds, chains and helices, as they are alone.
        let own = bonds::of(&one);
        let both = bonds::of(&two);
        assert_eq!(both[..own.len()], own);
        let second = both[own.len()..].iter();
        let back: Vec<(u32, u32)> = second.map(|&(i, j)| (i - n as u32, j - n as u32)).collect();
        assert_eq!(back, own);
        let (p1, p2) = (Polymer::of(&one), Polymer::of(&two));
        assert_eq!((p1.backbones.len(), p2.backbones.len()), (1, 2));
        let chains = sequence::chains(&two, &p2);
        let of: Vec<(usize, &str)> = chains.iter().map(|c| (c.structure, &*c.name)).collect();
        assert_eq!(of, [(0, "A"), (1, "A")]);
        let alone = secondary::assign(&one, &p1, 0);
        let structure = secondary::assign(&two, &p2, 0);
        assert_eq!(structure, [alone[0].clone(), alone[0].clone()]);
        // And as hydrogen bonds show them, with no strand bonded to the other structure's.
        let mut unstated = (one.clone(), two.clone());
        unstated.0.secondary.clear();
        unstated.1.secondary.clear();
        let alone = secondary::assign(&unstated.0, &p1, 0);
        let structure = secondary::assign(&unstated.1, &p2, 0);
        assert_eq!(structure, [alone[0].clone(), alone[0].clone()]);
        // Where only one file states them, the other's are from hydrogen bonds.
        let mut first = two.clone();
        first.secondary.retain(|s| s.structure == 0);
        assert_eq!(secondary::stated(&first), [true, false]);
        let structure = secondary::assign(&first, &p2, 0);
        let stated = secondary::assign(&one, &p1, 0);
        assert_eq!(structure, [stated[0].clone(), alone[0].clone()]);
    }

    #[test]
    fn a_surface_is_round_one_structure() {
        let t = twice();
        let polymer = Polymer::of(&t);
        let scene = Scene::of_all(Style::Surface, Colouring::Structure);
        let plan = scene.plan(&t, &polymer);
        assert_eq!(plan.surfaces.len(), 2);
        let n = t.elements.len() / 2;
        for (skin, own) in plan.surfaces.iter().zip([0..n, n..2 * n]) {
            assert!((0..2 * n).all(|i| skin.round[i] == own.contains(&i)));
        }
        // And each of them a colour.
        let colours = Colouring::Structure.atoms(&t, &polymer);
        let carbon = |from: usize| (from..).find(|&i| t.elements[i] == crate::Element::C);
        let [first, second] = [0, n].map(|from| colours[carbon(from).expect("a carbon")]);
        assert_ne!(first, second);
    }

    #[test]
    fn a_structure_is_selected_by_name_or_place_and_clicks_say_which() {
        let t = twice();
        let polymer = Polymer::of(&t);
        let n = t.elements.len() / 2;
        let atoms = |text: &str| {
            let of = Selection::parse(text).expect(text);
            let atoms = of.atoms(&t, &polymer, 0).unwrap_or_else(|e| panic!("{e}"));
            let chosen = atoms.iter().enumerate().filter(|(_, &a)| a);
            chosen.map(|(i, _)| i).collect::<Vec<usize>>()
        };
        let second: Vec<usize> = (n..2 * n).collect();
        for text in [
            "structure 1crn-2",
            "structure 2",
            "model 2",
            "not structure 1CRN",
        ] {
            assert_eq!(atoms(text), second, "{text}");
        }
        assert_eq!(atoms("structure 1crn*").len(), 2 * n);
        assert_eq!(atoms("chain A").len(), 2 * n);
        assert_eq!(atoms("structure 2 and chains (1)"), second);
        assert_eq!(atoms("chains (structure 2 and 1)"), second);
        let unknown = Selection::parse("structure 4hhb").expect("a selection");
        let unknown = unknown.atoms(&t, &polymer, 0).expect_err("not here");
        assert!(unknown.message.contains("1crn, 1crn-2"), "{unknown}");
        // A click in the second, and one in each.
        let one = select::of_residues(&t, &[n as u32]).expect("a residue");
        assert_eq!(one, "structure 1crn-2 and chain A and 1");
        assert!(atoms(&one).iter().all(|&i| i >= n));
        let both = select::of_residues(&t, &[0, n as u32 + 10]).expect("residues");
        let said = "structure 1crn and chain A and 1 or structure 1crn-2 and chain A and 2";
        assert_eq!(both, said);
        let chains = select::of_chains(&t, &[0, n as u32]).expect("chains");
        let said = "structure 1crn and chain A or structure 1crn-2 and chain A";
        assert_eq!(chains, said);
        assert_eq!(atoms(&chains).len(), 2 * n);
    }

    #[test]
    fn a_file_that_names_nothing_and_one_of_several_frames_go_with_a_protein() {
        let (protein, water) = (crambin(), samples::water_stretch(5).named("run"));
        let both = [&protein, &water].map(|t| (t, Operation::IDENTITY));
        let t = Trajectory::together(&both);
        let n = protein.elements.len();
        assert_eq!(t.frames.count(), 5);
        for k in 0..5 {
            assert_eq!(
                t.frames.at(k).positions[..n],
                protein.frames.at(0).positions
            );
            assert_eq!(t.frames.at(k).positions[n..], water.frames.at(k).positions);
        }
        let polymer = Polymer::of(&t);
        assert_eq!(polymer.backbones.len(), 1);
        // Its atoms are of no residue: each is picked alone, by its number in its file.
        let said = select::of_residues(&t, &[n as u32 + 1]);
        assert_eq!(said.as_deref(), Some("structure run and #2"));
        let ligand = Selection::parse("ligand").expect("a selection");
        let ligand = ligand.atoms(&t, &polymer, 0).expect("there are");
        assert!((0..n + 3).all(|i| ligand[i] == (i >= n)));
        // A B factor there is none of keeps its element's colour.
        let colours = Colouring::BFactor.atoms(&t, &polymer);
        assert_eq!(colours[n], water.elements[0].color());
        assert_eq!(colours[..n], Colouring::BFactor.atoms(&protein, &polymer));
    }

    #[test]
    fn a_prediction_s_confidence_is_not_taken_for_a_b_factor() {
        let crystal = crambin();
        let mut model = crambin();
        model.b_factors.fill(95.0);
        model.confidence = true;
        let model = model.named("AF-P01542-F1");
        let both = [&crystal, &model].map(|t| (t, Operation::IDENTITY));
        let t = Trajectory::together(&both);
        let polymer = Polymer::of(&t);
        let n = crystal.elements.len();
        let elements =
            |of: &Trajectory| -> Vec<[f32; 3]> { of.elements.iter().map(|e| e.color()).collect() };
        assert!(Colouring::BFactor.suits(&t) && Colouring::Confidence.suits(&t));
        let b = Colouring::BFactor.atoms(&t, &polymer);
        assert_eq!(b[..n], Colouring::BFactor.atoms(&crystal, &polymer));
        assert_eq!(b[n..], elements(&model));
        let confidence = Colouring::Confidence.atoms(&t, &polymer);
        assert_eq!(confidence[..n], elements(&crystal));
        assert!(confidence[n..].iter().all(|&c| c == confidence[n]));
    }
}
