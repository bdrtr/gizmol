//! Residues in several conformations, in a real entry: all of them read at once are what each is by
//! itself.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use gizmol_core::colour::Colouring;
use gizmol_core::contacts::{self, Chemistry, Which};
use gizmol_core::formats::pdb;
use gizmol_core::polymer::Polymer;
use gizmol_core::scene::{Part, Role, Scene};
use gizmol_core::select::{self, Selection};
use gizmol_core::style::Style;
use gizmol_core::{bonds, measure, Trajectory};

/// Residues 19 to 27 of crambin at 0.54 Å, its hydrogens too: 22 is a proline in one conformation
/// and a serine in two, 25 a leucine and an isoleucine.
const CRAMBIN: &str = include_str!("data/1ejg_19-27.pdb");

/// The residue an atom's line is of, and its conformation's letter.
fn of_line(line: &str) -> Option<(&str, &str)> {
    let is_atom = line.starts_with("ATOM") || line.starts_with("HETATM");
    is_atom.then(|| (&line[21..27], &line[16..17]))
}

/// The letters in `text`, and `text` with one conformation alone: of each residue `letter`'s or, where
/// it has none, the first listed.
fn alone(text: &str, letter: &str) -> String {
    let mut letters: HashMap<&str, Vec<&str>> = HashMap::new();
    for (residue, letter) in text.lines().filter_map(of_line) {
        if letter != " " {
            letters.entry(residue).or_default().push(letter);
        }
    }
    let is_kept = |line: &&str| {
        of_line(line).is_none_or(|(residue, own)| {
            let has = letters.get(residue).filter(|_| own != " ");
            has.is_none_or(|has| {
                own == if has.contains(&letter) {
                    letter
                } else {
                    has[0]
                }
            })
        })
    };
    let kept: Vec<&str> = text.lines().filter(is_kept).collect();
    kept.join("\n")
}

/// What joins atoms, each by who and where it is: bonds, and whether the order of each is known; and
/// hydrogen bonds and salt bridges.
fn joined(t: &Trajectory) -> (BTreeMap<String, bool>, BTreeSet<String>) {
    let first = t.frames.first();
    let name = |i: u32| format!("{} {:?}", t.labels[i as usize], first.positions[i as usize]);
    let pair = |a: u32, b: u32| {
        let mut pair = [name(a), name(b)];
        pair.sort();
        pair.join(" to ")
    };
    let found = bonds::of(t);
    let polymer = Polymer::of(t);
    let chemistry = Chemistry::of(t, &polymer, &found);
    let count = t.elements.len();
    let all = vec![true; count];
    let none = vec![false; count];
    let polar = contacts::between(&chemistry, &first.positions, &all, &none, Which::Polar);
    let bonded = found
        .iter()
        .map(|&(a, b)| (pair(a, b), t.orders.contains_key(&(a, b))));
    let held = polar.iter().map(|c| pair(c.atoms[0], c.atoms[1]));
    (bonded.collect(), held.collect())
}

/// Has `text`'s conformations, `letters`, read together and one by one, and checks that what joins
/// their atoms is the same.
fn check(text: &str, letters: &[&str]) {
    let (bonds, held) = joined(&pdb::parse_all(text).expect("all of them read"));
    let (mut each_bond, mut each_held) = (BTreeMap::new(), BTreeSet::new());
    for letter in letters {
        let alone = pdb::parse(&alone(text, letter)).expect("one reads");
        let (bonds, held) = joined(&alone);
        each_bond.extend(bonds);
        each_held.extend(held);
    }
    assert_eq!(bonds, each_bond);
    assert_eq!(held, each_held);
}

#[test]
fn crambin_s_conformations_are_together_what_each_is_alone() {
    check(CRAMBIN, &["A", "B", "C"]);
}

fn crambin(read: fn(&str) -> Result<Trajectory, gizmol_core::formats::ParseError>) -> Trajectory {
    read(CRAMBIN).expect("it reads")
}

/// The atoms `text` selects, by their numbers in the file.
fn selected(t: &Trajectory, text: &str) -> Vec<usize> {
    let selection = Selection::parse(text).expect(text);
    let atoms = selection.atoms(t, &Polymer::of(t), 0).expect(text);
    let atoms = (0..atoms.len()).filter(|&i| atoms[i]);
    atoms.map(|i| t.number_of(i)).collect()
}

#[test]
fn the_first_or_every_one_under_the_same_numbers() {
    let (first, all) = (crambin(pdb::parse), crambin(pdb::parse_all));
    assert_eq!(
        (first.alternates, all.alternates),
        (4, 4),
        "residues 19, 22, 23 and 25"
    );
    let lines: Vec<&str> = CRAMBIN.lines().filter(|l| l.starts_with("ATOM")).collect();
    assert_eq!((lines.len(), all.elements.len()), (173, 173));
    let is_first = |line: &&&str| [" ", "A"].contains(&&line[16..17]);
    assert_eq!(first.elements.len(), lines.iter().filter(is_first).count());
    // Each under its place in the file, whichever are read.
    for t in [&first, &all] {
        for i in 0..t.elements.len() {
            let line = lines[t.number_of(i) - 1];
            let label = &t.labels[i];
            assert_eq!(label.name, line[12..16].trim());
            assert_eq!(label.alternate, line[16..17].trim().chars().next());
            assert_eq!(
                t.occupancies[i],
                line[54..60].trim().parse::<f32>().expect("one")
            );
        }
    }
    assert_eq!(selected(&first, "#1-173"), selected(&first, "all"));
    assert_eq!(selected(&all, "22 and atom CA"), [44, 57, 58]);
    assert_eq!(selected(&first, "22 and atom CA"), [44]);
}

#[test]
fn a_chain_runs_through_the_first() {
    let (first, all) = (crambin(pdb::parse), crambin(pdb::parse_all));
    let (one, every) = (Polymer::of(&first), Polymer::of(&all));
    let numbers = |t: &Trajectory, p: &Polymer| -> Vec<[usize; 3]> {
        let residues = p.backbones.iter().flat_map(|b| &b.residues);
        let of_one = residues.map(|r| [r.n, r.ca, r.c].map(|i| t.number_of(i as usize)));
        of_one.collect()
    };
    assert_eq!(numbers(&first, &one), numbers(&all, &every));
    assert_eq!((every.backbones.len(), every.residue_count()), (1, 9));
    // And all of them are the protein's, the serine beside the proline too.
    assert!(every.members.iter().all(|&m| m));
    assert_eq!(selected(&all, "protein").len(), 173);
    assert_eq!(
        selected(&all, "residues (SER and 22)"),
        selected(&all, "22")
    );
}

#[test]
fn they_are_chosen_by_their_letters() {
    let all = crambin(pdb::parse_all);
    let count = |text: &str| selected(&all, text).len();
    let letters = ["alt none", "alt A", "alt B", "altloc c"].map(count);
    assert_eq!(letters.iter().sum::<usize>(), 173);
    assert!(letters.iter().all(|&n| n > 0), "{letters:?}");
    assert_eq!(count("not alt A, B, C"), letters[0]);
    assert_eq!(count("22 and alt B, C"), count("22 and SER"));
    assert_eq!(count("occupancy < 1"), 173 - letters[0]);
    // An atom is found again by its letter.
    let polymer = Polymer::of(&all);
    for atom in [0, 43, 56, 57, 100] {
        let text = select::of_atom(&all, &polymer, atom);
        assert_eq!(
            selected(&all, text.text()),
            [all.number_of(atom as usize)],
            "{text}"
        );
        assert!(!text.text().contains('#'), "{text}");
    }
    let second = select::of_atom(&all, &polymer, 56);
    assert_eq!(second.text(), "chain A and 22 and atom CA and alt B");
    let said = measure::describe(&all, 0, 56);
    assert!(said.starts_with("C  CA SER 22 A alt B  #57  ("), "{said}");
    assert!(said.ends_with(")  occupancy 0.21  B 1.55"), "{said}");
    assert_eq!(
        select::of_residues(&all, &[22, 43, 56, 69]).as_deref(),
        Some("chain A and 20, 22-23")
    );
}

#[test]
fn a_surface_and_a_cartoon_are_of_one() {
    let all = crambin(pdb::parse_all);
    let polymer = Polymer::of(&all);
    let plan = |parts: &[(&str, Role)]| {
        let part = |(of, role): &(&str, Role)| Part::new(Selection::parse(of).expect(of), *role, 0);
        let parts = parts.iter().map(part).collect();
        let scene = Scene {
            parts,
            ..Scene::default()
        };
        scene.plan(&all, &polymer)
    };
    let drawn = |style| Role::Drawn(style, Colouring::default());
    let letters = |marked: &[bool]| -> BTreeSet<Option<char>> {
        let of = marked.iter().zip(&all.labels).filter(|(m, _)| **m);
        of.map(|(_, label)| label.alternate).collect()
    };
    let surface = plan(&[("all", drawn(Style::Surface))]);
    assert_eq!(
        letters(&surface.surfaces[0].round),
        [None, Some('A')].into()
    );
    assert_eq!(surface.surfaces[0].shown, None, "the whole of it is drawn");
    assert!(
        surface.balls.iter().all(Option::is_none),
        "the others are not balls beside it"
    );
    // Round the second, where that is what it is of, or the first is hidden.
    let of_second = plan(&[("alt B", drawn(Style::Surface))]);
    assert!(letters(&of_second.surfaces[0].round).contains(&Some('B')));
    assert_eq!(letters(of_second.surfaces[0].covers()), [Some('B')].into());
    let hidden = plan(&[("all", drawn(Style::Surface)), ("alt A", Role::Hidden)]);
    assert_eq!(letters(&hidden.surfaces[0].round), [None, Some('B')].into());
    // The ribbon goes on where the first is hidden, and not where all are.
    let ribbons = |hidden: &str| {
        let plan = plan(&[("all", drawn(Style::Cartoon)), (hidden, Role::Hidden)]);
        plan.ribbons.iter().filter(|r| r.is_some()).count()
    };
    assert_eq!((ribbons("alt A"), ribbons("22")), (9, 8));
}
