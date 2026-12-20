//! How much of a run each contact is there ([`Shares`]): in what share of its frames, counted over
//! residues, as a carboxylate that turns holds on by its other oxygen, and one water takes the place of
//! another. And how long it lasts: a contact that is there in half of the frames may hold for the first
//! half of the run, or let go and form again a hundred times. It lasts for as many frames as it is there one
//! after another, and has formed as many times as there are such stretches.

use std::collections::BTreeMap;

use super::{each_once, Chemistry, Contact, Kind, Which};
use crate::{tables, Trajectory};

/// What contacts are looked for: those of some atoms with the rest, several times over.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Joining {
    /// The atoms of each, and which contacts of theirs.
    pub of: Vec<(Vec<bool>, Which)>,
    /// The atoms that have none.
    pub hidden: Vec<bool>,
}

impl Joining {
    /// The contacts, each once, with the atoms at `positions`.
    pub fn contacts(&self, chemistry: &Chemistry, positions: &[[f64; 3]]) -> Vec<Contact> {
        self.contacts_on(crate::parallel::threads(), chemistry, positions)
    }

    fn contacts_on(
        &self,
        threads: usize,
        chemistry: &Chemistry,
        positions: &[[f64; 3]],
    ) -> Vec<Contact> {
        let each = self.of.iter().flat_map(|(of, which)| {
            super::between_on(threads, chemistry, positions, of, &self.hidden, *which)
        });
        let mut all: Vec<Contact> = each.collect();
        if self.of.len() > 1 {
            // (the same two the other way round, where each is of one of them)
            each_once(&mut all);
        }
        all
    }

    /// Whether `atom` is of what the contacts are of.
    fn has(&self, atom: u32) -> bool {
        self.of.iter().any(|(of, _)| of[atom as usize])
    }
}

/// Every water, as a side of a contact: which of them it is changes from frame to frame.
const WATER: u32 = u32::MAX;

/// In how many of a run's frames each contact is there.
#[doc(alias("occupancy", "persistence", "frequency"))]
#[derive(Clone, Debug, Default)]
pub struct Shares {
    /// The residue each atom is of, or where the file names none its molecule, by its first atom.
    sides: Vec<u32>,
    /// How many frames were looked at.
    frames: usize,
    /// In how many of them there is a contact of a kind between two residues, and the sum of its
    /// lengths, of the shortest in each.
    found: BTreeMap<(Kind, [u32; 2]), (usize, f64)>,
    /// The frames each is there in: a bit for each frame of the run, 64 to a number.
    when: BTreeMap<(Kind, [u32; 2]), Vec<u64>>,
    /// When each frame looked at is, ps, where its file says.
    times: Vec<Option<f64>>,
}

/// How a contact lasts through a run.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Lasting {
    /// How many times it formed: the stretches of frames, one after another, that it is there in.
    pub times: usize,
    /// How many frames such a stretch has on average, and the longest.
    pub mean: f64,
    pub longest: usize,
}

impl Shares {
    /// Of no frame yet, of a system with this `chemistry`.
    pub fn new(chemistry: &Chemistry) -> Shares {
        let sides = chemistry.unit.iter().zip(&chemistry.water);
        Shares {
            sides: sides
                .map(|(&unit, &is_water)| if is_water { WATER } else { unit })
                .collect(),
            ..Shares::default()
        }
    }

    /// How many frames were looked at.
    pub fn frames(&self) -> usize {
        self.frames
    }

    /// The same contact in another frame has the same.
    fn who(&self, contact: &Contact) -> (Kind, [u32; 2]) {
        let mut sides = contact.atoms.map(|atom| self.sides[atom as usize]);
        sides.sort_unstable();
        (contact.kind, sides)
    }

    /// Looks for the contacts `joining` in `frames` of `run`, with `share` of the machine's threads. A
    /// frame that cannot be read is none.
    pub fn count(
        &mut self,
        run: &Trajectory,
        chemistry: &Chemistry,
        joining: &Joining,
        frames: &[usize],
        share: f64,
    ) {
        let found = |k: usize| {
            let frame = run.frames.once(frames[k]).ok()?;
            let mut shortest = BTreeMap::new();
            for contact in joining.contacts_on(1, chemistry, frame.exact()) {
                let length = shortest.entry(self.who(&contact)).or_insert(f64::INFINITY);
                *length = contact.length.min(*length);
            }
            Some((shortest, frame.time))
        };
        let threads = (crate::parallel::threads() as f64 * share).round() as usize;
        let found = crate::parallel::in_parallel_on(threads, frames.len(), found);
        for (&frame, found) in frames.iter().zip(found) {
            let Some((found, time)) = found else {
                continue;
            };
            self.frames += 1;
            if self.times.len() <= frame {
                self.times.resize(frame + 1, None);
            }
            self.times[frame] = time;
            for (who, length) in found {
                let (count, sum) = self.found.entry(who).or_default();
                *count += 1;
                *sum += length;
                let when = self.when.entry(who).or_default();
                if when.len() <= frame / 64 {
                    when.resize(frame / 64 + 1, 0);
                }
                when[frame / 64] |= 1 << (frame % 64);
            }
        }
    }

    /// How the contact `who` lasts: in stretches of frames one after another. A frame not looked at ends
    /// one.
    fn lasting(&self, who: &(Kind, [u32; 2])) -> Option<Lasting> {
        let when = self.when.get(who)?;
        let is_there = |frame: usize| when[frame / 64] >> (frame % 64) & 1 == 1;
        let (mut times, mut all, mut longest, mut now) = (0, 0, 0, 0);
        for frame in 0..=when.len() * 64 {
            match frame < when.len() * 64 && is_there(frame) {
                true => now += 1,
                false if now > 0 => {
                    (times, all, longest, now) = (times + 1, all + now, longest.max(now), 0);
                }
                false => {}
            }
        }
        (times > 0).then(|| Lasting {
            times,
            mean: all as f64 / times as f64,
            longest,
        })
    }

    /// How long it is from one frame to the next, ps, where the frames looked at are evenly apart.
    fn step(&self) -> Option<f64> {
        crate::motion::evenly_apart(&self.times).map(|(_, each)| each)
    }

    /// Where each of `contacts` that were looked for is written how much of the run it is there: one
    /// text for all between the same two residues, and the place of the first of them.
    pub fn said(&self, contacts: &[Contact]) -> Vec<(usize, String)> {
        let mut said = BTreeMap::new();
        for (k, contact) in contacts.iter().enumerate() {
            let who = self.who(contact);
            if let Some((count, _)) = self.found.get(&who) {
                said.entry(who)
                    .or_insert_with(|| (k, percent(*count, self.frames)));
            }
        }
        let mut said: Vec<(usize, String)> = said.into_values().collect();
        said.sort_unstable();
        said
    }

    /// All of them as a table: kind by kind, the ones there the most first. What `joining` is of is
    /// the first of the two.
    pub fn table(&self, run: &Trajectory, joining: &Joining) -> String {
        let named = run.labels.len() == run.elements.len();
        let several = run.structures.len() > 1;
        let columns = match (named, several) {
            (true, true) => "structure,chain,residue,number",
            (true, false) => "chain,residue,number",
            (false, _) => "index",
        };
        let other = columns.split(',').map(|column| format!("other {column}"));
        let other = other.collect::<Vec<_>>().join(",");
        // How long it lasts in the run's own time, where its frames are evenly apart in it.
        let (unit, step) = match self.step() {
            Some(step) => ("ps", step),
            None => ("frames", 1.0),
        };
        let mut table = format!(
            "contact,{columns},{other},frames,% of the run,mean length (Å),times formed,lasts ({unit}),longest ({unit})\n"
        );
        let mut found: Vec<_> = self.found.iter().collect();
        found.sort_by_key(|((kind, _), (count, _))| (*kind, std::cmp::Reverse(*count)));
        for ((kind, sides_as_found), (count, sum)) in found {
            let mut sides = *sides_as_found;
            let is_of = |side: u32| side != WATER && joining.has(side);
            if !is_of(sides[0]) && is_of(sides[1]) {
                sides.reverse();
            }
            table += kind.name(1);
            for side in sides {
                table.push(',');
                table += &match (named, side) {
                    (false, WATER) => "water".into(),
                    (false, atom) => run.number_of(atom as usize).to_string(),
                    (true, WATER) if several => ",,water,".into(),
                    (true, WATER) => ",water,".into(),
                    (true, atom) => {
                        let label = &run.labels[atom as usize];
                        let who = [&label.chain, &label.residue, &label.number];
                        let who = who.map(|part| tables::field(part)).join(",");
                        match run.structures.get(run.structure_of(atom as usize)) {
                            Some(of) if several => format!("{},{who}", tables::field(&of.name)),
                            _ => who,
                        }
                    }
                };
            }
            let share = 100.0 * *count as f64 / self.frames as f64;
            table += &format!(",{count},{share:.1},{:.2}", sum / *count as f64);
            let lasting = self.lasting(&(*kind, *sides_as_found));
            table += &match lasting {
                Some(lasting) => format!(
                    ",{},{},{}\n",
                    lasting.times,
                    written(lasting.mean * step),
                    written(lasting.longest as f64 * step)
                ),
                None => ",,,\n".into(),
            };
        }
        table
    }
}

/// A time or a number of frames, to a hundredth, without noughts at its end.
fn written(number: f64) -> String {
    let text = format!("{number:.2}");
    text.trim_end_matches('0').trim_end_matches('.').into()
}

/// `count` of `all` in percent; all of them alone is 100, and none is 0.
fn percent(count: usize, all: usize) -> String {
    match (100.0 * count as f64 / all as f64).round() as usize {
        0 => "<1%".into(),
        100 if count < all => ">99%".into(),
        share => format!("{share}%"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::polymer::Polymer;
    use crate::select::Selection;
    use crate::{bonds, formats::gro};

    /// Four frames of a hydroxyl: beside an asparagine in three, of which in one beside the water that
    /// is beside it in the last.
    fn run() -> Trajectory {
        let frame = |asparagine: f64, [one, other]: [f64; 2]| {
            let atoms = [
                (1, "LIG", "C1", [-1.0, 1.0]),
                (1, "LIG", "O1", [0.0, 0.0]),
                (2, "ASN", "CG", [asparagine, 1.2]),
                (2, "ASN", "OD1", [asparagine, 0.0]),
                (3, "SOL", "OW", [0.0, one]),
                (4, "SOL", "OW", [0.0, other]),
            ];
            let line =
                |(k, (number, residue, name, [x, y])): (usize, &(u32, &str, &str, [f64; 2]))| {
                    let [x, y] = [x / 10.0, y / 10.0];
                    format!(
                        "{number:>5}{residue:<5}{name:>5}{:>5}{x:8.3}{y:8.3}{:8.3}\n",
                        k + 1,
                        0.0
                    )
                };
            let lines: String = atoms.iter().enumerate().map(line).collect();
            format!("made\n    6\n{lines}   5.0   5.0   5.0\n")
        };
        let frames = [
            frame(2.8, [9.0, 12.0]),
            frame(3.0, [-2.8, 12.0]),
            frame(2.9, [9.0, 12.0]),
            frame(8.0, [9.0, -2.8]),
        ];
        gro::parse(&frames.concat()).expect("it reads")
    }

    fn counted(of: &str, which: Which) -> (Trajectory, Joining, Chemistry, Shares) {
        let run = run();
        let polymer = Polymer::of(&run);
        let atoms = Selection::parse(of).expect(of);
        let atoms = atoms.atoms(&run, &polymer, 0).expect(of);
        let joining = Joining {
            of: vec![(atoms, which)],
            hidden: vec![false; 6],
        };
        let chemistry = Chemistry::of(&run, &polymer, &bonds::of(&run));
        let mut shares = Shares::new(&chemistry);
        shares.count(&run, &chemistry, &joining, &[3, 0], 1.0);
        shares.count(&run, &chemistry, &joining, &[1, 2], 0.0);
        (run, joining, chemistry, shares)
    }

    #[test]
    fn a_contact_is_counted_in_every_frame_and_any_water_is_the_same() {
        let (run, joining, chemistry, shares) = counted("LIG", Which::Polar);
        assert_eq!(shares.frames(), 4);
        assert_eq!(
            shares.table(&run, &joining),
            "contact,chain,residue,number,other chain,other residue,other number,frames,% of the run,mean length (Å),\
             times formed,lasts (frames),longest (frames)\n\
             hydrogen bond,,LIG,1,,ASN,2,3,75.0,2.04,1,3,3\n\
             hydrogen bond,,LIG,1,,water,,2,50.0,1.80,2,1,1\n"
        );
        // The asparagine holds on for three frames on end; a water is there twice, a frame each time.
        let lasting = |other: u32| {
            let who = shares.when.keys().find(|(_, sides)| sides.contains(&other));
            who.and_then(|who| shares.lasting(who))
        };
        assert_eq!(
            lasting(WATER),
            Some(Lasting {
                times: 2,
                mean: 1.0,
                longest: 1
            })
        );
        assert_eq!(written(2.50), "2.5");
        assert_eq!(written(30.0), "30");
        let said = |frame: usize| {
            let now = run.frames.at(frame);
            let contacts = joining.contacts(&chemistry, now.exact());
            let said = shares.said(&contacts);
            said.into_iter().map(|(_, text)| text).collect::<Vec<_>>()
        };
        assert_eq!(said(0), ["75%"]);
        assert_eq!(said(1), ["75%", "50%"]);
        assert_eq!(said(3), ["50%"]);
    }

    #[test]
    fn a_share_is_all_or_nothing_only_where_it_is() {
        let said = [(1, 1000), (5, 1000), (333, 1000), (999, 1000), (1000, 1000)];
        let said = said.map(|(count, all)| percent(count, all));
        assert_eq!(said, ["<1%", "1%", "33%", ">99%", "100%"]);
    }
}
