//! Tables to be read by other programs, as CSV: what is measured in every frame of a run, how much each
//! residue moves, and the atoms themselves. Frames and atoms are counted from 1, as files do.

use crate::clusters::{Clusters, Distances};
use crate::contact_map::{ContactMap, Where};
use crate::displaced::{self, Like};
use crate::map_fit;
use crate::polymer::Polymer;
use crate::ramachandran::Bend;
use crate::rotamers::SideChain;
use crate::secondary::Secondary;
use crate::Trajectory;

/// What is measured in each frame, as `heading` says, to four decimals: the frames from 1, and when each
/// is where `times` says. One where there was nothing to measure is left out.
pub fn over_frames(heading: &str, values: &[f64], times: &[Option<f64>]) -> String {
    let timed = times.iter().any(Option::is_some);
    let time = if timed { "time (ps)," } else { "" };
    let mut table = format!("frame,{time}{heading}\n");
    for (k, value) in values.iter().enumerate().filter(|(_, v)| !v.is_nan()) {
        let time = times.get(k).copied().flatten();
        let time = column_of(time, timed);
        table += &format!("{},{time}{value:.4}\n", k + 1);
    }
    table
}

/// The helices and strands of each frame ([`crate::secondary::followed_in`]): how many of the amino acids
/// with an atom `marked` are in a helix and in a strand, and each of them as a letter, `H`, `E` or `-`, one
/// chain after another with a blank between; before the first row, which amino acids those are.
pub fn folds(
    polymer: &Polymer,
    marked: &[bool],
    found: &[Option<(Vec<Secondary>, Option<f64>)>],
) -> String {
    let amino = polymer.backbones.iter().flat_map(|b| &b.residues);
    let wanted: Vec<bool> = amino.map(|r| marked[r.ca as usize]).collect();
    let ends: Vec<usize> = polymer
        .backbones
        .iter()
        .scan(0, |sum, b| {
            *sum += b.residues.len();
            Some(*sum)
        })
        .collect();
    let timed = found.iter().flatten().any(|(_, time)| time.is_some());
    let time = if timed { "time (ps)," } else { "" };
    let mut table = format!("frame,{time}in a helix,in a strand,each amino acid\n");
    for (k, found) in found.iter().enumerate() {
        let Some((each, time)) = found else {
            continue;
        };
        let (mut helix, mut strand, mut letters) = (0, 0, String::new());
        for (m, structure) in each.iter().enumerate().filter(|(m, _)| wanted[*m]) {
            if ends.contains(&m) && !letters.is_empty() {
                letters.push(' ');
            }
            letters.push(match structure {
                Secondary::Helix => 'H',
                Secondary::Sheet => 'E',
                Secondary::Coil => '-',
            });
            helix += usize::from(*structure == Secondary::Helix);
            strand += usize::from(*structure == Secondary::Sheet);
        }
        let time = column_of(*time, timed);
        table += &format!("{},{time}{helix},{strand},{letters}\n", k + 1);
    }
    table
}

/// A frame's `time`, ps, with the comma after it, in a table whose frames are `timed`.
fn column_of(time: Option<f64>, timed: bool) -> String {
    match (timed, time) {
        // (one a file has in 32 bits is written as short as it was: 100, not 100.00000762939453)
        (true, Some(time)) if f64::from(time as f32) == time => format!("{},", time as f32),
        (true, Some(time)) => format!("{time},"),
        (true, None) => ",".into(),
        (false, _) => String::new(),
    }
}

/// The cluster that each frame compared is in, the largest being 1; the frame that stands for that, and how
/// far it is from it.
pub fn clusters(distances: &Distances, clusters: &Clusters) -> String {
    let timed = distances.times.iter().any(Option::is_some);
    let time = if timed { "time (ps)," } else { "" };
    let mut table = format!("frame,{time}cluster,middle,RMSD to it (Å)\n");
    for (k, &of) in clusters.of.iter().enumerate() {
        let middle = clusters.each[of].middle;
        table += &format!(
            "{},{}{},{},{:.4}\n",
            distances.frames[k] + 1,
            column_of(distances.times[k], timed),
            of + 1,
            distances.frames[middle] + 1,
            distances.at(k, middle)
        );
    }
    table
}

/// The RMSF of `atoms` of `trajectory`: the number of each, and who it is where the file says.
pub fn rmsf(rmsf: &[f64], atoms: &[u32], trajectory: &Trajectory) -> String {
    let named = trajectory.labels.len() == trajectory.elements.len();
    let mut table = String::from(match named {
        true => "chain,residue,number,atom,index,RMSF (Å)\n",
        false => "index,RMSF (Å)\n",
    });
    for (&atom, rmsf) in atoms.iter().zip(rmsf) {
        if named {
            let label = &trajectory.labels[atom as usize];
            for part in [&label.chain, &label.residue, &label.number, &label.name] {
                table += &field(part);
                table.push(',');
            }
        }
        let number = trajectory.number_of(atom as usize);
        table += &format!("{number},{rmsf:.4}\n");
    }
    table
}

/// The area of each residue that has some of the atoms `marked`, of those: `areas` are the atoms' own
/// ([`crate::area`]). Of atoms the file names nothing of, each one's.
pub fn areas(trajectory: &Trajectory, marked: &[bool], areas: &[f64]) -> String {
    let residues: Vec<_> = trajectory.residues().collect();
    if residues.is_empty() {
        let mut table = String::from("index,area (Å²)\n");
        for i in (0..marked.len()).filter(|&i| marked[i]) {
            table += &format!("{},{:.2}\n", trajectory.number_of(i), areas[i]);
        }
        return table;
    }
    let mut each: Vec<Option<f64>> = vec![None; residues.len()];
    let owners = trajectory.residues_owning(&residues);
    for (residue, &owner) in residues.iter().zip(&owners) {
        for i in residue.clone().map(|i| i as usize).filter(|&i| marked[i]) {
            *each[owner].get_or_insert(0.0) += areas[i];
        }
    }
    let mut table = String::from("chain,residue,number,structure,area (Å²)\n");
    for (residue, area) in residues.iter().zip(each) {
        let Some(area) = area else { continue };
        let first = residue.start as usize;
        let label = &trajectory.labels[first];
        let structure = trajectory.structures.get(trajectory.structure_of(first));
        for part in [&label.chain, &label.residue, &label.number] {
            table += &field(part);
            table.push(',');
        }
        let structure = structure.map_or(String::new(), |s| field(&s.name));
        table += &format!("{structure},{area:.2}\n");
    }
    table
}

/// How each amino acid that has some of the atoms `marked` is bent, of `bends`: its angles, the kind it is
/// held to, how many in 100 of that are somewhere rarer, and what is thought of it.
pub fn backbone(trajectory: &Trajectory, marked: &[bool], bends: &[Bend]) -> String {
    let mut table =
        String::from("chain,residue,number,structure,phi (°),psi (°),kind,rarer (%),verdict\n");
    for bend in bends {
        let atom = bend.atom as usize;
        if !marked[atom] {
            continue;
        }
        table += &format!(
            "{},{:.1},{:.1},{},{:.2},{}\n",
            residue_of(trajectory, atom),
            bend.phi,
            bend.psi,
            bend.kind.name(),
            bend.share * 100.0,
            bend.verdict().name()
        );
    }
    table
}

/// How the side chain of each residue is bent that has some of the atoms `marked`, of `side_chains`: what
/// its rotamer is called, how many in 100 of its kind are bent some rarer way, what is thought of it, and
/// its angles, as many as there are.
pub fn side_chains(trajectory: &Trajectory, marked: &[bool], side_chains: &[SideChain]) -> String {
    let angles = "χ1 (°),χ2 (°),χ3 (°),χ4 (°)";
    let mut table = format!("chain,residue,number,structure,rotamer,rarer (%),verdict,{angles}\n");
    for side in (side_chains.iter()).filter(|side| marked[side.atom as usize]) {
        let angle = |k: usize| {
            let angle = side.angles().get(k);
            angle.map_or(String::new(), |angle| format!("{angle:.1}"))
        };
        table += &format!(
            "{},{},{:.2},{},{}\n",
            residue_of(trajectory, side.atom as usize),
            side.rotamer().unwrap_or_default(),
            side.share * 100.0,
            side.verdict().name(),
            [0, 1, 2, 3].map(angle).join(",")
        );
    }
    table
}

/// Which residue `atom` is of, as the first four columns of a table: its chain, its name, its number and
/// its structure, if there are several.
fn residue_of(trajectory: &Trajectory, atom: usize) -> String {
    let label = &trajectory.labels[atom];
    let structure = trajectory.structures.get(trajectory.structure_of(atom));
    let structure = structure.map_or(String::new(), |s| field(&s.name));
    let [chain, residue, number] = [&label.chain, &label.residue, &label.number].map(|p| field(p));
    format!("{chain},{residue},{number},{structure}")
}

/// Every two residues that touch by `map`, of which one has an atom `marked`, and how far apart their nearest
/// atoms are. Of two structures it is so in either: how far in each, and which they touch in; the residues are
/// named as the first has them.
pub fn touching(trajectory: &Trajectory, marked: &[bool], map: &ContactMap) -> String {
    let who = "chain,residue,number,structure,its chain,its residue,its number,its structure";
    let of = |atom: u32| {
        let structure = trajectory
            .structures
            .get(trajectory.structure_of(atom as usize));
        structure.map_or("", |s| s.name.as_str())
    };
    // (by the first row: each structure is the same in all)
    let names = map
        .rows
        .first()
        .and_then(|row| Some([of(row.trace), of(row.like.as_ref()?.1)]));
    let mut table = match names {
        Some([first, second]) => format!(
            "{who},{},{},touch in\n",
            field(&format!("apart in {first} (Å)")),
            field(&format!("apart in {second} (Å)"))
        ),
        None => format!("{who},apart (Å)\n"),
    };
    let is_marked = |k: usize| {
        let row = &map.rows[k];
        let like = row.like.iter().flat_map(|(atoms, _)| atoms.clone());
        row.atoms
            .clone()
            .chain(like)
            .any(|atom| marked[atom as usize])
    };
    let is_marked: Vec<bool> = (0..map.rows.len()).map(is_marked).collect();
    for touch in &map.touches {
        if !touch.rows.iter().any(|&k| is_marked[k]) {
            continue;
        }
        for k in touch.rows {
            table += &residue_of(trajectory, map.rows[k].trace as usize);
            table.push(',');
        }
        let [a, b] = touch.apart;
        table += &match names {
            Some([first, second]) => {
                let at = match touch.at {
                    Where::Both => "both".into(),
                    Where::First => field(first),
                    Where::Second => field(second),
                };
                format!("{a:.2},{b:.2},{at}\n")
            }
            None => format!("{a:.2}\n"),
        };
    }
    table
}

/// How far each of `likes` ([`crate::displaced`]) is apart `at` where the atoms are, of those with an atom
/// `marked` on either side.
pub fn displacements(
    trajectory: &Trajectory,
    marked: &[bool],
    likes: &[Like],
    at: &[[f64; 3]],
) -> String {
    let who = "chain,residue,number,structure,its chain,its residue,its number,its structure";
    let mut table = format!("{who},{}\n", displaced::NAME);
    let is_marked = |like: &&Like| {
        let mut atoms = like.atoms.iter().flat_map(|atoms| atoms.clone());
        atoms.any(|atom| marked[atom as usize])
    };
    for like in likes.iter().filter(is_marked) {
        let apart = like.apart(at);
        if apart.is_nan() {
            continue;
        }
        for atom in like.traces.map(|atom| atom as usize) {
            let label = &trajectory.labels[atom];
            let structure = trajectory.structures.get(trajectory.structure_of(atom));
            for part in [&label.chain, &label.residue, &label.number] {
                table += &field(part);
                table.push(',');
            }
            table += &structure.map_or(String::new(), |s| field(&s.name));
            table.push(',');
        }
        table += &format!("{apart:.3}\n");
    }
    table
}

/// The mean of `q`, the atoms' own ([`crate::map_fit`]), over each residue that has some of them; of atoms
/// the file names nothing of, each one's.
pub fn q_scores(trajectory: &Trajectory, q: &[f32]) -> String {
    let residues: Vec<_> = trajectory.residues().collect();
    if residues.is_empty() {
        let mut table = String::from("index,Q-score\n");
        for (i, q) in q.iter().enumerate().filter(|(_, q)| q.is_finite()) {
            table += &format!("{},{q:.3}\n", trajectory.number_of(i));
        }
        return table;
    }
    let mut table = String::from("chain,residue,number,structure,Q-score\n");
    for residue in residues {
        let atoms = residue.start as usize..residue.end as usize;
        let (first, q) = (atoms.start, map_fit::mean(&q[atoms]));
        if q.is_nan() {
            continue;
        }
        let label = &trajectory.labels[first];
        let structure = trajectory.structures.get(trajectory.structure_of(first));
        for part in [&label.chain, &label.residue, &label.number] {
            table += &field(part);
            table.push(',');
        }
        let structure = structure.map_or(String::new(), |s| field(&s.name));
        table += &format!("{structure},{q:.3}\n");
    }
    table
}

/// The atoms of `trajectory` that are `marked`, and where they are in frame `frame`, Å. What the file
/// does not say of an atom is empty, and so is where one is that is not in the frame.
pub fn atoms(trajectory: &Trajectory, marked: &[bool], frame: usize) -> String {
    let frame = trajectory.frames.at(frame);
    let mut table = String::from(
        "index,atom,element,residue,number,chain,alternate,structure,B,occupancy,charge,x,y,z\n",
    );
    let number = |of: &[f32], i: usize| match of.get(i) {
        Some(number) if number.is_finite() => number.to_string(),
        _ => String::new(),
    };
    let blank = crate::AtomLabel::default();
    for i in (0..marked.len()).filter(|&i| marked[i]) {
        let label = trajectory.labels.get(i).unwrap_or(&blank);
        let structure = trajectory.structures.get(trajectory.structure_of(i));
        let place = match frame.has(i) {
            true => frame.exact()[i].map(|v| v.to_string()),
            false => Default::default(),
        };
        let said = [
            trajectory.number_of(i).to_string(),
            field(&label.name),
            trajectory.elements[i].symbol().into(),
            field(&label.residue),
            field(&label.number),
            field(&label.chain),
            label
                .alternate
                .map_or(String::new(), |c| field(&c.to_string())),
            structure.map_or(String::new(), |s| field(&s.name)),
            number(&trajectory.b_factors, i),
            number(&trajectory.occupancies, i),
            number(&trajectory.charges, i),
        ];
        table += &format!("{},{}\n", said.join(","), place.join(","));
    }
    table
}

/// `text` in a column: one with a comma or a quotation mark in it, which a name in an mmCIF file may
/// have, in quotation marks.
pub(crate) fn field(text: &str) -> String {
    match text.contains([',', '"', '\n']) {
        true => format!("\"{}\"", text.replace('"', "\"\"")),
        false => text.to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::formats;
    use crate::samples;

    fn crambin() -> Trajectory {
        formats::pdb::parse(include_str!("../tests/data/1crn.pdb")).expect("it reads")
    }

    #[test]
    fn what_is_measured_in_each_frame_has_its_time_where_the_file_says() {
        let rmsd = [0.0, f64::NAN, 1.234_56];
        assert_eq!(
            over_frames(
                "RMSD (Å)",
                &rmsd,
                &[Some(0.1), None, Some(f64::from(100.1_f32))]
            ),
            "frame,time (ps),RMSD (Å)\n1,0.1,0.0000\n3,100.1,1.2346\n"
        );
        assert_eq!(
            over_frames("RMSD (Å)", &rmsd, &[None; 3]),
            "frame,RMSD (Å)\n1,0.0000\n3,1.2346\n"
        );
    }

    #[test]
    fn each_frame_has_its_cluster_and_how_far_it_is_from_the_middle() {
        // Three corners of a triangle that is pulled out in the last frame, 0.1 ps after the second.
        let frame = |side: f64, time| crate::Frame {
            positions: vec![[0.0; 3], [side, 0.0, 0.0], [0.0, side, 0.0]],
            time: Some(time),
            ..crate::Frame::default()
        };
        let frames = vec![frame(2.0, 0.0), frame(2.0, 0.1), frame(5.0, 0.2)];
        let mut run =
            Trajectory::single("", vec![crate::Element::C; 3], frames[0].positions.clone());
        run.frames = crate::frames::Frames::held(frames);
        let mut comparing = crate::clusters::Comparing::new(&run, &[0, 1, 2]).expect("comparable");
        let chosen = comparing.chosen().to_vec();
        comparing.take(&chosen, 1.0);
        comparing.compare(1, 1.0);
        let distances = comparing.done();
        let table = clusters(&distances, &distances.clusters(0.5));
        assert_eq!(
            table,
            "frame,time (ps),cluster,middle,RMSD to it (Å)\n\
             1,0,1,1,0.0000\n2,0.1,1,1,0.0000\n3,0.2,2,3,0.0000\n"
        );
    }

    #[test]
    fn the_residues_are_named_as_the_file_does() {
        let mut crambin = crambin();
        crambin.labels[1].chain = "A,\"1\"".into();
        assert_eq!(
            rmsf(&[0.5, 0.25], &[1, 8], &crambin),
            "chain,residue,number,atom,index,RMSF (Å)\n\
             \"A,\"\"1\"\"\",THR,1,CA,2,0.5000\nA,THR,2,CA,9,0.2500\n"
        );
        crambin.labels.clear();
        let table = rmsf(&[0.5], &[6], &crambin);
        assert_eq!(table, "index,RMSF (Å)\n7,0.5000\n");
    }

    #[test]
    fn the_area_of_a_residue_is_its_marked_atoms() {
        let mut crambin = crambin();
        let count = crambin.elements.len();
        let marked: Vec<bool> = (0..count).map(|i| (5..9).contains(&i)).collect();
        let each: Vec<f64> = (0..count).map(|i| i as f64).collect();
        // (the first two are threonine 1's last, the others threonine 2's first)
        assert_eq!(
            areas(&crambin, &marked, &each),
            "chain,residue,number,structure,area (Å²)\nA,THR,1,,11.00\nA,THR,2,,15.00\n"
        );
        crambin.labels.clear();
        let table = areas(&crambin, &marked, &each);
        assert!(
            table.starts_with("index,area (Å²)\n6,5.00\n7,6.00\n"),
            "{table}"
        );
    }

    #[test]
    fn the_backbone_of_what_is_marked_has_its_angles_and_what_is_thought_of_them() {
        let crambin = crambin();
        let polymer = crate::polymer::Polymer::of(&crambin);
        let frame = crambin.frames.at(0);
        let bends = crate::ramachandran::bends(&crambin, &polymer, &frame.positions);
        let of_tenth = |label: &crate::AtomLabel| label.number == "10";
        let marked: Vec<bool> = crambin.labels.iter().map(of_tenth).collect();
        assert_eq!(
            backbone(&crambin, &marked, &bends),
            "chain,residue,number,structure,phi (°),psi (°),kind,rarer (%),verdict\n\
             A,ARG,10,,-63.2,-43.3,general,98.57,favoured\n"
        );
    }

    #[test]
    fn the_atoms_have_what_the_file_says_of_them() {
        let crambin = crambin();
        let mut marked = vec![false; crambin.elements.len()];
        marked[1] = true;
        let table = atoms(&crambin, &marked, 0);
        let lines: Vec<&str> = table.lines().collect();
        assert_eq!(lines.len(), 2);
        assert_eq!(lines[0].split(',').count(), lines[1].split(',').count());
        assert!(lines[1].starts_with("2,CA,C,THR,1,A,,"), "{}", lines[1]);
        // A file that names nothing.
        let benzene = samples::benzene();
        let table = atoms(&benzene, &[true; 12], 0);
        assert_eq!(table.lines().count(), 13);
        assert!(table.lines().nth(1).unwrap().starts_with("1,,C,,,,,"));
    }
}
