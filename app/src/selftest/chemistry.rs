//! Files of molecules: a ligand docked beside a protein, two ways and another ligand after it. And
//! what holds molecules together: DNA's two strands.

use gizmol_core::contacts::Kind;

use super::*;

/// Two poses of one molecule and one of another, at the edge of crambin.
const POSES: &str = "cyanide
  by hand 3D

  3  2  0  0  0  0  0  0  0  0999 V2000
   21.9400    0.0000   14.0000 H   0  0
   23.0000    0.0000   14.0000 C   0  0
   24.1600    0.0000   14.0000 N   0  0
  1  2  1  0
  2  3  3  0
M  END
> <minimizedAffinity>
-4.5

$$$$
cyanide
  by hand 3D

  3  2  0  0  0  0  0  0  0  0999 V2000
   23.0000   -1.0600   14.0000 H   0  0
   23.0000    0.0000   14.0000 C   0  0
   23.0000    1.1600   14.0000 N   0  0
  1  2  1  0
  2  3  3  0
M  END
> <minimizedAffinity>
-4.1

$$$$
pyridinium
  by hand 3D

  6  6  0  0  0  0  0  0  0  0999 V2000
   24.3900    0.0000   14.0000 N   0  0
   23.6950    1.2037   14.0000 C   0  0
   22.3050    1.2037   14.0000 C   0  0
   21.6100    0.0000   14.0000 C   0  0
   22.3050   -1.2037   14.0000 C   0  0
   23.6950   -1.2037   14.0000 C   0  0
  1  2  4  0
  2  3  4  0
  3  4  4  0
  4  5  4  0
  5  6  4  0
  1  6  4  0
M  CHG  1   1   1
M  END
> <minimizedAffinity>
-5.9

$$$$
";

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let files = ["crambin.pdb", "poses.sdf"].map(|name| dir.join(name));
    write(
        &files[0],
        include_str!("../../../core/tests/data/1crn.pdb"),
        0,
    );
    write(&files[1], POSES, 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    let sources = files.map(|file| Source::File(file.into()));
    if view::setup(&mut world, font, sources).is_err() {
        checks.push(("poses beside a protein are read", false));
        return;
    }
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);

    // Beside the cartoon, each record's molecule alone: its balls, its bonds' lines, its score.
    let mut each = Vec::new();
    for _ in 0..3 {
        let (balls, _, sticks) = counts(&run);
        each.push((balls, sticks, hud(&run)));
        press(&mut run, KeyCode::ArrowRight);
    }
    let says = |k: usize, what: &str| each[k].2.contains(what);
    checks.push((
        "a docking's poses are gone through beside their protein, each with its score and it alone",
        each[..2]
            .iter()
            .all(|(balls, sticks, _)| (*balls, *sticks) == (3, 2 * (1 + 3)))
            && (each[2].0, each[2].1) == (6, 2 * 2 * 6)
            && says(0, "330 atoms")
            && says(2, "333 atoms")
            && says(0, "cyanide · minimizedAffinity -4.5")
            && says(1, "minimizedAffinity -4.1")
            && says(2, "pyridinium · minimizedAffinity -5.9"),
    ));

    // A pick stays an atom of its molecule: not marked where that is not. (The third is the last.)
    press(&mut run, KeyCode::ArrowLeft);
    let nitrogen = 327 + 2;
    click_atom(&mut run, nitrogen);
    let halo = |run: &HeadlessFrames| copies(run, view(run).marks.halos()).len();
    let (picked, marked) = (view(&run).picks().atoms().to_vec(), halo(&run));
    press(&mut run, KeyCode::ArrowRight);
    let (gone, said) = (halo(&run), hud(&run).contains("not in this frame"));
    press(&mut run, KeyCode::ArrowLeft);
    checks.push((
        "an atom picked is marked in the frames that have it, and said not to be in the others",
        picked == [nitrogen] && marked == 1 && gone == 0 && said && halo(&run) == 1,
    ));

    // Coloured by the charge their file states; nothing of it is a run to smooth or lay over.
    press(&mut run, KeyCode::ArrowRight);
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.act(Action::Colour(Colouring::Charge));
    }
    seconds(&mut run, 0.1);
    let colours: Vec<Vec4> = copies(&run, sets(&run).0).iter().map(|c| c.color).collect();
    let nitrogen = colours.first().copied().unwrap_or_default();
    let charged = nitrogen.z > 4.0 * nitrogen.x && colours[1..].windows(2).all(|c| c[0] == c[1]);
    let legend = hud(&run).contains("charge: red −1, through grey, blue +1 e");
    press(&mut run, KeyCode::KeyE);
    let refused = hud(&run).contains("not smoothed: each frame is of another molecule");
    checks.push((
        "colours by the charges a file states, and no smoothing of frames of different molecules",
        charged && legend && refused,
    ));

    // N with nothing selected: what surrounds the ligand; and again, all of it.
    press(&mut run, KeyCode::Escape);
    press(&mut run, KeyCode::KeyN);
    let is_about = |run: &HeadlessFrames| hud(run).contains("residues within 5 of (ligand)");
    let narrowed = is_about(&run) && view(&run).plan.site.is_some();
    press(&mut run, KeyCode::KeyN);
    checks.push((
        "N with nothing selected shows what surrounds the ligand, and again all",
        narrowed && !is_about(&run) && view(&run).plan.site.is_none(),
    ));
    contacts(dir, checks);
}

fn contacts(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let file = dir.join("strands.pdb");
    write(&file, include_str!("../../../core/tests/data/1bna.pdb"), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    if view::setup(&mut world, font, [Source::File(file.into())]).is_err() {
        checks.push(("DNA is read", false));
        return;
    }
    let mut run = HeadlessFrames::new(world);
    seconds(&mut run, 0.1);
    let count = |run: &HeadlessFrames, kind: Kind| {
        let view = view(run);
        view.contacts.iter().filter(|c| c.kind == kind).count()
    };
    let dashes = |run: &HeadlessFrames| copies(run, view(run).notes.dashes());

    // Of one strand with all that is not of it: the other, once the water is hidden.
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.select("water").expect("there is water");
        v.act(Action::Hide);
        v.select("chain A").expect("there is a strand A");
    }
    press(&mut run, KeyCode::KeyX);
    let polar = [Kind::Hydrogen, Kind::Salt, Kind::Hydrophobic].map(|kind| count(&run, kind));
    let drawn = dashes(&run);
    let blue = crate::draw::opaque(Kind::Hydrogen.colour());
    let said = hud(&run);
    press(&mut run, KeyCode::KeyX);
    // (its bases' carbons are beside nitrogen and oxygen, and its sugars far from the other's)
    let more = hud(&run).contains("no hydrophobic contacts of chain A");
    press(&mut run, KeyCode::KeyX);
    let none = dashes(&run).len();
    checks.push((
        "X draws the 33 hydrogen bonds between DNA's strands, says by whose criterion, then all, none",
        polar == [33, 0, 0]
            && drawn.len() > 3 * 33
            && drawn.iter().all(|dash| dash.color.distance(blue) < KEPT)
            && said.contains("33 hydrogen bonds of chain A, blue · H···A < 2.5 Å")
            && said.contains("Baker & Hubbard 1984, hydrogens placed")
            && said.contains("no salt bridges of chain A")
            && more
            && none == 0,
    ));

    // With nothing selected and no ligand, of everything; undone, and done again.
    press(&mut run, KeyCode::Escape);
    press(&mut run, KeyCode::KeyX);
    let all = (count(&run, Kind::Hydrogen), dashes(&run).len());
    let said = hud(&run).contains("hydrogen bonds of everything, blue");
    press(&mut run, KeyCode::KeyX);
    let more = count(&run, Kind::Hydrophobic);
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.act(Action::Undo);
        v.act(Action::Undo);
    }
    seconds(&mut run, 0.1);
    let undone = dashes(&run).len();
    checks.push((
        "X with nothing selected draws those of everything; undone, none",
        all.0 >= 33 && all.1 > 3 * 33 && said && more > 0 && undone == 0,
    ));

    press(&mut run, KeyCode::KeyN);
    checks.push((
        "N with neither a selection nor a ligand says that nothing is selected",
        view(&run).plan.site.is_none() && hud(&run).contains("nothing is selected yet"),
    ));
}
