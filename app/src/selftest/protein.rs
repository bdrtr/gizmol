//! Crambin from its PDB file, in a view of its own: opened as a cartoon, picked on its ribbon,
//! shown in another style and back, coloured three ways, and its helices and strands worked out
//! once the file no longer states them.

use super::*;

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let path = dir.join("crambin.pdb");
    let text = include_str!("../../../core/tests/data/1crn.pdb");
    write(&path, text, 0);
    let mut world = World::new();
    if view::setup(
        &mut world,
        HeadlessFrames::font(),
        [Source::File(path.clone().into())],
    )
    .is_err()
    {
        checks.push(("crambin is read", false));
        return;
    }
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world);
    seconds(&mut run, 0.25);
    let balls = |run: &HeadlessFrames| copies(run, sets(run).0).len();
    checks.push((
        "a protein opens as a cartoon: ribbons, no balls, its structure as the file states",
        look(&run).0 == Style::Cartoon
            && ribbon_vertices(&run) > 0
            && balls(&run) == 0
            && hud(&run).contains(
                "cartoon: 46 amino acids in 1 chain · helices and strands as the file states",
            ),
    ));

    // A click on the ribbon where it passes an alpha carbon picks one.
    let ca = view(&run).polymer.backbones[0].residues[9].ca;
    click_atom(&mut run, ca);
    let picked = view(&run).picks().atoms().to_vec();
    let name = |a: &u32| view(&run).trajectory.labels[*a as usize].name;
    checks.push((
        "a click on the ribbon picks an alpha carbon",
        picked.len() == 1 && name(&picked[0]) == "CA" && hud(&run).contains("\n1  C  CA "),
    ));

    // With it picked the keys are for its residue: over the cartoon, in licorice and then in
    // balls, its own atoms alone.
    let ribbons = ribbon_vertices(&run);
    let labels = view(&run).trajectory.labels.clone();
    let number = &labels[picked[0] as usize].number;
    let residue = labels.iter().filter(|l| l.number == *number).count();
    let keys = format!("selected: chain A and {number} · 1 residue, {residue} atoms · ");
    let target = hud(&run).contains(&format!("{keys}cartoon"));
    press(&mut run, KeyCode::Digit3);
    let licorice = (ribbon_vertices(&run), balls(&run), look(&run).0);
    press(&mut run, KeyCode::Digit2);
    let parts = view(&run).scene.parts.len();
    let filling = hud(&run).contains(&format!("{keys}space filling"));
    press(&mut run, KeyCode::Escape);
    checks.push((
        "3 with a residue picked draws it in licorice over the cartoon; 2, the same one in balls",
        target
            && licorice == (ribbons, residue, Style::Cartoon)
            && filling
            && parts == 2
            && balls(&run) == residue,
    ));

    press(&mut run, KeyCode::Digit1);
    let as_balls = (ribbon_vertices(&run), balls(&run));
    press(&mut run, KeyCode::Digit4);
    checks.push((
        "1 draws its 327 atoms and no ribbons; 4 the cartoon again, the residue over it",
        as_balls == (0, 327) && ribbon_vertices(&run) == ribbons && balls(&run) == residue,
    ));
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.show(view::Look::default()).expect("everything is there");
    }
    run.frame(1.0 / 60.0, view::update);

    // C steps the colouring: by structure (helix, strand, coil), by chain (crambin has one), a
    // rainbow (an amino acid each), by B factor, its scale in the HUD, by hydrophobicity (crambin's
    // fifteen kinds of amino acid have thirteen numbers), and back.
    let mut seen = Vec::new();
    let mut scaled = Vec::new();
    for _ in 0..5 {
        scaled.push(hud(&run).contains("B factor: blue"));
        seen.push((
            mesh_colours(&run, view(&run).drawing.ribbons()),
            hud(&run).contains(&*look(&run).1.name()),
        ));
        press(&mut run, KeyCode::KeyC);
    }
    checks.push((
        "C colours the cartoon by structure, by chain, as a rainbow, by two numbers, and back",
        seen[..3] == [(3, true), (1, true), (46, true)]
            && seen[3].0 > 20
            && seen[3].1
            && seen[4] == (13, true)
            && scaled == [false, false, false, true, false]
            && mesh_colours(&run, view(&run).drawing.ribbons()) == 3,
    ));

    // N on Tyr 29's alpha carbon: the residues around it in ball and stick over the cartoon, the
    // camera nearer; N again, everything as it was.
    press(&mut run, KeyCode::Escape);
    let tyr = view(&run).polymer.backbones[0].residues[28].ca;
    click_atom(&mut run, tyr);
    let before = (view(&run).eye.orbit.distance, balls(&run));
    press(&mut run, KeyCode::KeyN);
    let (atoms, residues) = near(&run, tyr);
    let atoms = atoms.iter().filter(|&&a| a).count();
    let narrowed = (
        balls(&run),
        ribbon_vertices(&run) > 0,
        view(&run).eye.orbit.distance,
    );
    let said = hud(&run).contains(&format!(
        "site: {residues} residues, residues within 5 of (chain A and 29) ·"
    ));
    press(&mut run, KeyCode::KeyN);
    let after = (view(&run).eye.orbit.distance, balls(&run));
    checks.push((
        "N shows the residues around the picked one over the cartoon, nearer; N again, all",
        atoms == narrowed.0 && narrowed.1 && narrowed.2 < before.0 && said && after == before,
    ));
    press(&mut run, KeyCode::Escape);

    // P, the view turned: a picture of it beside the file, twice the window's size, and the HUD
    // says where. Without a graphics driver (a CI machine) the HUD says why there is none.
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.eye.orbit.yaw += 1.0;
    }
    if draws_by_processor() {
        println!("[test] --   P: not tried, a picture that large takes the processor minutes");
    } else {
        press(&mut run, KeyCode::KeyP);
        let drawing = hud(&run).contains("picture: drawing");
        for _ in 0..600 {
            if !hud(&run).contains("picture: drawing") {
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(20));
            run.frame(1.0 / 60.0, view::update);
        }
        let out = dir.join("crambin-1.png");
        let said = hud(&run);
        let written = image::image_dimensions(&out).ok() == Some((2560, 1600))
            && said.contains(&format!("picture: {}", out.display()));
        let no_driver =
            !out.exists() && said.contains("picture: not drawn: cannot draw without a window");
        checks.push((
            "P draws the view, turned, into a picture beside the file, twice the window's size",
            drawing && (written || no_driver),
        ));
    }

    // The file without its HELIX and SHEET records: the structure from hydrogen bonds.
    let stated = view(&run).structure.clone();
    let unstated: String = text
        .lines()
        .filter(|l| !l.starts_with("HELIX") && !l.starts_with("SHEET"))
        .map(|l| format!("{l}\n"))
        .collect();
    write(&path, &unstated, 1);
    seconds(&mut run, 1.5);
    let found = view(&run).structure.clone();
    checks.push((
        "a file that states no helices: found from hydrogen bonds",
        hud(&run).contains("helices and strands from hydrogen bonds")
            && found.len() == 1
            && found != stated
            && found[0].iter().filter(|&&k| k == Secondary::Helix).count() >= 15,
    ));
}
