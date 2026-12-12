//! The molecular surface (5): crambin's, clicked and cut to a site; then a strand of 1BNA's hidden,
//! and a molecule that moves.

use super::*;

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let path = dir.join("surface-crambin.pdb");
    write(&path, include_str!("../../../core/tests/data/1crn.pdb"), 0);
    let mut world = World::new();
    if view::setup(
        &mut world,
        HeadlessFrames::font(),
        [Source::File(path.into())],
    )
    .is_err()
    {
        checks.push(("crambin is read for its surface", false));
        return;
    }
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world);
    run.frame(1.0 / 60.0, view::update);
    // While it is being made the cartoon stays, and the HUD says why.
    let ribbons = ribbon_vertices(&run);
    press(&mut run, KeyCode::Digit5);
    let waited = view(&run).is_behind()
        && (ribbon_vertices(&run), surface_vertices(&run)) == (ribbons, 0)
        && hud(&run).contains("surface: being made");
    settle(&mut run);
    let whole = surface_vertices(&run);
    let drawn = waited
        && whole > 0
        && ribbon_vertices(&run) == 0
        && counts(&run).0 == 0
        && mesh_colours(&run, view(&run).drawing.surfaces()[0]) == 4
        && surface_lies_on(&run, |_| true)
        && hud(&run).contains("surface: what water can touch");
    let (at, atom) = front_of_surface(&run, false);
    click(&mut run, at);
    checks.push((
        "5 draws crambin's surface once it is made; a click on it picks the atom there",
        drawn && view(&run).picks().atoms() == [atom],
    ));
    press(&mut run, KeyCode::Escape);

    // C: the old colours stay until the new are ready. Along the chain each amino acid has its own,
    // and more borders to cut; in either colouring no triangle is of two.
    let clean = surface_is_cut(&run);
    press(&mut run, KeyCode::KeyC);
    let kept = view(&run).is_behind() && surface_vertices(&run) == whole;
    settle(&mut run);
    while look(&run).1 != Colouring::Rainbow {
        press(&mut run, KeyCode::KeyC);
        settle(&mut run);
    }
    let coloured = mesh_colours(&run, view(&run).drawing.surfaces()[0]) > 40
        && surface_vertices(&run) > whole
        && surface_is_cut(&run)
        && surface_lies_on(&run, |_| true);
    while look(&run).1 != Colouring::Standard {
        press(&mut run, KeyCode::KeyC);
        settle(&mut run);
    }
    checks.push((
        "C colours the surface again once it is ready, every triangle in one colour",
        clean && kept && coloured && surface_vertices(&run) == whole,
    ));

    // N: the part of it that is the site's, about its atoms as they are drawn now, the camera
    // turned about them; N again, all of it. Then the cartoon, and no surface to click.
    let (in_site, _) = near(&run, atom);
    // Later than a double click's second.
    seconds(&mut run, 0.5);
    click(&mut run, at);
    press(&mut run, KeyCode::KeyN);
    settle(&mut run);
    let part = surface_vertices(&run);
    let cut = part > 0 && part < whole && surface_lies_on(&run, |a| in_site[a as usize]);
    press(&mut run, KeyCode::KeyN);
    settle(&mut run);
    let again = surface_vertices(&run) == whole && surface_lies_on(&run, |_| true);
    press(&mut run, KeyCode::Escape);
    press(&mut run, KeyCode::Digit4);
    checks.push((
        "N cuts the surface to the site's; N again, all of it; 4, the cartoon in its place",
        cut && again
            && (ribbon_vertices(&run), surface_vertices(&run)) == (ribbons, 0)
            && surface(&run).is_none(),
    ));

    // 6: the ribbons inside the same surface, which is drawn see-through, there at once. A click
    // goes to what is inside, and beside it to the surface. 5: as before.
    press(&mut run, KeyCode::Digit6);
    let material = |run: &HeadlessFrames| {
        let surface = view(run).drawing.surfaces()[0];
        let m = run.world.query::<&MaterialDesc>().get(surface).cloned();
        m.map(|m| (m.is_transparent, m.single_layer, m.albedo.w < 1.0))
    };
    let within = !view(&run).is_behind()
        && (ribbon_vertices(&run), surface_vertices(&run)) == (ribbons, whole)
        && material(&run) == Some((true, true, true))
        && hud(&run).contains("cartoon: 46 amino acids")
        && hud(&run).contains("surface: what water can touch");
    press(&mut run, KeyCode::Escape);
    let (at, nearest) = front_of_ribbons(&run);
    click(&mut run, at);
    let inside = view(&run).picks().atoms() == [nearest];
    press(&mut run, KeyCode::Escape);
    let (at, atom) = front_of_surface(&run, true);
    click(&mut run, at);
    let beside = view(&run).picks().atoms() == [atom];
    // N: the site's part of the surface, its atoms inside, no ribbon before them.
    press(&mut run, KeyCode::KeyN);
    settle(&mut run);
    let pocket = ribbon_vertices(&run) == 0
        && (1..whole).contains(&surface_vertices(&run))
        && counts(&run).0 > 0
        && !hud(&run).contains("cartoon:");
    press(&mut run, KeyCode::KeyN);
    settle(&mut run);
    press(&mut run, KeyCode::Escape);
    press(&mut run, KeyCode::Digit5);
    let solid = (ribbon_vertices(&run), surface_vertices(&run)) == (0, whole)
        && material(&run) == Some((false, false, false));
    checks.push((
        "6 draws the cartoon inside the surface, seen through; a click goes to what is inside first",
        within && inside && beside && pocket && solid,
    ));

    // 1BNA in its place, strand A hidden: strand B's surface alone. Then a molecule of three
    // atoms that moves: its surface with it.
    let dodecamer = dir.join("surface-1bna.pdb");
    write(
        &dodecamer,
        include_str!("../../../core/tests/data/1bna.pdb"),
        0,
    );
    let opened = open(&mut run, &dodecamer, false).is_ok();

    // N while the surface is being made: the camera turns to the site at once, in the cartoon still
    // there, and nothing moves when the surface comes.
    let c4 = view(&run).polymer.nucleic[0].nucleotides[5].c4;
    let place = |run: &HeadlessFrames| {
        let centre = centre_of(&view(run), c4);
        seen(run, centre).unwrap_or(Vec2::NAN)
    };
    let whole_view = place(&run);
    press(&mut run, KeyCode::Digit5);
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.pick(Some(c4));
    }
    press(&mut run, KeyCode::KeyN);
    // The tube on the screen passes the C4' where the view says it is.
    let passed = {
        let (mesh, centre) = (view(&run).drawing.ribbons(), centre_of(&view(&run), c4));
        run.world.query::<&MeshData>().get(mesh).is_some_and(|d| {
            let away = |v: &Vertex| (Vec3::from(v.position) - centre).length();
            d.vertices().iter().any(|v| away(v) < 0.7)
        })
    };
    let waiting = (view(&run).is_behind() && passed, place(&run));
    settle(&mut run);
    let still = waiting.0
        && (waiting.1 - whole_view).length() > 20.0
        && (waiting.1 - place(&run)).length() < 0.5;
    press(&mut run, KeyCode::KeyN);
    settle(&mut run);
    let both = surface_lies_on(&run, |_| true);
    press(&mut run, KeyCode::KeyH);
    settle(&mut run);
    let labels = view(&run).trajectory.labels.clone();
    let alone = surface_lies_on(&run, |a| labels[a as usize].chain == "B");
    checks.push((
        "N while a surface is made moves the camera alone; H closes a strand's over the other's place",
        opened && still && both && alone,
    ));

    // A molecule of three atoms that moves, played: each frame's surface on its atoms, whichever
    // frames there was time for. Then its file written again with fewer frames than the one on the
    // screen, an atom picked: the view goes to the last there is.
    let moving = dir.join("surface-water.xyz");
    write(&moving, xyz::write(&samples::water_stretch(600)), 0);
    let opened = open(&mut run, &moving, false).is_ok();
    press(&mut run, KeyCode::Digit5);
    settle(&mut run);
    press(&mut run, KeyCode::Space);
    let mut seen = std::collections::BTreeSet::new();
    let mut on_atoms = true;
    // As fast as the frames go, so that several pass while each surface is made.
    let begun = std::time::Instant::now();
    while seen.len() <= 5 && begun.elapsed().as_secs() < 5 {
        run.frame(1.0 / 60.0, view::update);
        on_atoms &= surface_lies_on(&run, |_| true);
        if !view(&run).is_behind() {
            let spot = surface(&run).map(|s| s.positions.clone());
            seen.insert(format!("{spot:?}"));
        }
    }
    press(&mut run, KeyCode::End);
    settle(&mut run);
    if let Some(mut v) = run.world.get_resource_mut::<View>() {
        v.pick(Some(1));
    }
    write(&moving, xyz::write(&samples::water_stretch(4)), 1);
    let mut shorter = false;
    for _ in 0..240 {
        run.frame(1.0 / 60.0, view::update);
        shorter |= view(&run).trajectory.frames.count() == 4;
    }
    settle(&mut run);
    checks.push((
        "a molecule that moves is played with its surface on it, and followed when its file shrinks",
        opened
            && on_atoms
            && seen.len() > 5
            && shorter
            && view(&run).frame() == 3
            && picked(&run).0 == [1]
            && surface_lies_on(&run, |_| true),
    ));
}

/// The spot of the surface drawn that is nearest the camera, in the window, and the atom it is the
/// surface of; `beside` the ribbons, the nearest with no alpha carbon before or behind it.
fn front_of_surface(run: &HeadlessFrames, beside: bool) -> (Vec2, u32) {
    let v = view(run);
    let surface = surface(run).expect("a surface");
    let eye = v.eye.orbit.eye();
    let carbons: Vec<Vec3> = v
        .polymer
        .monomers()
        .map(|(_, trace)| centre_of(&v, trace) - eye)
        .collect();
    let clear = |spot: Vec3| {
        let along = (spot - eye).normalize();
        carbons.iter().all(|c| c.cross(along).length() > 1.5)
    };
    let spot = surface
        .triangles
        .iter()
        .flatten()
        .map(|&k| Vec3::from(surface.positions[k as usize]))
        .filter(|&spot| !beside || clear(spot))
        .min_by(|a, b| (*a - eye).length().total_cmp(&(*b - eye).length()))
        .expect("triangles");
    let hit = surface.first_hit(eye.to_array(), (spot - eye).to_array());
    let at = seen(run, spot).expect("in view");
    (at, hit.expect("the surface").atom)
}

/// The alpha carbon nearest the camera of those behind another atom's surface, in the window, and
/// which atom it is.
fn front_of_ribbons(run: &HeadlessFrames) -> (Vec2, u32) {
    let v = view(run);
    let surface = surface(run).expect("a surface");
    let eye = v.eye.orbit.eye();
    let to = |atom: u32| centre_of(&v, atom) - eye;
    let mut carbons: Vec<u32> = v.polymer.monomers().map(|(_, trace)| trace).collect();
    carbons.sort_by(|&a, &b| to(a).length().total_cmp(&to(b).length()));
    let behind = |k: usize| {
        let along = to(carbons[k]).normalize();
        let hit = surface.first_hit(eye.to_array(), along.to_array());
        // And no nearer one before it, which the click would meet.
        let nearer = carbons[..k].iter();
        hit.is_some_and(|hit| hit.atom != carbons[k])
            && nearer
                .map(|&c| to(c).cross(along).length())
                .all(|d| d > 1.5)
    };
    let k = (0..carbons.len()).find(|&k| behind(k));
    let atom = carbons[k.expect("an alpha carbon behind another atom")];
    let at = seen(run, eye + to(atom)).expect("in view");
    (at, atom)
}

/// Whether the surface drawn lies on the atoms it is the surface of, as they are drawn now, and is
/// only of those `which` says.
fn surface_lies_on(run: &HeadlessFrames, which: impl Fn(u32) -> bool) -> bool {
    let v = view(run);
    let Some(surface) = surface(run).filter(|s| !s.triangles.is_empty()) else {
        return false;
    };
    surface.triangles.iter().flatten().all(|&k| {
        let atom = surface.owner[k as usize];
        let away = Vec3::from(surface.positions[k as usize]) - centre_of(&v, atom);
        let radius = v.trajectory.elements[atom as usize].vdw_radius() as f32;
        which(atom) && (-0.1..1.4).contains(&(away.length() - radius))
    })
}

/// Whether every triangle drawn of the surface has its three corners in one colour.
fn surface_is_cut(run: &HeadlessFrames) -> bool {
    let v = view(run);
    let colours = look(run).1.atoms(&v.trajectory, &v.polymer);
    surface(run).is_some_and(|surface| {
        surface.triangles.iter().all(|tri| {
            let [a, b, c] = tri.map(|k| colours[surface.owner[k as usize] as usize]);
            a == b && b == c
        })
    })
}
