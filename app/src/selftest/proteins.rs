//! Which protein a chain is (`proteins`, `uniprot`): crambin, whose file says it is P01542 of UniProt's.

use super::*;

pub fn check(dir: &Path, checks: &mut Vec<(&'static str, bool)>) {
    let dir = &dir.join("proteins");
    let made = std::fs::create_dir_all(dir).is_ok();
    let path = dir.join("crambin.cif");
    write(&path, include_str!("../../../core/tests/data/1crn.cif"), 0);
    let mut world = World::new();
    let font = HeadlessFrames::font();
    let opens = view::setup(&mut world, font, [Source::File(path.into())]).is_ok();
    if !made || !opens {
        checks.push(("a protein is read for what UniProt calls it", false));
        return;
    }
    sequence::setup(&mut world, font);
    a_window(&mut world);
    let mut run = HeadlessFrames::new(world).add_plugin(gizmo::ui::UiPlugin);
    seconds(&mut run, 0.1);

    let said = match does(&mut run, dir, "proteins all") {
        Ok(Said::Answer(said)) => said,
        _ => String::new(),
    };
    let told = said.starts_with("chain A: P01542, 1 to 46 of it (as the file says");
    let selected = does(&mut run, dir, "select uniprot 10-12").is_ok();
    let three = {
        let view = view(&run);
        let found = view.selected();
        let residues = view
            .trajectory
            .labels
            .iter()
            .zip(found.map_or(&[][..], |f| &f.set.atoms));
        let mut numbers: Vec<_> = residues
            .filter(|(_, &is)| is)
            .map(|(l, _)| l.number)
            .collect();
        numbers.dedup();
        numbers.iter().map(|n| n.to_string()).collect::<Vec<_>>() == ["10", "11", "12"]
    };
    let other = does(&mut run, dir, "select uniprot Q00000").is_err();
    let listed = does(&mut run, dir, "protein-numbers all into p.csv").is_ok();
    until_written(&mut run);
    let table = std::fs::read_to_string(dir.join("p.csv")).unwrap_or_default();
    let is_listed =
        table.lines().count() == 47 && table.lines().nth(3) == Some("A,CYS,3,crambin,P01542,3");
    // What UniProt says of it, out of a file of its JSON.
    let json = dir.join("P01542.json");
    write(
        &json,
        include_str!("../../../core/tests/data/uniprot/P01542.json"),
        0,
    );
    let unasked = does(&mut run, dir, "select feature binding-site").is_err();
    let known = match does(&mut run, dir, "features P01542.json") {
        Ok(Said::Answer(said)) => said,
        _ => String::new(),
    };
    let is_known =
        known.starts_with("P01542 CRAM_CRAAB, Crambin: 3 disulfide bonds, 1 binding site");
    let bound = does(&mut run, dir, "select feature binding-site").is_ok();
    let three_bound = {
        let view = view(&run);
        let atoms = view
            .selected()
            .map_or(Vec::new(), |found| found.set.atoms.clone());
        let residues = view.trajectory.labels.iter().zip(&atoms);
        let mut numbers: Vec<_> = residues
            .filter(|(_, &is)| is)
            .map(|(l, _)| l.number)
            .collect();
        numbers.dedup();
        numbers.iter().map(|n| n.to_string()).collect::<Vec<_>>() == ["12", "13", "14"]
    };
    let featured = does(&mut run, dir, "feature-list all into f.csv").is_ok();
    until_written(&mut run);
    let features = std::fs::read_to_string(dir.join("f.csv")).unwrap_or_default();
    let are_listed = features.lines().count() == 9
        && features.lines().nth(2) == Some("P01542,CRAM_CRAAB,Disulfide bond,3,40,,,,2");
    let varied = does(&mut run, dir, "variant-list all into v.csv").is_ok();
    until_written(&mut run);
    let variants = std::fs::read_to_string(dir.join("v.csv")).unwrap_or_default();
    let has_variants = variants.lines().count() == 3
        && variants.lines().nth(1)
            == Some("P01542,22,22,P,S,in isoform SI,A,PRO,22,crambin,P as the protein");
    checks.push((
        "variant-list has the variants UniProt knows of a protein, each with the residue that lies there and what it is",
        varied && has_variants && does(&mut run, dir, "select variant").is_ok(),
    ));
    checks.push((
        "features takes in what UniProt says of a protein, feature selects by its kinds, and the table has each with how much of it is here",
        unasked && is_known && bound && three_bound && featured && are_listed,
    ));
    // Its domains, out of a file of PDBe's JSON.
    let json = dir.join("mappings.json");
    write(
        &json,
        include_str!("../../../core/tests/data/pdbe/1crn-mappings.json"),
        0,
    );
    let unfetched = does(&mut run, dir, "select domain pfam").is_err();
    let domains = match does(&mut run, dir, "domains mappings.json") {
        Ok(Said::Answer(said)) => said,
        _ => String::new(),
    };
    let are_known = domains.starts_with("Pfam: PF00321 Thionin (P01542 2-45) · CATH: 3.30.1350.10");
    let of_cath = does(&mut run, dir, "select domain cath").is_ok();
    let forty_two = {
        let view = view(&run);
        let atoms = view
            .selected()
            .map_or(Vec::new(), |found| found.set.atoms.clone());
        let residues = view.trajectory.labels.iter().zip(&atoms);
        let mut numbers: Vec<_> = residues
            .filter(|(_, &is)| is)
            .map(|(l, _)| l.number)
            .collect();
        numbers.dedup();
        numbers.len() == 42
    };
    let nothing = does(&mut run, dir, "select nothing").is_ok();
    let coloured = does(&mut run, dir, "colour cath").is_ok();
    settle(&mut run);
    seconds(&mut run, 0.1);
    let in_colours = hud(&run).contains("CATH: 2 domains, each in a colour; white is in none");
    let tabled = does(&mut run, dir, "domain-list all into d.csv").is_ok();
    until_written(&mut run);
    let table = std::fs::read_to_string(dir.join("d.csv")).unwrap_or_default();
    let has_each = table.lines().count() == 4
        && table.lines().nth(1) == Some("Pfam,PF00321,Thionin,P01542,2-45,44");
    checks.push((
        "domains takes in Pfam's and CATH's, domain selects them by name, a colouring has each in a colour of its own, and the table lists them",
        unfetched && are_known && of_cath && forty_two && nothing && coloured && in_colours
            && tabled && has_each,
    ));
    // What a validation report says of its residues, out of a file of the wwPDB's XML.
    let xml = dir.join("report.xml");
    write(
        &xml,
        include_str!("../../../core/tests/data/wwpdb/1crn_validation.xml"),
        0,
    );
    let unread = does(&mut run, dir, "validation RSRZ").is_err();
    let report = match does(&mut run, dir, "validation report.xml") {
        Ok(Said::Answer(said)) => said,
        _ => String::new(),
    };
    let is_read = report.starts_with("1CRN: 4 residues: 1 fit the density badly, 1 have clashes");
    let fitted = does(&mut run, dir, "validation RSRZ").is_ok();
    settle(&mut run);
    seconds(&mut run, 0.1);
    let by_fit = view(&run).look().1 == Colouring::Values && hud(&run).contains("RSRZ");
    let no_such = does(&mut run, dir, "validation B").is_err();
    let reported = does(&mut run, dir, "validation-list all into r.csv").is_ok();
    until_written(&mut run);
    let rows = std::fs::read_to_string(dir.join("r.csv")).unwrap_or_default();
    let has_rows = rows.lines().count() == 4
        && rows.lines().nth(2) == Some("A,2,THR,3.25,0.712,2,1,5,OUTLIER,OUTLIER");
    checks.push((
        "validation reads the wwPDB's report of an entry, colours the residues by its numbers, and the table has what it says of each",
        unread && is_read && fitted && by_fit && no_such && reported && has_rows,
    ));
    checks.push((
        "proteins says which protein of UniProt's a chain is, uniprot selects by its numbers, and the table has each residue's",
        told && selected && three && other && listed && is_listed,
    ));
}
