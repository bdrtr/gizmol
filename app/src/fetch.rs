//! Structures by identifier: `gizmol 4hhb`, or F in the window — an entry of the Protein Data Bank,
//! or a protein's predicted structure from AlphaFold's database. And maps, which are entries of their own
//! here: the electron density of an X-ray structure and the differences to it, as PDBe works them out
//! (`1iep-density`, `1iep-differences`), and what cryo-EM reconstructed, of the Electron Microscopy Data
//! Bank (`EMD-11638`). These can be of hundreds of megabytes: how large they are is asked first
//! ([`size_of`]).
//!
//! With an entry of the PDB's comes what SIFTS says its chains are, which proteins of UniProt's, asked of PDBe
//! once and kept beside it ([`proteins_of`]); and, when it is asked for, what UniProt says of those proteins
//! ([`Entry::Protein`]), their domains ([`Entry::Domains`]) and the entry's validation report
//! ([`Entry::Validation`]).
//!
//! Nothing else in gizmol uses the network, and this only for the entry asked for. What was
//! fetched is kept in the platform's folder for such files ([`folder`]) and read from there the
//! next time; delete a file there to have it fetched again. In a browser it is kept until the page
//! is closed (`crate::host`).

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;
#[cfg(not(target_arch = "wasm32"))]
use std::time::Duration;

use crate::host::Pending;

/// An entry of a public archive.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Entry {
    /// The Protein Data Bank's, by its four characters, in capitals: `4HHB`.
    Pdb(String),
    /// AlphaFold's database's, by the protein's UniProt accession: `P69905`.
    AlphaFold(String),
    /// How far that prediction trusts where its parts lie to one another, by the same accession. It is not
    /// shown by itself, so nobody names it.
    AlignedError(String),
    /// What UniProt says of a protein, by its accession there. It is not shown by itself either.
    Protein(String),
    /// The wwPDB's validation report of an entry of the PDB's, by the entry's characters. Nor is this shown
    /// by itself.
    Validation(String),
    /// The domains of an entry of the PDB's, as Pfam and CATH have them and SIFTS lays them along its chains,
    /// by the entry's characters. Nor is this.
    Domains(String),
    /// The electron density of an X-ray entry of the PDB's, 2mFo−DFc, by the entry's characters.
    Density(String),
    /// The differences of what was measured to its model, mFo−DFc.
    Differences(String),
    /// The Electron Microscopy Data Bank's, by its number: `11638`.
    Volume(String),
}

impl Entry {
    /// The entry `text` names, in any case: `4hhb` or `pdb_00004hhb`; `P69905`, `AF-P69905` or
    /// `AF-P69905-F1`; `1iep-density` or `1iep-2fofc`, `1iep-differences` or `1iep-fofc`; `EMD-11638`.
    pub fn parse(text: &str) -> Option<Entry> {
        let text = text.trim().to_ascii_uppercase();
        let pdb = text.strip_prefix("PDB_0000").unwrap_or(&text);
        if is_pdb(pdb) {
            return Some(Entry::Pdb(pdb.to_string()));
        }
        if let Some((of, what)) = pdb.split_once(['-', '_']) {
            let is_number =
                |t: &str| (4..=6).contains(&t.len()) && t.bytes().all(|b| b.is_ascii_digit());
            match what {
                "DENSITY" | "2FOFC" if is_pdb(of) => return Some(Entry::Density(of.into())),
                "DIFFERENCES" | "FOFC" if is_pdb(of) => return Some(Entry::Differences(of.into())),
                number if of == "EMD" && is_number(number) => {
                    return Some(Entry::Volume(number.into()))
                }
                _ => {}
            }
        }
        let protein = text.strip_prefix("AF-").unwrap_or(&text);
        let protein = protein.strip_suffix("-F1").unwrap_or(protein);
        is_accession(protein).then(|| Entry::AlphaFold(protein.to_string()))
    }

    /// What it is called: `4HHB`, `P69905`, `1IEP-density`, `EMD-11638`.
    pub fn id(&self) -> String {
        match self {
            Entry::Pdb(id) | Entry::AlphaFold(id) => id.clone(),
            Entry::Density(id) => format!("{id}-density"),
            Entry::Differences(id) => format!("{id}-differences"),
            Entry::Volume(number) => format!("EMD-{number}"),
            Entry::AlignedError(protein) => format!("the predicted aligned error of {protein}"),
            Entry::Protein(protein) => format!("what is known of {protein}"),
            Entry::Domains(id) => format!("the domains of {id}"),
            Entry::Validation(id) => format!("the validation report of {id}"),
        }
    }

    /// Whether it is a map.
    pub fn is_map(&self) -> bool {
        matches!(
            self,
            Entry::Density(_) | Entry::Differences(_) | Entry::Volume(_)
        )
    }

    /// Its name, and whose it is: `4HHB from the PDB`.
    pub fn describe(&self) -> String {
        match self {
            Entry::Pdb(id) => format!("{id} from the PDB"),
            Entry::AlphaFold(_) | Entry::AlignedError(_) => {
                format!("{} from AlphaFold's database", self.id())
            }
            Entry::Density(_) | Entry::Differences(_) | Entry::Domains(_) => {
                format!("{} from PDBe", self.id())
            }
            Entry::Volume(_) => format!("{} from the EMDB", self.id()),
            Entry::Protein(_) => format!("{} from UniProt", self.id()),
            Entry::Validation(_) => format!("{} from the wwPDB", self.id()),
        }
    }

    /// Why its archive has none.
    fn none_there(&self) -> String {
        match self {
            Entry::Density(_) | Entry::Differences(_) => format!(
                "{}: there is none: it has those of X-ray structures whose data were deposited",
                self.describe()
            ),
            _ => format!("{}: there is no such entry", self.describe()),
        }
    }

    /// The names of the file it is kept in: a structure's as BinaryCIF, smaller and sooner read, and as
    /// text, which gizmol 0.1 fetched and which is fetched still where there is no other.
    fn file_names(&self) -> Vec<String> {
        let each = |name: &dyn Fn(&str) -> String| ["bcif", "cif"].map(name).to_vec();
        match self {
            Entry::Pdb(id) => each(&|kind| format!("{}.{kind}.gz", id.to_ascii_lowercase())),
            Entry::AlphaFold(protein) => each(&|kind| format!("AF-{protein}-F1.{kind}")),
            Entry::Density(_) | Entry::Differences(_) => {
                vec![format!("{}.ccp4", self.id().to_ascii_lowercase())]
            }
            Entry::Volume(number) => vec![format!("emd_{number}.map.gz")],
            Entry::AlignedError(protein) => vec![format!("AF-{protein}-F1-pae.json")],
            Entry::Protein(protein) => vec![format!("{protein}.uniprot.json")],
            Entry::Domains(id) => vec![format!("{}.domains.json", id.to_ascii_lowercase())],
            Entry::Validation(id) => {
                vec![format!("{}.validation.xml.gz", id.to_ascii_lowercase())]
            }
        }
    }

    /// The name of the file that what its archive says of it is kept in: of a map of the EMDB's, the level
    /// its authors advise; of an entry of the PDB's, which proteins its chains are.
    fn said_name(&self) -> Option<String> {
        match self {
            Entry::Volume(number) => Some(format!("emd_{number}.json")),
            Entry::Pdb(id) => Some(format!("{}.proteins.json", id.to_ascii_lowercase())),
            _ => None,
        }
    }

    /// Reads the file at `path` as what it is, so that it is known to be one.
    fn check(&self, path: &Path) -> Result<(), String> {
        if let Entry::AlignedError(_) = self {
            return gizmol_core::aligned_error::AlignedError::read(path).map(|_| ());
        }
        if let Entry::Validation(_) = self {
            let bytes = gizmol_core::files::read(path).map_err(|e| e.to_string())?;
            return gizmol_core::validation::Report::read(&bytes).map(|_| ());
        }
        if let Entry::Domains(_) = self {
            let text = gizmol_core::files::read_to_string(path).map_err(|e| e.to_string())?;
            return gizmol_core::domains::stated(&text, &[]).map(|_| ());
        }
        if let Entry::Protein(_) = self {
            let text = gizmol_core::files::read_to_string(path).map_err(|e| e.to_string())?;
            return gizmol_core::features::read(&text).map(|_| ());
        }
        let (read, what) = match self.is_map() {
            true => (gizmol_core::formats::read_maps(path).map(|_| ()), "map"),
            false => (gizmol_core::read(path).map(|_| ()), "structure"),
        };
        read.map_err(|e| format!("{}: not a {what}: {e}", self.describe()))
    }
}

/// A digit, then three letters or digits, as the PDB numbers its entries: capitals here.
fn is_pdb(text: &str) -> bool {
    let b = text.as_bytes();
    b.len() == 4
        && (b'1'..=b'9').contains(&b[0])
        && b[1..].iter().all(|c| c.is_ascii_alphanumeric())
}

/// UniProt's accessions, as its help gives them: `[OPQ][0-9][A-Z0-9]{3}[0-9]`, or
/// `[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}`; capitals here.
fn is_accession(text: &str) -> bool {
    let b = text.as_bytes();
    if !matches!(b.len(), 6 | 10) || !b.iter().all(|c| c.is_ascii_alphanumeric()) {
        return false;
    }
    let digit = |k: usize| b[k].is_ascii_digit();
    let letter = |k: usize| b[k].is_ascii_uppercase();
    let first = letter(0) && digit(1) && digit(5);
    match b[0] {
        b'O' | b'P' | b'Q' => b.len() == 6 && first,
        _ => first && letter(2) && (b.len() == 6 || letter(6) && digit(9)),
    }
}

/// Where the archives are.
struct Archives {
    /// The PDB's files as BinaryCIF, `ID.bcif.gz` after it, and as text, `ID.cif.gz`: every entry it
    /// has had is there, also one that another took the place of.
    pdb: [String; 2],
    /// AlphaFold's database's predictions, the accession after it: it answers with where their
    /// files are.
    alphafold: String,
    /// Where AlphaFold's database keeps its files: an answer that names a file elsewhere is not
    /// followed.
    alphafold_files: String,
    /// PDBe's maps of X-ray entries, `ID.ccp4` after it, and `ID_diff.ccp4`.
    pdbe: String,
    /// The EMDB's files, as the wwPDB has them: the EBI's own server refuses some who ask.
    emdb: String,
    /// What the EMDB says of a map, `EMD-` and its number after it.
    emdb_said: String,
    /// Which proteins of UniProt's the chains of an entry of the PDB's are, as SIFTS has it at PDBe, the
    /// entry's name after it.
    proteins: String,
    /// UniProt's entries, the accession and `.json` after it.
    uniprot: String,
    /// What SIFTS lays along the chains of an entry of the PDB's, at PDBe, the entry's name after it.
    along: String,
    /// The wwPDB's validation reports: the two middle characters of the entry's name, the name, and the
    /// file's after it.
    validation: String,
}

impl Default for Archives {
    fn default() -> Self {
        Archives {
            pdb: [
                "https://models.rcsb.org/".into(),
                "https://files.rcsb.org/download/".into(),
            ],
            alphafold: "https://alphafold.ebi.ac.uk/api/prediction/".into(),
            alphafold_files: "https://alphafold.ebi.ac.uk/files/".into(),
            pdbe: "https://www.ebi.ac.uk/pdbe/entry-files/".into(),
            emdb: "https://files.wwpdb.org/pub/emdb/structures/".into(),
            emdb_said: "https://www.ebi.ac.uk/emdb/api/entry/map/".into(),
            proteins: "https://www.ebi.ac.uk/pdbe/api/mappings/uniprot_segments/".into(),
            uniprot: "https://rest.uniprot.org/uniprotkb/".into(),
            along: "https://www.ebi.ac.uk/pdbe/api/mappings/".into(),
            validation: "https://files.wwpdb.org/pub/pdb/validation_reports/".into(),
        }
    }
}

impl Archives {
    /// What is asked first: AlphaFold's database for where the files of `entry` are, the EMDB for what
    /// it says of the map.
    fn asked_first(&self, entry: &Entry) -> Option<String> {
        match entry {
            Entry::AlphaFold(protein) | Entry::AlignedError(protein) => {
                Some(format!("{}{protein}", self.alphafold))
            }
            Entry::Volume(_) => Some(format!("{}{}", self.emdb_said, entry.id())),
            _ => None,
        }
    }

    /// What is asked once `entry` is there, and kept beside it ([`Entry::said_name`]): of an entry of the
    /// PDB's, which proteins its chains are. The entry is there without it.
    fn asked_after(&self, entry: &Entry) -> Option<String> {
        match entry {
            Entry::Pdb(id) => Some(format!("{}{}", self.proteins, id.to_ascii_lowercase())),
            _ => None,
        }
    }

    /// Where the files of `entry` are, as [`Entry::file_names`] has them: of AlphaFold's, as its
    /// database's `answer` says, and none outside its own.
    fn files_of(&self, entry: &Entry, answer: Option<&str>) -> Result<Vec<Option<String>>, String> {
        let pdbe = |id: &str, what: &str| {
            let id = id.to_ascii_lowercase();
            vec![Some(format!("{}{id}{what}.ccp4", self.pdbe))]
        };
        match entry {
            Entry::Pdb(id) => {
                let [binary, text] = &self.pdb;
                let files = [
                    format!("{binary}{id}.bcif.gz"),
                    format!("{text}{id}.cif.gz"),
                ];
                return Ok(files.map(Some).to_vec());
            }
            Entry::Density(id) => return Ok(pdbe(id, "")),
            Entry::Differences(id) => return Ok(pdbe(id, "_diff")),
            Entry::Volume(number) => {
                let name = format!("EMD-{number}/map/emd_{number}.map.gz");
                return Ok(vec![Some(format!("{}{name}", self.emdb))]);
            }
            Entry::Protein(protein) => {
                return Ok(vec![Some(format!("{}{protein}.json", self.uniprot))]);
            }
            Entry::Domains(id) => {
                let id = id.to_ascii_lowercase();
                return Ok(vec![Some(format!("{}{id}", self.along))]);
            }
            Entry::Validation(id) => {
                let id = id.to_ascii_lowercase();
                let middle = id.get(1..3).unwrap_or_default();
                let file = format!("{middle}/{id}/{id}_validation.xml.gz");
                return Ok(vec![Some(format!("{}{file}", self.validation))]);
            }
            Entry::AlphaFold(_) | Entry::AlignedError(_) => {}
        }
        let named: &[&str] = match entry {
            Entry::AlignedError(_) => &["paeDocUrl"],
            _ => &["bcifUrl", "cifUrl"],
        };
        let addresses = file_addresses(answer.unwrap_or_default(), named);
        let within = |address: &&String| address.starts_with(&self.alphafold_files);
        if let Some(elsewhere) = addresses.iter().flatten().find(|a| !within(a)) {
            return Err(format!(
                "{}: its answer names a file outside {}, which is not fetched: {elsewhere}",
                entry.describe(),
                self.alphafold_files
            ));
        }
        Ok(addresses)
    }
}

/// The folder what is fetched is kept in (`crate::host::fetched_folder`).
pub fn folder() -> PathBuf {
    crate::host::fetched_folder()
}

/// The file `entry` is kept in, or will be once it is fetched; but see [`found`].
pub fn path_of(entry: &Entry) -> PathBuf {
    let first = entry.file_names().swap_remove(0);
    kept(&folder(), entry).unwrap_or_else(|| folder().join(first))
}

/// Which proteins of UniProt's the chains of the entry at `path` are, as SIFTS had it when the entry was
/// fetched; nothing for a file that is no entry fetched, or was fetched without.
pub fn proteins_of(path: &Path) -> Option<Vec<gizmol_core::Stretch>> {
    let said = folder().join(entry_at(path)?.said_name()?);
    let said = gizmol_core::files::read_to_string(&said).ok()?;
    gizmol_core::proteins::stated(&said).ok()
}

/// The level that the map at `path` is best seen at, as its authors told the archive it was fetched from.
pub fn advised_level(path: &Path) -> Option<f64> {
    let said = folder().join(entry_at(path)?.said_name()?);
    level_in(&gizmol_core::files::read_to_string(&said).ok()?)
}

/// The level that the EMDB's answer has for a map: the one it is first to be seen at, or the first.
fn level_in(answer: &str) -> Option<f64> {
    let answer: serde_json::Value = serde_json::from_str(answer).ok()?;
    let levels = answer
        .get("map")?
        .get("contour_list")?
        .get("contour")?
        .as_array()?;
    let is_first = |level: &&serde_json::Value| level.get("primary").is_some_and(|p| p == true);
    let level = levels.iter().find(is_first).or(levels.first())?;
    level.get("level")?.as_f64().filter(|level| *level > 0.0)
}

/// The file in `folder` that `entry` is kept in, if it is.
fn kept(folder: &Path, entry: &Entry) -> Option<PathBuf> {
    let mut files = entry.file_names().into_iter().map(|name| folder.join(name));
    files.find(|file| gizmol_core::files::is_there(file).is_ok())
}

/// The file at `path`; where there is none and it is an entry's, the one that is kept in after all:
/// which that is, is known once it has been fetched.
pub fn found(path: &Path) -> PathBuf {
    match entry_at(path).filter(|_| gizmol_core::files::is_there(path).is_err()) {
        Some(entry) => path_of(&entry),
        None => path.to_path_buf(),
    }
}

/// The entry kept in the file at `path`, if it is one of those fetched.
pub fn entry_at(path: &Path) -> Option<Entry> {
    let name = path.file_name()?.to_str()?;
    let entry = Entry::parse(name.split('.').next()?)?;
    let files = entry.file_names().into_iter();
    files
        .map(|name| folder().join(name))
        .any(|file| file == path)
        .then_some(entry)
}

/// The file of `entry`, fetched unless it is kept already; or why there is none.
#[cfg(not(target_arch = "wasm32"))]
pub fn fetch(entry: &Entry) -> Result<PathBuf, String> {
    fetch_into(&folder(), &Archives::default(), entry, &Progress::default())
}

/// How far the fetching of something has come, bytes.
#[derive(Default)]
struct Progress {
    come: AtomicU64,
    /// Of how many, or 0 where the server has not said.
    of: AtomicU64,
}

impl Progress {
    /// It in words, of what is worth them: ` (12 of 62 MB)`.
    fn said(&self) -> String {
        let [come, of] = [&self.come, &self.of].map(|bytes| bytes.load(Ordering::Relaxed));
        match of {
            0..1_000_000 => String::new(),
            _ => format!(" ({} of {})", come / 1_000_000, megabytes(of)),
        }
    }
}

/// `bytes` in words: `62 MB`.
pub fn megabytes(bytes: u64) -> String {
    format!("{} MB", (bytes as f64 / 1e6).round().max(1.0))
}

#[cfg(not(target_arch = "wasm32"))]
fn fetch_into(
    folder: &Path,
    archives: &Archives,
    entry: &Entry,
    progress: &Progress,
) -> Result<PathBuf, String> {
    if let Some(kept) = kept(folder, entry) {
        // (one fetched by a gizmol that did not ask yet)
        ask_after(folder, archives, entry);
        return Ok(kept);
    }
    std::fs::create_dir_all(folder).map_err(|e| format!("{}: {e}", folder.display()))?;
    let answer = archives.asked_first(entry).map(|address| {
        let said = get(&address, entry)?.read_to_string();
        said.map_err(|e| format!("{}: {e}", entry.describe()))
    });
    // (a map is there without what is said of it)
    let answer = match answer.transpose() {
        Err(_) if entry.is_map() => None,
        answer => answer?,
    };
    let addresses = archives.files_of(entry, answer.as_deref())?;
    // Where the first is not to be had, the other; and why not, if neither is.
    let mut fetched = Err(format!("{}: its answer names no file", entry.describe()));
    for (address, name) in addresses.iter().zip(entry.file_names()) {
        if let Some(address) = address.as_ref().filter(|_| fetched.is_err()) {
            fetched = fetch_file(address, entry, &folder.join(name), progress);
        }
    }
    if let (Ok(_), Some(answer), Some(name)) = (&fetched, answer, entry.said_name()) {
        std::fs::write(folder.join(name), answer).ok();
    }
    if fetched.is_ok() {
        ask_after(folder, archives, entry);
    }
    fetched
}

/// Has what is asked once `entry` is there kept beside it, unless it is: an answer that is what it should
/// be, or that there is none to have, so that it is asked once. Nothing where the server is not reached.
#[cfg(not(target_arch = "wasm32"))]
fn ask_after(folder: &Path, archives: &Archives, entry: &Entry) {
    let (Some(address), Some(name)) = (archives.asked_after(entry), entry.said_name()) else {
        return;
    };
    let kept = folder.join(name);
    if kept.exists() {
        return;
    }
    let Ok(answer) = agent().get(&address).call() else {
        return;
    };
    let said = match answer.status().as_u16() {
        200 => answer.into_body().read_to_string().ok(),
        404 => Some("{}".into()),
        _ => None,
    };
    if let Some(said) = said.filter(|said| gizmol_core::proteins::stated(said).is_ok()) {
        std::fs::write(kept, said).ok();
    }
}

/// How many bytes are to be fetched for `entries`, but for those kept already.
#[cfg(not(target_arch = "wasm32"))]
pub fn size_of(entries: &[Entry]) -> Result<u64, String> {
    sizes_in(&folder(), &Archives::default(), entries)
}

#[cfg(not(target_arch = "wasm32"))]
fn sizes_in(folder: &Path, archives: &Archives, entries: &[Entry]) -> Result<u64, String> {
    let missing = entries.iter().filter(|entry| kept(folder, entry).is_none());
    let sizes = missing.map(|entry| {
        let address = archives.files_of(entry, None)?.into_iter().flatten().next();
        let Some(address) = address else {
            return Ok(0);
        };
        let answer = answered(agent().head(&address).call(), entry)?;
        let length = answer.headers().get("content-length");
        let length = length.and_then(|length| length.to_str().ok()?.parse().ok());
        Ok(length.unwrap_or(0))
    });
    sizes.sum()
}

/// The same in a browser.
#[cfg(target_arch = "wasm32")]
async fn size_in_browser(entries: &[Entry]) -> Result<u64, String> {
    let (folder, archives, mut sizes) = (folder(), Archives::default(), 0);
    for entry in entries.iter().filter(|e| kept(&folder, e).is_none()) {
        let address = archives.files_of(entry, None)?.into_iter().flatten().next();
        if let Some(address) = address {
            let size = crate::host::browser::size(&address).await;
            sizes += size.map_err(|failed| why_not(failed, entry))?;
        }
    }
    Ok(sizes)
}

/// The same in a browser, which asks the network as it gets to it, and keeps what it fetched given
/// under the folder's name (`crate::host`).
#[cfg(target_arch = "wasm32")]
async fn fetch_in_browser(entry: &Entry) -> Result<PathBuf, String> {
    let (folder, archives) = (folder(), Archives::default());
    if let Some(kept) = kept(&folder, entry) {
        return Ok(kept);
    }
    let answer = match archives.asked_first(entry) {
        Some(address) => match got(&address, entry).await {
            Err(_) if entry.is_map() => None,
            answer => Some(String::from_utf8_lossy(&answer?).into_owned()),
        },
        None => None,
    };
    let addresses = archives.files_of(entry, answer.as_deref())?;
    let mut fetched = Err(format!("{}: its answer names no file", entry.describe()));
    for (address, name) in addresses.iter().zip(entry.file_names()) {
        if let Some(address) = address.as_ref().filter(|_| fetched.is_err()) {
            let kept = folder.join(name);
            fetched = got(address, entry).await.and_then(|bytes| {
                gizmol_core::files::give(kept.clone(), bytes);
                let read = entry.check(&kept);
                if read.is_err() {
                    gizmol_core::files::take_back(&kept);
                }
                read.map(|_| kept)
            });
        }
    }
    if let (Ok(_), Some(answer), Some(name)) = (&fetched, answer, entry.said_name()) {
        gizmol_core::files::give(folder.join(name), answer.into_bytes());
    }
    if let (Ok(_), Some(address), Some(name)) =
        (&fetched, archives.asked_after(entry), entry.said_name())
    {
        use crate::host::browser::Failed;
        let said = match crate::host::browser::get(&address).await {
            Ok(said) => Some(said),
            Err(Failed::Status(404)) => Some(b"{}".to_vec()),
            Err(_) => None,
        };
        let is_one = |said: &Vec<u8>| {
            std::str::from_utf8(said).is_ok_and(|said| gizmol_core::proteins::stated(said).is_ok())
        };
        if let Some(said) = said.filter(is_one) {
            gizmol_core::files::give(folder.join(name), said);
        }
    }
    fetched
}

/// What the server at `address` sends a browser, or why not, in words.
#[cfg(target_arch = "wasm32")]
async fn got(address: &str, entry: &Entry) -> Result<Vec<u8>, String> {
    let got = crate::host::browser::get(address).await;
    got.map_err(|failed| why_not(failed, entry))
}

#[cfg(target_arch = "wasm32")]
fn why_not(failed: crate::host::browser::Failed, entry: &Entry) -> String {
    use crate::host::browser::Failed;
    match failed {
        Failed::Status(404) => entry.none_there(),
        Failed::Status(status) => format!("{}: its server answers {status}", entry.describe()),
        Failed::Unasked(why) => format!("{}: {why}", entry.describe()),
    }
}

/// Has the file of `entry` at `address` kept in `kept`, if it is a structure, or a map.
#[cfg(not(target_arch = "wasm32"))]
fn fetch_file(
    address: &str,
    entry: &Entry,
    kept: &Path,
    progress: &Progress,
) -> Result<PathBuf, String> {
    // Under another name until it is whole and has been read: neither half a file nor some
    // network's page in its place is kept as the entry.
    let name = kept.file_name().unwrap_or_default().to_string_lossy();
    let part = kept.with_file_name(format!("part-{}-{name}", std::process::id()));
    let fetched = save(address, entry, &part, progress).and_then(|()| entry.check(&part));
    let moved = fetched
        .and_then(|_| std::fs::rename(&part, kept).map_err(|e| format!("{}: {e}", kept.display())));
    if moved.is_err() {
        std::fs::remove_file(&part).ok();
    }
    moved.map(|()| kept.to_path_buf())
}

/// The addresses of the first prediction's files in the database's answer, a list of predictions, which has
/// them under the names `named`.
fn file_addresses(answer: &str, named: &[&str]) -> Vec<Option<String>> {
    let answer: serde_json::Value = serde_json::from_str(answer).unwrap_or_default();
    let address = |name: &&str| Some(answer.get(0)?.get(*name)?.as_str()?.to_string());
    named.iter().map(address).collect()
}

/// What asks the servers. A large map may take an hour to come.
#[cfg(not(target_arch = "wasm32"))]
fn agent() -> ureq::Agent {
    ureq::Agent::config_builder()
        .timeout_connect(Some(Duration::from_secs(15)))
        .timeout_recv_response(Some(Duration::from_secs(60)))
        .timeout_recv_body(Some(Duration::from_secs(3600)))
        .http_status_as_error(false)
        .build()
        .into()
}

#[cfg(not(target_arch = "wasm32"))]
type Answer = ureq::http::Response<ureq::Body>;

/// The `answer` of a server asked for something of `entry`, or why it has none, in words.
#[cfg(not(target_arch = "wasm32"))]
fn answered(answer: Result<Answer, ureq::Error>, entry: &Entry) -> Result<Answer, String> {
    let what = entry.describe();
    let answer = answer.map_err(|e| format!("{what}: {e}"))?;
    match answer.status() {
        status if status.is_success() => Ok(answer),
        status if status.as_u16() == 404 => Err(entry.none_there()),
        status => Err(format!("{what}: its server answers {status}")),
    }
}

/// What the server at `address` sends, or why not, in words.
#[cfg(not(target_arch = "wasm32"))]
fn get(address: &str, entry: &Entry) -> Result<ureq::Body, String> {
    let answer = answered(agent().get(address).call(), entry);
    answer.map(|answer| answer.into_body())
}

/// What is read, with how much of it has come.
#[cfg(not(target_arch = "wasm32"))]
struct Counted<'a, R>(R, &'a Progress);

#[cfg(not(target_arch = "wasm32"))]
impl<R: std::io::Read> std::io::Read for Counted<'_, R> {
    fn read(&mut self, into: &mut [u8]) -> std::io::Result<usize> {
        let count = self.0.read(into)?;
        self.1.come.fetch_add(count as u64, Ordering::Relaxed);
        Ok(count)
    }
}

/// Writes what is at `address` to `to`.
#[cfg(not(target_arch = "wasm32"))]
fn save(address: &str, entry: &Entry, to: &Path, progress: &Progress) -> Result<(), String> {
    let mut body = get(address, entry)?;
    progress.come.store(0, Ordering::Relaxed);
    progress
        .of
        .store(body.content_length().unwrap_or(0), Ordering::Relaxed);
    let file = std::fs::File::create(to).map_err(|e| format!("{}: {e}", to.display()))?;
    std::io::copy(
        &mut Counted(body.as_reader(), progress),
        &mut std::io::BufWriter::with_capacity(1 << 16, file),
    )
    .map(|_| ())
    .map_err(|e| format!("{}: {e}", entry.describe()))
}

/// Entries being fetched, one after another, on a thread of their own.
pub struct Fetching {
    entries: Vec<Entry>,
    fetching: Pending<Result<Vec<PathBuf>, String>>,
    progress: Arc<Progress>,
}

impl Fetching {
    /// Starts fetching `entries`.
    pub fn start(entries: Vec<Entry>) -> Fetching {
        let asked = entries.clone();
        let progress = Arc::new(Progress::default());
        #[cfg(not(target_arch = "wasm32"))]
        let fetching = {
            let progress = progress.clone();
            let fetch =
                move |entry: &Entry| fetch_into(&folder(), &Archives::default(), entry, &progress);
            Pending::work(move || asked.iter().map(fetch).collect())
        };
        #[cfg(target_arch = "wasm32")]
        let fetching = Pending::wait_for(async move {
            let mut fetched = Vec::with_capacity(asked.len());
            for entry in &asked {
                fetched.push(fetch_in_browser(entry).await?);
            }
            Ok(fetched)
        });
        Fetching {
            entries,
            fetching,
            progress,
        }
    }

    /// What is being fetched, and from where; of something large, how much of it has come.
    pub fn describe(&self) -> String {
        described(&self.entries) + &self.progress.said()
    }

    /// Whether they are there, or will not be.
    pub fn is_done(&self) -> bool {
        self.fetching.is_done()
    }

    /// Their files, or why there is none of one; waits for them.
    pub fn finish(self) -> Result<Vec<PathBuf>, String> {
        self.fetching
            .finish()
            .unwrap_or_else(|_| Err("the fetching stopped".into()))
    }
}

/// What `entries` are, and from where.
pub fn described(entries: &[Entry]) -> String {
    let entries = entries.iter().map(Entry::describe);
    entries.collect::<Vec<_>>().join(", ")
}

/// How large entries are being asked, before they are fetched.
pub struct Sizing {
    /// What is asked of.
    pub entries: Vec<Entry>,
    sizing: Pending<Result<u64, String>>,
}

impl Sizing {
    /// Starts asking how large `entries` are.
    pub fn start(entries: Vec<Entry>) -> Sizing {
        let asked = entries.clone();
        #[cfg(not(target_arch = "wasm32"))]
        let sizing = Pending::work(move || size_of(&asked));
        #[cfg(target_arch = "wasm32")]
        let sizing = Pending::wait_for(async move { size_in_browser(&asked).await });
        Sizing { entries, sizing }
    }

    /// One of `entries` that the answer is there of.
    #[cfg(test)]
    pub fn of(entries: Vec<Entry>, size: Result<u64, String>) -> Sizing {
        Sizing {
            entries,
            sizing: Pending::work(|| size),
        }
    }

    /// Whether the answer is there.
    pub fn is_done(&self) -> bool {
        self.sizing.is_done()
    }

    /// How many bytes there are to fetch, or why they cannot be had; waits for it.
    pub fn finish(self) -> Result<u64, String> {
        let size = self.sizing.finish();
        size.unwrap_or_else(|_| Err("the asking stopped".into()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{BufRead, BufReader, Write};
    use std::net::TcpListener;

    #[test]
    fn identifiers_are_told_apart() {
        let pdb = |id: &str| Some(Entry::Pdb(id.into()));
        let alphafold = |protein: &str| Some(Entry::AlphaFold(protein.into()));
        for (text, want) in [
            ("4hhb", pdb("4HHB")),
            (" 1AON ", pdb("1AON")),
            ("pdb_00004hhb", pdb("4HHB")),
            ("P69905", alphafold("P69905")),
            ("af-p69905-f1", alphafold("P69905")),
            ("AF-Q8WZ42", alphafold("Q8WZ42")),
            ("A0A024R161", alphafold("A0A024R161")),
            ("1iep-density", Some(Entry::Density("1IEP".into()))),
            ("1IEP-2FOFC", Some(Entry::Density("1IEP".into()))),
            ("1iep-fofc", Some(Entry::Differences("1IEP".into()))),
            (
                "pdb_00001iep-differences",
                Some(Entry::Differences("1IEP".into())),
            ),
            ("emd-11638", Some(Entry::Volume("11638".into()))),
            ("EMD_1001", Some(Entry::Volume("1001".into()))),
            ("emd-11", None),
            ("iep-density", None),
            // Four letters, a word, a file, a bad accession.
            ("hhbb", None),
            ("0hhb", None),
            ("benzene", None),
            ("4hhb.cif", None),
            ("P6990X", None),
            ("", None),
        ] {
            assert_eq!(Entry::parse(text), want, "{text}");
        }
    }

    #[test]
    fn a_file_kept_is_known_for_its_entry() {
        for id in [
            "4HHB",
            "P69905",
            "1IEP-density",
            "1AB2-differences",
            "EMD-11638",
        ] {
            let entry = Entry::parse(id).expect(id);
            assert_eq!(entry.id(), id);
            assert_eq!(entry_at(&path_of(&entry)).as_ref(), Some(&entry));
            for name in entry.file_names() {
                assert_eq!(entry_at(&folder().join(name)).as_ref(), Some(&entry));
            }
        }
        assert_eq!(entry_at(Path::new("4hhb.cif.gz")), None, "someone's own");
        assert_eq!(entry_at(&folder().join("notes.txt")), None);
    }

    /// A server on this machine that answers each path with the status and body given for it, 404
    /// to any other, and counts what it is asked.
    fn server(answers: Vec<(&'static str, u16, Vec<u8>)>) -> (String, impl Fn() -> usize) {
        let listener = TcpListener::bind("127.0.0.1:0").expect("a port");
        let address = format!("http://{}/", listener.local_addr().expect("its address"));
        let asked = std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0));
        let count = asked.clone();
        std::thread::spawn(move || {
            for stream in listener.incoming() {
                let mut stream = stream.expect("a connection");
                count.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                let mut lines = BufReader::new(stream.try_clone().expect("the same")).lines();
                let request = lines.next().and_then(Result::ok).unwrap_or_default();
                // The rest of the request, to its empty line.
                for line in lines.map_while(Result::ok) {
                    if line.is_empty() {
                        break;
                    }
                }
                let path = request.split(' ').nth(1).unwrap_or("").to_string();
                let found = answers.iter().find(|(p, ..)| *p == path);
                let (status, body) = found.map_or((404, &[][..]), |(_, s, b)| (*s, b));
                let length = body.len();
                let head = format!(
                    "HTTP/1.1 {status} X\r\nContent-Length: {length}\r\nConnection: close\r\n\r\n"
                );
                stream.write_all(head.as_bytes()).ok();
                stream.write_all(body).ok();
            }
        });
        (address, move || {
            asked.load(std::sync::atomic::Ordering::SeqCst)
        })
    }

    fn gzipped(text: &str) -> Vec<u8> {
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        gz.write_all(text.as_bytes()).expect("in memory");
        gz.finish().expect("in memory")
    }

    /// What PDBe answers for crambin.
    const SAID: &str = r#"{"1crn": {"UniProt": {"P01542": {"identifier": "CRAM_CRAAB", "name": "CRAM_CRAAB",
        "mappings": [{"entity_id": 1, "chain_id": "A", "struct_asym_id": "A", "unp_start": 1, "unp_end": 46,
        "start": {"author_residue_number": 1, "author_insertion_code": "", "residue_number": 1},
        "end": {"author_residue_number": 46, "author_insertion_code": "", "residue_number": 46}}]}}}}"#;

    #[test]
    fn an_entry_is_fetched_once_and_only_a_structure_is_kept() {
        let crambin = include_str!("../../core/tests/data/1crn.cif");
        let binary = include_bytes!("../../core/tests/data/1crn.bcif.gz");
        let page = b"<html>Log in to the network</html>".to_vec();
        let (address, asked) = server(vec![
            ("/1CRN.bcif.gz", 200, binary.to_vec()),
            ("/said/1crn", 200, SAID.as_bytes().to_vec()),
            ("/2CRN.bcif.gz", 200, page.clone()),
            ("/2CRN.cif.gz", 200, page),
            ("/3CRN.cif.gz", 503, Vec::new()),
            ("/5CRN.cif.gz", 200, gzipped(crambin)),
        ]);
        let folder = std::env::temp_dir().join(format!("gizmol-fetch-{}", std::process::id()));
        let archives = Archives {
            pdb: [address.clone(), address.clone()],
            proteins: format!("{address}said/"),
            ..Archives::default()
        };
        let come = Progress::default();
        let fetch = |id: &str| fetch_into(&folder, &archives, &Entry::Pdb(id.into()), &come);

        let path = fetch("1CRN").expect("it is there");
        assert_eq!(path, folder.join("1crn.bcif.gz"));
        let t = gizmol_core::read(&path).expect("it reads");
        assert_eq!(t.elements.len(), 327);
        // What SIFTS says of it came with it, and is kept beside it.
        let said = std::fs::read_to_string(folder.join("1crn.proteins.json")).expect("it is kept");
        let stretches = gizmol_core::proteins::stated(&said).expect("it is read");
        assert_eq!((stretches.len(), stretches[0].at), (1, 1));
        assert_eq!((fetch("1CRN"), asked()), (Ok(path), 2), "kept");
        // One that is there as text alone, which is kept as that.
        let path = fetch("5CRN").expect("it is there");
        assert_eq!(path, folder.join("5crn.cif.gz"));
        // (SIFTS has nothing for it, which is kept too, so that it is asked once)
        assert_eq!((fetch("5CRN"), asked()), (Ok(path), 5), "kept");

        for (id, says) in [
            ("2CRN", "not a structure"),
            ("3CRN", "answers 503"),
            ("4CRN", "no such entry"),
        ] {
            let error = fetch(id).expect_err(id);
            assert!(error.contains(says) && error.contains(id), "{error}");
        }
        let mut kept: Vec<_> = std::fs::read_dir(&folder)
            .expect("the folder")
            .map(|f| f.expect("a file").file_name())
            .collect();
        kept.sort();
        let expected = [
            "1crn.bcif.gz",
            "1crn.proteins.json",
            "5crn.cif.gz",
            "5crn.proteins.json",
        ];
        assert_eq!(kept, expected);
        std::fs::remove_dir_all(&folder).ok();
    }

    /// The least CCP4 map there is: two points a side, none of them alike.
    fn a_map() -> Vec<u8> {
        let mut bytes = vec![0; 1024];
        let mut word = |k: usize, four: [u8; 4]| bytes[4 * (k - 1)..4 * k].copy_from_slice(&four);
        (1..=3).for_each(|k| word(k, 2_i32.to_le_bytes()));
        word(4, 2_i32.to_le_bytes());
        (8..=10).for_each(|k| word(k, 2_i32.to_le_bytes()));
        (11..=13).for_each(|k| word(k, 4_f32.to_le_bytes()));
        (14..=16).for_each(|k| word(k, 90_f32.to_le_bytes()));
        (17..=19)
            .zip(1_i32..)
            .for_each(|(k, axis)| word(k, axis.to_le_bytes()));
        word(53, *b"MAP ");
        (0..8).for_each(|k| bytes.extend((k as f32).to_le_bytes()));
        bytes
    }

    #[test]
    fn a_map_s_size_is_known_before_it_is_fetched_and_its_level_after() {
        let map = a_map();
        let zipped = {
            let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
            gz.write_all(&map).expect("in memory");
            gz.finish().expect("in memory")
        };
        let answer = br#"{"map": {"contour_list": {"contour": [
            {"primary": false, "level": 0.2}, {"primary": true, "level": 0.116}]}}}"#;
        let (address, asked) = server(vec![
            ("/1iep.ccp4", 200, map.clone()),
            ("/1iep_diff.ccp4", 200, map.clone()),
            ("/EMD-11638/map/emd_11638.map.gz", 200, zipped.clone()),
            ("/EMD-11638", 200, answer.to_vec()),
            // One that nothing is said of.
            ("/EMD-1001/map/emd_1001.map.gz", 200, zipped.clone()),
            ("/EMD-1002/map/emd_1002.map.gz", 200, b"no map".to_vec()),
        ]);
        let folder = std::env::temp_dir().join(format!("gizmol-maps-{}", std::process::id()));
        let archives = Archives {
            pdbe: address.clone(),
            emdb: address.clone(),
            emdb_said: address,
            ..Archives::default()
        };
        let entries = |ids: &[&str]| -> Vec<Entry> {
            ids.iter().map(|id| Entry::parse(id).expect(id)).collect()
        };
        let size = |ids: &[&str]| sizes_in(&folder, &archives, &entries(ids));
        let come = Progress::default();
        let fetch = |id: &str| fetch_into(&folder, &archives, &entries(&[id])[0], &come);

        let both = ["1iep-density", "1iep-differences"];
        assert_eq!(size(&both), Ok(2 * map.len() as u64));
        assert_eq!(asked(), 2);
        assert_eq!(fetch(both[0]), Ok(folder.join("1iep-density.ccp4")));
        let [come, of] = [&come.come, &come.of].map(|bytes| bytes.load(Ordering::Relaxed));
        assert_eq!((come, of), (map.len() as u64, map.len() as u64));
        assert_eq!(size(&both), Ok(map.len() as u64), "the one is kept");
        let none = size(&["1crn-density"]).expect_err("there is none");
        assert!(
            none.contains("X-ray structures whose data were deposited"),
            "{none}"
        );

        assert_eq!(size(&["EMD-11638"]), Ok(zipped.len() as u64));
        assert_eq!(fetch("EMD-11638"), Ok(folder.join("emd_11638.map.gz")));
        let said = std::fs::read_to_string(folder.join("emd_11638.json")).expect("it is kept");
        assert_eq!(level_in(&said), Some(0.116));
        assert_eq!(fetch("EMD-1001"), Ok(folder.join("emd_1001.map.gz")));
        assert!(!folder.join("emd_1001.json").exists());
        assert!(fetch("EMD-1002").is_err_and(|e| e.contains("not a map")));
        assert!(!folder.join("emd_1002.map.gz").exists());
        assert!(fetch("EMD-1003").is_err_and(|e| e.contains("no such entry")));
        assert_eq!(level_in("<html>"), None);
        std::fs::remove_dir_all(&folder).ok();
    }

    #[test]
    fn how_far_it_has_come_is_said_of_what_is_large() {
        let progress = |come: u64, of: u64| Progress {
            come: AtomicU64::new(come),
            of: AtomicU64::new(of),
        };
        assert_eq!(progress(12_300_000, 62_233_797).said(), " (12 of 62 MB)");
        assert_eq!(progress(3_000, 200_000).said(), "");
        assert_eq!(progress(3_000_000, 0).said(), "");
        assert_eq!(
            (megabytes(62_233_797), megabytes(10)),
            ("62 MB".into(), "1 MB".into())
        );
    }

    #[test]
    fn a_prediction_is_fetched_from_where_the_database_says() {
        // Where the file is depends on the port, which is known only once the server is up: two.
        let crambin = include_str!("../../core/tests/data/1crn.cif");
        let error = r#"[{"predicted_aligned_error":[[0,5],[6,0]]}]"#;
        let (files, _) = server(vec![
            ("/model.cif", 200, crambin.into()),
            ("/error.json", 200, error.into()),
        ]);
        let answer = format!(
            r#"[{{"entryId":"AF-P01542-F1","cifUrl":"{files}model.cif","paeDocUrl":"{files}error.json"}}]"#
        );
        let (api, _) = server(vec![
            ("/P01542", 200, answer.into_bytes()),
            ("/P01543", 200, b"[]".to_vec()),
            (
                "/P01545",
                200,
                br#"[{"cifUrl":"http://elsewhere.test/model.cif"}]"#.to_vec(),
            ),
        ]);
        let folder = std::env::temp_dir().join(format!("gizmol-af-{}", std::process::id()));
        let archives = Archives {
            alphafold: api,
            alphafold_files: files,
            ..Archives::default()
        };
        let come = Progress::default();
        let fetch = |p: &str| fetch_into(&folder, &archives, &Entry::AlphaFold(p.into()), &come);
        assert_eq!(fetch("P01542"), Ok(folder.join("AF-P01542-F1.cif")));
        let error = Entry::AlignedError("P01542".into());
        let error = fetch_into(&folder, &archives, &error, &come);
        assert_eq!(error, Ok(folder.join("AF-P01542-F1-pae.json")));
        assert!(fetch("P01543").is_err_and(|e| e.contains("names no file")));
        assert!(fetch("P01544").is_err_and(|e| e.contains("no such entry")));
        // An answer that sends it elsewhere is not followed, and says where.
        let error = fetch("P01545").expect_err("elsewhere");
        assert!(
            error.contains("outside") && error.contains("http://elsewhere.test/model.cif"),
            "{error}"
        );
        std::fs::remove_dir_all(&folder).ok();
    }
}
