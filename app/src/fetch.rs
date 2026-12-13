//! Structures by identifier: `gizmol 4hhb`, or F in the window — an entry of the Protein Data Bank,
//! or a protein's predicted structure from AlphaFold's database.
//!
//! Nothing else in gizmol uses the network, and this only for the entry asked for. What was
//! fetched is kept in the platform's folder for such files ([`folder`]) and read from there the
//! next time; delete a file there to have it fetched again. In a browser it is kept until the page
//! is closed (`crate::host`).

use std::path::{Path, PathBuf};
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
}

impl Entry {
    /// The entry `text` names, in any case: `4hhb` or `pdb_00004hhb`; `P69905`, `AF-P69905` or
    /// `AF-P69905-F1`.
    pub fn parse(text: &str) -> Option<Entry> {
        let text = text.trim().to_ascii_uppercase();
        let pdb = text.strip_prefix("PDB_0000").unwrap_or(&text);
        if is_pdb(pdb) {
            return Some(Entry::Pdb(pdb.to_string()));
        }
        let protein = text.strip_prefix("AF-").unwrap_or(&text);
        let protein = protein.strip_suffix("-F1").unwrap_or(protein);
        is_accession(protein).then(|| Entry::AlphaFold(protein.to_string()))
    }

    /// What it is called there: `4HHB`, `P69905`.
    pub fn id(&self) -> &str {
        match self {
            Entry::Pdb(id) | Entry::AlphaFold(id) => id,
        }
    }

    /// Its name, and whose it is: `4HHB from the PDB`.
    pub fn describe(&self) -> String {
        match self {
            Entry::Pdb(id) => format!("{id} from the PDB"),
            Entry::AlphaFold(protein) => format!("{protein} from AlphaFold's database"),
        }
    }

    /// The names of the file it is kept in: as BinaryCIF, smaller and sooner read, and as text, which
    /// gizmol 0.1 fetched and which is fetched still where there is no other.
    fn file_names(&self) -> [String; 2] {
        ["bcif", "cif"].map(|kind| match self {
            Entry::Pdb(id) => format!("{}.{kind}.gz", id.to_ascii_lowercase()),
            Entry::AlphaFold(protein) => format!("AF-{protein}-F1.{kind}"),
        })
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
        }
    }
}

impl Archives {
    /// What is asked first, for where the files of `entry` are: AlphaFold's database's answer.
    fn asked_first(&self, entry: &Entry) -> Option<String> {
        match entry {
            Entry::Pdb(_) => None,
            Entry::AlphaFold(protein) => Some(format!("{}{protein}", self.alphafold)),
        }
    }

    /// Where the files of `entry` are, as [`Entry::file_names`] has them: of AlphaFold's, as its
    /// database's `answer` says, and none outside its own.
    fn files_of(&self, entry: &Entry, answer: Option<&str>) -> Result<[Option<String>; 2], String> {
        let Entry::AlphaFold(_) = entry else {
            let [binary, text] = &self.pdb;
            let id = entry.id();
            return Ok([
                format!("{binary}{id}.bcif.gz"),
                format!("{text}{id}.cif.gz"),
            ]
            .map(Some));
        };
        let addresses = file_addresses(answer.unwrap_or_default());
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
    let [first, _] = entry.file_names();
    kept(&folder(), entry).unwrap_or_else(|| folder().join(first))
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
    let files = entry.file_names().map(|name| folder().join(name));
    files.iter().any(|file| file == path).then_some(entry)
}

/// The file of `entry`, fetched unless it is kept already; or why there is none.
#[cfg(not(target_arch = "wasm32"))]
pub fn fetch(entry: &Entry) -> Result<PathBuf, String> {
    fetch_into(&folder(), &Archives::default(), entry)
}

#[cfg(not(target_arch = "wasm32"))]
fn fetch_into(folder: &Path, archives: &Archives, entry: &Entry) -> Result<PathBuf, String> {
    if let Some(kept) = kept(folder, entry) {
        return Ok(kept);
    }
    std::fs::create_dir_all(folder).map_err(|e| format!("{}: {e}", folder.display()))?;
    let answer = match archives.asked_first(entry) {
        Some(address) => Some(
            get(&address, entry)?
                .read_to_string()
                .map_err(|e| format!("{}: {e}", entry.describe()))?,
        ),
        None => None,
    };
    let addresses = archives.files_of(entry, answer.as_deref())?;
    // Where the first is not to be had, the other; and why not, if neither is.
    let mut fetched = Err(format!("{}: its answer names no file", entry.describe()));
    for (address, name) in addresses.iter().zip(entry.file_names()) {
        if let Some(address) = address.as_ref().filter(|_| fetched.is_err()) {
            fetched = fetch_file(address, entry, &folder.join(name));
        }
    }
    fetched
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
        Some(address) => Some(String::from_utf8_lossy(&got(&address, entry).await?).into_owned()),
        None => None,
    };
    let addresses = archives.files_of(entry, answer.as_deref())?;
    let mut fetched = Err(format!("{}: its answer names no file", entry.describe()));
    for (address, name) in addresses.iter().zip(entry.file_names()) {
        if let Some(address) = address.as_ref().filter(|_| fetched.is_err()) {
            let kept = folder.join(name);
            fetched = got(address, entry).await.and_then(|bytes| {
                gizmol_core::files::give(kept.clone(), bytes);
                let read = gizmol_core::read(&kept);
                let read = read.map_err(|e| format!("{}: not a structure: {e}", entry.describe()));
                if read.is_err() {
                    gizmol_core::files::take_back(&kept);
                }
                read.map(|_| kept)
            });
        }
    }
    fetched
}

/// What the server at `address` sends a browser, or why not, in words.
#[cfg(target_arch = "wasm32")]
async fn got(address: &str, entry: &Entry) -> Result<Vec<u8>, String> {
    use crate::host::browser::{get, Failed};
    let what = entry.describe();
    get(address).await.map_err(|failed| match failed {
        Failed::Status(404) => format!("{what}: there is no such entry"),
        Failed::Status(status) => format!("{what}: its server answers {status}"),
        Failed::Unasked(why) => format!("{what}: {why}"),
    })
}

/// Has the file of `entry` at `address` kept in `kept`, if it is a structure.
#[cfg(not(target_arch = "wasm32"))]
fn fetch_file(address: &str, entry: &Entry, kept: &Path) -> Result<PathBuf, String> {
    // Under another name until it is whole and has been read: neither half a file nor some
    // network's page in its place is kept as the entry.
    let name = kept.file_name().unwrap_or_default().to_string_lossy();
    let part = kept.with_file_name(format!("part-{}-{name}", std::process::id()));
    let fetched = save(address, entry, &part).and_then(|()| {
        gizmol_core::read(&part).map_err(|e| format!("{}: not a structure: {e}", entry.describe()))
    });
    let moved = fetched
        .and_then(|_| std::fs::rename(&part, kept).map_err(|e| format!("{}: {e}", kept.display())));
    if moved.is_err() {
        std::fs::remove_file(&part).ok();
    }
    moved.map(|()| kept.to_path_buf())
}

/// The addresses of the first prediction's files, as [`Entry::file_names`] has them, in the database's
/// answer, a list of predictions.
fn file_addresses(answer: &str) -> [Option<String>; 2] {
    let answer: serde_json::Value = serde_json::from_str(answer).unwrap_or_default();
    ["bcifUrl", "cifUrl"].map(|name| Some(answer.get(0)?.get(name)?.as_str()?.to_string()))
}

/// What the server at `address` sends, or why not, in words.
#[cfg(not(target_arch = "wasm32"))]
fn get(address: &str, entry: &Entry) -> Result<ureq::Body, String> {
    let agent: ureq::Agent = ureq::Agent::config_builder()
        .timeout_connect(Some(Duration::from_secs(15)))
        .timeout_recv_response(Some(Duration::from_secs(60)))
        .timeout_recv_body(Some(Duration::from_secs(600)))
        .http_status_as_error(false)
        .build()
        .into();
    let what = entry.describe();
    let answer = agent
        .get(address)
        .call()
        .map_err(|e| format!("{what}: {e}"))?;
    match answer.status() {
        status if status.is_success() => Ok(answer.into_body()),
        status if status.as_u16() == 404 => Err(format!("{what}: there is no such entry")),
        status => Err(format!("{what}: its server answers {status}")),
    }
}

/// Writes what is at `address` to `to`.
#[cfg(not(target_arch = "wasm32"))]
fn save(address: &str, entry: &Entry, to: &Path) -> Result<(), String> {
    let mut body = get(address, entry)?;
    let file = std::fs::File::create(to).map_err(|e| format!("{}: {e}", to.display()))?;
    std::io::copy(
        &mut body.as_reader(),
        &mut std::io::BufWriter::with_capacity(1 << 16, file),
    )
    .map(|_| ())
    .map_err(|e| format!("{}: {e}", entry.describe()))
}

/// Entries being fetched, one after another, on a thread of their own.
pub struct Fetching {
    entries: Vec<Entry>,
    fetching: Pending<Result<Vec<PathBuf>, String>>,
}

impl Fetching {
    /// Starts fetching `entries`.
    pub fn start(entries: Vec<Entry>) -> Fetching {
        let asked = entries.clone();
        #[cfg(not(target_arch = "wasm32"))]
        let fetching = Pending::work(move || asked.iter().map(fetch).collect());
        #[cfg(target_arch = "wasm32")]
        let fetching = Pending::wait_for(async move {
            let mut fetched = Vec::with_capacity(asked.len());
            for entry in &asked {
                fetched.push(fetch_in_browser(entry).await?);
            }
            Ok(fetched)
        });
        Fetching { entries, fetching }
    }

    /// What is being fetched, and from where.
    pub fn describe(&self) -> String {
        let entries = self.entries.iter().map(Entry::describe);
        entries.collect::<Vec<_>>().join(", ")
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
        for id in ["4HHB", "P69905"] {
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

    #[test]
    fn an_entry_is_fetched_once_and_only_a_structure_is_kept() {
        let crambin = include_str!("../../core/tests/data/1crn.cif");
        let binary = include_bytes!("../../core/tests/data/1crn.bcif.gz");
        let page = b"<html>Log in to the network</html>".to_vec();
        let (address, asked) = server(vec![
            ("/1CRN.bcif.gz", 200, binary.to_vec()),
            ("/2CRN.bcif.gz", 200, page.clone()),
            ("/2CRN.cif.gz", 200, page),
            ("/3CRN.cif.gz", 503, Vec::new()),
            ("/5CRN.cif.gz", 200, gzipped(crambin)),
        ]);
        let folder = std::env::temp_dir().join(format!("gizmol-fetch-{}", std::process::id()));
        let archives = Archives {
            pdb: [address.clone(), address],
            ..Archives::default()
        };
        let fetch = |id: &str| fetch_into(&folder, &archives, &Entry::Pdb(id.into()));

        let path = fetch("1CRN").expect("it is there");
        assert_eq!(path, folder.join("1crn.bcif.gz"));
        let t = gizmol_core::read(&path).expect("it reads");
        assert_eq!(t.elements.len(), 327);
        assert_eq!((fetch("1CRN"), asked()), (Ok(path), 1), "kept");
        // One that is there as text alone, which is kept as that.
        let path = fetch("5CRN").expect("it is there");
        assert_eq!(path, folder.join("5crn.cif.gz"));
        assert_eq!((fetch("5CRN"), asked()), (Ok(path), 3), "kept");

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
        assert_eq!(kept, ["1crn.bcif.gz", "5crn.cif.gz"]);
        std::fs::remove_dir_all(&folder).ok();
    }

    #[test]
    fn a_prediction_is_fetched_from_where_the_database_says() {
        // Where the file is depends on the port, which is known only once the server is up: two.
        let crambin = include_str!("../../core/tests/data/1crn.cif");
        let (files, _) = server(vec![("/model.cif", 200, crambin.into())]);
        let answer = format!(r#"[{{"entryId":"AF-P01542-F1","cifUrl":"{files}model.cif"}}]"#);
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
        let fetch = |p: &str| fetch_into(&folder, &archives, &Entry::AlphaFold(p.into()));
        assert_eq!(fetch("P01542"), Ok(folder.join("AF-P01542-F1.cif")));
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
