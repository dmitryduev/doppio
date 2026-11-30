//! vgosDB wrapper (`.wrp`) files: the ASCII manifest naming the netCDF files that make up one
//! version of a session. File names vary between producers and versions
//! (`GroupDelayFull_bX.nc` vs `GroupDelayFull_iGSFC_bX.nc`, `Ephemeris_kDE405JPL.nc` vs
//! `_kDE421JPL`), so files must always be resolved through the wrapper, by *stem* and band.

use std::path::{Path, PathBuf};

use doppio_core::{Error, Result};

/// One netCDF file referenced by a wrapper.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Entry {
    /// Name of the enclosing `Begin Station <name>` block, if any.
    pub station: Option<String>,
    /// The `Default_Dir` in force (empty = session root).
    pub dir: String,
    /// File name as written, e.g. `Cal-EarthTide_kIERS2003.nc`.
    pub file: String,
    /// File name up to the first `_` qualifier: `Cal-EarthTide`.
    pub stem: String,
    /// `_b<band>` qualifier: `X`, `S`, ...
    pub band: Option<String>,
    /// `_k<kind>` qualifier: `IERS2003`, `DE405JPL`, `NMF`, ...
    pub kind: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Wrapper {
    /// The `.wrp` file.
    pub path: PathBuf,
    /// The session directory (parent of the wrapper).
    pub root: PathBuf,
    /// `Session` line of the wrapper, e.g. `I13363`.
    pub session: String,
    pub entries: Vec<Entry>,
}

/// (version, kind, institution) from `<session>_V<nnn>_i<inst>_k<kind>.wrp`.
fn name_tags(path: &Path) -> (u32, String, String) {
    let stem = path.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    let (mut version, mut kind, mut inst) = (0, String::new(), String::new());
    for tok in stem.split('_').skip(1) {
        match tok.split_at_checked(1) {
            Some(("V", n)) if n.parse::<u32>().is_ok() => version = n.parse().unwrap(),
            Some(("k", k)) => kind = k.to_string(),
            Some(("i", i)) => inst = i.to_string(),
            _ => {}
        }
    }
    (version, kind, inst)
}

impl Wrapper {
    /// The newest wrapper of a session directory: highest `_V<nnn>`, then kind `all` (the complete
    /// manifest) over partial ones (`ngs`), then the IVS copy over an analysis centre's, then by name.
    pub fn newest(dir: impl AsRef<Path>) -> Result<PathBuf> {
        let dir = dir.as_ref();
        let listing = std::fs::read_dir(dir).map_err(|e| Error::Other(format!("{}: {e}", dir.display())))?;
        let wrappers = listing.flatten().map(|e| e.path()).filter(|p| p.extension().is_some_and(|x| x == "wrp"));
        wrappers
            .max_by_key(|p| {
                let (version, kind, inst) = name_tags(p);
                (version, kind == "all", inst == "IVS", p.file_name().map(|n| n.to_os_string()))
            })
            .ok_or_else(|| Error::Missing(format!("vgosDB wrapper (*.wrp) in {}", dir.display())))
    }

    pub fn open(path: impl AsRef<Path>) -> Result<Wrapper> {
        let path = path.as_ref();
        let bytes = std::fs::read(path).map_err(|e| Error::Other(format!("{}: {e}", path.display())))?;
        let (session, entries) = parse(&String::from_utf8_lossy(&bytes));
        let root = path.parent().unwrap_or(Path::new(".")).to_path_buf();
        Ok(Wrapper { path: path.to_path_buf(), root, session, entries })
    }

    /// The file `<stem>[_k..][_b<band>].nc` listed under `Default_Dir <dir>` outside station blocks.
    /// An entry without a `_k` qualifier wins; otherwise the match must be unique.
    pub fn find(&self, dir: &str, stem: &str, band: Option<&str>) -> Result<Option<&Entry>> {
        self.pick(|e| e.station.is_none() && e.dir.eq_ignore_ascii_case(dir), stem, band)
    }

    /// The file `<stem>[_k..].nc` of the `Begin Station <station>` block.
    pub fn find_station(&self, station: &str, stem: &str) -> Result<Option<&Entry>> {
        // ponytail: station names with embedded blanks are assumed to appear with '_' in the wrapper
        // (none in the sessions at hand); adjust here if a wrapper says otherwise.
        let want = station.trim().replace(' ', "_");
        self.pick(|e| e.station.as_deref() == Some(want.as_str()), stem, None)
    }

    fn pick(&self, scope: impl Fn(&Entry) -> bool, stem: &str, band: Option<&str>) -> Result<Option<&Entry>> {
        let hits: Vec<&Entry> =
            self.entries.iter().filter(|e| scope(e) && e.stem == stem && e.band.as_deref() == band).collect();
        if let Some(plain) = hits.iter().rev().find(|e| e.kind.is_none()) {
            return Ok(Some(plain));
        }
        match hits.as_slice() {
            [] => Ok(None),
            [one] => Ok(Some(one)),
            many => {
                let names: Vec<&str> = many.iter().map(|e| e.file.as_str()).collect();
                Err(Error::Other(format!("{}: ambiguous {stem}: {names:?}", self.path.display())))
            }
        }
    }

    pub fn path_of(&self, entry: &Entry) -> PathBuf {
        self.root.join(&entry.dir).join(&entry.file)
    }
}

/// (session name, entries) of a wrapper text. `Default_Dir` persists through nested blocks
/// (`Begin Program Solve` / `Begin Session`) and is reset when the outermost block ends.
fn parse(text: &str) -> (String, Vec<Entry>) {
    let (mut session, mut entries) = (String::new(), Vec::new());
    let (mut dir, mut station, mut depth) = (String::new(), None, 0usize);
    for line in text.lines() {
        let mut tok = line.split_whitespace();
        let Some(first) = tok.next() else { continue };
        if first.starts_with('!') {
            continue;
        }
        match first.to_ascii_lowercase().as_str() {
            "begin" => {
                depth += 1;
                if tok.next().is_some_and(|t| t.eq_ignore_ascii_case("station")) {
                    station = tok.next().map(str::to_string);
                }
            }
            "end" => {
                depth = depth.saturating_sub(1);
                if depth == 0 {
                    dir.clear();
                    station = None;
                }
            }
            "default_dir" => dir = tok.next().unwrap_or("").to_string(),
            "session" => session = tok.next().unwrap_or("").to_string(),
            _ => {
                if let Some(base) = first.strip_suffix(".nc") {
                    let mut parts = base.split('_');
                    let stem = parts.next().unwrap_or("").to_string();
                    let (mut band, mut kind) = (None, None);
                    for p in parts {
                        match p.split_at_checked(1) {
                            Some(("b", b)) => band = Some(b.to_string()),
                            Some(("k", k)) => kind = Some(k.to_string()),
                            _ => {} // _i<institution>, _V<version>
                        }
                    }
                    entries.push(Entry {
                        station: station.clone(),
                        dir: dir.clone(),
                        file: first.to_string(),
                        stem,
                        band,
                        kind,
                    });
                }
            }
        }
    }
    (session, entries)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_blocks() {
        let text = "VERSION 1.004\n! comment\nBegin History\nBegin Process x\nDefault_dir History\nHistory a.hist\nEnd Process x\nEnd History\n\
            Begin Session\nSession I13363\nHead.nc\nDefault_Dir Apriori\nStation.nc\nEnd Session\n\
            Begin Station KOKEE\nDefault_Dir KOKEE\nCal-Cable.nc  \nCal-Cable_kCDMS.nc\nEnd Station KOKEE\n\
            Begin Scan\nDefault_Dir Scan\nEphemeris_kDE405JPL.nc\nNutationEQX_kWahr.nc\nNutationEQX_kIAU2006.nc\nEnd Scan\n\
            Begin Observation\nDefault_Dir ObsEdit\nGroupDelayFull_iGSFC_bX.nc\nGroupDelayFull_iGSFC_bS.nc\n\
            Default_Dir ObsDerived\n! EffFreq_kDB_bS.nc\nEffFreq_bX.nc\nEffFreq_kEqWt_bX.nc\nEnd Observation\n\
            Begin Program Solve\nDefault_dir Solve\nBegin Session\nCalcInfo.nc\nCalcInfo_V004.nc\nEnd Session\nBegin Scan\nScanTimeMJD.nc\nEnd Scan\nEnd Program Solve\n";
        let (session, entries) = parse(text);
        let w = Wrapper { path: "x/s_V006_iIVS_kall.wrp".into(), root: "x".into(), session, entries };
        assert_eq!(w.session, "I13363");
        assert_eq!(w.entries.len(), 14);
        let file = |e: Option<&Entry>| e.map(|e| w.path_of(e).to_string_lossy().into_owned());
        assert_eq!(file(w.find("", "Head", None).unwrap()).unwrap(), "x/Head.nc");
        assert_eq!(file(w.find("apriori", "Station", None).unwrap()).unwrap(), "x/Apriori/Station.nc");
        assert_eq!(file(w.find("Scan", "Ephemeris", None).unwrap()).unwrap(), "x/Scan/Ephemeris_kDE405JPL.nc");
        assert_eq!(w.find("Scan", "Ephemeris", None).unwrap().unwrap().kind.as_deref(), Some("DE405JPL"));
        assert!(w.find("Scan", "NutationEQX", None).is_err(), "two kinds, none plain: ambiguous");
        assert_eq!(
            file(w.find("ObsEdit", "GroupDelayFull", Some("X")).unwrap()).unwrap(),
            "x/ObsEdit/GroupDelayFull_iGSFC_bX.nc"
        );
        assert_eq!(file(w.find("ObsDerived", "EffFreq", Some("X")).unwrap()).unwrap(), "x/ObsDerived/EffFreq_bX.nc");
        assert!(w.find("ObsDerived", "EffFreq", Some("S")).unwrap().is_none(), "commented out");
        assert!(w.find("ObsEdit", "GroupDelayFull", None).unwrap().is_none());
        // Default_dir set at program level survives the nested blocks; the later plain file wins
        assert_eq!(file(w.find("Solve", "CalcInfo", None).unwrap()).unwrap(), "x/Solve/CalcInfo_V004.nc");
        assert_eq!(file(w.find("Solve", "ScanTimeMJD", None).unwrap()).unwrap(), "x/Solve/ScanTimeMJD.nc");
        assert_eq!(file(w.find_station("KOKEE", "Cal-Cable").unwrap()).unwrap(), "x/KOKEE/Cal-Cable.nc");
        assert!(
            w.find("KOKEE", "Cal-Cable", None).unwrap().is_none()
                && w.find_station("WETTZELL", "Cal-Cable").unwrap().is_none()
        );
    }

    #[test]
    fn wrapper_name_tags() {
        assert_eq!(name_tags(Path::new("20131229-i13363_V006_iGSFC_kall.wrp")), (6, "all".into(), "GSFC".into()));
        assert_eq!(name_tags(Path::new("/a/b/13DEC29XU_V003_kngs.wrp")), (3, "ngs".into(), String::new()));
        assert_eq!(name_tags(Path::new("odd.wrp")), (0, String::new(), String::new()));
    }
}
