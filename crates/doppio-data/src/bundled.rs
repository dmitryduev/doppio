//! Files that never change and ship inside doppio, so that a new installation needs the network
//! only for what depends on time (Earth orientation, leap seconds, ephemerides, daily atmosphere
//! products). [`crate::Store::fetch`] unpacks a bundled file into the store the first time it is
//! asked for, online or not; a copy already in the store wins.
//!
//! Each file is the byte-for-byte upstream file (the SHA-256 below is that of the download),
//! gzipped. Who made it, where it was taken from and under which terms: `REFERENCES.md`, and the
//! documentation of the resource constructor ([`crate::catalogs::rfc`], [`crate::media::gpt3_grid`]).
//!
//! Catalogues without a licence ship with attribution. A file under a licence that does not fit
//! MIT does not belong here: the station catalogue of the EVN Observation Planner (GPL-3.0) stays
//! a download ([`crate::catalogs::planner_stations`]).
// ponytail: compiled into every program (the extension module, doppio and crema), so a wheel
// carries three copies, 4.7 MB in all; ship one copy as a wheel data file if that ever matters.

use std::io::Read;

use doppio_core::{Error, Result};

/// A bundled file: the cache path of its [`crate::Resource`], the gzipped bytes, the SHA-256 of
/// the inflated file.
pub struct Bundled {
    pub path: &'static str,
    gz: &'static [u8],
    pub sha256: &'static str,
}

pub const BUNDLED: [Bundled; 2] = [
    // The source catalogue of the Radio Fundamental Catalogue, data release rfc_2026c (L. Petrov;
    // Petrov and Kovalev 2025, ApJS 276, 38, doi:10.3847/1538-4365/ad8c36; dataset
    // doi:10.25966/dhrk-zh08), https://astrogeo.org/sol/rfc/rfc_2026c/rfc_2026c_cat.txt, taken
    // 2026-11-23. No licence; the citation that https://astrogeo.org/rfc/ asks for: REFERENCES.md.
    Bundled {
        path: "catalogs/rfc_2026c_cat.txt",
        gz: include_bytes!("../bundled/rfc_2026c_cat.txt.gz"),
        sha256: "78ba66135f2145a19e583b0009b13160a4228f49e283b2f31641e489aec86289",
    },
    // The 5-degree grid of the GPT3 troposphere climatology (TU Wien; Landskron and Boehm 2018,
    // J. Geod. 92, 349), https://vmf.geo.tuwien.ac.at/codes/gpt3_5.grd, taken 2026-11-21. The
    // terms of use of the VMF Data Server: free of charge, with the citation REFERENCES.md gives.
    Bundled {
        path: "vmf3/gpt3_5.grd",
        gz: include_bytes!("../bundled/gpt3_5.grd.gz"),
        sha256: "3bf35c611e7cd5c42a0650ee14652a8f36430127ec213ed7b7b867bd29245b3d",
    },
];

/// The bundled file cached at `path`, if there is one.
pub fn find(path: &str) -> Option<&'static Bundled> {
    BUNDLED.iter().find(|b| b.path == path)
}

impl Bundled {
    /// The file as upstream serves it.
    pub fn bytes(&self) -> Result<Vec<u8>> {
        let mut out = Vec::new();
        flate2::read::GzDecoder::new(self.gz)
            .read_to_end(&mut out)
            .map_err(|e| Error::parse(format!("bundled {}", self.path), e.to_string()))?;
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use sha2::{Digest, Sha256};

    use super::*;

    #[test]
    fn bundled_files_are_the_upstream_bytes() {
        for b in &BUNDLED {
            let hash: String = Sha256::digest(b.bytes().unwrap()).iter().map(|x| format!("{x:02x}")).collect();
            assert_eq!(hash, b.sha256, "{}", b.path);
        }
    }

    /// Every third-party file that ships inside doppio is named in REFERENCES.md.
    #[test]
    fn every_shipped_data_file_is_in_the_references() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let references = std::fs::read_to_string(root.join("REFERENCES.md")).unwrap();
        let mut seen = 0;
        for krate in std::fs::read_dir(root.join("crates")).unwrap().flatten() {
            for dir in ["data", "bundled", "assets"] {
                for file in std::fs::read_dir(krate.path().join(dir)).into_iter().flatten().flatten() {
                    let name = file.file_name().to_string_lossy().trim_end_matches(".gz").to_string();
                    if name.ends_with(".py") {
                        continue; // the script that builds an asset, not data
                    }
                    assert!(references.contains(&name), "{} is not named in REFERENCES.md", file.path().display());
                    seen += 1;
                }
            }
        }
        assert!(seen > 20, "only {seen} shipped files found: has the layout changed?");
        // compiled into crema from a tests directory (crates/doppio-tui/src/screens/papers.rs)
        assert!(references.contains("fig14_digitized.csv"));
    }
}
