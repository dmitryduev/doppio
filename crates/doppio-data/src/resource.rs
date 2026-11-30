//! What a downloadable file is: where it lives, where it is cached, what it must look like.

use std::time::Duration;

use doppio_core::{Error, Result};
use serde::{Deserialize, Serialize};

/// Expected content of a download, checked on its first bytes. Servers that want a login or are
/// in maintenance answer `200 OK` with an HTML page: the check turns that into an error.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Kind {
    /// NAIF DAF container (SPK, binary PCK): `DAF/SPK `, `DAF/PCK ` or the pre-N0052 `NAIF/DAF`.
    Daf,
    /// gzip stream (`1F 8B`), also `.tgz`.
    Gzip,
    /// Unix compress / LZW (`1F 9D`).
    Compress,
    /// Plain text that is not an HTML page.
    Text,
    /// An HTML page (directory index).
    Html,
}

impl Kind {
    /// Check the first bytes of a file (pass up to ~1 kB) against this kind.
    pub fn check(self, head: &[u8]) -> std::result::Result<(), String> {
        let html = looks_like_html(head);
        let ok = match self {
            Kind::Daf => head.starts_with(b"DAF/") || head.starts_with(b"NAIF/DAF"),
            Kind::Gzip => head.starts_with(&[0x1f, 0x8b]),
            Kind::Compress => head.starts_with(&[0x1f, 0x9d]),
            Kind::Text => !head.is_empty() && !html && !head.contains(&0),
            Kind::Html => html,
        };
        if ok {
            return Ok(());
        }
        let got = if head.is_empty() {
            "an empty file".to_string()
        } else if html {
            "an HTML page (login, maintenance or error page?)".to_string()
        } else {
            format!("bytes {:02x?}", &head[..head.len().min(8)])
        };
        Err(format!("expected {self:?}, got {got}"))
    }
}

fn looks_like_html(head: &[u8]) -> bool {
    let text = String::from_utf8_lossy(&head[..head.len().min(512)]).to_ascii_lowercase();
    let text = text.trim_start_matches(|c: char| c.is_whitespace() || c == '\u{feff}');
    text.starts_with("<!doctype html") || text.starts_with("<html") || text.starts_with("<head")
}

/// One external file: where to get it and where it is cached.
#[derive(Clone, Debug, PartialEq)]
pub struct Resource {
    /// Download URLs tried in order (`https://`, `http://` or `ftp://`): the primary source, then
    /// mirrors serving the same bytes.
    pub urls: Vec<String>,
    /// Cache path of the file as served, relative to the store root, `/`-separated.
    pub path: String,
    pub kind: Kind,
    /// Decompress `.gz` / `.Z` into a sibling file (the path without that suffix), which is then
    /// what [`crate::Store::fetch`] returns.
    pub inflate: bool,
    /// Refresh a cached copy older than this; `None` for products that never change.
    pub max_age: Option<Duration>,
}

impl Resource {
    pub fn new(url: impl Into<String>, path: impl Into<String>, kind: Kind) -> Resource {
        Resource { urls: vec![url.into()], path: path.into(), kind, inflate: false, max_age: None }
    }
    /// Add a mirror serving the same bytes.
    pub fn mirror(mut self, url: impl Into<String>) -> Resource {
        self.urls.push(url.into());
        self
    }
    /// Refresh when older than `days`.
    pub fn max_age_days(mut self, days: f64) -> Resource {
        self.max_age = Some(Duration::from_secs_f64(days * 86_400.0));
        self
    }
    /// Inflate `.gz` / `.Z` to a sibling file after download.
    pub fn inflated(mut self) -> Resource {
        self.inflate = true;
        self
    }
    /// Relative cache path of the usable file: [`Self::path`] minus `.gz` / `.Z` when inflating.
    pub fn usable_path(&self) -> &str {
        if !self.inflate {
            return &self.path;
        }
        self.path.strip_suffix(".gz").or_else(|| self.path.strip_suffix(".Z")).unwrap_or(&self.path)
    }
    /// Reject cache paths that could escape the store root, and inflation of unknown suffixes.
    pub(crate) fn validate(&self) -> Result<()> {
        let bad = self.path.is_empty()
            || self.path.starts_with('/')
            || self.path.contains('\\')
            || self.path.split('/').any(|c| c.is_empty() || c == "." || c == "..");
        if bad || self.urls.is_empty() {
            return Err(Error::Other(format!("invalid resource: path {:?}, {} urls", self.path, self.urls.len())));
        }
        if self.inflate && self.usable_path() == self.path {
            return Err(Error::Other(format!("cannot inflate {}: not .gz or .Z", self.path)));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn magic() {
        assert!(Kind::Daf.check(b"DAF/SPK \x02\0\0\0").is_ok());
        assert!(Kind::Daf.check(b"NAIF/DAF\x02\0\0\0").is_ok());
        assert!(Kind::Gzip.check(&[0x1f, 0x8b, 8]).is_ok());
        assert!(Kind::Compress.check(&[0x1f, 0x9d, 0x90]).is_ok());
        assert!(Kind::Text.check(b"# leap seconds\n").is_ok());
        assert!(Kind::Html.check(b"\n<HTML><head>").is_ok());
        let page = b"  <!DOCTYPE html>\n<html><body>Earthdata Login</body></html>";
        for kind in [Kind::Daf, Kind::Gzip, Kind::Compress, Kind::Text] {
            assert!(kind.check(page).unwrap_err().contains("HTML page"), "{kind:?}");
            assert!(kind.check(b"").unwrap_err().contains("empty"));
        }
        assert!(Kind::Text.check(b"DAF/SPK \0\0").is_err());
        assert!(Kind::Daf.check(&[0x1f, 0x8b]).unwrap_err().contains("1f, 8b"));
    }

    #[test]
    fn paths() {
        let r = Resource::new("https://x/a.Z", "ionex/a.Z", Kind::Compress).inflated();
        assert_eq!(r.usable_path(), "ionex/a");
        assert!(r.validate().is_ok());
        for bad in ["", "/abs", "../up", "a//b", "a/./b", "a\\b"] {
            assert!(Resource::new("https://x", bad, Kind::Text).validate().is_err(), "{bad}");
        }
        assert!(Resource::new("https://x", "a.txt", Kind::Text).inflated().validate().is_err());
    }
}
