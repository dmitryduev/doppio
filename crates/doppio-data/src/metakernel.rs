//! SPICE meta-kernel (`.tm`) parser: just enough to know which kernels a mission wants loaded.
//! Format per the NAIF "Kernel Required Reading"; nothing here is derived from SPICE code.

use std::collections::BTreeMap;

use doppio_core::{Error, Result};

/// A meta-kernel reduced to what a downloader needs.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct MetaKernel {
    /// `KERNELS_TO_LOAD` with the `$SYMBOL`s of `PATH_SYMBOLS` replaced by their `PATH_VALUES`,
    /// in load order (in SPICE a later kernel takes precedence over an earlier one).
    pub kernels: Vec<String>,
    /// `MK_IDENTIFIER` and `SKD_VERSION`, when the file has them (ESA SPICE Service convention).
    pub id: Option<String>,
    pub skd_version: Option<String>,
}

impl MetaKernel {
    /// (kernel directory, file name) of every entry, e.g. `("spk", "DE405.BSP")`.
    pub fn entries(&self) -> impl Iterator<Item = (&str, &str)> {
        self.kernels.iter().map(|k| {
            let (dir, name) = k.rsplit_once('/').unwrap_or(("", k));
            (dir.rsplit('/').next().unwrap_or(""), name)
        })
    }

    /// File names of the entries in kernel directory `dir` (`"spk"`, `"lsk"`, ...), in load order.
    pub fn names_in<'a>(&'a self, dir: &'a str) -> impl Iterator<Item = &'a str> {
        self.entries().filter(move |(d, _)| d.eq_ignore_ascii_case(dir)).map(|(_, name)| name)
    }
}

/// Parse the text of a meta-kernel.
pub fn parse_meta_kernel(text: &str) -> Result<MetaKernel> {
    let bad = |detail: String| Error::parse("meta-kernel", detail);
    let vars = string_assignments(text).map_err(bad)?;
    let get = |name: &str| vars.get(name).cloned().unwrap_or_default();
    let (symbols, values) = (get("PATH_SYMBOLS"), get("PATH_VALUES"));
    if symbols.len() != values.len() {
        return Err(bad(format!("{} PATH_SYMBOLS but {} PATH_VALUES", symbols.len(), values.len())));
    }
    let raw = vars.get("KERNELS_TO_LOAD").ok_or_else(|| bad("no KERNELS_TO_LOAD".into()))?;
    // a file name continues into the next element when it ends with the marker `+`
    let mut kernels: Vec<String> = Vec::new();
    let mut open = false;
    for piece in raw {
        let (body, more) = match piece.strip_suffix('+') {
            Some(body) => (body, true),
            None => (piece.as_str(), false),
        };
        match kernels.last_mut() {
            Some(last) if open => last.push_str(body),
            _ => kernels.push(body.to_string()),
        }
        open = more;
    }
    for k in &mut kernels {
        for (symbol, value) in symbols.iter().zip(&values) {
            *k = k.replace(&format!("${symbol}"), value);
        }
        if k.contains('$') {
            return Err(bad(format!("undefined path symbol in {k:?}")));
        }
    }
    let one = |name: &str| vars.get(name).and_then(|v| v.first().cloned());
    Ok(MetaKernel { kernels, id: one("MK_IDENTIFIER"), skd_version: one("SKD_VERSION") })
}

/// All string-valued assignments of the `\begindata` sections of a text kernel: `NAME = 'a'`,
/// `NAME = ( 'a' 'b' )`, `NAME += ...`. Numeric values are skipped.
fn string_assignments(text: &str) -> std::result::Result<BTreeMap<String, Vec<String>>, String> {
    let mut data = String::new();
    let mut in_data = false;
    for line in text.lines() {
        match line.trim() {
            "\\begindata" => in_data = true,
            "\\begintext" => in_data = false,
            _ if in_data => {
                data.push_str(line);
                data.push('\n');
            }
            _ => {}
        }
    }

    let mut vars: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut target: Option<String> = None; // variable currently being assigned
    let mut word = String::new(); // last bare word seen: becomes the variable name at `=`
    let mut chars = data.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '\'' => {
                let mut s = String::new();
                loop {
                    match chars.next() {
                        Some('\'') if chars.peek() == Some(&'\'') => {
                            chars.next();
                            s.push('\'');
                        }
                        Some('\'') => break,
                        Some('\n') | None => return Err(format!("unterminated string '{s}")),
                        Some(c) => s.push(c),
                    }
                }
                let name = target.as_ref().ok_or_else(|| format!("string '{s}' outside an assignment"))?;
                vars.entry(name.clone()).or_default().push(s);
            }
            '=' | '+' if c == '=' || chars.peek() == Some(&'=') => {
                if c == '+' {
                    chars.next();
                } else if let Some(old) = vars.get_mut(&word) {
                    old.clear(); // direct assignment replaces earlier values
                }
                if word.is_empty() {
                    return Err("assignment without a variable name".into());
                }
                target = Some(std::mem::take(&mut word));
            }
            c if c.is_whitespace() || matches!(c, '(' | ')' | ',') => {}
            c => {
                // a bare word: a variable name or a number
                word.clear();
                word.push(c);
                while let Some(&n) = chars.peek() {
                    if n.is_whitespace() || matches!(n, '(' | ')' | ',' | '=' | '\'') {
                        break;
                    }
                    if n == '+' && chars.clone().nth(1) == Some('=') {
                        break;
                    }
                    word.push(n);
                    chars.next();
                }
            }
        }
    }
    Ok(vars)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn syntax_corner_cases() {
        let mk = parse_meta_kernel(
            "KPL/MK\n ignored = ( 'not data' )\n\\begindata\n\
             PATH_VALUES = ( '..', '/abs' )\n PATH_SYMBOLS = ( 'K' 'ABS' )\n\
             N = 3.5D+01\n\
             KERNELS_TO_LOAD = ( '$K/lsk/naif0012.tls'\n '$K/spk/a_very_long_+'\n 'name.bsp' )\n\
             \\begintext\n KERNELS_TO_LOAD = ( 'comment' )\n\\begindata\n\
             KERNELS_TO_LOAD += ( '$ABS/pck/it''s.tpc' )\n MK_IDENTIFIER='x_v1'\n\\begintext\n",
        )
        .unwrap();
        assert_eq!(mk.kernels, ["../lsk/naif0012.tls", "../spk/a_very_long_name.bsp", "/abs/pck/it's.tpc"]);
        assert_eq!(mk.id.as_deref(), Some("x_v1"));
        assert_eq!(mk.skd_version, None);
        assert_eq!(mk.names_in("SPK").collect::<Vec<_>>(), ["a_very_long_name.bsp"]);

        let err = |text: &str| parse_meta_kernel(text).unwrap_err().to_string();
        assert!(err("\\begindata\n X = ( 'a' )\n").contains("KERNELS_TO_LOAD"));
        assert!(err("\\begindata\n KERNELS_TO_LOAD = ( '$K/a' )\n").contains("undefined path symbol"));
        assert!(err("\\begindata\n KERNELS_TO_LOAD = ( 'a\n )\n").contains("unterminated"));
        assert!(err("\\begindata\n PATH_VALUES = ('.')\n KERNELS_TO_LOAD = ('a')\n").contains("PATH_SYMBOLS"));
    }
}
