//! Gravitational parameters from NAIF text PCKs (`BODYn_GM = ( value )`, km^3/s^2).

use std::collections::HashMap;

use doppio_core::{Body, Error, Result};

/// DE440 GM set: the NAIF generic kernel `gm_de440.tpc` of 2022-12-14 (planets, Sun and Moon from
/// DE440, Park et al. 2021, AJ 161, 105; satellites and small bodies from JPL Horizons). The data
/// sections are verbatim, the comments shortened. Origin and NAIF's rule on redistributing
/// kernels: `REFERENCES.md` at the root of the repository.
pub const GM_DE440_TPC: &str = include_str!("../data/gm_de440.tpc");

/// Parse every `BODY<id>_GM` assignment in the data sections of a NAIF text kernel.
/// Values are converted from km^3/s^2 to m^3/s^2 (TDB-compatible, as distributed with the DE).
pub fn parse_gm(text: &str) -> Result<HashMap<Body, f64>> {
    let bad = |detail: String| Error::parse("text kernel (GM)", detail);
    let mut out = HashMap::new();
    let mut in_data = false;
    let mut tokens = Vec::new();
    // text kernels are free-form inside \begindata ... \begintext; parentheses and commas only group
    for line in text.lines() {
        match line.trim() {
            "\\begindata" => in_data = true,
            "\\begintext" => in_data = false,
            l if in_data => {
                tokens.extend(l.split(|c: char| c.is_whitespace() || "(),".contains(c)).filter(|t| !t.is_empty()))
            }
            _ => {}
        }
    }
    for (i, name) in tokens.iter().enumerate() {
        let Some(id) = name.strip_prefix("BODY").and_then(|r| r.strip_suffix("_GM")) else { continue };
        let id: i32 = id.parse().map_err(|_| bad(format!("bad body id in '{name}'")))?;
        let value = match (tokens.get(i + 1), tokens.get(i + 2)) {
            // Fortran D exponents occur next to E exponents in the same file
            (Some(&"="), Some(v)) => v.replace(['D', 'd'], "E").parse::<f64>().ok(),
            _ => None,
        };
        // zero is legal (gm_de440.tpc lists Styx, 905, with GM = 0); negative or NaN is not
        let value = value.filter(|v| *v >= 0.0).ok_or_else(|| bad(format!("no valid value for '{name}'")))?;
        out.insert(Body(id), value * 1e9);
    }
    if out.is_empty() {
        return Err(bad("no BODYn_GM assignments found".into()));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[allow(clippy::excessive_precision)] // digits exactly as printed in gm_de440.tpc
    fn de440_gm_set() {
        let gm = parse_gm(GM_DE440_TPC).unwrap();
        // values printed in gm_de440.tpc / DE440 tech comments (km^3/s^2), incl. one with a D exponent
        let km3 = 1e9;
        assert_eq!(gm[&Body::SUN], 1.3271244004127942e11 * km3);
        assert_eq!(gm[&Body::EARTH], 3.9860043550702266e5 * km3);
        assert_eq!(gm[&Body::MOON], 4.9028001184575496e3 * km3);
        assert_eq!(gm[&Body::NEPTUNE_BARYCENTER], 6.8365271005803989e6 * km3);
        assert_eq!(gm[&Body::MARS], 4.282837362069909e4 * km3);
        assert_eq!(gm[&Body::PHOBOS], 7.087546066894452e-4 * km3);
        // every body that enters Shapiro/proper-time terms is present
        assert!(Body::GRAVITATING.iter().all(|b| gm.contains_key(b)));
        // the core constant is the same number
        assert!((gm[&Body::SUN] / doppio_core::constants::GM_SUN - 1.0).abs() < 1e-15);
        assert!(parse_gm("BODY10_GM = ( 1.0 )").is_err(), "assignments outside \\begindata are comments");
        assert!(parse_gm("\\begindata\nBODY10_GM = ( x )\n").is_err());
    }
}
