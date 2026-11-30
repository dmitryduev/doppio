//! Stage-A report: how well the consensus model fed with the vgosDB's own stored quantities
//! reproduces Calc's `DelayTheoretical`, per session.
//!
//! usage: cargo run -p doppio-validate --example stage_a [SESSION_DIR ...]
//! Without arguments: every session under $DOPPIO_VALIDATION_DATA/vgosdb/*_x/ (default
//! <workspace>/.notes/downloads), or the Intensive committed with the crate if there is none.

use std::path::{Path, PathBuf};

use doppio_validate::Session;
use doppio_validate::stage_a::{stage_a, stats};

fn main() -> doppio_core::Result<()> {
    let mut dirs: Vec<PathBuf> = std::env::args_os().skip(1).map(PathBuf::from).collect();
    if dirs.is_empty() {
        let root = std::env::var_os("DOPPIO_VALIDATION_DATA")
            .map(PathBuf::from)
            .unwrap_or_else(|| Path::new(env!("CARGO_MANIFEST_DIR")).join("../../.notes/downloads"));
        for outer in std::fs::read_dir(root.join("vgosdb")).into_iter().flatten().flatten() {
            if outer.file_name().to_string_lossy().ends_with("_x") {
                dirs.extend(std::fs::read_dir(outer.path())?.flatten().map(|e| e.path()).filter(|p| p.is_dir()));
            }
        }
        dirs.sort();
    }
    if dirs.is_empty() {
        dirs.push(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/20131229-i13363"));
    }
    println!(
        "DelayTheoretical - model [s]   (model = eq. 11.9 vacuum [+ eq. 11.10 site-1 atmosphere] + bend + tides + axis offset)"
    );
    for dir in dirs {
        let s = Session::open(&dir)?;
        let (with, without) = (stage_a(&s, true), stage_a(&s, false));
        println!(
            "{:8} Calc {:5} {:9} {:5} obs {:2} stn",
            s.name,
            s.calc_version,
            s.ephemeris,
            s.obs.len(),
            s.stations.len()
        );
        println!("    eq. 11.9 only       : {}", stats(&without.residual));
        println!("    with eq. 11.10 term : {}   (term: {})", stats(&with.residual), stats(&with.atm1));
        let size = |v: &[f64]| stats(v).rms;
        println!(
            "    term sizes (rms)    : bend {:.1e}  solid tide {:.1e}  pole tide {:.1e}  axis offset {:.1e}",
            size(&s.theo.bend.value),
            size(&s.theo.earth_tide.value),
            size(&s.theo.pole_tide.value),
            size(&with.axis)
        );
    }
    Ok(())
}
