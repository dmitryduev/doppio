use doppio::fringe::InputFile;
use doppio::image::Polarization;
use doppio::phaseref::{self, *};
fn main() { let _ = Polarization::Product(-1);
    for combine in [Combine::None, Combine::Bands] { let weak = weak_calibrator(1); let (t, v) = weak.file();
        let input = InputFile { path: "s".into(), sha256: String::new() };
        let bands: Vec<usize> = (0..4).collect();
        let _ = (&bands, &input, &t, &v);
        let dir = std::path::PathBuf::from("rv73_weak.fits");
        std::fs::write(&dir, doppio::doppio_io::idi::write_products(&t, &v)).unwrap();
        let r = phaseref::phaseref(&dir, &Options { check: Some("CHECK".into()), combine, ..Options::new("CAL", "TARGET") }).unwrap();
        println!("== {combine:?} {:?} misses {:?}", r.connection(), r.misses()); for w in &r.warnings { println!("WARN {w}"); } for n in &r.notes { println!("NOTE {n}"); } }
}
