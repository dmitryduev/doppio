//! Sexagesimal parsing/formatting against astropy.coordinates.Angle (tools/oracle/io_text.py).

mod common;
use common::*;
use doppio_io::text::*;

#[test]
fn parse_matches_astropy() {
    let fx = fixture("text.json");
    let mut worst_legacy: f64 = 0.0;
    for case in arr(&fx["parse"]) {
        let (text, value) = (s(&case["text"]), f(&case["value"]));
        // Tolerance: both sides evaluate lead + min/60 + sec/3600 in f64; for |value| < 90 the three
        // roundings amount to at most 3 ulp(90) = 4e-14 (in units of the leading field).
        close(parse_sexagesimal(text).unwrap(), value, 4e-14, text);

        // LEGACY B11: sign lost exactly in the band -1 < value < 0, unchanged elsewhere
        let legacy = parse_sexagesimal_legacy_sign(text).unwrap();
        if -1.0 < value && value < 0.0 {
            close(legacy, -value, 4e-14, text);
            worst_legacy = worst_legacy.max((legacy - value).abs());
        } else {
            close(legacy, value, 4e-14, text);
        }
    }
    // size of the legacy defect: 2 |Dec|, approaching 2 degrees at the edge of the band
    println!("legacy sign defect: largest declination error in the fixture = {worst_legacy:.4} deg");
    assert!(worst_legacy > 1.5 && worst_legacy < 2.0, "{worst_legacy}");
}

#[test]
fn format_matches_astropy() {
    let fx = fixture("text.json");
    for case in arr(&fx["format"]) {
        let (value, decimals) = (f(&case["value"]), case["decimals"].as_u64().unwrap() as usize);
        for (key, seps, plus) in [("colon", [":", ":", ""], false), ("dms_plus", ["d", "'", "\""], true)] {
            let mut expected = s(&case[key]).to_string();
            let ours = format_sexagesimal(value, decimals, seps, plus);
            // astropy prints a negative angle that rounds to zero as "-00:00:00"; we print it unsigned
            // (or "+" when a sign is forced), because the printed value *is* zero
            if expected.starts_with('-') && !expected.bytes().any(|b| (b'1'..=b'9').contains(&b)) {
                expected = format!("{}{}", if plus { "+" } else { "" }, &expected[1..]);
            }
            assert_eq!(ours, expected, "value {value} decimals {decimals}");
        }
        // what was printed parses back to within half a unit of the last printed digit
        // (a float epsilon is added for the division by 3600)
        let back = parse_sexagesimal(&format_sexagesimal(value, decimals, [":", ":", ""], false)).unwrap();
        close(back, value, 0.5 * 10f64.powi(-(decimals as i32)) / 3600.0 + 1e-12, "round trip");
    }
}

#[test]
fn radians() {
    // GR035 phase-reference calibrator J1232-0224 as written in GR035.vix; astropy values
    // Angle('12h32m00.0160120s').rad, Angle('-02d24m04.794880s').rad
    close(parse_ra("12h32m00.0160120s").unwrap(), 3.281_220_158_174_838_4, 1e-15, "ra");
    close(parse_dec("-02d24'04.794880\"").unwrap(), -0.041_911_148_282_096_69, 1e-16, "dec");
}
