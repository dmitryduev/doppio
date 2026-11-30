//! netCDF-3 reader against netCDF4-python (tools/oracle/validate_netcdf.py).

mod common;

use std::path::Path;

use doppio_validate::netcdf::{File, Values};

/// The u64 word of every value (bit pattern / sign-extended integer / char byte), as in the oracle.
fn words(v: &Values) -> Vec<u64> {
    match v {
        Values::Byte(x) => x.iter().map(|&b| b as i64 as u64).collect(),
        Values::Char(x) => x.iter().map(|&b| b as u64).collect(),
        Values::Short(x) => x.iter().map(|&b| b as i64 as u64).collect(),
        Values::Int(x) => x.iter().map(|&b| b as i64 as u64).collect(),
        Values::Float(x) => x.iter().map(|&b| b.to_bits() as u64).collect(),
        Values::Double(x) => x.iter().map(|&b| b.to_bits()).collect(),
    }
}

fn type_code(v: &Values) -> u64 {
    match v {
        Values::Byte(_) => 1,
        Values::Char(_) => 2,
        Values::Short(_) => 3,
        Values::Int(_) => 4,
        Values::Float(_) => 5,
        Values::Double(_) => 6,
    }
}

/// (number of variables, digest) of a file; definition in tools/oracle/validate_netcdf.py.
fn file_digest(path: &Path) -> (u64, String) {
    const P: u64 = 1_099_511_628_211;
    let f = File::open(path).unwrap();
    let mut sum = 0u64;
    for v in &f.vars {
        let step = |h: u64, x: u64| h.wrapping_mul(P).wrapping_add(x);
        let mut h = v.name.chars().fold(0u64, |h, c| step(h, c as u64));
        h = v.shape.iter().fold(h, |h, &d| step(h, d as u64));
        h = step(h, type_code(&v.data));
        if let Some(r) = v.attr_f64("REPEAT") {
            h = step(h, r as u64);
        }
        let data =
            words(&v.data).iter().enumerate().fold(0u64, |s, (i, &w)| s.wrapping_add(w.wrapping_mul(2 * i as u64 + 1)));
        sum = sum.wrapping_add(step(h, data));
    }
    (f.vars.len() as u64, format!("{sum:016x}"))
}

/// Every variable of every file of `dir` agrees bit-for-bit with netCDF4; returns (files, variables).
fn check_session(dir: &Path, expected: &serde_json::Value) -> (usize, u64) {
    let files = expected.as_object().unwrap();
    let mut nvars = 0;
    for (rel, want) in files {
        let (n, digest) = file_digest(&dir.join(rel));
        assert_eq!(
            (n, digest.as_str()),
            (want[0].as_u64().unwrap(), want[1].as_str().unwrap()),
            "{}/{rel}",
            dir.display()
        );
        nvars += n;
    }
    // and no .nc file of the session escaped the oracle
    fn count(dir: &Path) -> usize {
        std::fs::read_dir(dir)
            .unwrap()
            .flatten()
            .map(|e| e.path())
            .map(|p| if p.is_dir() { count(&p) } else { usize::from(p.extension().is_some_and(|x| x == "nc")) })
            .sum()
    }
    assert_eq!(count(dir), files.len(), "{}", dir.display());
    (files.len(), nvars)
}

#[test]
fn committed_session_bit_for_bit() {
    let fx = common::fixture("netcdf_digests.json");
    let (files, vars) = check_session(&common::intensive(), &fx["20131229-i13363"]);
    assert_eq!((files, vars), (129, 1715));
}

/// Property: Rust reader == netCDF4 on every variable of every downloaded session (exact).
#[test]
fn downloaded_sessions_bit_for_bit() {
    let fx = common::fixture("netcdf_digests.json");
    let (mut files, mut vars) = (0, 0);
    for dir in common::downloaded_sessions() {
        let name = dir.file_name().unwrap().to_string_lossy().into_owned();
        let Some(want) = fx.get(&name) else {
            eprintln!("SKIP {name}: not in netcdf_digests.json (rerun tools/oracle/validate_netcdf.py)");
            continue;
        };
        let (f, v) = check_session(&dir, want);
        files += f;
        vars += v;
    }
    eprintln!("netCDF bit-for-bit: {files} files, {vars} variables");
}

fn check_values(got: &Values, want: &serde_json::Value, what: &str) {
    match got {
        Values::Char(b) => {
            assert_eq!(b.iter().map(|&c| c as char).collect::<String>(), want.as_str().unwrap(), "{what}")
        }
        Values::Float(x) => assert_eq!(x.iter().map(|&v| v as f64).collect::<Vec<_>>(), common::f64s(want), "{what}"),
        Values::Double(x) => assert_eq!(x, &common::f64s(want), "{what}"),
        ints => {
            let want: Vec<i64> = want.as_array().unwrap().iter().map(|v| v.as_i64().unwrap()).collect();
            assert_eq!(ints.to_i64().unwrap(), want, "{what}");
        }
    }
}

/// CDF-1 and CDF-2 files with record variables, all six types and global attributes: exact equality
/// of dimensions, attributes, shapes, types and values (floats compared as exact binary values).
#[test]
fn synthetic_files() {
    let fx = common::fixture("netcdf_synthetic.json");
    for (name, want) in fx.as_object().unwrap() {
        let f = File::open(common::data(name)).unwrap();
        assert_eq!(f.version as u64, want["version"].as_u64().unwrap(), "{name}");
        let dims: Vec<(String, usize)> =
            want["dims"].as_object().unwrap().iter().map(|(k, v)| (k.clone(), v.as_u64().unwrap() as usize)).collect();
        assert_eq!(f.dims.len(), dims.len());
        for (k, n) in dims {
            assert!(f.dims.contains(&(k.clone(), n)), "{name}: dim {k}={n}");
        }
        let gattrs = want["attrs"].as_object().unwrap();
        assert_eq!(f.attrs.len(), gattrs.len());
        for a in &f.attrs {
            check_values(&a.values, &gattrs[&a.name], &format!("{name} global attr {}", a.name));
        }
        let vars = want["vars"].as_object().unwrap();
        assert_eq!(f.vars.len(), vars.len());
        for v in &f.vars {
            let w = &vars[&v.name];
            let what = format!("{name}:{}", v.name);
            assert_eq!(type_code(&v.data), w["type"].as_u64().unwrap(), "{what}");
            assert_eq!(v.dims, common::strs(&w["dims"]), "{what}");
            assert_eq!(
                v.shape.iter().map(|&n| n as u64).collect::<Vec<_>>(),
                w["shape"].as_array().unwrap().iter().map(|x| x.as_u64().unwrap()).collect::<Vec<_>>(),
                "{what}"
            );
            check_values(&v.data, &w["values"], &what);
            let attrs = w["attrs"].as_object().unwrap();
            assert_eq!(v.attrs.len(), attrs.len(), "{what}");
            for a in &v.attrs {
                check_values(&a.values, &attrs[&a.name], &format!("{what} attr {}", a.name));
            }
        }
    }
    // typed accessors on the record/char variables
    let f = File::open(common::data("synthetic_cdf2.nc")).unwrap();
    assert_eq!(f.var("rc").unwrap().strings().unwrap(), ["rec00", "rec01", "rec02", "rec03"]);
    assert_eq!(f.var("fc").unwrap().strings().unwrap(), ["KOKEE", "WETTZ", "ab"]);
    assert_eq!(f.var("rs").unwrap().i64s().unwrap(), [-1500, -500, 500, 1500]);
    assert_eq!(f.var("rd").unwrap().shape, [4, 3]);
    assert_eq!(f.var("fc").unwrap().attr_f64("REPEAT"), Some(42.0));
    assert!(f.var("rd").unwrap().i64s().is_err() && f.var("fc").unwrap().f64s().is_err());
}
