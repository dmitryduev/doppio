//! Tests on real data through the complete pipeline: DE440, IERS C04, ESOC orbits, VMF3, CODE
//! ionosphere maps, all resolved offline from the data store. They skip (with a note on stderr)
//! only when `DOPPIO_DATA` is not set. With it set, anything the store lacks FAILS the test (a
//! skip there reported "ok" in 0.00 s for a store that was empty or misnamed); fill the store
//! with `DOPPIO_DATA=... cargo run -p doppio --example fetch`.

use std::path::{Path, PathBuf};

use doppio::config::{FarField, IonosphereModel, StationCatalogue, TroposphereModel};
use doppio::{Config, Context, Link, Plan, SpacecraftConfig, StationOverride, Target};
use doppio_core::constants::{C, DEG};
use doppio_core::{Epoch, Error, Ramp, Utc};
use doppio_io::{DelFormat, Experiment, MarsL2};
use doppio_media::vmf_grid::parse_orography;
use doppio_media::{AzEl, Geodetic, Gpt3Grid, GridSite, TropoModel, TropoSource, VmfKind, VmfSite, troposphere};
use doppio_model::{near_field_delay, sekido_fukushima_delay};
use doppio_station::Mount;
use sha2::Digest;

const PS: f64 = 1e-12;
const MHZ: f64 = 1e-3;

fn repo(rel: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("..").join(rel)
}

fn utc(text: &str) -> Epoch<Utc> {
    Epoch::parse(text).unwrap()
}

/// The default configuration plus a spacecraft from the ESA SPICE Service, offline.
fn config(mission: Option<&str>) -> Config {
    let mut c = Config::default();
    c.data.offline = true;
    if let Some(m) = mission {
        c.spacecraft.push(SpacecraftConfig { name: m.into(), mission: Some(m.into()), ..Default::default() });
    }
    c
}

/// A context from the data store, or `None` (test skipped) if `DOPPIO_DATA` is not set. A store
/// that is named but lacks something is a failure, not a skip.
fn context(config: Config, t0: &str, t1: &str) -> Option<Context> {
    if std::env::var_os("DOPPIO_DATA").is_none() {
        eprintln!("SKIP: DOPPIO_DATA is not set");
        return None;
    }
    Some(Context::new(config, utc(t0), utc(t1)).unwrap_or_else(|e| panic!("{e}")))
}

fn stats(x: &[f64]) -> (f64, f64, f64) {
    let mean = x.iter().sum::<f64>() / x.len() as f64;
    let sd = (x.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / x.len() as f64).sqrt();
    (mean, sd, x.iter().fold(0.0, |m, v| m.max(v.abs())))
}

const GR035: (&str, &str) = ("2013-12-28T17:40:00", "2013-12-29T18:30:00");

/// (a) GR035: Mars Express near-field delays through the pipeline equal direct doppio_model
/// calls, agree with the Sekido-Fukushima closed form, and make it into Parquet and `.del`.
#[test]
fn gr035_near_field_delays() {
    let Some(ctx) = context(config(Some("mex")), GR035.0, GR035.1) else { return };
    let (mex, gc) = (ctx.target("mex").unwrap(), ctx.geocentre());
    let Target::Body { worldline, .. } = &mex else { panic!("mex is a body") };
    let names = ["ONSALA60", "HARTRAO", "URUMQI", "HOBART12", "SC-VLBA", "MK-VLBA"];
    let stations: Vec<_> = names.iter().map(|n| ctx.observer(n).unwrap()).collect();
    let (mut sf, mut n, mut media) = (Vec::new(), 0, 0.0f64);
    for k in 0..40 {
        let t = utc(GR035.0).shift(k as f64 * 2235.0);
        for (i, obs) in stations.iter().enumerate() {
            // geocentre - station (the SFXC case) and a station - station baseline
            for first in [&gc, &stations[(i + 1) % stations.len()]] {
                let d = ctx.delay(first, obs, &mex, t, Some(8.42e9)).unwrap();
                let (a, b) = (ctx.terrestrial(first), ctx.terrestrial(obs));
                let direct = near_field_delay(worldline.as_ref(), &a, &b, t.to_tt()).unwrap();
                assert_eq!(d.geometric, direct.total);
                sf.push(d.geometric - sekido_fukushima_delay(worldline.as_ref(), &a, &b, t.to_tt()).unwrap());
                assert!(d.geometric.abs() < 0.043 && d.total.is_finite());
                if d.station2.el > 15.0 * DEG && first.is_geocentre() {
                    let s = &d.station2;
                    let (tropo, iono) = (s.troposphere.unwrap().total, s.ionosphere.unwrap());
                    assert!((4e-9..3e-8).contains(&tropo) && (0.0..3e-9).contains(&iono), "{tropo} {iono}");
                    media = media.max(iono);
                }
                n += 1;
            }
        }
    }
    let (mean, sd, max) = stats(&sf);
    println!(
        "GR035 MEX, {n} delays: light-time model - Sekido-Fukushima: mean {:+.4} ps, sd {:.4} ps, max {:.4} ps; \
         largest ionospheric group delay above 15 deg at 8.42 GHz: {:.1} ps",
        mean / PS,
        sd / PS,
        max / PS,
        media / PS
    );
    assert!(max < 0.1 * PS, "light-time model vs Sekido-Fukushima: {max}");

    // the experiment: every scan of the schedule for two stations, one row a minute
    let exp = Experiment::parse(&std::fs::read_to_string(repo("doppio-io/tests/data/GR035.vix")).unwrap()).unwrap();
    let plan = Plan {
        step: 60.0,
        stations: vec!["On".into(), "Hh".into()],
        frequency: Some(8.42e9),
        near_field: vec![("M36*".into(), "mex".into()), ("MEXFLYBY".into(), "mex".into())],
        ..Plan::default()
    };
    let table = doppio::delays(&ctx, &exp, &plan).unwrap();
    let near: &arrow_array::BooleanArray = table.column_by_name("near_field").unwrap().as_any().downcast_ref().unwrap();
    assert!(near.true_count() > 100 && near.false_count() > 100, "{} {}", near.true_count(), near.false_count());
    // the station clock of the VEX file is reported, not added: Hartebeesthoek is 7.66 us early
    let f64s = |name: &str| -> &arrow_array::Float64Array {
        table.column_by_name(name).unwrap().as_any().downcast_ref().unwrap()
    };
    let station: &arrow_array::StringArray = table.column_by_name("station").unwrap().as_any().downcast_ref().unwrap();
    let mjd: &arrow_array::Int32Array = table.column_by_name("mjd").unwrap().as_any().downcast_ref().unwrap();
    let i = (0..table.num_rows()).rev().find(|&i| station.value(i) == "Hh").unwrap();
    let t = Epoch::<Utc>::new(mjd.value(i), f64s("sec").value(i));
    let clock = exp.station("Hh").unwrap().clock(t).unwrap().at(t);
    assert!((clock - 7.66e-6).abs() < 1e-7 && (f64s("clock").value(i) - clock).abs() < 1e-15, "{clock}");
    let provenance = ctx.provenance();
    assert!(provenance.stations_without_ocean_loading.is_empty() && provenance.eop_kinds.r#final == 5);
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"));
    doppio::write_parquet(dir.join("gr035.parquet"), &table, &provenance).unwrap();
    let (back, back_provenance) = doppio::read_parquet(dir.join("gr035.parquet")).unwrap();
    assert_eq!((&back, &back_provenance), (&table, &provenance));
    let off = doppio::Dispersive::Off;
    let paths = doppio::write_del(dir.join("gr035_del_real"), "GR035", &table, DelFormat::V0, off, false).unwrap();
    assert_eq!(paths.len(), 2);
}

/// `[media] troposphere = "v3gr"` reads TU Wien's site product with gradients, and what it changes
/// is the gradient term: the complete GR035 schedule, one row a minute, against the default. The
/// table this prints is the one docs/CLI.md quotes.
#[test]
fn gr035_gradients_from_v3gr() {
    let mut with = config(Some("mex"));
    with.media.troposphere = TroposphereModel::V3gr;
    let Some(plain) = context(config(Some("mex")), GR035.0, GR035.1) else { return };
    let grad = context(with, GR035.0, GR035.1).unwrap();
    let exp = Experiment::parse(&std::fs::read_to_string(repo("doppio-io/tests/data/GR035.vix")).unwrap()).unwrap();
    let near_field = vec![("M36*".into(), "mex".into()), ("MEXFLYBY".into(), "mex".into())];
    let plan = Plan { step: 60.0, near_field, ..Plan::default() };
    let (a, b) = (doppio::delays(&plain, &exp, &plan).unwrap(), doppio::delays(&grad, &exp, &plan).unwrap());
    fn f64s<'a>(t: &'a arrow_array::RecordBatch, name: &str) -> &'a arrow_array::Float64Array {
        t.column_by_name(name).unwrap().as_any().downcast_ref().unwrap()
    }
    let station: &arrow_array::StringArray = a.column_by_name("station").unwrap().as_any().downcast_ref().unwrap();
    let (ta, tb, el) = (f64s(&a, "troposphere"), f64s(&b, "troposphere"), f64s(&a, "el"));
    // per station: change of the troposphere term [ps] and the elevation [deg] of each row
    let mut rows = std::collections::BTreeMap::<&str, Vec<(f64, f64)>>::new();
    for i in (0..a.num_rows()).filter(|&i| arrow_array::Array::is_valid(ta, i)) {
        rows.entry(station.value(i)).or_default().push(((tb.value(i) - ta.value(i)) / PS, el.value(i) / DEG));
    }
    println!("GR035, V3GR minus VMF3, troposphere term per station:\nstation  rows  rms[ps]  max[ps]  at el[deg]");
    // (rms, largest, elevation of the largest) of rows of (change, elevation)
    let summary = |d: &[(f64, f64)]| {
        let worst = d.iter().fold((0.0f64, 0.0), |m, x| if x.0.abs() > m.0 { (x.0.abs(), x.1) } else { m });
        ((d.iter().map(|x| x.0 * x.0).sum::<f64>() / d.len() as f64).sqrt(), worst.0, worst.1)
    };
    for (code, d) in &rows {
        let (rms, max, at) = summary(d);
        println!("{code:7}  {:4}  {rms:7.1}  {max:7.1}  {at:10.1}", d.len());
    }
    let all: Vec<(f64, f64)> = rows.into_values().flatten().collect();
    println!("elevation[deg]  rows  rms[ps]  max[ps]");
    for (lo, hi) in [(0.0, 10.0), (10.0, 20.0), (20.0, 40.0), (40.0, 90.0)] {
        let band: Vec<(f64, f64)> = all.iter().copied().filter(|x| (lo..hi).contains(&x.1)).collect();
        let (rms, max, _) = summary(&band);
        println!("{lo:4.0} .. {hi:2.0}      {:5}  {rms:7.1}  {max:7.1}", band.len());
    }
    let (rms, max, at) = summary(&all);
    println!("all: {} rows, rms {rms:.1} ps, max {max:.1} ps at {at:.1} deg", all.len());
    // Millimetres of zenith gradient, mapped. A wrong unit is far outside these bounds.
    assert!((5.0..40.0).contains(&rms) && max < 500.0 && at < 10.0, "{rms} {max} {at}");
    // the change IS the gradient term of the product (its other columns equal the VMF3 file's)
    let (onsala, mex, t) =
        (grad.observer("ONSALA60").unwrap(), grad.target("mex").unwrap(), utc("2013-12-29T08:00:00"));
    let with = grad.delay(&grad.geocentre(), &onsala, &mex, t, None).unwrap().station2;
    let without =
        plain.delay(&plain.geocentre(), &plain.observer("ONSALA60").unwrap(), &mex, t, None).unwrap().station2;
    let (tw, to) = (with.troposphere.unwrap(), without.troposphere.unwrap());
    assert_eq!(with.troposphere_source, Some(TropoSource::Site { kind: VmfKind::Vmf3, gradients: true }));
    assert!(tw.gradient != 0.0 && to.gradient == 0.0 && (tw.total - to.total - tw.gradient).abs() < 1e-18);
    // Check the sign separately. At 08 UT interpolate the Onsala gradients [mm] one third
    // of the way from 06 to 12 UT (2013363.v3gr_r), then apply Chen & Herring (1997).
    let [nh, eh, nw, ew] =
        [(-0.550, -0.483), (0.310, 0.079), (0.049, 0.261), (-0.018, -0.272)].map(|(a, b)| (2.0 * a + b) / 3.0);
    let mapped = |n, e, c| (n * with.az.cos() + e * with.az.sin()) / (with.el.sin() * with.el.tan() + c);
    let mm = mapped(nh, eh, 0.0031) + mapped(nw, ew, 0.0007);
    assert!((tw.gradient * 299_792_458_000.0 - mm).abs() < 1e-8);
    let files = grad.provenance().files;
    assert!(files.iter().any(|f| f.path == "vmf3/v3gr/2013/2013363.v3gr_r" && f.url.is_some()));
    assert!(!files.iter().any(|f| f.path.ends_with(".vmf3_r")));
}

/// A station that the site product lacks is read from TU Wien's grid, through the pipeline: the
/// source of its troposphere, the provenance, and which configurations have no such stand-in.
#[test]
fn stations_the_site_product_lacks_take_the_grid() {
    let Some(ctx) = context(config(Some("mex")), GR035.0, GR035.1) else { return };
    let mex = ctx.target("mex").unwrap();
    // (Mars is up at Yamaguchi in the evening of the experiment, at the two ESTRACK stations in its morning)
    let source = |ctx: &Context, station: &str| {
        let t = utc(if station == "YAMAGU32" { "2013-12-28T22:52:00" } else { "2013-12-29T08:00:00" });
        let d = ctx.delay(&ctx.geocentre(), &ctx.observer(station).unwrap(), &mex, t, None).unwrap();
        d.station2.troposphere_source.unwrap_or_else(|| panic!("{station}: Mars is down"))
    };
    // Yamaguchi is listed as YAMAGUCH. Check the alias before fetching any grid.
    assert_eq!(source(&ctx, "YAMAGU32"), TropoSource::Site { kind: VmfKind::Vmf3, gradients: false });
    assert!(!ctx.provenance().files.iter().any(|f| f.role.starts_with("troposphere (grid")));
    for station in ["CEBREROS", "MALARGUE"] {
        assert_eq!(source(&ctx, station), TropoSource::Grid { gradients: false }, "{station}");
    }
    assert_eq!(source(&ctx, "HARTRAO"), TropoSource::Site { kind: VmfKind::Vmf3, gradients: false });
    let p = ctx.provenance();
    assert_eq!(p.stations_on_grid, ["CEBREROS", "MALARGUE"]);
    assert!(p.stations_on_gpt3.is_empty());
    // the orography, and the nine epochs from 00 UT of the first day to 00 UT of the day after
    let grid: Vec<_> = p.files.iter().filter(|f| f.role.starts_with("troposphere (grid")).collect();
    assert!(grid.iter().all(|f| f.url.as_deref().is_some_and(|u| u.starts_with("https://vmf.geo.tuwien.ac.at/"))));
    let paths: Vec<&str> = grid.iter().map(|f| f.path.as_str()).collect();
    assert_eq!(paths.len(), 10, "{paths:?}");
    assert_eq!((paths[0], paths[1]), ("vmf3/orography_ell_1x1", "vmf3/grid1x1/2013/VMF3_20131228.H00"));
    assert_eq!(paths[9], "vmf3/grid1x1/2013/VMF3_20131230.H00");
    // with gradients, the grid that has them; under the legacy VMF1 product, the climatology as before
    let mut gradients = config(Some("mex"));
    gradients.media.troposphere = TroposphereModel::V3gr;
    let gradients = context(gradients, GR035.0, GR035.1).unwrap();
    assert_eq!(source(&gradients, "CEBREROS"), TropoSource::Grid { gradients: true });
    assert!(gradients.provenance().files.iter().any(|f| f.path == "vmf3/v3gr/grid1x1/2013/V3GR_20131229.H06"));
    let mut vmf1 = config(Some("mex"));
    vmf1.enable_legacy("tropo-vmf1").unwrap();
    let vmf1 = context(vmf1, GR035.0, GR035.1).unwrap();
    assert_eq!(source(&vmf1, "CEBREROS"), TropoSource::Gpt3 { gradients: false });
    let p = vmf1.provenance();
    assert!(p.stations_on_grid.is_empty() && p.stations_on_gpt3 == ["CEBREROS"]);
    assert!(!p.files.iter().any(|f| f.role.starts_with("troposphere (grid")));
}

/// How good the grid is, where it can be checked: every station of GR035 that the site files do
/// have, with its records taken out of them, against the complete files, every hour of the
/// experiment. And what the two uplink stations that the files lack had before: the climatology.
/// The tables this prints are in docs/VERIFICATION.md.
#[test]
fn gridded_vmf3_against_the_site_product() {
    let Some(ctx) = context(config(Some("mex")), GR035.0, GR035.1) else { return };
    let store = PathBuf::from(std::env::var_os("DOPPIO_DATA").unwrap());
    let read = |rel: &str| std::fs::read_to_string(store.join(rel)).unwrap_or_else(|e| panic!("{rel}: {e}"));
    let site_text: String = (362..=364).map(|doy| read(&format!("vmf3/site/2013/2013{doy}.vmf3_r"))).collect();
    let product = VmfSite::parse_vmf3(&site_text).unwrap();
    let gpt3 = Gpt3Grid::parse(&read("vmf3/gpt3_5.grd")).unwrap();
    let orography = parse_orography(&read("vmf3/orography_ell_1x1")).unwrap();
    let epochs: Vec<String> =
        ["28.H00", "28.H06", "28.H12", "28.H18", "29.H00", "29.H06", "29.H12", "29.H18", "30.H00"]
            .iter()
            .map(|e| read(&format!("vmf3/grid1x1/2013/VMF3_201312{e}")))
            .collect();
    let exp = Experiment::parse(&std::fs::read_to_string(repo("doppio-io/tests/data/GR035.vix")).unwrap()).unwrap();
    // (mean, rms, largest) [mm]
    let summary = |d: &[f64]| {
        let n = d.len() as f64;
        (d.iter().sum::<f64>() / n, (d.iter().map(|x| x * x).sum::<f64>() / n).sqrt(), stats(d).2)
    };
    let dir = AzEl::new(0.0, 10.0 * DEG);
    let (mut all, mut all_gpt3, mut lacking) = (Vec::new(), Vec::new(), Vec::new());
    println!(
        "grid minus site [mm]                     zhd            zwd       slant at 10 deg    GPT3, slant\n\
         station  name      height[m]  nodes[m]  mean   rms   mean   rms   mean   rms    max    rms    max"
    );
    let mut stations: Vec<(&str, &str)> =
        exp.stations.iter().map(|s| (s.code.as_str(), s.site_name.as_str())).collect();
    stations.extend([("", "CEBREROS"), ("", "MALARGUE")]); // the uplink stations of the Doppler examples
    for (code, name) in stations {
        let observer = ctx.observer(name).unwrap();
        let (name, g) = (observer.name.as_str(), observer.site().unwrap().geodetic());
        let geo = Geodetic { lat: g.lat, lon: g.lon, height: g.height };
        let grid = GridSite::new(&geo, &orography, epochs.iter().cloned().map(Ok)).unwrap();
        // how far above the station its four nodes lie, on average (rows from 89.5 deg north,
        // columns from 0.5 deg east; none of these stations is in the first column)
        let (row, column) = ((89.5 - g.lat / DEG).floor() as usize, ((g.lon / DEG).rem_euclid(360.0) - 0.5) as usize);
        let above = [0, 1, 360, 361].map(|k| orography[row * 360 + column + k]).iter().sum::<f64>() / 4.0 - g.height;
        // Yamaguchi is in the files under its IVS name
        let listed = if name == "YAMAGU32" { "YAMAGUCH" } else { name };
        let in_product = product.stations().iter().any(|s| s == listed);
        let rest: String = site_text.lines().filter(|l| l[..8].trim() != listed).flat_map(|l| [l, "\n"]).collect();
        let without = VmfSite::parse_vmf3(&rest).unwrap();
        let (mut zhd, mut zwd, mut slant, mut climatology) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let mut moved = (Vec::new(), Vec::new());
        for hour in 0..25 {
            let t = utc(GR035.0).shift(f64::from(hour) * 3600.0);
            let gridded =
                troposphere(&TropoModel::SiteGridOrGpt3(&without, &grid, &gpt3), listed, &geo, t, &dir).unwrap();
            let before = troposphere(&TropoModel::SiteOrGpt3(&without, &gpt3), listed, &geo, t, &dir).unwrap();
            assert_eq!(gridded.source, TropoSource::Grid { gradients: false });
            assert_eq!(before.source, TropoSource::Gpt3 { gradients: false });
            // grid minus climatology: what the grid changes for a station that ran on GPT3
            moved.0.push((gridded.zenith.zhd + gridded.zenith.zwd - before.zenith.zhd - before.zenith.zwd) * 1e3);
            moved.1.push((gridded.delay.total - before.delay.total) * C * 1e3);
            if !in_product {
                continue;
            }
            let site = troposphere(&TropoModel::Site(&product), listed, &geo, t, &dir).unwrap();
            zhd.push((gridded.zenith.zhd - site.zenith.zhd) * 1e3);
            zwd.push((gridded.zenith.zwd - site.zenith.zwd) * 1e3);
            slant.push((gridded.delay.total - site.delay.total) * C * 1e3);
            climatology.push((before.delay.total - site.delay.total) * C * 1e3);
        }
        if !in_product {
            lacking.push((name.to_string(), g.height, above, summary(&moved.0), summary(&moved.1)));
            continue;
        }
        let (z, w, s, c) = (summary(&zhd), summary(&zwd), summary(&slant), summary(&climatology));
        println!(
            "{code:7}  {listed:8}  {:8.0}  {above:+8.0}  {:+5.1}  {:4.1}  {:+5.1}  {:4.1}  {:+5.1}  {:4.1}  {:5.1}  {:5.1}  {:5.1}",
            g.height, z.0, z.1, w.0, w.1, s.0, s.1, s.2, c.1, c.2
        );
        // a slip in the height reduction (35 cm of zenith delay at Hartebeesthoek) or in the nodes
        // is far outside
        assert!(z.2 < 40.0 && w.2 < 40.0 && s.2 < 300.0, "{name}: {z:?} {w:?} {s:?}");
        all.extend(slant);
        all_gpt3.extend(climatology);
    }
    assert_eq!((all.len(), lacking.len()), (29 * 25, 2));
    let (s, c) = (summary(&all), summary(&all_gpt3));
    println!(
        "{} stations, slant at 10 deg: grid rms {:.1} mm ({:.0} ps), max {:.1} mm; GPT3 rms {:.1} mm ({:.0} ps), max {:.1} mm",
        all.len() / 25,
        s.1,
        s.1 / C * 1e9,
        s.2,
        c.1,
        c.1 / C * 1e9,
        c.2
    );
    assert!(s.1 < 0.5 * c.1, "the grid should beat the climatology: {s:?} {c:?}");
    println!(
        "found in no site product by the pipeline, grid minus GPT3 [mm]:\n\
         name      height[m]  nodes[m]  zenith: mean   rms   slant at 10 deg: mean    rms    max"
    );
    for (name, height, above, z, s) in lacking {
        println!(
            "{name:8}  {height:8.0}  {above:+8.0}  {:+12.1}  {:5.1}  {:+21.1}  {:6.1}  {:6.1}",
            z.0, z.1, s.0, s.1, s.2
        );
    }
}

/// The u, v, w of the SFXC tables against SFXC's own generator (Calc 10): three scan starts of the
/// table it wrote for Effelsberg in EC094A on 2023-10-19 (seconds of day, source, u, v, w [m],
/// delay [s]; REFERENCES.md says where the table is from). SFXC has the vector from the station to
/// the geocentre, the opposite of the baseline of doppio's delay table, to 0.12 m; the delays
/// agree to 0.4 ns with the climatological troposphere (the store has no site product of 2023).
#[test]
fn del_uvw_is_what_sfxc_generates() {
    const SFXC: [(f64, &str, [f64; 3], f64); 3] = [
        (50400.0, "J1800+3848", [1753012.7926802065, -1528039.0483260194, -5925888.588805188], -0.01976728404392919),
        (50940.0, "J1720-2258", [941394.9277975481, -6056177.932692803, -1720638.5953062156], -0.0057396687085152715),
        (57480.0, "J1642+3948", [-1611520.6065758516, -1375418.277795655, -6002944.144885838], -0.02002360100059887),
    ];
    let mut c = config(None);
    (c.media.troposphere, c.media.ionosphere) = (TroposphereModel::Gpt3, IonosphereModel::Off);
    let Some(ctx) = context(c, "2023-10-19T13:00:00", "2023-10-19T17:00:00") else { return };
    // a schedule that has Effelsberg, moved to these epochs and to these sources at their ICRF3 positions
    let mut exp = Experiment::parse(&std::fs::read_to_string(repo("doppio-io/tests/data/n08c1.vix")).unwrap()).unwrap();
    let mut scan = exp.scans.iter().find(|s| s.stations.iter().any(|x| x.code == "Ef")).unwrap().clone();
    scan.stations.retain(|x| x.code == "Ef");
    scan.stations[0].data_stop = 0.0;
    let icrf = doppio_station::SourceCatalog::icrf3().unwrap();
    exp.scans.clear();
    for (sec, name, ..) in SFXC {
        let at = icrf.get(name).unwrap();
        let source =
            doppio_io::experiment::Source { name: name.into(), ra: at.ra, dec: at.dec, ..exp.sources[0].clone() };
        exp.sources.push(source);
        exp.scans.push(doppio_io::experiment::Scan {
            name: name.into(),
            start: Epoch::new(60236, sec),
            sources: vec![name.into()],
            ..scan.clone()
        });
    }
    let delays = doppio::delays(&ctx, &exp, &Plan::default()).unwrap();
    let table = &doppio::del_tables(&delays, DelFormat::V0, doppio::Dispersive::Off).unwrap()[0];
    assert_eq!((table.station.as_str(), table.scans.len()), ("Ef", 3));
    for (block, (sec, name, uvw, delay)) in table.scans.iter().zip(SFXC) {
        assert_eq!((block.source.as_str(), &block.time[..], block.mjd), (name, &[sec][..], 60236));
        let ours = [block.u[0], block.v[0], block.w[0]];
        println!("{name}: u, v, w {ours:?} m, SFXC {uvw:?} m; delay - SFXC {:+.1} ps", (block.delay[0] - delay) / PS);
        assert!(ours.iter().zip(uvw).all(|(a, b)| (a - b).abs() < 0.2), "{name}: {ours:?} against {uvw:?}");
        assert!((block.delay[0] - delay).abs() < 500.0 * PS, "{name}: {} against {delay}", block.delay[0]);
    }
}

/// (e) The provenance of a real run names every data file with a hash and survives Parquet.
#[test]
fn provenance_of_a_real_run() {
    let Some(ctx) = context(config(Some("mex")), "2013-12-29T01:00:00", "2013-12-29T03:00:00") else { return };
    ctx.observer("NWNORCIA").unwrap(); // what is known about a station is recorded when it is first used
    let p = ctx.provenance();
    assert_eq!(p.doppio_version, env!("CARGO_PKG_VERSION"));
    assert_eq!((p.ephemeris.as_str(), p.config_sha256.len()), ("de440s", 64));
    // the record is the configuration without `[data]` (here: offline), and hashes to its hash
    let recorded = Config::from_toml(&p.config_toml).unwrap();
    assert_eq!(recorded, Config { data: Default::default(), ..ctx.config().clone() });
    assert!(
        ctx.config().data.offline && recorded.sha256() == p.config_sha256 && p.config_sha256 == ctx.config().sha256()
    );
    for (role, path) in [
        ("leap seconds", "time/leap-seconds.list"),
        ("planetary ephemeris", "kernels/de440s.bsp"),
        ("spacecraft orbit", "esa/MARS-EXPRESS/spk/ORMM_T19_131201000000_01033.BSP"),
        ("planet centre (satellite ephemeris)", "kernels/mar099s.bsp"),
        ("EOP", "eop/eopc04.1962-now"),
        ("troposphere (site product)", "vmf3/site/2013/2013363.vmf3_r"),
        ("ionosphere (IONEX)", "ionex/2013/codg3630.13i"),
    ] {
        let f = p.files.iter().find(|f| f.path == path).unwrap_or_else(|| panic!("{path} not in the provenance"));
        assert_eq!((f.role.as_str(), f.sha256.len()), (role, 64));
    }
    // The hash is that of the file that was read: for an ionosphere product the inflated file,
    // which the manifest has no hash of. Regression: the hash of the .Z archive was copied from
    // there, so a changed map left the record as it was.
    let ionex = p.files.iter().find(|f| f.role == "ionosphere (IONEX)").unwrap();
    let read = std::fs::read(Path::new(&std::env::var("DOPPIO_DATA").unwrap()).join(&ionex.path)).unwrap();
    assert!(ionex.url.as_deref().is_some_and(|u| u.ends_with(".Z")), "{:?}", ionex.url);
    assert_eq!(ionex.sha256, format!("{:x}", sha2::Sha256::digest(read)));
    // a file doppio downloaded carries its URL
    let eop = p.files.iter().find(|f| f.role == "EOP").unwrap();
    assert!(eop.url.as_deref().is_some_and(|u| u.starts_with("https://hpiers.obspm.fr/")), "{:?}", eop.url);
    assert_eq!((p.eop_kinds.r#final, p.eop_kinds.rapid, p.eop_kinds.predicted), (5, 0, 0));
    assert!(p.stations_on_gpt3.is_empty() && p.stations_without_ocean_loading.is_empty());
    assert!(p.station_coordinates["NWNORCIA"].contains("glo.sit"));
    // `[eop] file` reads the same series as `series = "c04-14"`, and says which file it was
    let delay = |c: Config| {
        let ctx = context(c, "2013-12-29T01:00:00", "2013-12-29T03:00:00").unwrap();
        let d = ctx.delay(
            &ctx.geocentre(),
            &ctx.observer("ONSALA60").unwrap(),
            &ctx.target("mex").unwrap(),
            utc("2013-12-29T02:00:00"),
            None,
        );
        (d.unwrap().total, ctx.provenance().files.iter().any(|f| f.path == "eop/eopc04_14_IAU2000.62-now"))
    };
    let (mut by_file, mut by_series) = (config(Some("mex")), config(Some("mex")));
    by_file.eop.file = "eop/eopc04_14_IAU2000.62-now".into();
    by_series.enable_legacy("eop-c04-14").unwrap();
    assert_eq!(delay(by_file), delay(by_series));
    assert!(
        delay(config(Some("mex")))
            != delay({
                let mut c = config(Some("mex"));
                c.eop.file = "eop/eopc04_14_IAU2000.62-now".into();
                c
            })
    );
    let empty = arrow_array::RecordBatch::new_empty(std::sync::Arc::new(arrow_schema::Schema::empty()));
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join("provenance.parquet");
    doppio::write_parquet(&path, &empty, &p).unwrap();
    assert_eq!(doppio::read_parquet(&path).unwrap().1, p);
}

/// The SCHED locations catalogue of the store. By default it replaces Dwingeloo's map position
/// (the pypride row is 32 m from the one contributed to SCHED in 2018) and leaves the
/// stations of GR035 alone; put first, it moves them by a centimetre (median), Urumqi by 21 cm.
/// The entry valid at the epoch is the one used: Mauna Kea has three.
#[test]
fn sched_locations_of_the_store() {
    if std::env::var_os("DOPPIO_DATA").is_none() {
        eprintln!("SKIP: DOPPIO_DATA is not set");
        return;
    }
    let catalogue = |choice| {
        let mut c = config(None);
        c.stations.catalogue = choice;
        doppio::station_catalogue(&c).unwrap_or_else(|e| panic!("{e} (`doppio data fetch sched-locations`)"))
    };
    let (fill, first) = (catalogue(StationCatalogue::Builtin), catalogue(StationCatalogue::Sched));
    let tt = utc("2013-12-29T00:00:00").to_tt();

    let dwingeloo = fill.get("DWINGELO").unwrap();
    assert!(dwingeloo.provenance.starts_with("SCHED locations 20"), "{}", dwingeloo.provenance);
    assert_eq!((dwingeloo.mount, dwingeloo.axis_offset), (Some(Mount::AzEl), Some(1.901)));
    let map_read =
        doppio_station::StationCatalog::builtin().unwrap().get("DWINGELO").unwrap().itrs_position(tt).unwrap();
    let (position, geodetic) = (dwingeloo.itrs_position(tt).unwrap(), dwingeloo.geodetic(tt).unwrap());
    assert!(((position - map_read).norm() - 32.245).abs() < 0.01, "{} m", (position - map_read).norm());
    assert!((geodetic.height - 70.3).abs() < 0.2 && dwingeloo.ocean_loading.is_some(), "{} m", geodetic.height);

    let mauna_kea = first.get("MK-VLBA").unwrap();
    assert!(mauna_kea.solutions.len() == 3 && mauna_kea.provenance.contains("; antenna: IVS"));
    assert_eq!(mauna_kea.solution(tt).unwrap().valid_from, mauna_kea.solutions[1].valid_from);
    assert!(fill.get("MK-VLBA").unwrap().provenance.starts_with("ITRF2020"));

    // The Cambridge name used in N08C1 must survive the merge alongside the RFC's CAMBRIDG.
    let cm = fill.get("CAMBG32M").unwrap();
    assert_eq!(cm.name, "CAMB32");
    assert!(cm.provenance.starts_with("SCHED locations"));
    assert_eq!(cm.axis_offset, Some(1.503));

    // A nearby array pad or a second spelling must not change which builtin antennas can
    // participate in a network, or the sensitivities assigned to them.
    let builtin = doppio_station::StationCatalog::builtin().unwrap();
    let infos = doppio::library::station_infos(&doppio_data::Store::open().unwrap()).unwrap();
    let before = doppio::library::join_stations(&infos, &builtin);
    for catalogue in [&fill, &first] {
        let after = doppio::library::join_stations(&infos, catalogue);
        for (i, st) in builtin.stations().iter().enumerate() {
            assert_eq!(before[i].map(|s| &s.name), after[i].map(|s| &s.name), "{}", st.name);
        }
    }

    let exp = Experiment::parse(&std::fs::read_to_string(repo("doppio-io/tests/data/GR035.vix")).unwrap()).unwrap();
    let at = |cat: &doppio_station::StationCatalog, name: &str| cat.get(name).unwrap().itrs_position(tt).unwrap();
    let mut moved: Vec<(f64, &str)> = exp
        .stations
        .iter()
        .map(|s| ((at(&first, &s.site_name) - at(&fill, &s.site_name)).norm(), &*s.site_name))
        .collect();
    moved.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (median, most) = (moved[moved.len() / 2].0, moved[moved.len() - 1]);
    eprintln!("GR035, SCHED first against the default: median {median:.4} m, most {most:?}");
    assert!((0.005..0.02).contains(&median) && most.1 == "URUMQI" && (0.15..0.3).contains(&most.0), "{moved:?}");
}

/// (c) Far field: the IVS Intensive of 2013-12-29 (Kokee - Wettzell) against Calc's theoretical
/// delay. Calc's a-priori coordinates are injected; Earth orientation (20 C04), ephemeris (DE440),
/// tides and axis offsets are doppio's own. Calc's theoretical has no ocean loading, so that is off.
#[test]
fn intensive_against_calc() {
    let dir = repo("doppio-validate/tests/data/20131229-i13363");
    let session = doppio_validate::Session::open(&dir).unwrap();
    let mut c = config(None);
    c.model.far_field = FarField::Consensus;
    c.stations.ocean_loading = false;
    c.media.ionosphere = IonosphereModel::Off;
    for st in &session.stations {
        c.stations.overrides.push(StationOverride {
            name: st.name.clone(),
            position: st.xyz.into(),
            velocity: [0.0; 3],
            epoch: "2013-12-29".into(),
        });
    }
    let (first, last) = (session.obs.epoch[0], *session.obs.epoch.last().unwrap());
    let Some(ctx) = context(c, &format!("{first:.0}")[..19], &format!("{last:.0}")[..19]) else { return };
    let observers: Vec<_> = session.obs.stations.iter().map(|n| ctx.observer(n).unwrap()).collect();
    let mut residual = Vec::new();
    for i in 0..session.obs.len() {
        let source = &session.sources[session.obs.src[i]];
        let target = Target::source(&source.name, source.ra, source.dec);
        let (s1, s2) = (&observers[session.obs.sta1[i]], &observers[session.obs.sta2[i]]);
        let d = ctx.delay(s1, s2, &target, session.obs.epoch[i], None).unwrap();
        // what Calc's theoretical contains: eq. 11.9, the eq. 11.10 term, tides, axis offsets
        residual.push(session.theo.delay[i] - (d.geometric + d.atmosphere_coupling + d.axis_offset));
    }
    let (mean, sd, max) = stats(&residual);
    println!(
        "Intensive {} ({} obs, Calc {}): Calc theoretical - doppio pipeline: mean {:+.1} ps, sd {:.1} ps, max {:.1} ps",
        session.name,
        residual.len(),
        session.calc_version,
        mean / PS,
        sd / PS,
        max / PS
    );
    // bound: 20 C04 against Calc's own EOP table, the sub-daily EOP model and the pole-tide
    // reference pole differ at the centimetre level on this 10 000 km baseline; the term-by-term
    // attribution is docs/verification/calc_end_to_end.md
    assert!(max < 150.0 * PS, "{max}");
}

/// (d) Two-way X-band Doppler of Mars Express at New Norcia on 2013-12-29 (ESA MaRS level 2,
/// IFMS closed loop): ten 1-s counts averaged, against the pipeline with everything doppio has.
/// And with New Norcia where the ESTRACK kernel of the ESA SPICE Service has it, 3.85 m from the
/// catalogue: these data are why a kernel never replaces a catalogue station unasked.
#[test]
fn mex_two_way_doppler_at_new_norcia() {
    let span = ("2013-12-29T01:00:00", "2013-12-29T04:00:00");
    let Some(ctx) = context(config(Some("mex")), span.0, span.1) else { return };
    // both passes of the store (`cargo run -p doppio --example fetch` gets them). The 100-s sample
    // committed with doppio-io is no substitute: two counts at 39 deg cannot carry these bounds.
    let dir = Path::new(&std::env::var_os("DOPPIO_DATA").unwrap()).join("pds/mexmrs_3624/level02/closed_loop/ifms/dp1");
    let files = ["m32icl1l02_d1x_133630120_00.tab", "m32icl1l02_d1x_133630203_00.tab"].map(|f| dir.join(f));
    // observed minus computed: [vacuum, with media, down-leg media only, the MaRS prediction]
    let residuals = |ctx: &Context| {
        let (nno, mex) = (ctx.observer("NWNORCIA").unwrap(), ctx.target("mex").unwrap());
        let (mut out, mut lowest): ([Vec<f64>; 4], f64) = (Default::default(), 90.0);
        for file in &files {
            let text = std::fs::read_to_string(file).unwrap_or_else(|e| panic!("{}: {e}", file.display()));
            let l2 = MarsL2::parse(&text).unwrap();
            for rows in (0..l2.len()).collect::<Vec<_>>().chunks_exact(10).step_by(6) {
                // ten consecutive 1-s counts with data and one uplink frequency
                let (a, b) = (rows[0], rows[9]);
                let whole = rows.iter().all(|&i| l2.observed[i].is_finite() && l2.tx_freq[i] == l2.tx_freq[a]);
                if !whole || (l2.utc[b].since(l2.utc[a]) - 9.0).abs() > 1e-6 {
                    continue;
                }
                let mid = l2.utc[a].shift(4.5);
                let observed = rows.iter().map(|&i| l2.observed[i]).sum::<f64>() / 10.0;
                let uplink = Ramp::constant(l2.tx_freq[a]);
                let link = Link::TwoWay { uplink: &uplink, turnaround: 880.0 / 749.0 };
                let d = ctx.doppler(&nno, &mex, &link, mid, Some(10.0)).unwrap();
                out[0].push(observed - d.vacuum);
                out[1].push(observed - d.frequency);
                out[2].push(observed - (d.vacuum + d.downlink.total()));
                out[3].push(rows.iter().map(|&i| l2.residual[i]).sum::<f64>() / 10.0);
                lowest = lowest.min(d.downlink.el / DEG);
            }
        }
        (out, lowest)
    };
    let (out, lowest) = residuals(&ctx);
    let n = out[0].len();
    let [raw, full, down_only, mars] = out.map(|x| stats(&x));
    println!(
        "MEX two-way at New Norcia, {n} ten-second counts from {} file(s), elevation down to {lowest:.1} deg:",
        files.len()
    );
    println!("  observed - doppio (vacuum):        mean {:+.2} mHz, sd {:.2} mHz", raw.0 / MHZ, raw.1 / MHZ);
    println!("  observed - doppio (with media):    mean {:+.2} mHz, sd {:.2} mHz", full.0 / MHZ, full.1 / MHZ);
    println!("  observed - doppio (down leg only): mean {:+.2} mHz", down_only.0 / MHZ);
    println!("  observed - MaRS prediction (file): mean {:+.2} mHz, sd {:.2} mHz", mars.0 / MHZ, mars.1 / MHZ);
    // bound: the station coordinates are pypride's glo.sit row (metres from the ESTRACK kernel);
    // the pass sets to 10 deg elevation, where the troposphere term alone is tens of mHz
    assert!(full.0.abs() < 15.0 * MHZ && full.1 < 15.0 * MHZ, "{full:?}");
    assert!(full.0.abs() < raw.0.abs(), "the media terms must improve the agreement");
    // the up leg on its own: without its media (troposphere scaled by 880/749) the mean is 22 mHz off
    assert!(full.0.abs() < down_only.0.abs(), "the uplink-leg media must improve the agreement");

    // the same counts with New Norcia taken from the ESTRACK kernel
    let mut moved = config(Some("mex"));
    moved.stations.kernels = vec![repo("doppio-data/tests/data/ESTRACK_V07.BSP").to_string_lossy().into_owned()];
    moved.stations.earth_fixed_is_itrf93 = true;
    moved.stations.prefer_kernel = vec!["NWNORCIA".into()];
    let (out, _) = residuals(&context(moved, span.0, span.1).unwrap());
    let kernel = stats(&out[1]);
    println!("  observed - doppio (ESTRACK kernel): mean {:+.2} mHz, sd {:.2} mHz", kernel.0 / MHZ, kernel.1 / MHZ);
    assert!(kernel.0.abs() > full.0.abs() + 5.0 * MHZ && kernel.1 > full.1, "{kernel:?} against {full:?}");
}

/// `[stations] kernels = ["earthstns"]`: the DSN antennas of NAIF's generic station kernel (DSN
/// 810-005 module 301 Rev. P, ITRF93 at 2003.0), from the store. Against the catalogue where both
/// have an antenna, and DSS-55, which only the kernel has, as the uplink of a three-way link.
#[test]
fn dsn_stations_from_the_naif_kernel() {
    let t = "2013-12-29T04:17:00";
    let mut with_kernel = config(Some("mex"));
    with_kernel.stations.kernels = vec!["earthstns".into()];
    let Some(ctx) = context(with_kernel.clone(), t, t) else { return };
    // the antennas the catalogue lacks come from the kernel, the others stay as they are
    let (catalogue, filled) = (doppio::station_catalogue(&config(None)).unwrap(), ctx.stations());
    // Some of these names can already be in the SCHED fallback. Check the
    // actual source of the solution, independently of catalogue order.
    let mut added: Vec<&str> =
        filled.stations().iter().filter(|s| s.provenance.starts_with("SPK kernel")).map(|s| s.name.as_str()).collect();
    added.sort_unstable();
    assert_eq!(added, ["DSS23", "DSS24", "DSS25", "DSS33", "DSS53", "DSS54", "DSS55"]);
    // every antenna in both, as the kernel has it (the catalogue's DSS65 is the pad the antenna
    // stood on until 2005, 61 m from where the kernel and the catalogue's DSS65A have it since)
    let both = ["DSS13", "DSS14", "DSS15", "DSS26", "DSS34", "DSS35", "DSS36", "DSS43", "DSS45", "DSS56", "DSS63"];
    assert_eq!(filled.get("DSS-43").unwrap().name, "TIDBIN64");
    assert_eq!(filled.get("DSS-63").unwrap().name, "DSS63");
    assert_eq!(filled.get("DSS-56").unwrap().name, "DSS56");
    assert!(!filled.contains("DSS-65"));
    with_kernel.stations.prefer_kernel = both.iter().chain(&["DSS65"]).map(|s| s.to_string()).collect();
    let kernel = doppio::station_catalogue(&with_kernel).unwrap();
    println!("DSN station kernel minus the catalogue, ITRF2020 [m]:");
    for (date, bound) in [("2003-01-01", 0.10), ("2013-12-29", 0.15), ("2026-01-01", 0.21)] {
        let tt = utc(date).to_tt();
        let apart = |a: &str, b: &str| {
            let (a, b) = (kernel.get(a).unwrap().itrs_position(tt), catalogue.get(b).unwrap().itrs_position(tt));
            Some((a.unwrap() - b.ok()?).norm())
        };
        let rows: Vec<(&str, f64)> = both.iter().filter_map(|&name| Some((name, apart(name, name)?))).collect();
        let text: Vec<String> = rows.iter().map(|(name, d)| format!("{name} {d:.3}")).collect();
        let moved = (apart("DSS65", "DSS65A").unwrap(), apart("DSS65", "DSS65").unwrap());
        println!("  {date}: {}; DSS-65 from DSS65A {:.3}, from DSS65 {:.1}", text.join(", "), moved.0, moved.1);
        // the catalogue has no DSS-15 after 2010-04-04
        assert_eq!(rows.len(), if date == "2003-01-01" { 11 } else { 10 });
        assert!(rows.iter().all(|&(_, d)| d < bound) && moved.0 < bound && (moved.1 - 61.1).abs() < 0.1, "{date}");
    }

    // DSS-55 -> Mars Express -> Hartebeesthoek, during an uplink pass of DSS-63, 864 m away: the
    // Earth's rotation carries the two 0.044 m/s apart, 1.24 Hz at 8.42 GHz if along the line of sight
    let (rx, mex, uplink) = (ctx.observer("HARTRAO").unwrap(), ctx.target("mex").unwrap(), Ramp::constant(7.1664e9));
    let from = |name: &str| {
        let tx = ctx.observer(name).unwrap();
        let link = Link::ThreeWay { tx: &tx, uplink: &uplink, turnaround: 880.0 / 749.0 };
        ctx.doppler(&rx, &mex, &link, utc(t), None).unwrap()
    };
    let (d55, d63) = (from("DSS55"), from("DSS63"));
    let up = d55.uplink.unwrap();
    println!(
        "DSS-55 -> MEX -> Hartebeesthoek at {t}: {:.4} Hz, {:+.4} Hz from the DSS-63 uplink; DSS-55 sees MEX at {:.1} deg",
        d55.frequency,
        d55.frequency - d63.frequency,
        up.el / DEG
    );
    assert!(up.el > 20.0 * DEG && (0.5..1.24).contains(&(d55.vacuum - d63.vacuum).abs()));
    // on record: which kernel (the manifest's hash of the download) and which terms it ran without
    let provenance = ctx.provenance();
    let file = provenance.files.iter().find(|f| f.role == "station kernel").unwrap();
    assert!(file.url.as_deref().is_some_and(|u| u.starts_with("https://naif.jpl.nasa.gov/")), "{file:?}");
    let coordinates = &provenance.station_coordinates["DSS55"];
    assert!(coordinates.contains(&file.sha256) && coordinates.contains("NAIF id 399055, ITRF93"), "{coordinates}");
    assert!(provenance.stations_without_axis_offset.contains(&"DSS55".to_string()));
}

/// Three-way Doppler, the PRIDE observable: 1-s frequency detections of Mars Express at Urumqi and
/// Hartebeesthoek (15 m) during GR035, uplink from New Norcia and DSS-63 per the uplink history
/// (`ramp.mex`, with DSS-63 ramps), through the pipeline with everything doppio has.
#[test]
fn three_way_doppler_against_pride_detections() {
    let Some(ctx) = context(config(Some("mex")), GR035.0, GR035.1) else { return };
    let io = |file: &str| std::fs::read_to_string(repo("doppio-io/tests/data").join(file)).unwrap();
    let uplinks = doppio_io::UplinkTable::parse(&io("ramp.mex")).unwrap();
    let mex = ctx.target("mex").unwrap();
    // median and 1.4826 x median absolute deviation: the detections have outliers
    let robust = |x: &[f64]| {
        let median = |v: &mut Vec<f64>| {
            v.sort_by(|a, b| a.total_cmp(b));
            v[v.len() / 2]
        };
        let m = median(&mut x.to_vec());
        (m, 1.4826 * median(&mut x.iter().map(|v| (v - m).abs()).collect()))
    };
    for (file, station, bound) in [
        ("Fdets.mex2013.12.28.Ur.complete.r2i.txt", "URUMQI", Some(30.0 * MHZ)),
        ("Fdets.mex2013.12.28.Ht.complete.r2i.txt", "HART15M", Some(30.0 * MHZ)),
        // the Phobos fly-by itself: the a-priori orbit is what the experiment was after
        ("Fdets.mex2013.12.28.Ht.flyby.r2i.txt", "HART15M", None),
    ] {
        let detections = doppio_io::Fdets::parse(&io(file)).unwrap();
        let rx = ctx.observer(station).unwrap();
        let (mut full, mut vacuum, mut transmitters, mut lowest) = (Vec::new(), Vec::new(), Vec::new(), 90.0f64);
        for i in (0..detections.len()).step_by(3) {
            let t = detections.time[i];
            // who was transmitting one round-trip light time earlier
            let down = ctx.pointing(&rx, &mex, t, false).unwrap().light_time.unwrap();
            let row = uplinks.row_at(t.shift(-2.0 * down), false).unwrap();
            let (tx, ramp) = (ctx.observer(&row.station).unwrap(), uplinks.ramp(&row.station).unwrap());
            let link = Link::ThreeWay { tx: &tx, uplink: &ramp, turnaround: 880.0 / 749.0 };
            // PRIDE 1-s detections are instantaneous frequencies, not count means
            // (docs/verification/gr035_doppler.md)
            let d = ctx.doppler(&rx, &mex, &link, t, None).unwrap();
            full.push(detections.sky_frequency(i) - d.frequency);
            vacuum.push(detections.sky_frequency(i) - d.vacuum);
            lowest = lowest.min(d.downlink.el / DEG);
            if !transmitters.contains(&row.station) {
                transmitters.push(row.station.clone());
            }
        }
        let ((median, spread), (raw, _)) = (robust(&full), robust(&vacuum));
        println!(
            "{station} <- MEX <- {transmitters:?}, {} one-second detections of {file}, elevation from {lowest:.1} deg: \
             observed - doppio median {:+.2} mHz, robust sd {:.2} mHz (without media: median {:+.2} mHz)",
            full.len(),
            median / MHZ,
            spread / MHZ,
            raw / MHZ
        );
        if let Some(bound) = bound {
            // bound: 1-s detections at 8-10 deg elevation; maser offsets of the stations are unknown
            // (zero in the VEX file) and New Norcia's coordinates are good to metres only
            assert!(median.abs() < bound && spread < bound && median.abs() < raw.abs(), "{median} {spread}");
        }
    }
}

/// The legacy registry is wired to the physics: enabling a defect changes the observable it
/// claims to affect, at one epoch of GR035 (geocentre - Hartebeesthoek delays for Mars Express and
/// for 3C 273, three-way Doppler New Norcia -> Mars Express -> Hartebeesthoek).
#[test]
fn every_defect_changes_what_it_claims() {
    use doppio::legacy::{Affects, DEFECTS};
    let span = ("2013-12-29T01:30:00", "2013-12-29T02:30:00");
    let observe = |ctx: &Context| {
        let (gc, hart, nno) = (ctx.geocentre(), ctx.observer("HARTRAO").unwrap(), ctx.observer("NWNORCIA").unwrap());
        let (mex, quasar) = (ctx.target("mex").unwrap(), ctx.target("3C273B").unwrap());
        let t = utc("2013-12-29T02:00:00");
        let uplink = Ramp::constant(7_166_445_042.992_178);
        let link = Link::ThreeWay { tx: &nno, uplink: &uplink, turnaround: 880.0 / 749.0 };
        [
            ctx.delay(&gc, &hart, &mex, t, Some(8.42e9)).unwrap().total,
            ctx.delay(&gc, &hart, &quasar, t, Some(8.42e9)).unwrap().total,
            ctx.doppler(&hart, &mex, &link, t, Some(10.0)).unwrap().frequency,
        ]
    };
    let Some(base) = context(config(Some("mex")), span.0, span.1).map(|ctx| observe(&ctx)) else { return };
    // not exercised by this job: the product-layer switches (see tests/offline.rs), tabulated
    // orbits, and 05 C04, which ends in 2012
    let elsewhere =
        ["dec-sign", "mode-frequency", "ramp-first-match", "del-negate-phase", "lagrange-tables", "eop-c04-05"];
    println!(
        "{:28} {:>14} {:>14} {:>16}",
        "defect at 2013-12-29T02:00", "MEX delay ps", "3C273 delay ps", "3-way Doppler mHz"
    );
    for d in DEFECTS.iter().filter(|d| !elsewhere.contains(&d.id)) {
        let mut c = config(Some("mex"));
        c.enable_legacy(d.id).unwrap();
        let ctx = context(c, span.0, span.1).unwrap_or_else(|| panic!("{}: the store lacks its data", d.id));
        let now = observe(&ctx);
        let [near, far, doppler] = [0, 1, 2].map(|k| now[k] - base[k]);
        println!("{:28} {:+14.3} {:+14.3} {:+16.4}", d.id, near / PS, far / PS, doppler / MHZ);
        let (delay, rate) = (near != 0.0 || far != 0.0, doppler != 0.0);
        match d.affects {
            Affects::Delay => assert!(delay, "{} changes no delay", d.id),
            Affects::Doppler => assert!(rate, "{} changes no Doppler", d.id),
            // (a predicted frequency is resolved to 2 uHz, so a sub-mm station shift does not show)
            Affects::Both => assert!(delay || rate, "{} changes nothing", d.id),
        }
    }
    // everything pypride did, at once
    let mut c = Config::legacy();
    c.data.offline = true;
    c.spacecraft = config(Some("mex")).spacecraft;
    let all = observe(&context(c, span.0, span.1).expect("the legacy configuration needs its data in the store"));
    println!(
        "{:28} {:+14.3} {:+14.3} {:+16.4}",
        "Config::legacy()",
        (all[0] - base[0]) / PS,
        (all[1] - base[1]) / PS,
        (all[2] - base[2]) / MHZ
    );
    // pypride's pierce-point formula has no solution at low latitudes: NaN there, as in pypride,
    // instead of an error that would stop the whole product
    let mut c = config(Some("mex"));
    c.enable_legacy("iono-pierce-point").unwrap();
    let ctx = context(c, "2013-12-29T04:30:00", "2013-12-29T07:30:00").unwrap();
    let (fortaleza, quasar) = (ctx.observer("FORTLEZA").unwrap(), ctx.target("3C273B").unwrap());
    let mut undefined = 0;
    for minutes in (0..180).step_by(10) {
        let t = utc("2013-12-29T04:30:00").shift(minutes as f64 * 60.0);
        let d = ctx.delay(&ctx.geocentre(), &fortaleza, &quasar, t, Some(8.42e9)).unwrap();
        if let Some(iono) = d.station2.ionosphere {
            assert!(d.geometric.is_finite() && d.station2.troposphere.unwrap().total.is_finite());
            assert_eq!(d.total.is_nan(), iono.is_nan());
            undefined += usize::from(iono.is_nan());
        }
    }
    assert!(undefined > 0, "Fortaleza (latitude -3.9 deg) must hit the undefined legacy pierce point");
    // 05 C04 has no data for 2013: an error that says so, not an extrapolation
    let mut c = config(Some("mex"));
    c.enable_legacy("eop-c04-05").unwrap();
    assert!(matches!(Context::new(c, utc(span.0), utc(span.1)), Err(Error::Missing(m)) if m.contains("EOP")));
}

/// The other orbit sources of `[[spacecraft]]`: explicit SPK files give exactly what the mission
/// lookup gives; a Horizons table and an OEM file of the same orbit give the same delays to
/// within their interpolation; the legacy table interpolation reaches the worldline.
#[test]
fn spacecraft_from_kernels_and_tables() {
    let gr035 = ("2013-12-29T01:00:00", "2013-12-29T02:00:00");
    let horizons = repo("doppio-ephem/tests/data/horizons_mex_20131229_1min.txt").to_string_lossy().into_owned();
    let mut c = config(Some("mex"));
    c.spacecraft.push(SpacecraftConfig {
        name: "mex-spk".into(),
        id: Some(-41),
        kernels: vec!["esa/MARS-EXPRESS/spk/ORMM_T19_131201000000_01033.BSP".into()],
        ..Default::default()
    });
    c.spacecraft.push(SpacecraftConfig { name: "mex-horizons".into(), horizons: Some(horizons), ..Default::default() });
    let Some(ctx) = context(c.clone(), gr035.0, gr035.1) else { return };
    let (gc, hart, t) = (ctx.geocentre(), ctx.observer("HARTRAO").unwrap(), utc("2013-12-29T01:40:00"));
    let delay =
        |ctx: &Context, name: &str| ctx.delay(&gc, &hart, &ctx.target(name).unwrap(), t, None).unwrap().geometric;
    // BCRS position of a named target half-way between two table nodes
    let position = |ctx: &Context, name: &str, at: &str| match ctx.target(name).unwrap() {
        Target::Body { worldline, .. } => worldline.state(ctx.ephemeris().tdb(utc(at).to_tt())).unwrap().pos,
        Target::Source { .. } => unreachable!(),
    };
    let mission = delay(&ctx, "mex");
    assert_eq!(delay(&ctx, "mex-spk"), mission);
    let mex_delay = delay(&ctx, "mex-horizons") - mission;
    let at = "2013-12-29T01:30:30";
    let mex_orbit = (position(&ctx, "mex-horizons", at) - position(&ctx, "mex", at)).norm();
    // LEGACY lagrange-tables changes the interpolated state of the tabulated orbit
    c.enable_legacy("lagrange-tables").unwrap();
    let legacy = context(c, gr035.0, gr035.1).unwrap();
    let moved = (position(&legacy, "mex-horizons", at) - position(&ctx, "mex-horizons", at)).norm();

    let em081c = ("2011-03-28T09:15:00", "2011-03-28T09:55:00");
    let mut c = config(Some("vex"));
    let oem = repo("doppio-ephem/tests/data/vex_em081c_tdb.oem").to_string_lossy().into_owned();
    c.spacecraft.push(SpacecraftConfig { name: "vex-oem".into(), oem: Some(oem), ..Default::default() });
    let Some(ctx) = context(c, em081c.0, em081c.1) else { return };
    let (gc, onsala, t) = (ctx.geocentre(), ctx.observer("ONSALA60").unwrap(), utc("2011-03-28T09:40:00"));
    let delay = |name: &str| ctx.delay(&gc, &onsala, &ctx.target(name).unwrap(), t, None).unwrap().geometric;
    let vex_delay = delay("vex-oem") - delay("vex");
    let vex_orbit =
        (position(&ctx, "vex-oem", "2011-03-28T09:32:30") - position(&ctx, "vex", "2011-03-28T09:32:30")).norm();
    println!(
        "tabulated orbit - ESOC SPK: MEX Horizons 1-min table {mex_orbit:.2e} m, delay {mex_delay:+.1e} s; VEX OEM \
         5-min table {vex_orbit:.2e} m, delay {vex_delay:+.1e} s; legacy 9-point Lagrange moves the MEX table by \
         {moved:.2e} m"
    );
    assert!(mex_orbit < 0.01 && vex_orbit < 0.01, "tabulated orbits must follow the SPK they were made from");
    assert!(mex_delay.abs() < 1e-15 && vex_delay.abs() < 1e-15 && moved > 0.0 && moved < 1.0);
}
