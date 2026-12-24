use doppio::doppio_core::Epoch;
use doppio::doppio_fringe::transfer::Link;
use doppio::doppio_image::synth::*;
use doppio::doppio_image::{ImageOptions, MAS};
use doppio::fringe::InputFile;
use doppio::image::{self, FitOptions, Polarization};
use doppio::phaseref::{self, *};
use rayon::prelude::*;
use std::f64::consts::{PI, TAU};
fn main() {
    let a: Vec<f64> = std::env::args().skip(1).map(|x| x.parse().unwrap()).collect();
    // cycles, target dwell, noise, wander ps/h, runs, solint(0 none), vary clocks
    let (cycles, dwell, noise, wander, runs, solint) = (a[0] as usize, a[1], a[2], a[3], a[4] as u64, a[5]);
    let arr = Array::at(&[(19.8, -155.5), (35.8, -106.2), (17.8, -64.6), (48.1, -119.7), (30.6, -103.9)]);
    let mut plan = Nodding { cycles, ..Default::default() };
    plan.sources[0].flux = 2.0; plan.sources[1].offset = [0.8 * MAS, -0.5 * MAS]; plan.sources[2].offset = [-0.3 * MAS, 0.4 * MAS]; plan.sources[1].dwell = dwell;
    let res: Vec<_> = (0..runs).into_par_iter().map(|seed| {
        let mut run = arr.nod(&plan);
        let dur = run.time.last().unwrap() + 200.0;
        let e = StationErrors { clock: vec![0.0, 31e-9, -18e-9, 7e-9, -42e-9], clock_rate: vec![0.0, 9e-13, -4e-13, 2.5e-13, -7e-13], wander: (wander > 0.0).then(|| Walk::new(5, dur, 15.0, wander * 1e-12 / 60.0, 100 + seed)), ..Default::default() };
        run.corrupt(&e); run.add_noise(noise, seed);
        let (t, v) = phaseref::synthetic_idi(&run, &["MK", "LA", "SC", "BR", "FD"], Epoch::from_ymd(2026, 3, 1, 3600.0));
        let data = Data::from_idi(&t, &[v], Polarization::Product(-1), &[0, 1], InputFile { path: "s".into(), sha256: String::new() }).unwrap();
        let of = |whole: bool| {
            let o = Options { check: Some("CHECK".into()), solint: (solint > 0.0).then_some(solint), connect: ConnectOptions { whole, ..Default::default() }, ..Options::new("CAL", "TARGET") };
            let r = match phaseref::calibrate(&data, &o) { Ok(r) => r, Err(_) => return None };
            let nb = r.groups.len(); let mut c = [0usize; 5]; let mut mid = vec![]; let mut zmid = vec![];
            let cal = |st: usize, f: f64, t: f64| { let el = arr.elevation(st, plan.sources[0].ra, plan.sources[0].dec, plan.sidereal_time + SIDEREAL_RATE * (t - 3600.0)); e.phase(st, f, t - 3600.0, el) };
            for (k, s) in r.series.iter().enumerate().filter(|(k, _)| k / nb != r.reference) {
                for (g, p) in s.points.windows(2).enumerate() { c[0] += 1; let run_did = s.whole.as_ref().is_some_and(|w| w.gaps[g].is_some());
                    if s.gaps[g].link != Link::Connected { continue; } c[1] += 1; c[2] += run_did as usize;
                    let tr = |t: f64| cal(k / nb, s.freq, t) - cal(r.reference, s.freq, t);
                    let d = (p[1].phase - p[0].phase) - (tr(p[1].time) - tr(p[0].time)); let bad = d.abs() > PI; c[3] += bad as usize; c[4] += (bad && run_did) as usize;
                    if !bad { let tm = 0.5 * (p[0].time + p[1].time); if p[1].time - p[0].time > 1000.0 || dwell < 1000.0 { let (ph, sg) = s.at(tm, s.freq).unwrap(); let e = (ph - tr(tm) + PI).rem_euclid(TAU) - PI; mid.push(e); zmid.push(e / sg); } } } }
            let src = r.source(Role::Target).unwrap();
            let f = image::fit_position(&src.vis, &ImageOptions::default(), &FitOptions { bootstrap: 30, ..Default::default() }).ok()?;
            let off = [(f.offset[0] - 0.8 * MAS) / MAS, (f.offset[1] + 0.5 * MAS) / MAS];
            Some((c, mid, zmid, off, f.fisher.sigma.map(|x| x / MAS), src.vis.len(), r.warnings.len(), r.whole_run().and_then(|w| w.rest())))
        };
        (of(false), of(true))
    }).collect();
    for (name, pick) in [("two", 0), ("run", 1)] {
        let v: Vec<_> = res.iter().filter_map(|r| if pick == 0 { r.0.as_ref() } else { r.1.as_ref() }).collect();
        let c = v.iter().fold([0; 5], |mut a, b| { for i in 0..5 { a[i] += b.0[i]; } a });
        let rms = |x: Vec<f64>| (x.iter().map(|a| a * a).sum::<f64>() / x.len().max(1) as f64).sqrt();
        println!("{name}: ok {}/{} gaps {} connected {} (run {}) wrong {} (run {}) | mid-gap err rms {:.0} deg = {:.1} stated sigma | target off rms {:.3} {:.3} mas = {:.1} {:.1} fisher; vis {} ; runs with warnings {}", v.len(), runs, c[0], c[1], c[2], c[3], c[4],
            rms(v.iter().flat_map(|r| r.1.clone()).collect()).to_degrees(), rms(v.iter().flat_map(|r| r.2.clone()).collect()), rms(v.iter().map(|r| r.3[0]).collect()), rms(v.iter().map(|r| r.3[1]).collect()), rms(v.iter().map(|r| r.3[0] / r.4[0]).collect()), rms(v.iter().map(|r| r.3[1] / r.4[1]).collect()), v.iter().map(|r| r.5).sum::<usize>(), v.iter().filter(|r| r.6 > 0).count());
        if pick == 1 { if let Some(s) = v.iter().find_map(|r| r.7.clone()) { println!("   rest: {s}"); } }
    }
}
