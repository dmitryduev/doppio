//! Independent per-feed simulator (own feed angles, own Jones algebra).
#![allow(dead_code, clippy::all)]
use doppio::doppio_core::Epoch;
use doppio::doppio_fringe::antenna::Outcome;
use doppio::doppio_image::synth::{Array, Nodding, Pointing, StationErrors};
use doppio::doppio_image::{Complex, ImageOptions, MAS};
use doppio::doppio_io::idi::{Idi, Visibilities};
use doppio::feed::{Kind, Mount};
use doppio::fringe::InputFile;
use doppio::image::{self, FitOptions};
use doppio::phaseref::{self, *};
use rayon::prelude::*;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};
type C = Complex<f64>;
fn wrap(x: f64) -> f64 { (x + PI).rem_euclid(TAU) - PI }
fn cis(x: f64) -> C { C::from_polar(1.0, x) }
struct R(u64);
impl R {
    fn u(&mut self) -> f64 { self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15); let mut z = self.0; z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9); z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB); z ^= z >> 31; ((z >> 11) as f64 + 0.5) / (1u64 << 53) as f64 }
    fn n(&mut self) -> C { let (r, a) = ((-2.0 * self.u().ln()).sqrt(), TAU * self.u()); C::new(r * a.cos(), r * a.sin()) }
}
#[derive(Clone)]
struct Sim {
    place: Vec<(f64, f64)>, mounts: Vec<Mount>, kinds: Vec<Kind>,
    sources: Vec<Pointing>, pol: Vec<[f64; 2]>, schedule: Vec<usize>,
    integration: f64, freq: Vec<f64>, width: f64, chans: usize, lst0_deg: f64,
    sigma: f64, noise: Vec<[f64; 2]>, gain: Vec<[f64; 2]>, leak: Vec<[C; 2]>, turned: Vec<f64>,
    /// [st][feed][band] phase, delay ; drift of the phase of the feed rad/s
    elec: Vec<Vec<Vec<[f64; 2]>>>, drift: Vec<[f64; 2]>, seed: u64, true_weights: bool, flip: bool,
    kill: Option<(usize, usize, usize)>, // station, feed, scan ordinal of BRIGHT (usize::MAX: always)
    linear_labels: bool,
    /// station, feed, time, per-band [phase, delay]; and station, feed, source, per-band
    steps: Vec<(usize, usize, f64, Vec<[f64; 2]>)>, on: Vec<(usize, usize, usize, Vec<[f64; 2]>)>,
    /// circular polarization per source; the channel a source is a line in (band, channel)
    circ: Vec<f64>, line: Vec<Option<(usize, usize)>>, bdrift: Vec<(usize, usize, Vec<f64>)>,
}
impl Sim {
    fn new(n: usize) -> Sim {
        let all = [(36.0, -106.0), (31.0, -104.0), (40.0, -90.0), (34.0, -118.0), (43.0, -72.0), (48.0, -119.0), (18.0, -66.0), (30.0, -97.0), (42.0, -100.0)];
        let mounts = [Mount::XyEast, Mount::Equatorial, Mount::AltAz, Mount::AltAz, Mount::AltAz, Mount::AltAz, Mount::AltAz, Mount::AltAz, Mount::AltAz];
        let mut sources = vec![Pointing::new("CAL", 150.0, 30.0, 1.0, 60.0), Pointing::new("TARGET", 150.0, 31.5, 0.3, 210.0), Pointing::new("CHECK", 151.0, 29.0, 1.0, 210.0), Pointing::new("BRIGHT", 120.0, 45.0, 7.4, 180.0)];
        sources[1].offset = [0.8 * MAS, -0.5 * MAS];
        let schedule = [&[3][..], &[0, 1, 0, 2].repeat(5), &[0, 3]].concat();
        let e = |k: usize| [3.0 * (2.4 * k as f64).sin(), 4e-9 * (1.3 * k as f64).cos()];
        Sim { place: all[..n].to_vec(), mounts: mounts[..n].to_vec(), kinds: vec![Kind::Linear; n], sources, pol: vec![[0.0; 2]; 4], schedule,
            integration: 20.0, freq: vec![8.400e9, 8.432e9, 8.464e9, 8.496e9], width: 4e6, chans: 8, lst0_deg: 150.0 + 106.0 - 20.0,
            sigma: (3.0f64 * 8.0).sqrt() / 9.0, noise: vec![[1.0; 2]; n], gain: vec![[1.0; 2]; n], leak: vec![[C::new(0.0, 0.0); 2]; n], turned: vec![0.0; n],
            elec: (0..n).map(|s| (0..2).map(|h| (0..4).map(|b| e(s * 8 + h * 4 + b)).collect()).collect()).collect(), drift: vec![[0.0; 2]; n], seed: 1, true_weights: true, flip: false, kill: None, linear_labels: false, steps: vec![], on: vec![], circ: vec![0.0; 8], line: vec![None; 8], bdrift: vec![] }
    }
    fn long(n: usize, blocks: usize) -> Sim {
        let mut s = Sim::new(n);
        s.sources[0] = Pointing::new("CAL", 150.0, 62.0, 1.0, 60.0);
        s.sources[1] = Pointing::new("TARGET", 150.0, 63.5, 0.3, 210.0); s.sources[1].offset = [0.8 * MAS, -0.5 * MAS];
        s.sources[2] = Pointing::new("CHECK", 152.0, 61.0, 1.0, 210.0);
        s.sources[3] = Pointing::new("BRIGHT", 120.0, 70.0, 7.4, 180.0);
        let block = [&[3][..], &[0, 1, 0, 2].repeat(5)].concat();
        s.schedule = [block.repeat(blocks), vec![3]].concat();
        s.lst0_deg = 150.0 + 106.0 - 60.0; s.sigma /= 10.0; s
    }
    /// own feed angle: hour angle from own sidereal time, textbook formulas on geodetic latitude.
    fn chi(&self, st: usize, lst_gw: f64, ra: f64, dec: f64, lat: f64, lon: f64) -> f64 {
        let h = lst_gw + lon - ra; let (sl, cl) = lat.sin_cos(); let (sd, cd) = dec.sin_cos();
        // position angle (N through E) of a horizon vector (e,n,u) at the source, by numerical projection
        // local vectors in the hour-angle frame: x to meridian, y west... build in equatorial (h toward west)
        let src = [cd * h.cos(), -cd * h.sin(), sd]; // station meridian = x axis, y = east
        let east_sky = [h.sin(), h.cos(), 0.0]; // d src / d ra  (ra up -> h down)
        let north_sky = [-sd * h.cos(), sd * h.sin(), cd];
        let up = [cl, 0.0, sl]; let north = [-sl, 0.0, cl]; let east = [0.0, 1.0, 0.0];
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let pa = |v: [f64; 3]| dot(v, east_sky).atan2(dot(v, north_sky)); let el = dot(up, src).asin();
        self.turned[st] + match self.mounts[st] { Mount::AltAz => pa(up), Mount::Equatorial => 0.0, Mount::XyEast => pa(east), Mount::XyNorth => pa(north), Mount::NasmythRight => pa(up) + el, Mount::NasmythLeft => pa(up) - el }
    }
    fn make(&self) -> (Idi, Vec<Visibilities>, Array) {
        let array = Array::at(&self.place);
        let mut run = array.nod(&Nodding { sources: self.sources.clone(), schedule: self.schedule.clone(), slew: 15.0, integration: self.integration, freq: self.freq.clone(), channel_width: self.width, channels: self.chans, sidereal_time: self.lst0_deg.to_radians(), ..Default::default() });
        let n = self.place.len(); let ck = clocks(n);
        run.corrupt(&StationErrors { clock: ck.iter().map(|c| c.0).collect(), clock_rate: ck.iter().map(|c| c.1).collect(), ..Default::default() });
        let start = Epoch::from_ymd(2026, 3, 1, 3600.0);
        let names: Vec<String> = (0..n).map(|k| ["AA", "BB", "CC", "DD", "EE", "FF", "GG", "HH", "II"][k].to_string()).collect();
        let names: Vec<&str> = names.iter().map(|s| s.as_str()).collect();
        let (mut idi, base) = synthetic_idi(&run, &names, start);
        for (k, a) in idi.antennas.iter_mut().enumerate() { a.mount = self.mounts[k].code(); }
        // own GMST (IAU 1982 low precision) and geodetic latitudes from the file's coordinates
        let d = start.mjd() - 51544.5; let gmst0 = (280.46061837 + 360.98564736629 * d).to_radians();
        let geo: Vec<(f64, f64)> = idi.antennas.iter().map(|a| { let p = a.xyz[0].hypot(a.xyz[1]); let e2 = 0.00669438; let mut lat = a.xyz[2].atan2(p * (1.0 - e2)); for _ in 0..5 { let nn = 6378137.0 / (1.0 - e2 * lat.sin().powi(2)).sqrt(); lat = (a.xyz[2] + e2 * nn * lat.sin()).atan2(p); } (lat, a.xyz[1].atan2(a.xyz[0])) }).collect();
        let mut out: Vec<Visibilities> = (0..4).map(|k| { let mut v = base.clone(); v.stokes = if self.linear_labels { -5 - k } else { -1 - k }; v }).collect();
        let (nb, nc) = (self.freq.len(), self.chans); let mut rng = R(self.seed.wrapping_mul(1_000_003).wrapping_add(77));
        let mut bright: Vec<u32> = Vec::new();
        for row in 0..run.rows() {
            let (a, b) = (run.baseline[row].0 as usize - 1, run.baseline[row].1 as usize - 1);
            let (a, b) = if self.flip { (b, a) } else { (a, b) };
            let src = run.source[row]; let s = &self.sources[src]; let t = run.time[row];
            if src == 3 && !bright.contains(&run.scan[row]) { bright.push(run.scan[row]); }
            let ord = if src == 3 { bright.iter().position(|x| *x == run.scan[row]).unwrap() } else { usize::MAX - 1 };
            let lst = gmst0 + t * 7.292115855e-5;
            let (q, u, vv) = (self.pol[src][0], self.pol[src][1], self.circ[src]);
            // field coherency <E_k* E_l>, k,l = north, east
            let co = [[C::new(1.0 + q, 0.0), C::new(u, -vv)], [C::new(u, vv), C::new(1.0 - q, 0.0)]];
            // feed row vectors on (north, east)
            let feeds = |st: usize| -> [[C; 2]; 2] {
                let c = self.chi(st, lst, s.ra, s.dec, geo[st].0, geo[st].1); let (sn, cs) = c.sin_cos();
                let ideal = match self.kinds[st] {
                    Kind::Linear => [[C::new(cs, 0.0), C::new(sn, 0.0)], [C::new(-sn, 0.0), C::new(cs, 0.0)]],
                    // R phase -chi, L +chi (convention on main): R = e^{-ic}(n + i e)/sqrt2
                    Kind::Circular => { let r = cis(-c) * FRAC_1_SQRT_2; let l = cis(c) * FRAC_1_SQRT_2; [[r, r * C::new(0.0, 1.0)], [l, l * C::new(0.0, -1.0)]] }
                };
                let lk = self.leak[st];
                std::array::from_fn(|f| std::array::from_fn(|k| (ideal[f][k] + lk[f] * ideal[1 - f][k]) * self.gain[st][f]))
            };
            let (fa, fb) = (feeds(a), feeds(b));
            for (code, (p, qf)) in [(0, 0), (1, 1), (0, 1), (1, 0)].into_iter().enumerate() {
                let mut resp = C::new(0.0, 0.0);
                for k in 0..2 { for l in 0..2 { resp += fa[p][k].conj() * co[k][l] * fb[qf][l]; } }
                let sig = self.sigma * self.noise[a][p] * self.noise[b][qf];
                let dead = self.kill.is_some_and(|(st, fd, o)| ((st == a && fd == p) || (st == b && fd == qf)) && (o == usize::MAX || o == ord));
                let v = &mut out[code];
                for band in 0..nb {
                    v.weight[row * nb + band] = if dead { 0.0 } else if self.sigma == 0.0 { 1.0 } else if self.true_weights { (1.0 / (sig * sig)) as f32 } else { (1.0 / (self.sigma * self.sigma)) as f32 };
                    let mid = self.freq[band] + self.width * (nc - 1) as f64 / 2.0;
                    let (ea, eb) = (self.elec[a][p][band], self.elec[b][qf][band]);
                    for c in 0..nc {
                        let nu = self.freq[band] + self.width * c as f64;
                        let ph = |e: [f64; 2], x: [f64; 2], dr: f64| e[0] + x[0] + dr * t - TAU * (nu - mid) * (e[1] + x[1]);
                        let mut sky = run.vis[(row * nb + band) * nc + c]; if self.flip { sky = sky.conj(); } if let Some((lb, lc)) = self.line[src] { sky *= if (lb, lc) == (band, c) { nc as f64 } else { 0.0 }; }
                        let x = sky * resp * cis(ph(eb, self.extra(b, qf, band, src, t), self.drift[b][qf]) - ph(ea, self.extra(a, p, band, src, t), self.drift[a][p])) + rng.n() * sig;
                        v.data[(row * nb + band) * nc + c] = [x.re as f32, x.im as f32];
                    }
                }
                if self.flip { v.baseline[row] = (b as i32 + 1, a as i32 + 1); v.baseline[row] = (a as i32 + 1, b as i32 + 1); v.uvw[row] = base.uvw[row].map(|x| -x); }
            }
        }
        idi.stokes = out.iter().map(|v| v.stokes).collect();
        (idi, out, array)
    }
    fn data(&self) -> Data {
        let (t, p, _) = self.make(); let bands: Vec<usize> = (0..self.freq.len()).collect();
        Data::from_idi_apart(&t, &p[..2], &bands, InputFile { path: "x".into(), sha256: String::new() }).unwrap().with_cross(&p[2..]).unwrap()
    }
    fn extra(&self, st: usize, f: usize, b: usize, src: usize, t: f64) -> [f64; 2] { let mut x = [0.0; 2];
        for s in self.steps.iter().filter(|s| s.0 == st && s.1 == f && t >= s.2) { x[0] += s.3[b][0]; x[1] += s.3[b][1]; }
        for s in self.on.iter().filter(|s| s.0 == st && s.1 == f && s.2 == src) { x[0] += s.3[b][0]; x[1] += s.3[b][1]; }
        for s in self.bdrift.iter().filter(|s| s.0 == st && s.1 == f) { x[0] += s.2[b] * t; } x }
    /// the X-Y phase and delay that are true for a source at a time
    fn truth(&self, st: usize, b: usize, src: usize, t: f64) -> [f64; 2] { let (a, y, x) = (self.xy(st, b, t), self.extra(st, 1, b, src, t), self.extra(st, 0, b, src, t)); [a[0] + y[0] - x[0], a[1] + y[1] - x[1]] }
    fn mid(&self, b: usize) -> f64 { self.freq[b] + self.width * (self.chans - 1) as f64 / 2.0 }
    fn xy(&self, st: usize, b: usize, t: f64) -> [f64; 2] { let e = &self.elec[st]; [e[1][b][0] - e[0][b][0] + (self.drift[st][1] - self.drift[st][0]) * t, e[1][b][1] - e[0][b][1]] }
    /// common phase and delay of station s against the reference over the aligned windows
    fn common(&self, s: usize, rf: usize) -> (f64, f64) {
        let nb = self.freq.len(); let cen = (self.freq[0] + self.freq[nb - 1] + self.width * (self.chans - 1) as f64) / 2.0;
        let hand = |st: usize, h: usize| if self.kinds[st] == Kind::Linear { 0 } else { h };
        let of = |h: usize, b: usize, k: usize| self.elec[s][hand(s, h)][b][k] - self.elec[rf][hand(rf, h)][b][k];
        let w: Vec<(usize, usize)> = (0..2).flat_map(|h| (0..nb).map(move |b| (h, b))).collect();
        let d = w.iter().map(|w| of(w.0, w.1, 1)).sum::<f64>() / w.len() as f64;
        let l: Vec<f64> = w.iter().map(|w| of(w.0, w.1, 0) + TAU * (self.mid(w.1) - cen) * d).collect();
        let tw = l.iter().map(|x| cis(*x)).sum::<C>().arg(); (tw + l.iter().map(|x| wrap(x - tw)).sum::<f64>() / l.len() as f64, d)
    }
}
fn clocks(n: usize) -> Vec<(f64, f64)> { [(0.0, 0.0), (31e-9, 3e-13), (-18e-9, -2e-13), (12e-9, 1e-13), (-7e-9, -1e-13), (22e-9, 2e-13), (3e-9, 0.0), (-28e-9, 1e-13), (9e-9, -3e-13)][..n].to_vec() }
#[derive(Default, Clone)]
struct Out { err: Option<String>, states: String, amp: Vec<f64>, z: Vec<[f64; 4]>, pos: Vec<f64>, posraw: Vec<f64>, possig: Vec<f64>, xy: Vec<[f64; 4]>, warn: Vec<String>, notes: Vec<String>, cross: (f64, f64), coh: Vec<f64>, outcomes: Vec<usize>, src: String, phase: Vec<f64>,
    /// error, z, sigma, delay error ns, source, station, band, time of the X-Y phase used at every row time
    used: Vec<[f64; 8]>, left: f64, steps: Vec<String>, tone: String }
fn go(s: &Sim, opt: &Options) -> Out {
    let mut o = Out::default(); let data = s.data();
    let r = match phaseref::calibrate(&data, opt) { Ok(r) => r, Err(e) => { o.err = Some(e.to_string()); return o } };
    o.states = r.feeds.as_ref().map_or("none".into(), |f| f.stations.iter().map(|x| match (x.kind, x.turned) { (Kind::Circular, _) => 'C', (_, false) => 'L', _ => 'T' }).collect());
    if let Some(f) = &r.feeds { o.cross = (f.cross_as_labeled, f.cross_converted); o.src = f.source.clone();
        for st in f.linear() { for b in 0..s.freq.len() { for x in f.xy.of(st, 0, b) { if s.kinds[st] == Kind::Linear { let t = s.xy(st, b, x.time - 3600.0); o.xy.push([wrap(x.phase - t[0]), wrap(x.phase - t[0]) / x.sigma_phase, (x.delay - t[1]) / x.sigma_delay, x.sigma_phase]); } } } } }
    if let Some(f) = &r.feeds { let mut times: Vec<(f64, usize)> = data.time.iter().zip(&data.source).map(|(t, i)| (*t, s.sources.iter().position(|p| data.sources.iter().any(|d| d.id == *i && d.name == p.name)).unwrap())).collect(); times.sort_by(|a, b| a.0.total_cmp(&b.0)); times.dedup();
        let (mut lost, mut all) = (0, 0); for st in f.linear() { if s.kinds[st] != Kind::Linear { continue } for b in 0..s.freq.len() { for (t, src) in &times { all += 1; match f.track.at(st, b, *t) { Ok(a) if a.sigma <= 0.35 => { let tr = s.truth(st, b, *src, *t - 3600.0); let e = wrap(a.phase - tr[0]); o.used.push([e, e / a.sigma, a.sigma, (a.delay - tr[1]) * 1e9, *src as f64, st as f64, b as f64, *t - 3600.0]); } _ => lost += 1 } } } } o.left = lost as f64 / all.max(1) as f64;
        o.steps = f.track.steps.iter().map(|x| format!("{}b{} {:.0}..{:.0} {:+.0}deg {:.0}sig {}>{}", x.station, x.band, x.from - 3600.0, x.to - 3600.0, x.phase.to_degrees(), x.sigmas, f.track.sources[x.before], f.track.sources[x.after])).collect();
        if let Some(t) = &f.tone { o.tone = format!("{:?} {:?} {:?}", t.sources, t.confirmed, t.levels.iter().map(|l| format!("{}:{:+.0}+-{:.0} n{} r{:.0}/h", l.station, l.offset.to_degrees(), l.sigma.to_degrees(), l.measurements, l.rate.to_degrees() * 3600.0)).collect::<Vec<_>>()); } }
    o.warn = r.warnings.clone(); o.notes = r.notes.clone(); o.coh = r.coherence.iter().map(|c| c.figure).collect(); o.outcomes = r.outcomes().to_vec();
    let ck = clocks(s.place.len()); let nb = s.freq.len(); let nu = (s.freq[0] + s.freq[nb - 1] + s.width * (s.chans - 1) as f64) / 2.0;
    if r.groups.len() == 1 { for x in &r.solutions { if x.station == r.reference { continue } if let Outcome::Solved(q) = x.outcome { let (p, d) = s.common(x.station, r.reference); let dt = x.time - 3600.0;
        let rf = r.reference; let clock = ck[x.station].0 - ck[rf].0 + (ck[x.station].1 - ck[rf].1) * dt;
        o.z.push([wrap(q.phase - p + TAU * nu * clock) / q.sigma_phase, (q.delay - clock - d) / q.sigma_delay, (q.rate - ck[x.station].1 + ck[rf].1) / q.sigma_rate, x.station as f64]); } } }
    if let Some(c) = r.source(Role::Check) { let v = &c.vis; let mut by = std::collections::BTreeMap::new();
        for i in 0..v.len() { let e = by.entry((v.scan[i], v.baseline[i])).or_insert((C::new(0.0, 0.0), 0.0)); e.0 += v.vis[i]; e.1 += 1.0; }
        o.amp = by.values().map(|e: &(C, f64)| e.0.norm() / e.1).collect(); o.phase = by.values().map(|e: &(C, f64)| e.0.arg().to_degrees()).collect(); }
    for (role, k) in [(Role::Target, 1), (Role::Check, 2)] { let Some(q) = r.source(role) else { continue }; let off = s.sources[k].offset;
        if let (Some(c), Ok(f)) = (q.calibration_error(), image::fit_position(&q.vis, &ImageOptions { n: 8, ..Default::default() }, &FitOptions { bootstrap: 0, ..Default::default() })) { for a in 0..2 { let sg = f.fisher.sigma[a].hypot(c[a]); o.pos.push((f.offset[a] - off[a]) / sg); o.posraw.push((f.offset[a] - off[a]) / MAS * 1e3); o.possig.push(sg / MAS * 1e3); } } }
    o
}
fn opt(combine: Combine) -> Options { Options { check: Some("CHECK".into()), combine, ..Options::new("CAL", "TARGET") } }
fn rng(v: &[f64]) -> String { let mut v = v.to_vec(); v.sort_by(f64::total_cmp); if v.is_empty() { return "-".into() } format!("{:.3}/{:.3}/{:.3}", v[0], v[v.len() / 2], v[v.len() - 1]) }
fn show(tag: &str, o: &Out) {
    if let Some(e) = &o.err { println!("{tag}: REFUSED {}", e.chars().take(330).collect::<String>()); return }
    let xy: Vec<f64> = o.xy.iter().map(|x| x[0].to_degrees()).collect();
    println!("{tag}: feeds {} on {} cross {:.2}->{:.3}; amp min/med/max {}; check phase deg {}; xy err deg {} (n {}); coh {:?}; pos err uas {:?} (sig {:?}); outcomes {:?}", o.states, o.src, o.cross.0, o.cross.1, rng(&o.amp), rng(&o.phase), rng(&xy), xy.len(), o.coh.iter().map(|c| (c * 1000.0).round() / 1000.0).collect::<Vec<_>>(), o.posraw.iter().map(|x| x.round()).collect::<Vec<_>>(), o.possig.iter().map(|x| x.round()).collect::<Vec<_>>(), o.outcomes);
    for w in o.warn.iter().filter(|w| !(w.starts_with("the alignment of") && w.contains("moved by -0 deg") || w.contains("moved by 0 deg"))) { println!("     W {}", w.chars().take(240).collect::<String>()); }
}
fn used(o: &Out) { if o.err.is_some() { return }
    for src in 0..4 { let e: Vec<f64> = o.used.iter().filter(|x| x[4] == src as f64).map(|x| x[0].to_degrees().abs()).collect(); if e.is_empty() { continue } let z: Vec<f64> = o.used.iter().filter(|x| x[4] == src as f64).map(|x| x[1].abs()).collect(); let d: Vec<f64> = o.used.iter().filter(|x| x[4] == src as f64).map(|x| x[3].abs()).collect();
        println!("     used on src {src}: |err| deg {} |z| {} |delay err| ns {} n {}", rng(&e), rng(&z), rng(&d), e.len()); }
    println!("     left out {:.3}; steps {:?}; tone {}", o.left, o.steps, o.tone); }
fn mc(tag: &str, n: u64, base: &Sim, op: &Options) {
    let all: Vec<Out> = (1..=n).into_par_iter().map(|k| go(&Sim { seed: k, ..base.clone() }, op)).collect();
    let ok: Vec<&Out> = all.iter().filter(|o| o.err.is_none()).collect();
    let mut st = std::collections::BTreeMap::new(); all.iter().for_each(|o| *st.entry(o.err.as_ref().map_or(o.states.clone(), |e| format!("ERR {}", e.chars().take(110).collect::<String>()))).or_insert(0) += 1);
    let ms = |v: Vec<f64>| { let n = v.len().max(1) as f64; format!("{:+.2}/{:.2}", v.iter().sum::<f64>() / n, (v.iter().map(|x| x * x).sum::<f64>() / n).sqrt()) };
    let z = |k: usize| ms(ok.iter().flat_map(|o| o.z.iter().map(move |z| z[k])).collect()); let p = |k: usize| ms(ok.iter().filter_map(|o| o.pos.get(k).copied()).collect());
    let xs = |k: usize| ms(ok.iter().flat_map(|o| o.xy.iter().map(move |z| z[k])).collect());
    // delay about the mean of its run
    let own = ms(ok.iter().flat_map(|o| { let mut v = vec![]; for s in 0..9 { let d: Vec<f64> = o.z.iter().filter(|z| z[3] == s as f64).map(|z| z[1]).collect(); let m = d.iter().sum::<f64>() / d.len().max(1) as f64; v.extend(d.iter().map(|x| x - m)); } v }).collect());
    let pr = |k: usize| ms(ok.iter().filter_map(|o| o.posraw.get(k).copied()).collect());
    println!("{tag}: {st:?}\n   z mean/rms phase {} delay {} (about run mean {own}) rate {}; pos z TE {} TN {} CE {} CN {}; pos raw uas TE {} TN {}; xy z phase {} delay {}; amp {}; warned {}", z(0), z(1), z(2), p(0), p(1), p(2), p(3), pr(0), pr(1), xs(1), xs(2), rng(&ok.iter().flat_map(|o| o.amp.clone()).collect::<Vec<_>>()), ok.iter().filter(|o| !o.warn.is_empty()).count());
}
include!("rv74_cases.inc");
