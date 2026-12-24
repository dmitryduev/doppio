use doppio_fringe::transfer::{ConnectOptions, Link, Point, Series};
use std::f64::consts::{PI, TAU};
const NU: f64 = 8.4e9;
struct R(u64, u64);
impl R {
    fn new(s: u64) -> R { let mut r = R(s ^ 0xdead_beef_1234, s.wrapping_mul(0x5851_F42D_4C95_7F2D) | 1); for _ in 0..10 { r.n(); } r }
    fn n(&mut self) -> u64 { let (mut a, b) = (self.0, self.1); self.0 = b; a ^= a << 23; self.1 = a ^ b ^ (a >> 17) ^ (b >> 26); self.1.wrapping_add(b) }
    fn u(&mut self) -> f64 { (self.n() >> 11) as f64 / (1u64 << 53) as f64 }
    fn g(&mut self) -> f64 { (-2.0 * (1.0 - self.u()).ln()).sqrt() * (TAU * self.u()).cos() }
}
fn wrap(x: f64) -> f64 { (x + PI).rem_euclid(TAU) - PI }
#[derive(Clone, Copy, Debug)]
struct Spec { n: usize, cycle: f64, t: f64, sp: f64, atm: f64, under: f64, uneven: u8, accel: f64, jump: f64, bad: f64, alpha: f64 }
// atm: rms deg of phase difference over one cycle, structure function ~ dt^alpha
fn make(s: &Spec, seed: u64) -> (Vec<Point>, Vec<f64>) {
    let mut r = R::new(seed);
    let mut times = vec![s.t / 2.0];
    for k in 1..s.n {
        let d = match s.uneven { 1 => s.cycle * (0.4 + 2.2 * r.u() * r.u()), 2 => if k == s.n / 2 { 8.0 * s.cycle } else { s.cycle }, 3 => if r.u() < 0.3 { 3.0 * s.cycle } else { s.cycle }, _ => s.cycle };
        times.push(times[k - 1] + d.max(s.t));
    }
    let span = times[s.n - 1] + s.t;
    let (r0, c0, ph0) = ((r.u() - 0.5) * 6.0 / s.cycle, s.accel * r.g(), r.u());
    // modes, log spaced from 1/(5 span) to 1/4 s
    let nm = 250; let (f0, f1) = (0.2 / span, 0.25f64);
    let modes: Vec<(f64, f64, f64)> = (0..nm).map(|i| { let f = f0 * (f1 / f0).powf((i as f64 + r.u()) / nm as f64); (TAU * f, f.powf(-s.alpha / 2.0) * r.g(), TAU * r.u()) }).collect();
    let var: f64 = (0..nm).map(|i| { let f = f0 * (f1 / f0).powf((i as f64 + 0.5) / nm as f64); f.powf(-s.alpha) * (1.0 - (TAU * f * s.cycle).cos()) }).sum();
    let scale = if s.atm > 0.0 { s.atm.to_radians() / var.sqrt() } else { 0.0 };
    let phase = |t: f64| TAU * (ph0 + r0 * t + 0.5 * c0 * ((t - span / 2.0) / s.cycle).powi(2)) + if scale > 0.0 { scale * modes.iter().map(|(w, a, p)| a * (w * t + p).cos()).sum::<f64>() } else { 0.0 };
    let at = 1 + (r.u() * (s.n - 1) as f64) as usize;
    let mut pts = vec![]; let mut turns = vec![];
    for (k, &tm) in times.iter().enumerate() {
        let m = 24; let (mut p, mut sl, mut xx) = (0.0, 0.0, 0.0);
        for i in 0..m { let x = ((i as f64 + 0.5) / m as f64 - 0.5) * s.t; let y = phase(tm + x); p += y / m as f64; sl += x * y; xx += x * x; }
        sl /= xx;
        let e = s.sp.to_radians() * if r.u() < s.bad { 4.0 } else { 1.0 };
        let sr = 12f64.sqrt() * e / s.t;
        let y = p + e * r.g() + if k >= at { s.jump.to_radians() } else { 0.0 };
        let rate = -(sl + sr * s.under * r.g()) / (TAU * NU);
        turns.push(((y + PI) / TAU).floor());
        pts.push(Point { time: tm, start: tm - s.t / 2.0, stop: tm + s.t / 2.0, phase: wrap(y), delay: 1e-9, rate, sigma_phase: e, sigma_delay: 3e-10, sigma_rate: sr / (TAU * NU) });
    }
    (pts, turns)
}
#[derive(Default, Clone, Copy, Debug)]
struct C { gaps: usize, pb: usize, pw: usize, rb: usize, rw: usize, runs_w: usize, rw_clean: usize, runs_w_clean: usize, changed: usize, jumps: usize, first: u64 }
fn count(s: &Spec, runs: u64) -> C {
    let nt = 12u64;
    let parts: Vec<C> = std::thread::scope(|sc| { let h: Vec<_> = (0..nt).map(|t| sc.spawn(move || { let mut c = C::default(); let mut seed = t; while seed < runs {
        let (p, tr) = make(s, seed);
        let two = Series::connect(NU, p.clone(), &ConnectOptions { whole: false, ..Default::default() });
        let all = Series::connect(NU, p, &ConnectOptions::default());
        let (mut rw, mut pw) = (0, 0);
        for g in 0..tr.len() - 1 { let d = tr[g + 1] - tr[g]; c.gaps += 1;
            if two.gaps[g].link == Link::Connected { c.pb += 1; pw += (two.gaps[g].turns != d) as usize; }
            if two.gaps[g].link != Link::NotUnique && (two.gaps[g].link, two.gaps[g].turns) != (all.gaps[g].link, all.gaps[g].turns) { c.changed += 1; }
            if two.gaps[g].link == Link::NotUnique { if all.gaps[g].link == Link::Connected { c.rb += 1; rw += (all.gaps[g].turns != d) as usize; } c.jumps += (all.gaps[g].link == Link::Jump) as usize; }
        }
        c.pw += pw; c.rw += rw; if rw > 0 { c.runs_w += 1; if pw == 0 { c.rw_clean += rw; c.runs_w_clean += 1; if c.first == 0 { c.first = seed + 1; } } }
        seed += nt; } c })).collect(); h.into_iter().map(|h| h.join().unwrap()).collect() });
    parts.into_iter().fold(C::default(), |a, b| C { gaps: a.gaps + b.gaps, pb: a.pb + b.pb, pw: a.pw + b.pw, rb: a.rb + b.rb, rw: a.rw + b.rw, runs_w: a.runs_w + b.runs_w, rw_clean: a.rw_clean + b.rw_clean, runs_w_clean: a.runs_w_clean + b.runs_w_clean, changed: a.changed + b.changed, jumps: a.jumps + b.jumps, first: if a.first == 0 { b.first } else if b.first == 0 { a.first } else { a.first.min(b.first) } })
}
fn main() {
    let base = Spec { n: 12, cycle: 270.0, t: 60.0, sp: 4.0, atm: 0.0, under: 1.0, uneven: 0, accel: 0.0, jump: 0.0, bad: 0.0, alpha: 5.0 / 3.0 };
    let which = std::env::args().nth(1).unwrap(); let runs: u64 = std::env::args().nth(2).unwrap().parse().unwrap();
    let mut specs: Vec<Spec> = vec![];
    match which.as_str() {
        "atm" => for n in [6, 12, 24] { for sp in [2.0, 4.0, 8.0] { for atm in [0.0, 20.0, 40.0, 60.0, 90.0, 130.0, 200.0] { specs.push(Spec { n, sp, atm, ..base }) } } },
        "short" => for cycle in [120.0, 600.0] { for n in [5, 8, 24] { for sp in [1.0, 3.0, 6.0] { for atm in [0.0, 30.0, 60.0, 120.0] { specs.push(Spec { n, sp, atm, cycle, ..base }) } } } },
        "uneven" => for uneven in [1, 2, 3] { for n in [6, 12, 30] { for sp in [2.0, 4.0, 8.0] { for atm in [0.0, 20.0, 50.0] { for bad in [0.0, 0.4] { specs.push(Spec { n, sp, atm, uneven, bad, accel: 0.1, ..base }) } } } } },
        "under" => for under in [1.5, 2.0, 2.5, 3.0] { for n in [5, 6, 8, 12, 24] { for sp in [2.0, 4.0, 6.0, 9.0] { specs.push(Spec { n, sp, under, ..base }) } } },
        "jump" => for jump in [60.0, 100.0, 140.0, 180.0] { for n in [6, 12, 24] { for sp in [3.0, 5.0, 8.0] { specs.push(Spec { n, sp, jump, ..base }) } } },
        "accel" => for accel in [0.3, 1.0, 3.0, 10.0] { for n in [6, 12, 24] { for sp in [2.0, 4.0, 8.0] { specs.push(Spec { n, sp, accel: accel / 6.0, ..base }) } } },
        _ => {}
    }
    for s in specs { let c = count(&s, runs); println!("n {:3} cyc {:4.0} sp {:4.1} atm {:4.0} under {:.1} unev {} acc {:.2} jump {:3.0} bad {:.1} | gaps {:6} two {:6} wrong {:4} | run {:6} wrong {:4} in {:3} runs; no-pair-wrong {:4} in {:3} | changed {} jumps {} first {}", s.n, s.cycle, s.sp, s.atm, s.under, s.uneven, s.accel, s.jump, s.bad, c.gaps, c.pb, c.pw, c.rb, c.rw, c.runs_w, c.rw_clean, c.runs_w_clean, c.changed, c.jumps, c.first as i64 - 1); }
}
