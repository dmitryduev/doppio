include!("rv73_gen.inc");
// generic: continuous truth built here; f gives (points,turns)
fn build(times: &[f64], len: f64, sp: f64, r: &mut R, ph: &dyn Fn(f64) -> (f64, f64), scatter: f64, rerr: &mut dyn FnMut(&mut R) -> f64) -> (Vec<Point>, Vec<f64>) {
    let e = sp.to_radians(); let sr = 12f64.sqrt() * e / len;
    times.iter().map(|&t| { let (p, w) = ph(t); let y = p + e.hypot(scatter) * r.g(); let rate = -(w + sr * rerr(r)) / (TAU * NU);
        (Point { time: t, start: t - len / 2.0, stop: t + len / 2.0, phase: wrap(y), delay: 1e-9, rate, sigma_phase: e, sigma_delay: 3e-10, sigma_rate: sr / (TAU * NU) }, ((y + PI) / TAU).floor()) }).unzip()
}
fn tally(name: &str, runs: u64, f: &(dyn Fn(u64) -> (Vec<Point>, Vec<f64>) + Sync)) {
    let nt = 12;
    let v: Vec<[usize; 8]> = std::thread::scope(|sc| { let h: Vec<_> = (0..nt).map(|t| sc.spawn(move || { let mut c = [0usize; 8]; let mut s = t; while s < runs { let (p, tr) = f(s);
        let two = Series::connect(NU, p.clone(), &ConnectOptions { whole: false, ..Default::default() }); let all = Series::connect(NU, p, &ConnectOptions::default()); let (mut pw, mut rw) = (0, 0);
        for g in 0..tr.len() - 1 { let d = tr[g + 1] - tr[g]; c[0] += 1; if two.gaps[g].link == Link::Connected { c[1] += 1; pw += (two.gaps[g].turns != d) as usize; } else if two.gaps[g].link == Link::NotUnique && all.gaps[g].link == Link::Connected { c[3] += 1; rw += (all.gaps[g].turns != d) as usize; } }
        c[2] += pw; c[4] += rw; c[5] += (rw > 0) as usize; if pw == 0 { c[6] += rw; c[7] += (rw > 0) as usize; } s += nt; } c })).collect(); h.into_iter().map(|x| x.join().unwrap()).collect() });
    let c = v.iter().fold([0; 8], |mut a, b| { for i in 0..8 { a[i] += b[i]; } a });
    println!("{name:60} gaps {:6} two {:6} wrong {:4} | run {:6} wrong {:4} in {:3} runs | clean-pairs wrong {:4} in {:3}", c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]);
}
fn main() {
    let w = std::env::args().nth(1).unwrap(); let runs: u64 = std::env::args().nth(2).unwrap().parse().unwrap();
    let base = Spec { n: 12, cycle: 270.0, t: 60.0, sp: 4.0, atm: 0.0, under: 1.0, uneven: 0, accel: 0.0, jump: 0.0, bad: 0.0, alpha: 5.0 / 3.0 };
    if w == "swing" { for n in [6usize, 12, 24] { for per in [2.3, 2.7, 3.0, 3.3, 3.7, 4.5, 6.0, 9.0] { for amp in [0.1, 0.2, 0.35, 0.5, 0.8] { for sp in [6.0] {
        tally(&format!("swing n {n} period {per} amp {amp} turns sp {sp}"), runs, &move |s| { let mut r = R::new(s); let (r0, p0) = (TAU * (r.u() - 0.5) * 4.0 / 270.0, TAU * r.u()); let ts: Vec<f64> = (0..n).map(|k| 30.0 + 270.0 * k as f64).collect(); let wv = TAU / (per * 270.0);
            build(&ts, 60.0, sp, &mut r, &|t| (r0 * t + amp * TAU * (wv * t + p0).sin(), r0 + amp * TAU * wv * (wv * t + p0).cos()), 0.0, &mut |r| r.g()) }); } } } } }
    if w == "outlier" { for n in [5usize, 6, 8, 12, 24] { for sp in [2.5, 4.0, 6.0, 9.0] { for (frac, f) in [(0.1, 5.0), (0.2, 5.0), (0.1, 15.0), (0.3, 3.0)] {
        tally(&format!("rate outliers n {n} sp {sp} frac {frac} x{f}"), runs, &move |s| { let mut r = R::new(s); let r0 = TAU * (r.u() - 0.5) * 4.0 / 270.0; let ts: Vec<f64> = (0..n).map(|k| 30.0 + 270.0 * k as f64).collect();
            build(&ts, 60.0, sp, &mut r, &|t| (r0 * t, r0), 0.0, &mut |r| if r.u() < frac { f * r.g() } else { r.g() }) }); } } } }
    if w == "solint" { for blocks in [4usize, 6, 10] { for per in [2usize, 3, 5] { for sp in [3.0, 6.0, 12.0] { for atm in [0.0, 20.0, 40.0, 80.0] {
        tally(&format!("solint blocks {blocks} x{per} sp {sp} atm {atm}/270s"), runs, &move |s| { let mut r = R::new(s); let ts: Vec<f64> = (0..blocks).flat_map(|b| (0..per).map(move |i| 10.0 + 20.0 * i as f64 + 300.0 * b as f64)).collect(); at_atm(&ts, 20.0, sp, atm, &mut r) }); } } } } }
    if w == "mixed" { for n in [8usize, 16, 30] { for ratio in [0.1, 0.3] { for sp in [1.0, 2.0, 4.0, 8.0] { for atm in [0.0, 30.0, 80.0, 200.0] {
        tally(&format!("mostly long gaps n {n} short/long {ratio} sp {sp} atm {atm}/270s"), runs, &move |s| { let mut r = R::new(s); let mut t = 30.0; let ts: Vec<f64> = (0..n).map(|_| { let a = t; t += if r.u() < 0.35 { 900.0 * ratio } else { 900.0 }; a }).collect(); at_atm(&ts, 60.0, sp, atm, &mut r) }); } } } } }
    if w == "model" { for n in [6usize, 12, 30] { for walk in [30.0, 128.0, 256.0, 500.0] { for sc in [0.0, 20.0, 60.0, 150.0] { for sp in [1.5, 5.0] {
        tally(&format!("model truth n {n} walk {walk} scatter {sc} sp {sp}"), runs, &move |s| { let mut r = R::new(s); let c: f64 = 270.0; let q = 3.0 * (walk as f64).to_radians().powi(2) / c.powi(3); let mut st = vec![(TAU * r.u(), TAU * (r.u() - 0.5) * 4.0 / c)]; for _ in 1..n { let (p, w) = *st.last().unwrap(); let (a, b) = (r.g(), r.g()); let dw = (q * c).sqrt() * a; st.push((p + w * c + c * dw / 2.0 + (q * c.powi(3) / 12.0).sqrt() * b, w + dw)); }
            let ts: Vec<f64> = (0..n).map(|k| 30.0 + c * k as f64).collect(); let st2 = st.clone(); build(&ts, 60.0, sp, &mut r, &move |t| st2[((t - 30.0) / c).round() as usize], (sc as f64).to_radians(), &mut |r| r.g()) }); } } } } }
    if w == "bias" { for n in [5usize, 6, 8, 12, 24] { for b in [0.2, 0.3, 0.4, 0.5] { for sp in [2.0, 3.0, 5.0, 8.0] {
        tally(&format!("rate bias n {n} {b} turns/cycle sp {sp}"), runs, &move |s| { let mut r = R::new(s); let r0 = TAU * (r.u() - 0.5) * 4.0 / 270.0; let sr = 12f64.sqrt() * (sp as f64).to_radians() / 60.0; let ts: Vec<f64> = (0..n).map(|k| 30.0 + 270.0 * k as f64).collect(); build(&ts, 60.0, sp, &mut r, &|t| (r0 * t, r0), 0.0, &mut |r| r.g() + b * TAU / 270.0 / sr) }); } } } }
    if w == "pattern" { for n in [6usize, 7, 8, 12, 24] { for long in [3.0, 6.0, 11.0] { for sp in [0.7, 2.0, 4.0] { for atm in [5.0, 15.0, 30.0, 50.0, 80.0, 130.0] {
        tally(&format!("pattern n {n} short,long x{long} sp {sp} atm {atm}/270s"), runs, &move |s| { let mut r = R::new(s); let mut t = 30.0; let ts: Vec<f64> = (0..n).map(|k| { let a = t; t += if k % 2 == 1 { 220.0 * long } else { 220.0 }; a }).collect(); at_atm(&ts, 60.0, sp, atm, &mut r) }); } } } } }
    if w == "rand3" { for n in [5usize, 6, 8, 10, 14] { for sp in [2.0, 3.0, 4.0, 6.0] { for atm in [15.0, 30.0, 50.0, 80.0] {
        tally(&format!("one gap in three x3 n {n} sp {sp} atm {atm}/270s"), runs, &move |s| { let mut r = R::new(s); let mut t = 30.0; let ts: Vec<f64> = (0..n).map(|_| { let a = t; t += if r.u() < 0.33 { 810.0 } else { 270.0 }; a }).collect(); at_atm(&ts, 60.0, sp, atm, &mut r) }); } } } }
    if w == "alias" { for n in [6usize, 8, 12, 24, 48] { for sp in [5.3, 7.0, 9.0, 11.0] { for under in [1.0, 1.25, 1.5, 2.0] { let s0 = Spec { n, sp, under, ..base }; tally(&format!("alias n {n} rate err {:.0} deg/cycle stated, x{under}", 12f64.sqrt() * sp * 4.5), runs, &move |s| make(&s0, s)); } } } }
    if w == "null" { // wrong only by chance: many runs at the critical noise levels
        for n in [5usize, 6, 8, 12] { for sp in [4.0, 7.0, 10.0, 14.0, 20.0] { let s0 = Spec { n, sp, ..base }; tally(&format!("null n {n} sp {sp}"), runs, &move |s| make(&s0, s)); } } }
}
fn at_atm(ts: &[f64], len: f64, sp: f64, atm: f64, r: &mut R) -> (Vec<Point>, Vec<f64>) {
    let span = ts.last().unwrap() + len; let nm = 250; let (f0, f1) = (0.2 / span, 0.25f64); let al = 5.0 / 3.0;
    let m: Vec<(f64, f64, f64)> = (0..nm).map(|i| { let f = f0 * (f1 / f0).powf((i as f64 + r.u()) / nm as f64); (TAU * f, f.powf(-al / 2.0) * r.g(), TAU * r.u()) }).collect();
    let var: f64 = (0..nm).map(|i| { let f = f0 * (f1 / f0).powf((i as f64 + 0.5) / nm as f64); f.powf(-al) * (1.0 - (TAU * f * 270.0).cos()) }).sum();
    let sc = atm.to_radians() / var.sqrt(); let (r0, p0) = (TAU * (r.u() - 0.5) * 4.0 / 300.0, TAU * r.u());
    let ph = |t: f64| p0 + r0 * t + sc * m.iter().map(|(w, a, p)| a * (w * t + p).cos()).sum::<f64>();
    build(ts, len, sp, r, &|t| { let (mut p, mut sl, mut xx) = (0.0, 0.0, 0.0); for i in 0..16 { let x = ((i as f64 + 0.5) / 16.0 - 0.5) * len; let y = ph(t + x); p += y / 16.0; sl += x * y; xx += x * x; } (p, sl / xx) }, 0.0, &mut |r| r.g())
}
