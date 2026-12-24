include!("rv73_gen.inc");
// rate random walk of density q, scatter; phase error sp0 deg in a 60 s scan and band 1
fn model(n: usize, c: f64, len: f64, band: f64, sp0: f64, q: f64, sc: f64, seed: u64) -> (Vec<Point>, Vec<f64>) {
    let mut r = R::new(seed); let e = sp0.to_radians() / (len / 60.0 * band).sqrt(); let sr = 12f64.sqrt() * e / len;
    let (mut p, mut w) = (TAU * r.u(), TAU * (r.u() - 0.5) * 4.0 / c);
    (0..n).map(|k| { let t = len / 2.0 + c * k as f64; let y = p + e.hypot(sc) * r.g(); let rate = -(w + sr * r.g()) / (TAU * NU);
        let (a, b) = (r.g(), r.g()); let dw = (q * c).sqrt() * a; p += w * c + c * dw / 2.0 + (q * c.powi(3) / 12.0).sqrt() * b; w += dw;
        (Point { time: t, start: t - len / 2.0, stop: t + len / 2.0, phase: wrap(y), delay: 1e-9, rate, sigma_phase: e, sigma_delay: 3e-10, sigma_rate: sr / (TAU * NU) }, ((y + PI) / TAU).floor()) }).unzip()
}
fn frac(n: usize, c: f64, len: f64, band: f64, sp0: f64, q: f64, sc: f64) -> String {
    let (mut g, mut b, mut wr) = (0, 0, 0);
    for s in 0..200 { let (p, t) = model(n, c, len, band, sp0, q, sc, 900 + s); let a = Series::connect(NU, p, &ConnectOptions::default()); for k in 0..n - 1 { g += 1; if a.gaps[k].link == Link::Connected { b += 1; wr += (a.gaps[k].turns != t[k + 1] - t[k]) as usize; } } }
    format!("{:3.0}% bridged ({} wrong)", 100.0 * b as f64 / g as f64, wr)
}
fn main() {
    for (c0, sp0, walk) in [(600.0, 15.0, 40.0), (300.0, 20.0, 40.0)] { let w = f64::to_radians(walk); let q = 3.0 * w * w / f64::powi(c0, 3); for f in [0.8, 0.6, 0.45, 0.35, 0.25] { println!("cycle {c0} sp {sp0} walk {walk}: at cycle {:.0}: {}", c0 * f, frac(24, c0 * f, 60.0, 1.0, sp0, q, 0.0)); } for b in [8.0, 16.0, 32.0] { println!("   band x{b}: {}", frac(24, c0, 60.0, b, sp0, q, 0.0)); } } }
