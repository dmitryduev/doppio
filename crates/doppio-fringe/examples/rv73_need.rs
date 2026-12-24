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
    for n in [4usize, 24, 60] { for (c, sp0, walk, sc) in [(300.0, 8.0, 0.0, 0.0), (300.0, 14.0, 10.0, 0.0), (300.0, 6.0, 60.0, 0.0), (300.0, 6.0, 90.0, 10.0), (600.0, 15.0, 40.0, 0.0), (300.0, 20.0, 40.0, 0.0)] {
        let walk: f64 = f64::to_radians(walk); let sc = f64::to_radians(sc); let q = 3.0 * walk * walk / f64::powi(c, 3);
        let mut needs: Vec<_> = (0..101).filter_map(|s| Series::connect(NU, model(n, c, 60.0, 1.0, sp0, q, sc, s).0, &ConnectOptions::default()).whole.and_then(|w| w.needed)).collect();
        println!("n {n} cycle {c} sp {sp0} walk {:.0} scatter {:.0}: now {}; runs with needed {}", walk.to_degrees(), sc.to_degrees(), frac(n, c, 60.0, 1.0, sp0, q, sc), needs.len());
        needs.retain(|x| x.cycle.is_some() || x.scan.is_some() || x.bandwidth.is_some());
        let med = |mut v: Vec<f64>| { v.sort_by(f64::total_cmp); v.get(v.len() / 2).copied() };
        println!("    {} name a way; sigma_now median {:?}", needs.len(), med(needs.iter().map(|x| x.sigma_now.to_degrees()).collect()).map(|x| x.round()));
        if let Some(x) = med(needs.iter().filter_map(|x| x.cycle).collect()) { println!("    cycle {x:.0}: {}", frac(n, x, 60.0, 1.0, sp0, q, sc)); }
        if let Some(x) = med(needs.iter().filter_map(|x| x.scan).collect()) { println!("    scan {x:.0}: {}", frac(n, c, x, 1.0, sp0, q, sc)); }
        if let Some(x) = med(needs.iter().filter_map(|x| x.bandwidth).collect()) { println!("    band x{x:.1}: {}", frac(n, c, 60.0, x, sp0, q, sc)); }
    } }
}
