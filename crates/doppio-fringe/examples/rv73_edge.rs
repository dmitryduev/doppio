include!("rv73_gen.inc");
use std::time::Instant;
fn main() {
    let base = Spec { n: 12, cycle: 270.0, t: 60.0, sp: 8.0, atm: 0.0, under: 1.0, uneven: 0, accel: 0.0, jump: 0.0, bad: 0.0, alpha: 5.0 / 3.0 };
    let o = ConnectOptions::default();
    let run = |name: &str, p: Vec<Point>, o: &ConnectOptions| { let t = Instant::now(); let r = std::panic::catch_unwind(|| Series::connect(NU, p, o)); match r { Ok(s) => println!("{name:40} {:.2} s: connected {} open {} jumps {} by_run {:?} finite {}", t.elapsed().as_secs_f64(), s.count(Link::Connected), s.count(Link::NotUnique), s.count(Link::Jump), s.by_run(), s.points.iter().all(|p| p.phase.is_finite())), Err(_) => println!("{name:40} PANIC") } };
    for k in 0..3 { run(&format!("n={k}"), make(&Spec { n: 12, ..base }, 1).0[..k].to_vec(), &o); }
    for (nm, v) in [("nan", f64::NAN), ("inf", f64::INFINITY), ("-inf", f64::NEG_INFINITY), ("0", 0.0), ("1e300", 1e300), ("-1", -1.0)] { for fld in 0..6 { let mut p = make(&base, 3).0; match fld { 0 => p[4].phase = v, 1 => p[4].rate = v, 2 => p[4].sigma_phase = v, 3 => p[4].sigma_rate = v, 4 => p[4].time = v, _ => { p[4].start = v; p[4].delay = v } } run(&format!("{nm} in field {fld}"), p, &o); } }
    let mut p = make(&base, 3).0; let d = p[4]; p.insert(4, d); run("duplicate time", p, &o);
    let mut p = make(&base, 3).0; p.iter_mut().for_each(|q| q.time = 5.0); run("all times equal", p, &o);
    let mut p = make(&base, 3).0; p.iter_mut().for_each(|q| q.sigma_rate = 0.0); run("sigma_rate zero", p, &o);
    for s in [0.0, 0.1, 1.0, 10.0, f64::NAN] { run(&format!("sigmas {s}"), make(&base, 3).0, &ConnectOptions { sigmas: s, ..o }); }
    for (n, sp, atm) in [(24, 8.0, 0.0), (200, 8.0, 0.0), (500, 8.0, 0.0), (500, 8.0, 60.0), (500, 30.0, 0.0), (500, 14.0, 20.0), (1000, 20.0, 100.0), (2000, 14.0, 20.0)] { run(&format!("perf n {n} sp {sp} atm {atm}"), make(&Spec { n, sp, atm, ..base }, 5).0, &o); }
}
