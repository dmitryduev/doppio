include!("rv73_gen.inc");
fn main() {
    let a: Vec<f64> = std::env::args().skip(1).map(|x| x.parse().unwrap()).collect();
    let s = Spec { n: a[1] as usize, cycle: 270.0, t: 60.0, sp: a[2], atm: a[3], under: *a.get(6).unwrap_or(&1.0), uneven: a[4] as u8, accel: a[5], jump: 0.0, bad: 0.0, alpha: 5.0 / 3.0 };
    let (p, tr) = make(&s, a[0] as u64);
    let all = Series::connect(NU, p.clone(), &ConnectOptions::default());
    let w = all.whole.as_ref().unwrap();
    println!("stiff walk {:.1} scatter {:.1}", w.stiffness.walk.to_degrees(), w.stiffness.scatter.to_degrees());
    for g in 0..tr.len() - 1 { let c = -TAU * NU * (p[g + 1].time - p[g].time); println!("gap {g} dt {:.0} true {} got {} {:?} by {:?} rem {:.0} sig {:.0} rates {:.0} {:.0} deg/gap", p[g + 1].time - p[g].time, tr[g + 1] - tr[g], all.gaps[g].turns, all.gaps[g].link, w.gaps[g], all.gaps[g].remainder.to_degrees(), all.gaps[g].sigma.to_degrees(), (c * p[g].rate).to_degrees(), (c * p[g + 1].rate).to_degrees()); }
    for (wk, sc) in [(0.5, 0.0), (0.5, 8.0), (0.5, 16.0), (0.5, 32.0), (32.0, 0.0), (32.0, 16.0), (32.0, 32.0), (64.0, 0.0), (64.0, 32.0), (128.0, 0.0), (128.0, 32.0), (128.0, 64.0)] {
        let r = Series::connect(NU, p.clone(), &ConnectOptions { stiffness: Some(doppio_fringe::whole::Stiffness { walk: f64::to_radians(wk), scatter: f64::to_radians(sc) }), ..Default::default() });
        println!("walk {wk} scatter {sc}: {:?}", r.whole.unwrap().gaps.iter().flatten().map(|d| (d.link, d.turns, d.margin.round())).collect::<Vec<_>>()); }
}
