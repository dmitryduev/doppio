fn main() {
    let a = std::env::args().nth(1).unwrap_or_default(); let all = opt(Combine::All);
    use Kind::{Circular as Ci, Linear as Li}; use Mount::*;
    let names = ["AA", "BB", "CC", "DD", "EE", "FF", "GG", "HH", "II"];
    let named = |s: &Sim| Options { feeds: names.iter().zip(&s.kinds).map(|(n, m)| (n.to_string(), *m)).collect(), ..all.clone() };
    let both = |tag: &str, s: &Sim| { show(tag, &go(s, &all)); show(&format!("   {tag} NAMED"), &go(s, &named(s))); };
    if a == "detect" {
        for k in [[Li, Ci], [Ci, Li]] { for seed in 1..4 { let s = Sim { kinds: k.to_vec(), mounts: vec![AltAz, Equatorial], seed, ..Sim::new(2) }; both(&format!("2st {k:?} short seed {seed}"), &s); }
            let s = Sim { kinds: k.to_vec(), mounts: vec![AltAz, Equatorial], ..Sim::long(2, 4) }; both(&format!("2st {k:?} long"), &s); }
        for (k, m) in [([Li, Li, Ci], [Equatorial, Equatorial, AltAz]), ([Li, Li, Ci], [AltAz, AltAz, Equatorial]), ([Ci, Ci, Li], [AltAz, AltAz, Equatorial]), ([Li, Li, Ci], [AltAz, AltAz, AltAz])] {
            for seed in 1..3 { let s = Sim { kinds: k.to_vec(), mounts: m.to_vec(), seed, ..Sim::new(3) }; both(&format!("{k:?} {m:?} short seed {seed}"), &s); }
            let s = Sim { kinds: k.to_vec(), mounts: m.to_vec(), leak: vec![[C::from_polar(0.05, 1.0), C::from_polar(0.05, 2.0)], [C::from_polar(0.05, -1.0), C::from_polar(0.05, 0.3)], [C::from_polar(0.05, 2.7), C::from_polar(0.05, -2.0)]], ..Sim::new(3) }; both(&format!("{k:?} {m:?} short 5% leak"), &s);
            let s = Sim { kinds: k.to_vec(), mounts: m.to_vec(), ..Sim::long(3, 8) }; both(&format!("{k:?} {m:?} long"), &s);
        }
    }
    if a == "turned" {
        for t in [15.0, 30.0, 45.0, 60.0, 80.0] { for k in [[Li, Li, Li], [Li, Li, Ci]] { let r = |x: f64| x.to_radians();
            both(&format!("BB turned {t} {k:?} long"), &Sim { kinds: k.to_vec(), turned: vec![0.0, r(t), 0.0], ..Sim::long(3, 8) });
            both(&format!("BB turned {t} {k:?} short"), &Sim { kinds: k.to_vec(), turned: vec![0.0, r(t), 0.0], ..Sim::new(3) });
        } }
        both("AA -45, BB 45", &Sim { turned: vec![-0.785, 0.785, 0.0], ..Sim::long(3, 8) });
    }
    if a == "gain" { for g in [0.8, 0.5, 0.3] { for k in [[Li, Li, Li], [Li, Li, Ci]] {
        both(&format!("Y gain {g} at BB {k:?}"), &Sim { kinds: k.to_vec(), gain: vec![[1.0, 1.0], [1.0, g], [1.0, 1.0]], ..Sim::long(3, 8) });
        both(&format!("Y gain {g} at AA,BB {k:?}"), &Sim { kinds: k.to_vec(), gain: vec![[1.0, g], [1.0, g], [1.0, 1.0]], ..Sim::long(3, 8) }); } } }
    if a == "pol" { for k in [[Li, Li, Li], [Li, Li, Ci], [Li, Ci, Ci]] { for m in [0.1, 0.2, 0.24, 0.3, 0.4] { for ang in [0.0f64, 90.0] { let p = [m * ang.to_radians().cos(), m * ang.to_radians().sin()];
        show(&format!("pol {m} at {ang} {k:?} long"), &go(&Sim { kinds: k.to_vec(), pol: vec![[0.0; 2], [0.0; 2], [0.0; 2], p], ..Sim::long(3, 8) }, &all));
        show(&format!("     short"), &go(&Sim { kinds: k.to_vec(), pol: vec![[0.0; 2], [0.0; 2], [0.0; 2], p], ..Sim::new(3) }, &all)); } } }
        for k in [[Li, Li, Li], [Li, Li, Ci]] { show("target, check pol 0.3", &go(&Sim { kinds: k.to_vec(), pol: vec![[0.0; 2], [0.3, 0.0], [0.3, 0.0], [0.0; 2]], ..Sim::long(3, 8) }, &all)); } }
    if a == "xy" {
        for deg in [30.0f64, 90.0, 150.0, 200.0] { let mut s = Sim::new(3); let span = 3300.0; s.drift[1] = [0.0, deg.to_radians() / span]; both(&format!("BB X-Y drifts {deg} deg between the bright scans, LLL"), &s); s.kinds[2] = Ci; both("   LLC", &s); }
        for ns in [20.0, 60.0, 110.0, 200.0] { let mut s = Sim::long(3, 4); for b in 0..4 { s.elec[1][1][b][1] = ns * 1e-9; } both(&format!("BB Y delay {ns} ns, LLL"), &s); s.freq = vec![8.4e9, 8.5e9, 8.9e9, 9.0e9]; both("   gapped", &s); }
        for (st, f) in [(1, 1), (2, 0)] { both(&format!("station {st} feed {f} dead always"), &Sim { kill: Some((st, f, usize::MAX)), ..Sim::long(3, 4) }); for o in [0, 1] { both(&format!("station {st} feed {f} dead in bright scan {o}"), &Sim { kill: Some((st, f, o)), ..Sim::new(3) });
            both("  LLC", &Sim { kill: Some((st, f, o)), kinds: vec![Li, Li, Ci], ..Sim::new(3) }); } }
    }

    if a == "f56" {
        let p = |t: &str, o: &Out| { show(t, o); for n in o.notes.iter().filter(|n| n.contains("cross hand") || n.contains("linear")) { println!("     N {}", n.chars().take(420).collect::<String>()); } };
        let s = Sim { kill: Some((1, 1, usize::MAX)), ..Sim::long(3, 4) }; p("dead BB Y", &go(&s, &all)); p("dead BB Y NAMED", &go(&s, &named(&s)));
        let s = Sim { kill: Some((1, 1, usize::MAX)), ..Sim::new(3) }; p("dead BB Y short", &go(&s, &all)); p("dead BB Y short NAMED", &go(&s, &named(&s)));
        for deg in [0.0f64, 90.0, 150.0] { let mut s = Sim::new(3); s.drift[1] = [0.0, deg.to_radians() / 3300.0]; p(&format!("drift {deg} LLL"), &go(&s, &all)); p(&format!("drift {deg} LLL NAMED"), &go(&s, &named(&s))); }
        let s = Sim { pol: vec![[0.0; 2], [0.0; 2], [0.0; 2], [0.0, 0.2]], ..Sim::new(3) }; p("pol 0.2", &go(&s, &all)); p("pol 0.2 NAMED", &go(&s, &named(&s)));
    }
    if a == "hunt" {
        // random arrays, kinds, start; feeds as their mounts put them, no leakage, no polarization
        let n: u64 = std::env::args().nth(2).unwrap().parse().unwrap(); let single = std::env::args().nth(3).unwrap() == "1"; let force: Option<&str> = None; let _ = force;
        let blind = std::env::args().nth(4).unwrap_or_default();
        let res: Vec<(u64, Sim, Out, Out)> = (1..=n).into_par_iter().filter_map(|k| { let mut r = R(k * 104729); let ns = 3 + (r.u() * 2.0) as usize; let mut s = Sim::new(ns);
            for q in 0..ns { s.mounts[q] = [AltAz, AltAz, Equatorial, XyEast][(r.u() * 4.0) as usize]; s.kinds[q] = if blind == "L" || r.u() < 0.6 { Li } else { Ci }; s.place[q].0 += 6.0 * (r.u() - 0.5); s.place[q].1 += 6.0 * (r.u() - 0.5); }
            if s.kinds.iter().all(|k| *k == Ci) { return None }
            s.lst0_deg += 100.0 * (r.u() - 0.5); s.seed = k; if single { s.schedule.pop(); s.schedule.pop(); s.schedule.push(0); } s.sources[3].ra += 0.3 * (r.u() - 0.5); s.sources[3].dec += 0.5 * (r.u() - 0.5);
            if let (Some(only), Some(out)) = (std::env::args().nth(5), std::env::args().nth(6)) { if k.to_string() == only { let (t, p, _) = s.make(); std::fs::write(out, doppio::doppio_io::idi::write_products(&t, &p)).unwrap(); } } let o = go(&s, &all); let m = go(&s, &named(&s)); Some((k, s, o, m)) }).collect();
        let mut why = std::collections::BTreeMap::new(); for (k, _, o, m) in &res { if let (Some(e), None) = (&o.err, &m.err) { let key = if e.contains("were made into circular hands: on") { format!("after making {}", e.split("linear ones (").nth(1).unwrap().split(')').next().unwrap()) } else { e.chars().take(120).collect() }; let q = why.entry(key).or_insert((0, vec![])); q.0 += 1; q.1.push(*k); } } for (k, v) in &why { println!("REF {} x {k} {:?}", v.0, &v.1[..v.1.len().min(5)]); }
        if let Some(only) = std::env::args().nth(5) { for (k, s, o, m) in &res { if k.to_string() == only { println!("place {:?} mounts {:?} kinds {:?} lst {:.2} bright ra {:.3} dec {:.3}", s.place, s.mounts, s.kinds, s.lst0_deg, s.sources[3].ra, s.sources[3].dec); show("auto", o); for n in &o.notes { println!("  N {}", n.chars().take(300).collect::<String>()); } show("named", m); } } return }
        let truth = |s: &Sim| s.kinds.iter().map(|k| if *k == Li { 'L' } else { 'C' }).collect::<String>();
        let (mut ok, mut refused, mut wrong, mut wrong_silent, mut nr) = (0, 0, 0, 0, 0);
        for (k, s, o, m) in &res { if o.err.is_some() { refused += 1; if m.err.is_none() { nr += 1; } continue } let t = truth(s); let got = o.states.replace('T', "L"); if got == t { ok += 1; if !o.states.contains('T') || !o.warn.iter().any(|w| w.contains("quarter")) { let lo = o.amp.iter().cloned().fold(9.0, f64::min); if lo < 0.85 { println!("LOWAMP seed {k} truth {t} {:?}", s.mounts); show("   ", o); } } continue }
            wrong += 1; let heavy: Vec<&String> = o.warn.iter().filter(|w| !w.starts_with("the alignment of")).collect(); let big = o.pos.iter().map(|x| x.abs()).fold(0.0, f64::max);
            if heavy.is_empty() { wrong_silent += 1; }
            println!("{} seed {k} truth {t} got {} mounts {:?} amp {} max|pos z| {:.1} cross {:.2}->{:.2} outcomes {:?} coh {:?} warnings {} | named: {}", if heavy.is_empty() { "SILENT" } else { "warned" }, o.states, s.mounts, rng(&o.amp), big, o.cross.0, o.cross.1, o.outcomes, o.coh.iter().map(|c| (c * 100.0).round() / 100.0).collect::<Vec<_>>(), heavy.len(), m.err.clone().map_or(format!("{} amp {}", m.states, rng(&m.amp)), |e| e.chars().take(60).collect())); }
        println!("total {} right {ok} refused {refused} (of them fine when named {nr}) wrong {wrong}, silently {wrong_silent}", res.len());
    }

    if a == "mc" { let n: u64 = std::env::args().nth(2).unwrap().parse().unwrap();
        for k in [[Li, Li, Li], [Li, Li, Ci], [Li, Ci, Ci], [Ci, Ci, Ci]] {
            let s = Sim { kinds: k.to_vec(), ..Sim::new(3) }; mc(&format!("{k:?}"), n, &s, &named(&s));
            let mut b = s.clone(); b.sources[3].flux = 200.0; mc("   bright x27", n, &b, &named(&b));
            if k[0] == Li { for f in [2.0, 4.0] { for tw in [true, false] { let r = if k[1] == Li { [1.0, f] } else { [1.0, 1.0] }; let z = Sim { noise: vec![[1.0, f], r, [1.0, 1.0]], true_weights: tw, ..b.clone() }; mc(&format!("   bright, Y noise x{f} at AA (BB if linear), true weights {tw}"), n, &z, &named(&z)); } }
              let all4 = Sim { noise: vec![[1.0, 3.0]; 3], ..b.clone() }; mc("   bright, Y noise x3 at all", n, &all4, &named(&all4)); }
        } }

    if a == "leak" { // named kinds, random arrays, leakage and polarization within what the docs allow
        let n: u64 = std::env::args().nth(2).unwrap().parse().unwrap(); let lk: f64 = std::env::args().nth(3).unwrap().parse().unwrap(); let pl: f64 = std::env::args().nth(4).unwrap().parse().unwrap(); let mix = std::env::args().nth(5).unwrap() == "x";
        let res: Vec<(u64, Sim, Out)> = (1..=n).into_par_iter().filter_map(|k| { let mut r = R(k * 15485863); let ns = 3; let mut s = Sim::new(ns);
            for q in 0..ns { s.mounts[q] = [AltAz, AltAz, Equatorial, XyEast][(r.u() * 4.0) as usize]; if mix && r.u() < 0.4 { s.kinds[q] = Ci; } s.place[q].0 += 6.0 * (r.u() - 0.5); s.place[q].1 += 6.0 * (r.u() - 0.5); s.leak[q] = [C::from_polar(lk, TAU * r.u()), C::from_polar(lk, TAU * r.u())]; }
            if s.kinds.iter().all(|k| *k == Ci) { return None } let p = TAU * r.u(); s.pol[3] = [pl * p.cos(), pl * p.sin()];
            s.lst0_deg += 100.0 * (r.u() - 0.5); s.seed = k; s.sigma /= 3.0; s.sources[3].ra += 0.3 * (r.u() - 0.5); s.sources[3].dec += 0.5 * (r.u() - 0.5);
            if let Some(only) = std::env::args().nth(6) { if k.to_string() != only { return None } } let o = go(&s, &named(&s)); if std::env::args().nth(6).is_some() { println!("place {:?} lst {:.1} bright {:.3} {:.3} amps {:?}", s.place, s.lst0_deg, s.sources[3].ra, s.sources[3].dec, o.amp.iter().map(|x| (x * 100.0).round() / 100.0).collect::<Vec<_>>()); show("named", &o); let c = Sim { kinds: vec![Ci; 3], ..s.clone() }; let q = go(&c, &all); println!("circular twin amps {:?}", q.amp.iter().map(|x| (x * 100.0).round() / 100.0).collect::<Vec<_>>()); } Some((k, s, o)) }).collect();
        let (mut refd, mut flip, mut fsil, mut worst, mut low) = (0, 0, 0, vec![], vec![]);
        for (k, s, o) in &res { if o.err.is_some() { refd += 1; continue } let m = o.xy.iter().map(|x| x[0].abs().to_degrees()).fold(0.0, f64::max); worst.push(m); let lo = o.amp.iter().cloned().fold(9.0, f64::min); low.push(lo);
            let heavy = o.warn.iter().filter(|w| !w.starts_with("the alignment of")).count(); if m > 90.0 { flip += 1; } if (m > 40.0 || lo < 0.85) && heavy == 0 { fsil += 1; if fsil < 7 { println!("silent seed {k} {:?} {:?} {} xy err {} amp {} pos z {:?} cross {:.2}", s.mounts, s.kinds, o.states, rng(&o.xy.iter().map(|x| x[0].to_degrees()).collect::<Vec<_>>()), rng(&o.amp), o.pos.iter().map(|x| (x * 10.0).round() / 10.0).collect::<Vec<_>>(), o.cross.1); } } }
        println!("leak {lk} pol {pl} mix {mix}: runs {} refused {refd}; some X-Y error > 90 deg in {flip}; no warning though X-Y > 40 deg off or amp < 0.85: {fsil}; worst X-Y err per run {}; least amp per run {}", res.len(), rng(&worst), rng(&low));
    }
    if a == "big" { let n: u64 = std::env::args().nth(2).unwrap().parse().unwrap(); let pat: Vec<Vec<Kind>> = vec![vec![Li; 8], [vec![Li; 6], vec![Ci; 2]].concat(), [vec![Li; 4], vec![Ci; 4]].concat(), [vec![Li; 2], vec![Ci; 6]].concat(), [vec![Li; 1], vec![Ci; 7]].concat()];
        for eq in [false, true] { for p in &pat { let out: Vec<(Sim, Out)> = (1..=n).into_par_iter().map(|k| { let mut r = R(k * 32452843); let mut s = Sim::new(8); s.kinds = p.clone(); s.sources[3].dwell = 180.0; s.schedule = vec![3, 0, 1, 0, 2, 0, 1, 0, 2, 0]; s.seed = k; s.lst0_deg += 60.0 * (r.u() - 0.5); for q in 0..8 { s.mounts[q] = if eq && p[q] == Li { Equatorial } else { [AltAz, AltAz, AltAz, Equatorial, XyEast][(r.u() * 5.0) as usize] }; } let o = go(&s, &all); (s, o) }).collect();
            let truth: String = p.iter().map(|k| if *k == Li { 'L' } else { 'C' }).collect(); let mut m = std::collections::BTreeMap::new();
            for (_, o) in &out { let key = match &o.err { Some(e) => format!("REFUSED {}", e.chars().take(75).collect::<String>()), None => { let g = o.states.replace('T', "L"); if g == truth { "right".into() } else { format!("wrong {g}{}", if o.warn.iter().any(|w| !w.starts_with("the alignment")) { "" } else { " SILENT" }) } } }; let e = m.entry(key).or_insert((0, 9.0f64)); e.0 += 1; e.1 = e.1.min(o.amp.iter().cloned().fold(9.0, f64::min)); }
            println!("8 st {truth} linear mounts all equatorial {eq}: (count, least amp) {m:?}"); } } }

    if a == "files" { let out = std::env::args().nth(2).unwrap(); use doppio::doppio_io::idi; let w = |n: &str, t: &Idi, p: &[Visibilities]| std::fs::write(format!("{out}/{n}.fits"), idi::write_products(t, p)).unwrap();
        let s = Sim::new(3); let (mut t, p, _) = s.make(); w("circ_labels", &t, &p); t.feeds = (1..4).map(|k| (k, ['X', 'Y'])).collect(); w("circ_labels_poltya_x", &t, &p); t.feeds = (1..4).map(|k| (k, ['R', 'L'])).collect(); w("circ_labels_poltya_r", &t, &p);
        t.feeds.clear(); t.stokes = vec![-1, -2]; w("circ_labels_nocross", &t, &p[..2]);
        let s = Sim { linear_labels: true, ..Sim::new(3) }; let (mut t, p, _) = s.make(); w("xx_labels", &t, &p); t.feeds = vec![(1, ['X', 'Y']), (2, ['X', 'Y']), (3, ['R', 'L'])]; let s = Sim { linear_labels: true, kinds: vec![Li, Li, Ci], ..Sim::new(3) }; let p2 = s.make().1; w("xx_labels_mixed_poltya", &t, &p2); let _ = p; }

    if a == "last" {
        // zero-noise-ish mirror and half-turn checks, and one array of two linear stations 45 deg apart: linear + linear or linear + circular?
        for (t, m) in [("Y ahead by a further half turn at BB", 1.0)] { let mut s = Sim::long(3, 4); for b in 0..4 { s.elec[1][1][b][0] += PI * m; } show(t, &go(&s, &all)); }
        for seed in 1..=6 { let s = Sim { seed, turned: vec![0.0, 0.785, 0.0], ..Sim::new(3) }; let mut s1 = s.clone(); s1.schedule.pop(); s1.schedule.pop(); s1.schedule.push(0); show("BB 45 on, one bright scan", &go(&s1, &all)); }
        // two stations, one bright scan: which of the two is linear?
        let n = 60; for k in [[Li, Ci], [Ci, Li], [Li, Li]] { let out: Vec<(Out, Out)> = (1..=n).into_par_iter().map(|q| { let mut r = R(q * 7907); let mut s = Sim { kinds: k.to_vec(), seed: q, mounts: vec![AltAz, Equatorial], ..Sim::new(2) }; s.lst0_deg += 100.0 * (r.u() - 0.5); s.schedule = vec![3, 0, 2, 0, 1, 0, 2, 0, 1, 0]; (go(&s, &all), go(&s, &named(&s))) }).collect();
            let mut m = std::collections::BTreeMap::new(); for (o, _) in &out { let sil = o.warn.iter().all(|w| w.starts_with("the alignment")); *m.entry((o.err.as_ref().map_or(o.states.clone(), |_| "REFUSED".into()), sil)).or_insert(0) += 1; }
            let wrong: Vec<f64> = out.iter().filter(|(o, _)| o.err.is_none() && o.states.replace('T', "L") != k.iter().map(|k| if *k == Li { 'L' } else { 'C' }).collect::<String>()).flat_map(|(o, _)| o.amp.clone()).collect(); let nm: Vec<f64> = out.iter().flat_map(|(_, o)| o.amp.clone()).collect();
            println!("2 stations {k:?}, one bright scan, 60 runs, (states, no warning) {m:?}; check amp of the wrong ones {}; all when named {}", rng(&wrong), rng(&nm)); }
    }
}
