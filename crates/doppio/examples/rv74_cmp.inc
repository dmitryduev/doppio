/// 4 stations, weak calibrator, a run of about 100 minutes
fn base() -> Sim {
    let mut s = Sim::new(4); s.place = vec![(36.0, -106.0), (28.5, -16.0), (40.0, -90.0), (-23.0, -68.0)];
    s.mounts = vec![Mount::AltAz; 4]; s.lst0_deg = 150.0 + 70.0 - 20.0; s.integration = 10.0;
    s.schedule = [&[3][..], &[0, 1, 0, 2].repeat(6), &[0, 3]].concat(); s.sources[3].dwell = 120.0; s.sigma *= 1.2; s
}
fn tone(mut s: Sim, v: f64) -> Sim { s.line[1] = Some((1, 5)); s.circ[1] = v; s.sources[1].flux = 1.0; s }
/// a random run: array, mounts, hour angle, electronics
fn random(k: u64, weak: f64) -> (Sim, R) {
    let mut r = R(k * 104729 + 7); let ns = 3 + (r.u() * 3.0) as usize; let mut s = base(); let m = [Mount::AltAz, Mount::AltAz, Mount::Equatorial, Mount::XyEast, Mount::NasmythLeft];
    s.place = (0..ns).map(|q| { let c = [(36.0, -106.0), (28.5, -16.0), (40.0, -90.0), (18.0, -66.0), (48.0, -119.0)][q]; (c.0 + 6.0 * (r.u() - 0.5), c.1 + 6.0 * (r.u() - 0.5)) }).collect(); s.mounts = (0..ns).map(|_| m[(r.u() * 5.0) as usize]).collect(); s.kinds = vec![Kind::Linear; ns];
    s.noise = vec![[1.0; 2]; ns]; s.gain = vec![[1.0; 2]; ns]; s.leak = vec![[C::new(0.0, 0.0); 2]; ns]; s.turned = vec![0.0; ns]; s.drift = vec![[0.0; 2]; ns];
    s.elec = (0..ns).map(|_| (0..2).map(|_| (0..4).map(|_| [TAU * r.u() - PI, 8e-9 * (r.u() - 0.5)]).collect()).collect()).collect();
    s.sources[1].offset = [0.2 * MAS, -0.1 * MAS]; s.lst0_deg += 80.0 * (r.u() - 0.5); s.seed = k; s.sigma *= weak; s.sources[3].flux = 7.4 * weak; (s, r)
}

fn main() {
    if std::env::args().nth(1).unwrap() == "rfi" { for (amp, nc) in [(1.0f32, 8usize), (3.0, 8), (4.0, 8), (5.0, 8), (4.0, 32)] { for align in [None, Some("BRIGHT".to_string())] { let mut s = Sim { seed: 1, ..base() }; s.sources[1].offset = [0.2 * MAS, -0.1 * MAS]; s.chans = nc; s.width = 32e6 / nc as f64; let mut d = s.data(); let id = d.sources.iter().find(|x| x.name == "BRIGHT").unwrap().id; let nc = d.n_chan; let nb = d.bands.len(); for row in 0..d.rows() { if d.source[row] != id { continue } for h in 0..2 { let at = ((row * 2 + h) * nb + 2) * nc + 3; d.vis[at] = d.vis[at] * amp; d.cross[at] = d.cross[at] * amp; } }
        for named in [true, false] { let o = Options { align: align.clone(), feeds: if named { ["AA", "BB", "CC", "DD"].map(|n| (n.to_string(), Kind::Linear)).to_vec() } else { vec![] }, ..opt(Combine::All) }; println!("x{amp} in 1 of {nc} channels of 1 band of BRIGHT, --align {align:?}, --feeds given {named}: {}", match phaseref::calibrate(&d, &o) { Ok(r) => format!("made; coherence {:?}", r.coherence.iter().map(|c| c.figure).collect::<Vec<_>>()), Err(e) => format!("REFUSED {}", e.to_string().chars().take(700).collect::<String>()) }); } } } return }
let n: u64 = std::env::args().nth(1).unwrap().parse().unwrap(); let names = ["AA", "BB", "CC", "DD", "EE", "FF", "GG", "HH", "II"];
  let cases: Vec<(&str, usize)> = vec![("plain", 0), ("mount wrong", 1), ("feed 45 deg", 2), ("circular named linear", 3), ("all circular", 4), ("linear+circular", 5), ("bright in another state, Y", 6), ("weak 2.5 plain", 7), ("source polarized 0.1", 8), ("auto kinds", 9), ("wander 190 deg weak 2.5", 10), ("Y steps mid", 11)];
  for (tag, f) in cases { let mut v: Vec<(u64, String)> = (1..=n).into_par_iter().map(|k| { let (mut s, mut r) = random(k, if f == 7 || f == 10 { 2.5 } else { 1.0 }); let ns = s.kinds.len(); let mut mounts = vec![]; let mut feeds: Vec<(String, Kind)> = (0..ns).map(|q| (names[q].to_string(), Kind::Linear)).collect();
      match f { 1 => mounts = vec![("BB".to_string(), if s.mounts[1] == Mount::AltAz { Mount::Equatorial } else { Mount::AltAz })], 2 => s.turned[1] = std::f64::consts::FRAC_PI_4, 3 => s.kinds[1] = Kind::Circular, 4 => { s.kinds = vec![Kind::Circular; ns]; feeds.clear() } 5 => { s.kinds[0] = Kind::Circular; feeds[0].1 = Kind::Circular } 6 => s.on = vec![(1, 1, 3, (0..4).map(|_| [TAU * r.u() - PI, 0.0]).collect())], 8 => for q in 0..4 { s.pol[q] = [0.1, 0.0]; }, 9 => feeds.clear(), 10 => s.bdrift = vec![(1, 1, vec![190f64.to_radians() / 3810.0; 4])], 11 => s.steps = vec![(1, 1, 2000.0, (0..4).map(|_| [TAU * r.u() - PI, 0.0]).collect())], _ => {} }
      let o = go(&s, &Options { mounts, feeds, ..opt(Combine::All) }); let h = o.warn.iter().filter(|w| !w.starts_with("the alignment of")).count(); let two = o.warn.iter().any(|w| w.contains("between the scans of two sources"));
      (k, match &o.err { Some(e) => format!("REFUSED {}", e.chars().take(110).collect::<String>()), None => format!("ok {} heavy {h} two {two} least amp {:.5} med {:.5} max|z| {:.3} pos {:?} coh {:?}", o.states, o.amp.iter().cloned().fold(9.0, f64::min), { let mut a = o.amp.clone(); a.sort_by(f64::total_cmp); a.get(a.len() / 2).copied().unwrap_or(0.0) }, o.pos.iter().map(|x| x.abs()).fold(0.0, f64::max), o.posraw, o.coh) }) }).collect(); v.sort(); for (k, l) in v { println!("{tag} | {k} | {l}"); } } }
