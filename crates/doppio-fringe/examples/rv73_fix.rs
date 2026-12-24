include!("rv73_gen.inc");
fn main() { let base = Spec { n: 12, cycle: 270.0, t: 60.0, sp: 9.0, atm: 0.0, under: 1.0, uneven: 0, accel: 0.0, jump: 0.0, bad: 0.0, alpha: 5.0 / 3.0 };
    for n in [8usize, 12, 24] { for under in [1.0, 1.5, 2.0, 2.5] { for fix in [false, true] { let s = Spec { n, under, ..base };
        let runs = 1200u64; let nt = 12;
        let v: Vec<[usize; 5]> = std::thread::scope(|sc| (0..nt).map(|t| sc.spawn(move || { let mut c = [0usize; 5]; let mut k = t; while k < runs { let (mut p, tr) = make(&s, k);
            let x: f64 = p.windows(2).map(|w| (w[1].rate - w[0].rate).powi(2) / (w[0].sigma_rate.powi(2) + w[1].sigma_rate.powi(2))).sum::<f64>() / (n - 1) as f64;
            if fix { let f = x.sqrt().max(1.0); p.iter_mut().for_each(|q| q.sigma_rate *= f); }
            let a = Series::connect(NU, p, &ConnectOptions::default()); let mut w = 0; for g in 0..n - 1 { c[0] += 1; if a.gaps[g].link == Link::Connected { c[1] += 1; w += (a.gaps[g].turns != tr[g + 1] - tr[g]) as usize; } }
            c[2] += w; c[3] += (w > 0) as usize; c[4] += (w == n - 1) as usize; k += nt; } c })).collect::<Vec<_>>().into_iter().map(|h| h.join().unwrap()).collect());
        let c = v.iter().fold([0; 5], |mut a, b| { for i in 0..5 { a[i] += b[i]; } a });
        println!("n {n} rate errors x{under} sigma_rate rescaled {fix}: gaps {} bridged {} wrong {} in {} runs of {runs} (every gap wrong in {})", c[0], c[1], c[2], c[3], c[4]); } } } }
