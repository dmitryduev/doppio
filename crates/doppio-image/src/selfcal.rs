//! A phase per antenna and scan from a first sky estimate. The gain convention
//! is V_ab = g_a conj(g_b) M_ab. For fixed neighbors, the least-squares update
//! of g_a on the unit circle is the direction of sum_b w V_ab conj(M_ab) g_b.
//! Fixing one phase per scan removes the arbitrary common rotation.
//!
//! A phase is solved where the model gives the antenna a signal-to-noise ratio of [`MIN_SNR`] in
//! the scan. Data without a source would otherwise make one: every phase that follows the noise
//! turns some of it into the shape of the model.

use std::collections::{BTreeMap, BTreeSet};

use doppio_core::{Error, Result};

use crate::{Complex, Noise, VisSet};

/// Signal-to-noise ratio of an antenna in a scan, over its baselines, that a phase needs: an error
/// of a third of a radian.
pub const MIN_SNR: f64 = 3.0;

/// Phase of the instrumental gain relative to the lowest antenna number in a scan.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Phase {
    pub scan: u32,
    pub antenna: u16,
    pub reference: u16,
    pub radians: f64,
}

type Edges = BTreeMap<(u16, u16), Complex<f64>>;

type Gains = BTreeMap<u16, Complex<f64>>;

/// Drop the antennas with fewer than two baselines, and with `power` (the squared signal-to-noise
/// ratio of each baseline) those below [`MIN_SNR`], until every antenna left has what it needs;
/// then the largest connected part.
fn solvable(edges: &Edges, power: Option<&BTreeMap<(u16, u16), f64>>) -> BTreeSet<u16> {
    let mut active: BTreeSet<u16> = edges.keys().flat_map(|&(a, b)| [a, b]).collect();
    let linked = |&(a, b): &(u16, u16), active: &BTreeSet<u16>| active.contains(&a) && active.contains(&b);
    loop {
        let weakest = active
            .iter()
            .map(|&a| {
                let of = edges.keys().filter(|e| (e.0 == a || e.1 == a) && linked(e, &active));
                let (count, sum) = of.fold((0, 0.), |(n, s), e| (n + 1, s + power.map_or(f64::INFINITY, |p| p[e])));
                (if count < 2 { 0. } else { sum }, a)
            })
            .min_by(|x, y| x.0.total_cmp(&y.0));
        match weakest {
            Some((snr2, a)) if snr2 < MIN_SNR * MIN_SNR => active.remove(&a),
            _ => break,
        };
    }
    let mut largest = BTreeSet::new();
    while let Some(&start) = active.first() {
        let mut part = BTreeSet::new();
        let mut stack = vec![start];
        while let Some(a) = stack.pop() {
            if active.remove(&a) {
                part.insert(a);
                stack.extend(edges.keys().filter(|e| e.0 == a).map(|e| e.1).filter(|b| active.contains(b)));
                stack.extend(edges.keys().filter(|e| e.1 == a).map(|e| e.0).filter(|b| active.contains(b)));
            }
        }
        if part.len() > largest.len() {
            largest = part;
        }
    }
    largest
}

/// The gains of `antennas`; `None` without a stable solution.
fn solve(edges: &Edges, antennas: &BTreeSet<u16>) -> Option<Gains> {
    let mut neighbors = BTreeMap::<u16, Vec<_>>::new();
    for (&(a, b), &value) in edges {
        if antennas.contains(&a) && antennas.contains(&b) {
            neighbors.entry(a).or_default().push((b, value));
            neighbors.entry(b).or_default().push((a, value.conj()));
        }
    }
    let reference = *neighbors.keys().next()?;
    let mut gains: Gains = neighbors.keys().map(|&a| (a, Complex::new(1., 0.))).collect();
    for _ in 0..500 {
        let mut change: f64 = 0.;
        for (&a, links) in &neighbors {
            let z: Complex<f64> = links.iter().map(|&(b, w)| w * gains[&b]).sum();
            let norm = z.norm();
            if !norm.is_finite() || norm == 0. {
                return None;
            }
            let next = z / norm;
            change = change.max((next - gains[&a]).norm());
            gains.insert(a, next);
        }
        if change < 1e-9 {
            let common = gains[&reference].conj();
            gains.values_mut().for_each(|g| *g *= common);
            return Some(gains);
        }
    }
    None
}

/// The data with the phases of the model, the phases, and what to know of them.
pub(crate) type Calibrated = (VisSet, Vec<Phase>, Vec<String>);

/// Solve and remove the phases. The inner error is the reason why the data do not allow it.
pub(crate) fn calibrate(
    vis: &VisSet,
    prediction: &[Complex<f64>],
    significant: bool,
    noise: &Noise,
) -> Result<std::result::Result<Calibrated, String>> {
    let mut scans = BTreeMap::<u32, (Edges, BTreeMap<(u16, u16), f64>)>::new();
    for (i, &m) in prediction.iter().enumerate() {
        let (a, b) = vis.baseline[i];
        if a == b {
            return Err(Error::Missing(
                "self-calibration requires antenna1 and antenna2 for cross-correlations".into(),
            ));
        }
        let z = vis.vis[i] * m.conj() * vis.weight[i];
        let (edges, power) = scans.entry(vis.scan[i]).or_default();
        let pair = (a.min(b), a.max(b));
        *edges.entry(pair).or_default() += if a < b { z } else { z.conj() };
        *power.entry(pair).or_default() += m.norm_sqr() * vis.weight[i] / noise.scale.powi(2);
    }
    if scans.values().all(|(edges, _)| solvable(edges, None).is_empty()) {
        return Err(Error::Missing(
            "self-calibration needs a scan with a connected array and at least two baselines per antenna".into(),
        ));
    }
    if !significant || prediction.iter().all(|m| m.norm_sqr() == 0.) {
        return Ok(Err(format!(
            "the first image has no peak in its model above {:.1} times the thermal noise, which noise alone reaches \
             in {} % of maps of this field",
            noise.factor,
            crate::noise::FALSE_ALARM * 100.
        )));
    }
    // The first model lacks flux: CLEAN stops early, and station phases take from the peak. The mean
    // squared amplitude of the data does not depend on phases: what it surely holds counts.
    let (power, error) = mean_power(vis, &vis.weight, noise, prediction);
    let total: f64 = vis.weight.iter().sum();
    let modeled = prediction.iter().zip(&vis.weight).map(|(m, w)| w * m.norm_sqr()).sum::<f64>() / total;
    let lack = ((power - 2. * error) / modeled).max(1.);
    let (mut phases, mut gains) = (Vec::new(), BTreeMap::new());
    let (mut asked, mut largest) = (0, 0);
    for (&scan, (edges, power)) in scans.iter_mut() {
        power.values_mut().for_each(|p| *p *= lack);
        asked += edges.keys().flat_map(|&(a, b)| [a, b]).collect::<BTreeSet<_>>().len();
        let antennas = solvable(edges, Some(power));
        let Some(solution) = solve(edges, &antennas) else { continue };
        let reference = *solution.keys().next().unwrap();
        for (&antenna, &g) in &solution {
            phases.push(Phase { scan, antenna, reference, radians: g.arg() });
        }
        largest = largest.max(solution.len());
        gains.insert(scan, solution);
    }
    if phases.is_empty() {
        return Ok(Err(format!(
            "in no scan do three antennas have the signal-to-noise ratio of {MIN_SNR} that a phase needs"
        )));
    }
    let mut warnings = Vec::new();
    if phases.len() < asked {
        warnings.push(format!(
            "Phase self-calibration skipped {} of {asked} antenna phases ({} of {} scans entirely): signal-to-noise \
             ratio below {MIN_SNR}, or fewer than two baselines. Baselines to those antennas keep their original phases.",
            asked - phases.len(),
            scans.len() - gains.len(),
            scans.len()
        ));
    }
    if largest == 3 {
        warnings.push(
            "Phase self-calibration of three antennas leaves one closure phase per scan to test the model: the image \
             takes the shape of the first model whether it is right or not."
                .into(),
        );
    }
    let mut corrected = vis.clone();
    for (i, v) in corrected.vis.iter_mut().enumerate() {
        let (a, b) = vis.baseline[i];
        if let Some((ga, gb)) = gains.get(&vis.scan[i]).and_then(|gain| Some((gain.get(&a)?, gain.get(&b)?))) {
            *v *= ga.conj() * gb;
        }
    }
    Ok(Ok((corrected, phases, warnings)))
}

/// The weighted mean of the squared amplitude [Jy²] without the noise, and its error. The product
/// of successive samples has no noise in its mean, whatever the weights say of it; `model` takes
/// out how far the source turns between them. Without such pairs the noise that the weights
/// predict is subtracted.
fn mean_power(vis: &VisSet, weight: &[f64], noise: &Noise, model: &[Complex<f64>]) -> (f64, f64) {
    let variance = |i: usize| noise.scale.powi(2) / vis.weight[i];
    let (mut total, mut power, mut error) = (0., 0., 0.);
    let pairs = crate::noise::successive(vis);
    for &(i, j) in &pairs {
        let w = (weight[i] * weight[j]).sqrt();
        let turn = model[j] * model[i].conj();
        let turn = if turn.norm() > 0. { turn / turn.norm() } else { Complex::new(1., 0.) };
        total += w;
        power += w * (vis.vis[i] * vis.vis[j].conj() * turn).re;
        // a sample is in two pairs: twice the variance of independent ones
        error += 2.
            * w
            * w
            * (2. * variance(i) * variance(j)
                + vis.vis[i].norm_sqr() * variance(j)
                + vis.vis[j].norm_sqr() * variance(i));
    }
    if pairs.is_empty() {
        for (i, w) in weight.iter().enumerate() {
            let squared = vis.vis[i].norm_sqr();
            total += w;
            power += w * (squared - 2. * variance(i));
            error += w * w * 4. * variance(i) * (variance(i) + squared);
        }
    }
    (power / total, error.sqrt() / total)
}

/// The highest dirty peak [Jy/beam] that `vis` can give under any station phases. A peak is at
/// most the mean amplitude, so its square is at most the mean squared amplitude without the noise.
/// On top of that comes what the solved phases gain from the noise, about one `sigma^2` each
/// while they are well determined, four times the error of the mean, and 5 % for the peak between
/// pixels and a source that turns between samples.
pub(crate) fn ceiling(vis: &VisSet, weight: &[f64], noise: &Noise, model: &[Complex<f64>], phases: &[Phase]) -> f64 {
    let (power, error) = mean_power(vis, weight, noise, model);
    let solved = phases.iter().filter(|p| p.antenna != p.reference).count();
    1.05 * (power.max(0.) + solved as f64 * noise.sigma.powi(2) + 4. * error).sqrt()
}
