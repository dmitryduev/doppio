//! A phase per antenna and scan from a first sky estimate. The gain convention
//! is V_ab = g_a conj(g_b) M_ab. For fixed neighbors, the least-squares update
//! of g_a on the unit circle is the direction of sum_b w V_ab conj(M_ab) g_b.
//! Fixing one phase per scan removes the arbitrary common rotation.

use std::collections::{BTreeMap, BTreeSet};

use doppio_core::{Error, Result};

use crate::{Complex, VisSet};

/// Phase of the instrumental gain relative to the lowest antenna number in a scan.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Phase {
    pub scan: u32,
    pub antenna: u16,
    pub reference: u16,
    pub radians: f64,
}

type Edges = BTreeMap<(u16, u16), Complex<f64>>;

fn solve(scan: u32, edges: Edges) -> Result<BTreeMap<u16, Complex<f64>>> {
    let mut neighbors = BTreeMap::<u16, Vec<_>>::new();
    for ((a, b), value) in edges {
        if value.norm() > 0. && value.norm().is_finite() {
            neighbors.entry(a).or_default().push((b, value));
            neighbors.entry(b).or_default().push((a, value.conj()));
        }
    }
    let missing = || {
        Error::Missing(format!(
            "self-calibration scan {scan}: need a coherent model and a connected array with at least two baselines per antenna"
        ))
    };
    let reference = *neighbors.keys().next().ok_or_else(missing)?;
    if neighbors.values().any(|n| n.len() < 2) {
        return Err(missing());
    }
    let mut stack = vec![reference];
    let mut seen = BTreeSet::new();
    while let Some(a) = stack.pop() {
        if seen.insert(a) {
            stack.extend(neighbors[&a].iter().map(|&(b, _)| b));
        }
    }
    if seen.len() != neighbors.len() {
        return Err(missing());
    }
    let mut gains: BTreeMap<_, _> = neighbors.keys().map(|&a| (a, Complex::new(1., 0.))).collect();
    for _ in 0..500 {
        let mut change: f64 = 0.;
        for (&a, links) in &neighbors {
            let z: Complex<f64> = links.iter().map(|&(b, w)| w * gains[&b]).sum();
            let norm = z.norm();
            if !norm.is_finite() || norm == 0. {
                return Err(missing());
            }
            let next = z / norm;
            change = change.max((next - gains[&a]).norm());
            gains.insert(a, next);
        }
        if change < 1e-9 {
            let common = gains[&reference].conj();
            gains.values_mut().for_each(|g| *g *= common);
            return Ok(gains);
        }
    }
    Err(Error::Convergence(format!("self-calibration scan {scan}: no stable phase solution")))
}

pub(crate) fn calibrate(vis: &VisSet, prediction: &[Complex<f64>]) -> Result<(VisSet, Vec<Phase>)> {
    let mut scans = BTreeMap::<u32, Edges>::new();
    for (i, &m) in prediction.iter().enumerate() {
        let (a, b) = vis.baseline[i];
        if a == b {
            return Err(Error::Missing(
                "self-calibration requires antenna1 and antenna2 for cross-correlations".into(),
            ));
        }
        let z = vis.vis[i] * m.conj() * vis.weight[i];
        let edges = scans.entry(vis.scan[i]).or_default();
        *edges.entry((a.min(b), a.max(b))).or_default() += if a < b { z } else { z.conj() };
    }
    let mut phases = Vec::new();
    let mut gains = BTreeMap::new();
    for (scan, edges) in scans {
        let solution = solve(scan, edges)?;
        let reference = *solution.keys().next().unwrap();
        for (&antenna, &g) in &solution {
            phases.push(Phase { scan, antenna, reference, radians: g.arg() });
        }
        gains.insert(scan, solution);
    }
    let mut corrected = vis.clone();
    for (i, v) in corrected.vis.iter_mut().enumerate() {
        let (a, b) = vis.baseline[i];
        let gain = &gains[&vis.scan[i]];
        let (Some(ga), Some(gb)) = (gain.get(&a), gain.get(&b)) else {
            return Err(Error::Missing("self-calibration cannot constrain every antenna".into()));
        };
        *v *= ga.conj() * gb;
    }
    Ok((corrected, phases))
}
