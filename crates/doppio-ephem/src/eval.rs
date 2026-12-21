//! Evaluators for SPK segment types 1, 2, 3, 8, 9, 12, 13, 18, 19, 21.
//!
//! Each takes the segment's doubles and a two-part epoch and returns the raw record
//! `[x, y, z, vx, vy, vz]` in the file's units (km, km/s) and frame. Layouts and window rules follow
//! the NAIF SPK Required Reading and the code is written from those descriptions. The one exception
//! is the difference-line recurrence of types 1 and 21, which the Required Reading does not spell
//! out: it re-expresses the algorithm of NAIF's SPICELIB routines SPKE01 and SPKE21 (F. Krogh's
//! modified divided differences as used by JPL's DPTRAJ integrator). SPICE is the work of NAIF at
//! JPL (Acton 1996, Planet. Space Sci. 44, 65; Acton et al. 2018, Planet. Space Sci. 150, 9); what
//! NAIF's rules say about its code is recorded in `REFERENCES.md` at the root of the repository.

use doppio_core::interp;
use doppio_core::{Error, Result};

use crate::neville::{self, MAX_NODES};

/// TDB seconds past J2000 in two parts (exact whole seconds at 0h + seconds of day). Differences
/// against file epochs are formed as `(whole - t) + frac`, which keeps ~1e-11 s where a single
/// f64 of seconds past J2000 has 6e-8 s.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Et {
    pub whole: f64,
    pub frac: f64,
}

impl Et {
    /// Collapsed to one f64: only for locating records, never for interpolation arguments.
    pub fn approx(self) -> f64 {
        self.whole + self.frac
    }
    /// Seconds elapsed since the file epoch `t`.
    pub fn since(self, t: f64) -> f64 {
        (self.whole - t) + self.frac
    }
}

fn corrupt(detail: &str) -> Error {
    Error::parse("SPK segment", detail)
}

/// A non-negative integer stored as a double in a segment trailer.
fn count(x: f64) -> Result<usize> {
    if (0.0..1e9).contains(&x) && x.fract() == 0.0 {
        Ok(x as usize)
    } else {
        Err(corrupt("bad count in the segment trailer"))
    }
}

/// Types 2 (position coefficients, velocity by differentiation) and 3 (position and velocity coefficients).
/// Body: N records `[MID, RADIUS, coefficient sets]`; trailer `INIT, INTLEN, RSIZE, N`.
pub(crate) fn chebyshev(seg: &[f64], et: Et, own_velocity: bool) -> Result<[f64; 6]> {
    let len = seg.len();
    if len < 4 {
        return Err(corrupt("Chebyshev segment shorter than its trailer"));
    }
    let (init, intlen) = (seg[len - 4], seg[len - 3]);
    let (rsize, n) = (count(seg[len - 2])?, count(seg[len - 1])?);
    let sets = if own_velocity { 6 } else { 3 };
    if n == 0 || rsize < 2 + sets || (rsize - 2) % sets != 0 || n * rsize + 4 > len || intlen.is_nan() || intlen <= 0.0
    {
        return Err(corrupt("inconsistent Chebyshev trailer"));
    }
    let ncoef = (rsize - 2) / sets;
    let i = ((et.since(init) / intlen).floor().max(0.0) as usize).min(n - 1);
    let rec = &seg[i * rsize..][..rsize];
    let (mid, radius) = (rec[0], rec[1]);
    let tau = et.since(mid) / radius;
    let mut out = [0.0; 6];
    for c in 0..3 {
        let (p, dp) = interp::chebyshev(&rec[2 + c * ncoef..][..ncoef], tau);
        out[c] = p;
        out[3 + c] =
            if own_velocity { interp::chebyshev(&rec[2 + (3 + c) * ncoef..][..ncoef], tau).0 } else { dp / radius };
    }
    Ok(out)
}

/// Interpolate a window of 6-double states: Lagrange on each component, or Hermite on
/// (position, velocity) with the velocity taken as the derivative of the position polynomial.
fn interp_states(states: &[f64], xs: &[f64], x: f64, hermite: bool) -> Result<[f64; 6]> {
    let s = |c: usize| move |i: usize| states[6 * i + c];
    let mut out = [0.0; 6];
    if hermite {
        for c in 0..3 {
            (out[c], out[3 + c]) = neville::hermite(xs, s(c), s(3 + c), x)?;
        }
    } else {
        for (c, o) in out.iter_mut().enumerate() {
            *o = neville::lagrange(xs, s(c), x)?.0;
        }
    }
    Ok(out)
}

/// First node (0-based) of the full-size window of `w` nodes "centered" on the request, shifted (not
/// truncated) at the segment ends (types 8, 9, 12, 13). `low` is the last node at or before the
/// request; for odd `w` the caller passes the node nearest to the request instead.
fn shifted_window(center: usize, w: usize, n: usize) -> usize {
    center.saturating_sub((w - 1) / 2).min(n - w)
}

/// Types 8 (Lagrange) and 12 (Hermite): N equally spaced states; trailer
/// `epoch of first state, step, degree (type 8) | window size - 1 (type 12), N`.
pub(crate) fn equal_step(seg: &[f64], et: Et, hermite: bool) -> Result<[f64; 6]> {
    let len = seg.len();
    if len < 4 {
        return Err(corrupt("discrete segment shorter than its trailer"));
    }
    let (t0, step) = (seg[len - 4], seg[len - 3]);
    let (w, n) = (count(seg[len - 2])? + 1, count(seg[len - 1])?);
    if n < w || w > MAX_NODES || 6 * n + 4 > len || step.is_nan() || step <= 0.0 {
        return Err(corrupt("inconsistent type 8/12 trailer"));
    }
    let x = et.since(t0);
    let u = x / step;
    let center = if w % 2 == 0 { u.floor() } else { u.round() }.clamp(0.0, (n - 1) as f64) as usize;
    let first = shifted_window(center, w, n);
    let mut xs = [0.0; MAX_NODES];
    for (k, node) in xs[..w].iter_mut().enumerate() {
        *node = (first + k) as f64 * step;
    }
    interp_states(&seg[6 * first..][..6 * w], &xs[..w], x, hermite)
}

/// Types 9 (Lagrange) and 13 (Hermite): N states, N epochs, an epoch directory; trailer
/// `degree (type 9) | window size - 1 (type 13), N`.
pub(crate) fn unequal_step(seg: &[f64], et: Et, hermite: bool) -> Result<[f64; 6]> {
    let len = seg.len();
    if len < 2 {
        return Err(corrupt("discrete segment shorter than its trailer"));
    }
    let (w, n) = (count(seg[len - 2])? + 1, count(seg[len - 1])?);
    if n < w || w > MAX_NODES || 7 * n + 2 > len {
        return Err(corrupt("inconsistent type 9/13 trailer"));
    }
    let epochs = &seg[6 * n..7 * n];
    let t = et.approx();
    let low = epochs.partition_point(|&e| e < t).max(1) - 1;
    let nearer_high = low + 1 < n && t - epochs[low] >= epochs[low + 1] - t;
    let center = if w % 2 == 1 && nearer_high { low + 1 } else { low };
    let first = shifted_window(center, w, n);
    let t_ref = epochs[first];
    let mut xs = [0.0; MAX_NODES];
    for (k, node) in xs[..w].iter_mut().enumerate() {
        *node = epochs[first + k] - t_ref;
    }
    interp_states(&seg[6 * first..][..6 * w], &xs[..w], et.since(t_ref), hermite)
}

/// Type 18 segment / type 19 mini-segment: N packets, N epochs, an epoch directory; trailer
/// `subtype, window size, N`. The window holds at most `window/2` packets on either side of the
/// request and is truncated (not shifted) at the ends.
/// * subtype 0: 12-double packets; position = Hermite value of (pos, vel), velocity = Hermite value
///   of (vel', acc): two independent interpolations.
/// * subtype 1: 6-double packets; Lagrange on each component.
/// * subtype 2 (type 19 only): 6-double packets; Hermite on (pos, vel), velocity = derivative.
fn packets(seg: &[f64], et: Et, allow_joint_hermite: bool) -> Result<[f64; 6]> {
    let len = seg.len();
    if len < 3 {
        return Err(corrupt("type 18/19 packet set shorter than its trailer"));
    }
    let (subtype, w, n) = (count(seg[len - 3])?, count(seg[len - 2])?, count(seg[len - 1])?);
    let psize = match subtype {
        0 => 12,
        1 => 6,
        2 if allow_joint_hermite => 6,
        _ => return Err(Error::Other(format!("SPK type 18/19 subtype {subtype} is not supported"))),
    };
    // an odd window is refused, as by CSPICE: w/2 packets on either side would silently use w - 1
    if n == 0 || !(2..=MAX_NODES).contains(&w) || w % 2 == 1 || n * (psize + 1) + 3 > len {
        return Err(corrupt("inconsistent type 18/19 trailer"));
    }
    let epochs = &seg[n * psize..][..n];
    let t = et.approx();
    let low = epochs.partition_point(|&e| e < t).max(1); // 1-based index of the last epoch before the request
    let left = (w / 2).min(low);
    let right = (w / 2).min(n - low);
    let (first, m) = (low - left, left + right);
    let t_ref = epochs[first];
    let mut xs = [0.0; MAX_NODES];
    for (k, node) in xs[..m].iter_mut().enumerate() {
        *node = epochs[first + k] - t_ref;
    }
    let (xs, x) = (&xs[..m], et.since(t_ref));
    let p = |c: usize| move |i: usize| seg[(first + i) * psize + c];
    let mut out = [0.0; 6];
    match subtype {
        0 => {
            for c in 0..3 {
                out[c] = neville::hermite(xs, p(c), p(3 + c), x)?.0;
                out[3 + c] = neville::hermite(xs, p(6 + c), p(9 + c), x)?.0;
            }
        }
        1 => {
            for (c, o) in out.iter_mut().enumerate() {
                *o = neville::lagrange(xs, p(c), x)?.0;
            }
        }
        _ => {
            for c in 0..3 {
                (out[c], out[3 + c]) = neville::hermite(xs, p(c), p(3 + c), x)?;
            }
        }
    }
    Ok(out)
}

/// Type 18 (ESOC/DDID Hermite/Lagrange).
pub(crate) fn esoc18(seg: &[f64], et: Et) -> Result<[f64; 6]> {
    packets(seg, et, false)
}

/// Type 19 (ESOC/DDID piecewise): mini-segments laid out like type 18, then `n + 1` interval
/// bounds, a bound directory (`n / 100` entries), `n + 1` mini-segment pointers (1-based, relative to
/// the segment start; the last points one past the final mini-segment); trailer `boundary flag, n`.
/// On a shared boundary the flag selects the later (1) or the earlier (0) interval.
pub(crate) fn esoc19(seg: &[f64], et: Et) -> Result<[f64; 6]> {
    let len = seg.len();
    if len < 2 {
        return Err(corrupt("type 19 segment shorter than its trailer"));
    }
    let (flag, n) = (seg[len - 2], count(seg[len - 1])?);
    let tail = 2 + 2 * (n + 1) + n / 100;
    if n == 0 || tail > len {
        return Err(corrupt("inconsistent type 19 trailer"));
    }
    let pointers = &seg[len - 2 - (n + 1)..len - 2];
    let bounds = &seg[len - tail..][..n + 1];
    let t = et.approx();
    let i = if flag == 1.0 {
        bounds[..n].partition_point(|&b| b <= t).max(1) - 1
    } else {
        bounds[1..].partition_point(|&b| b < t).min(n - 1)
    };
    let (a, b) = (count(pointers[i])?, count(pointers[i + 1])?);
    if a < 1 || a >= b || b - 1 > len - tail {
        return Err(corrupt("bad type 19 mini-segment pointers"));
    }
    packets(&seg[a - 1..b - 1], et, true)
}

/// Types 1 and 21 (modified difference arrays, the output of JPL's trajectory integrators).
/// Body: N records, N final epochs, a directory (`N / 100` entries); trailer `N` (type 1, 15-term
/// records of 71 doubles) or `MAXDIM, N` (type 21, records of `4 * MAXDIM + 11` doubles).
/// Record: `TL, G(m), (x, vx, y, vy, z, vz) at TL, DT(m)[3] (per component), KQMAX1, KQ[3]`.
/// The record in force is the first whose final epoch is not less than the request.
///
/// Algorithm after NAIF SPICELIB `SPKE01`/`SPKE21` (the reference implementation of this data
/// type; variable names `G`, `FC`, `WC`, `W`, `KQ` follow it), re-written for 0-based slices and a
/// two-part epoch.
pub(crate) fn difference_lines(seg: &[f64], et: Et, extended: bool) -> Result<[f64; 6]> {
    let len = seg.len();
    if len < 2 {
        return Err(corrupt("difference-line segment shorter than its trailer"));
    }
    let n = count(seg[len - 1])?;
    let (m, trailer) = if extended { (count(seg[len - 2])?, 2) } else { (15, 1) };
    let rsize = 4 * m + 11;
    if n == 0 || m == 0 || m > MAX_TERMS || n * (rsize + 1) + n / 100 + trailer > len {
        return Err(corrupt("inconsistent type 1/21 trailer"));
    }
    let epochs = &seg[n * rsize..][..n];
    let i = epochs.partition_point(|&e| e < et.approx()).min(n - 1);
    let rec = &seg[i * rsize..][..rsize];

    let g = &rec[1..1 + m];
    let reference = &rec[1 + m..7 + m];
    let dt = &rec[7 + m..7 + 4 * m];
    let kqmax1 = count(rec[7 + 4 * m])?;
    if !(2..=m + 1).contains(&kqmax1) {
        return Err(corrupt("bad integration order in a difference line"));
    }
    let delta = et.since(rec[0]);

    // fc, wc: step-size ratio factors; w: the interpolation coefficient table, built by the
    // recurrence w[j + ks] = fc[j] * w[j + ks - 1] - wc[j - 1] * w[j + ks], ks = KQMAX1 - 1 .. 0.
    let mut fc = [0.0; MAX_TERMS + 2];
    let mut wc = [0.0; MAX_TERMS + 2];
    let mut w = [0.0; MAX_TERMS + 3];
    fc[0] = 1.0;
    let mut tp = delta;
    for j in 0..kqmax1 - 2 {
        if g[j] == 0.0 {
            return Err(corrupt("zero step size in a difference line"));
        }
        fc[j + 1] = tp / g[j];
        wc[j] = delta / g[j];
        tp = delta + g[j];
    }
    for (j, wj) in w[..kqmax1].iter_mut().enumerate() {
        *wj = 1.0 / (j + 1) as f64;
    }
    let mut ks = kqmax1 - 1;
    let mut jx = 0;
    let advance = |w: &mut [f64], ks: usize, jx: usize| {
        for j in 1..=jx {
            w[j + ks - 1] = fc[j] * w[j + ks - 2] - wc[j - 1] * w[j + ks - 1];
        }
    };
    while ks >= 2 {
        jx += 1;
        advance(&mut w, ks, jx);
        ks -= 1;
    }
    // sum over the difference table of component i with the coefficients w[j + ks - 1], j = kq..1
    let series = |w: &[f64], ks: usize, i: usize| -> Result<f64> {
        let kq = count(rec[8 + 4 * m + i])?;
        if kq >= kqmax1 {
            return Err(corrupt("bad component order in a difference line"));
        }
        Ok((1..=kq).rev().map(|j| dt[i * m + j - 1] * w[j + ks - 1]).sum())
    };
    let mut out = [0.0; 6];
    for i in 0..3 {
        out[i] = reference[2 * i] + delta * (reference[2 * i + 1] + delta * series(&w, ks, i)?);
    }
    advance(&mut w, ks, jx);
    ks -= 1;
    for i in 0..3 {
        out[3 + i] = reference[2 * i + 1] + delta * series(&w, ks, i)?;
    }
    Ok(out)
}

/// Largest difference-table dimension accepted for type 21 (NAIF's current limit is 25).
const MAX_TERMS: usize = 60;
