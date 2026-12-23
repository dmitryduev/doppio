//! Tabulated orbits: state tables relative to a center body (JPL Horizons vector tables, CCSDS
//! OEM, or states handed over directly), interpolated without ever crossing a table gap or
//! extrapolating.

use std::collections::HashMap;
use std::sync::Arc;

use doppio_core::constants::{AU, DAY};
use doppio_core::interp::window;
use doppio_core::time::Scale;
use doppio_core::{Body, Ephemeris, Epoch, Error, Result, State, Tai, Tdb, Tt, Utc, Vec3, Worldline};

use crate::neville;

/// Hermite window used when velocities are tabulated (degree 11, as in ESOC's own orbit products).
const HERMITE_NODES: usize = 6;
/// Lagrange window used for position-only tables (9 nodes, degree 8).
const LAGRANGE_NODES: usize = 9;

/// Interpolation of a state table.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Interp {
    /// `Hermite(6)` if the table has velocities (or what a CCSDS OEM prescribes with
    /// `INTERPOLATION`/`INTERPOLATION_DEGREE`: `Hermite`, or `LegacyLagrange` for LAGRANGE), else
    /// `Lagrange(9)`.
    #[default]
    Auto,
    /// Hermite through `n` nodes on position and velocity (degree `2n - 1`); the velocity is the
    /// derivative of the position polynomial. Self-consistent, but the velocity inherits any jitter
    /// of the tabulated positions divided by the step (raw ESOC nodes, whose time tags are rounded
    /// by ~3e-8 s: up to 0.6 mm/s at the MEX pericenter; tables on a regular grid are not affected).
    Hermite(usize),
    /// Lagrange through `n` nodes on the positions (degree `n - 1`); the velocity is the derivative
    /// of the position polynomial (tabulated velocities are ignored).
    Lagrange(usize),
    /// Lagrange through `n` nodes applied independently to each of the six state components (the
    /// scheme of SPK type 9 and of an OEM with `INTERPOLATION = LAGRANGE`), so the velocity comes
    /// from the tabulated velocities, is not the derivative of the position, and does not constrain
    /// the position. Also legacy pypride with `n = 9` (`load_slots`, vintlib.py:914-1176, Fortran
    /// `lagint`, vintflib.f:1-76). Measured with `n = 9` on the real ESOC nodes of the 2012/2016
    /// papers against the ESOC/DDID Hermite definition of those orbits: position within 0.31 mm,
    /// velocity within 2.3e-7 m/s (13 uHz in two-way X-band Doppler), i.e. no measurable effect on
    /// the published residuals.
    LegacyLagrange(usize),
}

/// Options for building a [`TabulatedOrbit`].
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct TableOptions {
    pub interp: Interp,
    /// Accept a table centered on the solar-system barycenter. Off by default for the same reason as
    /// [`crate::KernelOptions::allow_ssb_mixing`]: such a table is tied to the ephemeris it was made with.
    pub allow_ssb_center: bool,
}

/// One continuous arc of a table (struct of arrays; never interpolated across its ends).
struct TableArc {
    /// Node epochs [s since `TabulatedOrbit::t0`], strictly increasing.
    t: Vec<f64>,
    /// x, y, z (m) and, if tabulated, vx, vy, vz [m/s] (else empty).
    c: [Vec<f64>; 6],
    /// Usable span [s since t0] (the node span unless an OEM narrows it).
    usable: (f64, f64),
    /// Resolved interpolation (never `Auto`).
    interp: Interp,
}

/// A parsed arc before it is put on the common time origin.
#[derive(Default)]
struct RawArc {
    epochs: Vec<Epoch<Tdb>>,
    rows: Vec<[f64; 6]>,
    has_velocity: bool,
    usable: (Option<Epoch<Tdb>>, Option<Epoch<Tdb>>),
    /// Interpolation prescribed by the file, if any.
    hint: Option<Interp>,
}

/// An orbit given as a table of states relative to `center` (ICRF axes, TDB), lifted to the BCRS
/// with the barycentric state of the center from the run's ephemeris.
pub struct TabulatedOrbit {
    pub center: Body,
    /// Object name or id as given by the source (free text; empty if unknown).
    pub name: String,
    t0: Epoch<Tdb>,
    arcs: Vec<TableArc>,
    eph: Arc<dyn Ephemeris>,
}

impl TabulatedOrbit {
    /// From states [m, m/s] relative to `center` at strictly increasing TDB epochs (one arc).
    pub fn from_states(
        center: Body,
        epochs: &[Epoch<Tdb>],
        states: &[State],
        eph: Arc<dyn Ephemeris>,
        opts: TableOptions,
    ) -> Result<Self> {
        if epochs.len() != states.len() {
            return Err(Error::Other("tabulated orbit: epochs and states differ in length".into()));
        }
        let rows = states.iter().map(|s| [s.pos.x, s.pos.y, s.pos.z, s.vel.x, s.vel.y, s.vel.z]).collect();
        let arc = RawArc { epochs: epochs.to_vec(), rows, has_velocity: true, ..Default::default() };
        Self::build(center, String::new(), vec![arc], eph, opts)
    }

    /// From positions (m) only (velocities come from differentiating the interpolant).
    pub fn from_positions(
        center: Body,
        epochs: &[Epoch<Tdb>],
        positions: &[Vec3],
        eph: Arc<dyn Ephemeris>,
        opts: TableOptions,
    ) -> Result<Self> {
        if epochs.len() != positions.len() {
            return Err(Error::Other("tabulated orbit: epochs and positions differ in length".into()));
        }
        let rows = positions.iter().map(|p| [p.x, p.y, p.z, 0.0, 0.0, 0.0]).collect();
        let arc = RawArc { epochs: epochs.to_vec(), rows, ..Default::default() };
        Self::build(center, String::new(), vec![arc], eph, opts)
    }

    fn build(
        center: Body,
        name: String,
        raw: Vec<RawArc>,
        eph: Arc<dyn Ephemeris>,
        opts: TableOptions,
    ) -> Result<Self> {
        let bad = |d: String| Error::parse("tabulated orbit", d);
        if center == Body::SSB && !opts.allow_ssb_center {
            return Err(Error::Other(
                "tabulated orbit centered on the solar-system barycenter: it is only consistent with the planetary \
                 ephemeris it was produced with (barycenters of different DE versions differ by ~100 km); \
                 set allow_ssb_center to accept it"
                    .into(),
            ));
        }
        let t0 = *raw.first().and_then(|a| a.epochs.first()).ok_or_else(|| bad("no states".into()))?;
        let mut arcs = Vec::new();
        for a in raw {
            let t: Vec<f64> = a.epochs.iter().map(|&e| e - t0).collect();
            if t.is_empty() || !t.is_sorted_by(|x, y| x < y) {
                return Err(bad("epochs of an arc must be strictly increasing".into()));
            }
            let interp = match (opts.interp, a.hint) {
                (Interp::Auto, Some(hint)) => hint,
                (Interp::Auto, None) if a.has_velocity => Interp::Hermite(HERMITE_NODES),
                (Interp::Auto, None) => Interp::Lagrange(LAGRANGE_NODES),
                (chosen, _) => chosen,
            };
            let needs_velocity = matches!(interp, Interp::Hermite(_) | Interp::LegacyLagrange(_));
            let nodes = match interp {
                Interp::Hermite(n) | Interp::Lagrange(n) | Interp::LegacyLagrange(n) => n,
                Interp::Auto => unreachable!(),
            };
            if needs_velocity && !a.has_velocity {
                return Err(bad(format!("{interp:?} needs tabulated velocities")));
            }
            if nodes == 0 || nodes > neville::MAX_NODES {
                return Err(bad(format!("{interp:?}: unsupported number of nodes")));
            }
            let ncomp = if a.has_velocity { 6 } else { 3 };
            let c = std::array::from_fn(|k| if k < ncomp { a.rows.iter().map(|r| r[k]).collect() } else { Vec::new() });
            let usable = (
                a.usable.0.map_or(t[0], |e| (e - t0).max(t[0])),
                a.usable.1.map_or(t[t.len() - 1], |e| (e - t0).min(t[t.len() - 1])),
            );
            arcs.push(TableArc { t, c, usable, interp });
        }
        Ok(TabulatedOrbit { center, name, t0, arcs, eph })
    }

    /// First and last usable epoch over all arcs (arcs may leave gaps in between).
    pub fn coverage(&self) -> (Epoch<Tdb>, Epoch<Tdb>) {
        let lo = self.arcs.iter().map(|a| a.usable.0).fold(f64::INFINITY, f64::min);
        let hi = self.arcs.iter().map(|a| a.usable.1).fold(f64::NEG_INFINITY, f64::max);
        (self.t0 + lo, self.t0 + hi)
    }

    /// State relative to `center` at `tdb`, ICRF axes [m, m/s]. Fails outside the usable span of
    /// every arc: no extrapolation, no interpolation across gaps.
    pub fn relative_state(&self, tdb: Epoch<Tdb>) -> Result<State> {
        let x = tdb - self.t0;
        // later arcs take precedence where arcs overlap
        let arc = self.arcs.iter().rev().find(|a| a.usable.0 <= x && x <= a.usable.1).ok_or_else(|| {
            let (lo, hi) = self.coverage();
            Error::out_of_range("tabulated orbit", format!("{tdb} is outside the table ({lo} .. {hi}) or in a gap"))
        })?;
        let (n, independent, hermite) = match arc.interp {
            Interp::Hermite(n) => (n, false, true),
            Interp::Lagrange(n) => (n, false, false),
            Interp::LegacyLagrange(n) => (n, true, false),
            Interp::Auto => unreachable!(),
        };
        let n = n.min(arc.t.len());
        let first = window(&arc.t, x, n);
        let origin = arc.t[first];
        let mut xs = [0.0; neville::MAX_NODES];
        for (k, node) in xs[..n].iter_mut().enumerate() {
            *node = arc.t[first + k] - origin;
        }
        let (xs, x) = (&xs[..n], x - origin);
        let col = |k: usize| move |i: usize| arc.c[k][first + i];
        let mut s = [0.0; 6];
        for k in 0..3 {
            (s[k], s[3 + k]) = if hermite {
                neville::hermite(xs, col(k), col(3 + k), x)?
            } else if independent {
                (neville::lagrange(xs, col(k), x)?.0, neville::lagrange(xs, col(3 + k), x)?.0)
            } else {
                neville::lagrange(xs, col(k), x)?
            };
        }
        Ok(State { pos: Vec3::new(s[0], s[1], s[2]), vel: Vec3::new(s[3], s[4], s[5]) })
    }

    /// Parse a JPL Horizons vector table (`EPHEM_TYPE='VECTORS'`, `CSV_FORMAT='YES'`,
    /// `REF_PLANE='FRAME'`, `VEC_CORR='NONE'`, `TIME_TYPE='TDB'`; `VEC_TABLE` 1, 2 or 3). The center
    /// is read from the header and must be the center of a body, not a site on it; epochs are taken
    /// from the calendar column (exact for round seconds).
    // ponytail: CSV layout only; the multi-line default layout is refused with a clear message.
    pub fn from_horizons(text: &str, eph: Arc<dyn Ephemeris>, opts: TableOptions) -> Result<Self> {
        let bad = |d: String| Error::parse("Horizons vector table", d);
        let lines: Vec<&str> = text.lines().collect();
        let header =
            |key: &str| lines.iter().find_map(|l| l.strip_prefix(key)).ok_or_else(|| bad(format!("no '{key}' line")));
        // "Mars Express (spacecraft) (-41) {source: MEX_merged}" -> -41
        let naif_id = |key: &str| -> Result<i32> {
            let line = header(key)?.split('{').next().unwrap_or("");
            let id = line.rsplit_once('(').and_then(|(_, r)| r.split(')').next());
            id.and_then(|s| s.trim().parse().ok()).ok_or_else(|| bad(format!("no NAIF id in '{key}{line}'")))
        };
        let value = |key: &str| -> Result<&str> { Ok(header(key)?.trim_start_matches([' ', ':']).trim()) };
        if !value("Reference frame")?.starts_with("ICRF") {
            return Err(bad("reference frame is not ICRF (request REF_PLANE='FRAME')".into()));
        }
        if !value("Output type")?.starts_with("GEOMETRIC") {
            return Err(bad("states are not geometric (request VEC_CORR='NONE')".into()));
        }
        // states from an observatory would be hung on the center of its body, up to its radius off
        let site = value("Center-site name")?;
        if site != "BODY CENTER" {
            return Err(bad(format!("the center is the site {site}, not a body center (request CENTER='500@<body>')")));
        }
        let (length, time) = match value("Output units")? {
            "KM-S" => (1e3, 1.0),
            "KM-D" => (1e3, DAY),
            "AU-D" => (AU, DAY),
            other => return Err(bad(format!("unknown output units '{other}'"))),
        };
        let soe = lines.iter().position(|l| l.trim() == "$$SOE").ok_or_else(|| bad("no $$SOE marker".into()))?;
        let eoe = lines.iter().position(|l| l.trim() == "$$EOE").ok_or_else(|| bad("no $$EOE marker".into()))?;
        let columns: Vec<&str> = match soe.checked_sub(2).map(|i| lines[i]) {
            Some(l) if l.contains(',') => l.split(',').map(str::trim).collect(),
            _ => return Err(bad("not a CSV table (request CSV_FORMAT='YES')".into())),
        };
        if columns.first() != Some(&"JDTDB") {
            return Err(bad("time column is not JDTDB (request TIME_TYPE='TDB')".into()));
        }
        let find = |name: &str| columns.iter().position(|c| *c == name);
        let date = find("Calendar Date (TDB)").ok_or_else(|| bad("no 'Calendar Date (TDB)' column".into()))?;
        let pos = [find("X"), find("Y"), find("Z")];
        let vel = [find("VX"), find("VY"), find("VZ")];
        let has_velocity = vel.iter().all(Option::is_some);
        if pos.iter().any(Option::is_none) {
            return Err(bad("no X, Y, Z columns".into()));
        }
        let mut arc = RawArc { has_velocity, ..Default::default() };
        for line in &lines[soe + 1..eoe.max(soe + 1)] {
            let f: Vec<&str> = line.split(',').map(str::trim).collect();
            let num = |i: Option<usize>| -> Result<f64> {
                i.and_then(|i| f.get(i)).and_then(|s| s.parse().ok()).ok_or_else(|| bad(format!("bad row '{line}'")))
            };
            let epoch =
                f.get(date).and_then(|s| horizons_date(s)).ok_or_else(|| bad(format!("bad date in '{line}'")))?;
            let mut row = [0.0; 6];
            for k in 0..3 {
                row[k] = num(pos[k])? * length;
                if has_velocity {
                    row[3 + k] = num(vel[k])? * length / time;
                }
            }
            arc.epochs.push(epoch);
            arc.rows.push(row);
        }
        let name = header("Target body name:")?.split('{').next().unwrap_or("").trim().to_string();
        Self::build(Body(naif_id("Center body name:")?), name, vec![arc], eph, opts)
    }

    /// Parse a CCSDS Orbit Ephemeris Message in KVN notation (CCSDS 502.0-B). Supported:
    /// `REF_FRAME` EME2000 / ICRF / GCRF (all taken as ICRF axes, as SPICE does for J2000),
    /// `TIME_SYSTEM` TDB / TT / TAI / UTC / GPS (converted to TDB with the ephemeris' TDB-TT),
    /// `USEABLE_START_TIME` / `USEABLE_STOP_TIME`, `INTERPOLATION` (HERMITE or LAGRANGE) with
    /// `INTERPOLATION_DEGREE`, several segments (each interpolated on its own), optional
    /// accelerations (ignored) and covariance blocks (skipped).
    // ponytail: KVN only (no XML), and all segments must share one center.
    pub fn from_oem(text: &str, eph: Arc<dyn Ephemeris>, opts: TableOptions) -> Result<Self> {
        let bad = |d: String| Error::parse("CCSDS OEM", d);
        let mut arcs: Vec<RawArc> = Vec::new();
        let mut center: Option<Body> = None;
        let mut name = String::new();
        let mut meta: Option<HashMap<&str, &str>> = None;
        let mut system = "";
        let (mut in_covariance, mut versioned) = (false, false);
        for line in text.lines().map(str::trim) {
            match line {
                "" => {}
                l if l.starts_with("COMMENT") => {}
                "COVARIANCE_START" => in_covariance = true,
                "COVARIANCE_STOP" => in_covariance = false,
                _ if in_covariance => {}
                "META_START" => meta = Some(HashMap::new()),
                "META_STOP" => {
                    let m = meta.take().ok_or_else(|| bad("META_STOP without META_START".into()))?;
                    let get = |k: &str| m.get(k).copied().ok_or_else(|| bad(format!("metadata lacks {k}")));
                    let frame = get("REF_FRAME")?;
                    if !["EME2000", "ICRF", "GCRF"].contains(&frame) {
                        return Err(bad(format!("REF_FRAME {frame} is not supported (EME2000, ICRF, GCRF)")));
                    }
                    let c = body_from_name(get("CENTER_NAME")?)
                        .ok_or_else(|| bad(format!("unknown CENTER_NAME '{}'", m["CENTER_NAME"])))?;
                    if center.is_some_and(|prev| prev != c) {
                        return Err(bad("segments with different centers".into()));
                    }
                    center = Some(c);
                    name = get("OBJECT_NAME")?.to_string();
                    system = get("TIME_SYSTEM")?;
                    let usable = |k: &str| m.get(k).map(|s| oem_epoch(s, system, &*eph)).transpose();
                    let hint = match (m.get("INTERPOLATION").copied(), m.get("INTERPOLATION_DEGREE")) {
                        (Some(method), Some(degree)) => {
                            let d: usize =
                                degree.parse().map_err(|_| bad(format!("bad INTERPOLATION_DEGREE '{degree}'")))?;
                            match method.to_ascii_uppercase().as_str() {
                                "HERMITE" => Some(Interp::Hermite(d.div_ceil(2).max(1))),
                                // all six components, like SPK type 9: OEM lines carry velocities
                                "LAGRANGE" => Some(Interp::LegacyLagrange(d + 1)),
                                other => return Err(bad(format!("INTERPOLATION {other} is not supported"))),
                            }
                        }
                        _ => None,
                    };
                    arcs.push(RawArc {
                        has_velocity: true,
                        usable: (usable("USEABLE_START_TIME")?, usable("USEABLE_STOP_TIME")?),
                        hint,
                        ..Default::default()
                    });
                }
                l => match (l.split_once('='), meta.as_mut()) {
                    (Some((k, v)), Some(m)) => {
                        m.insert(k.trim(), v.trim());
                    }
                    (Some((k, _)), None) => versioned |= k.trim() == "CCSDS_OEM_VERS",
                    (None, None) if !arcs.is_empty() => {
                        // epoch x y z vx vy vz [ax ay az], km and km/s
                        let mut it = l.split_whitespace();
                        let epoch = oem_epoch(it.next().unwrap_or(""), system, &*eph)?;
                        let v: Vec<f64> = it
                            .map(|s| s.parse().map_err(|_| bad(format!("bad number in '{l}'"))))
                            .collect::<Result<_>>()?;
                        if v.len() != 6 && v.len() != 9 {
                            return Err(bad(format!("expected 6 or 9 values after the epoch in '{l}'")));
                        }
                        let arc = arcs.last_mut().unwrap();
                        arc.epochs.push(epoch);
                        arc.rows.push(std::array::from_fn(|k| v[k] * 1e3));
                    }
                    _ => return Err(bad(format!("unexpected line '{l}'"))),
                },
            }
        }
        if !versioned {
            return Err(bad("no CCSDS_OEM_VERS header".into()));
        }
        let center = center.ok_or_else(|| bad("no metadata block".into()))?;
        Self::build(center, name, arcs, eph, opts)
    }
}

impl Worldline for TabulatedOrbit {
    fn state(&self, tdb: Epoch<Tdb>) -> Result<State> {
        let rel = self.relative_state(tdb)?;
        let c = self.eph.state(self.center, tdb)?;
        Ok(State { pos: c.pos + rel.pos, vel: c.vel + rel.vel })
    }
}

/// `A.D. 2013-Dec-29 00:00:00.0000` (Horizons calendar column, Gregorian for modern dates).
fn horizons_date(s: &str) -> Option<Epoch<Tdb>> {
    const MONTHS: [&str; 12] = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
    let (date, time) = s.strip_prefix("A.D.")?.trim().split_once(' ')?;
    let mut d = date.split('-');
    let (y, mon, day) = (d.next()?.parse().ok()?, d.next()?, d.next()?.parse().ok()?);
    let month = MONTHS.iter().position(|m| *m == mon)? as u32 + 1;
    let mut t = time.trim().split(':');
    let (h, m, sec) = (t.next()?.parse().ok()?, t.next()?.parse().ok()?, t.next()?.parse().ok()?);
    Some(Epoch::from_ymd_hms(y, month, day, h, m, sec))
}

/// CCSDS epoch `YYYY-MM-DDThh:mm:ss[.f][Z]` or `YYYY-DDDThh:mm:ss[.f][Z]` on scale `S`.
fn ccsds_epoch<S: Scale>(s: &str) -> Result<Epoch<S>> {
    let bad = || Error::parse("CCSDS epoch", s);
    let (date, time) = s.trim_end_matches('Z').split_once('T').ok_or_else(bad)?;
    if date.matches('-').count() != 1 {
        return Epoch::parse(s);
    }
    let (y, doy) = date.split_once('-').ok_or_else(bad)?;
    let mut sod = 0.0;
    for (part, unit) in time.split(':').zip([3600.0, 60.0, 1.0]) {
        sod += part.parse::<f64>().map_err(|_| bad())? * unit;
    }
    Ok(Epoch::from_yday(y.parse().map_err(|_| bad())?, doy.parse().map_err(|_| bad())?, sod))
}

/// An OEM epoch in the segment's `TIME_SYSTEM`, converted to TDB (geocentric TDB-TT of `eph`).
fn oem_epoch(s: &str, system: &str, eph: &dyn Ephemeris) -> Result<Epoch<Tdb>> {
    Ok(match system {
        "TDB" => ccsds_epoch::<Tdb>(s)?,
        "TT" => eph.tdb(ccsds_epoch::<Tt>(s)?),
        "TAI" => eph.tdb(ccsds_epoch::<Tai>(s)?.to_tt()),
        "GPS" => eph.tdb((ccsds_epoch::<Tai>(s)? + 19.0).to_tt()),
        "UTC" => eph.tdb(ccsds_epoch::<Utc>(s)?.to_tt()),
        other => return Err(Error::parse("CCSDS OEM", format!("TIME_SYSTEM {other} is not supported"))),
    })
}

/// NAIF id of an OEM `CENTER_NAME`: Sun, Moon, planets (their centers), "<PLANET> BARYCENTER",
/// "EARTH-MOON BARYCENTER", "SOLAR SYSTEM BARYCENTER".
fn body_from_name(name: &str) -> Option<Body> {
    const PLANETS: [&str; 9] = ["MERCURY", "VENUS", "EARTH", "MARS", "JUPITER", "SATURN", "URANUS", "NEPTUNE", "PLUTO"];
    let n = name.trim().to_ascii_uppercase().replace('_', " ");
    match n.as_str() {
        "SUN" => Some(Body::SUN),
        "MOON" => Some(Body::MOON),
        "SOLAR SYSTEM BARYCENTER" | "SSB" => Some(Body::SSB),
        "EARTH-MOON BARYCENTER" | "EARTH MOON BARYCENTER" | "EMB" => Some(Body::EMB),
        _ => {
            let (base, barycenter) = match n.strip_suffix(" BARYCENTER") {
                Some(b) => (b, true),
                None => (n.as_str(), false),
            };
            let i = PLANETS.iter().position(|p| *p == base)? as i32 + 1;
            Some(Body(if barycenter { i } else { i * 100 + 99 }))
        }
    }
}
