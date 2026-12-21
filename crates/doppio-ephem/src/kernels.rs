//! The kernel pool: loaded SPK files, body-chain resolution, GMs and the time ephemeris.

use std::collections::HashMap;
use std::path::Path;

use doppio_core::constants::DAY;
use doppio_core::{Body, Ephemeris, Epoch, Error, Result, State, Tdb, Tt};

use crate::gm::{GM_DE440_TPC, parse_gm};
use crate::spk::Spk;

/// NAIF ids of the time-ephemeris segment of `de440t.bsp`/`de430t.bsp`/INPOP/EPM kernels:
/// "state" of 1000000001 relative to 1000000000 whose x component is TT - TDB (s) at the geocenter.
const TIME_EPHEMERIS: Body = Body(1_000_000_001);
const TIME_EPHEMERIS_CENTER: Body = Body(1_000_000_000);

/// Behavior switches of a [`Kernels`] pool. The defaults are the correct physics.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct KernelOptions {
    /// Accept (a) segments of spacecraft/small bodies centered directly on the solar-system
    /// barycenter and (b) more than one loaded file defining SSB-centered planetary segments.
    /// Off by default: barycenters of different DE versions differ by ~117 km (DE440 vs
    /// DE405/421/430), i.e. 27-100 mas of geocentric direction for Mars/Venus, so an SSB-centered
    /// orbit is only meaningful together with the ephemeris it was produced with.
    pub allow_ssb_mixing: bool,
    /// Legacy pypride defect: `pleph` received the TDB Julian date as ONE double
    /// (vintflib.f:11838-11839 `ET2(1)=ET; ET2(2)=0`, every call site e.g. vintlib.py:1072-1091),
    /// quantizing the epoch to 40 us. Effect: up to ~0.6 m (0.35 m rms) white noise on the Earth's
    /// barycentric position, 1-2 ns on one-way light times.
    pub legacy_single_f64_jd: bool,
    /// Legacy pypride defect: planetocentric ESOC orbits were attached to `pleph(jd, planet, 12)`,
    /// which is the planetary-system barycenter for Mars..Pluto (vintlib.py:1076-1084). With this
    /// switch a planet center x99 that has no segment in the pool is taken to coincide with
    /// barycenter x. Effect for Mars (499 vs 4): 0.10-0.21 m and up to 39 um/s, dominated by Phobos'
    /// 7.65 h period (+-2.2 mHz in two-way X-band Doppler); zero for Mercury and Venus; 100s of km
    /// for Jupiter/Saturn.
    pub legacy_planet_center_is_barycenter: bool,
}

/// A pool of SPK kernels plus a GM set: one self-consistent solar-system model.
///
/// Precedence follows SPICE: the last loaded file wins, and within a file the last segment
/// covering the epoch. All states are geometric, in ICRF/J2000 axes, [m, m/s], at TDB.
pub struct Kernels {
    /// Set before loading files (the mixing guard is applied at load time and at evaluation).
    pub options: KernelOptions,
    spks: Vec<Spk>,
    gm: HashMap<Body, f64>,
}

impl Default for Kernels {
    fn default() -> Self {
        Self::new()
    }
}

fn is_planetary(body: Body) -> bool {
    (1..=10).contains(&body.0)
}

fn defines_ssb(spk: &Spk) -> bool {
    spk.segments().iter().any(|s| s.center == Body::SSB && is_planetary(s.target))
}

impl Kernels {
    /// An empty pool with the embedded DE440 GM set and default options.
    pub fn new() -> Kernels {
        let gm = parse_gm(GM_DE440_TPC).expect("embedded gm_de440.tpc parses");
        Kernels { options: KernelOptions::default(), spks: Vec::new(), gm }
    }

    /// Load an SPK file with all its segments.
    pub fn load(&mut self, path: impl AsRef<Path>) -> Result<()> {
        self.add(Spk::open(path)?)
    }

    /// Load only the segments of the listed targets from an SPK file. Use it for satellite kernels
    /// (MAR097, mar099, jup365...) that also carry a copy of Sun/Earth/barycenter segments from
    /// some DE: take the planet center and moons from them, never a second set of barycenters.
    pub fn load_targets(&mut self, path: impl AsRef<Path>, targets: &[Body]) -> Result<()> {
        let mut spk = Spk::open(path)?;
        spk.retain(|s| targets.contains(&s.target));
        if spk.segments().is_empty() {
            return Err(Error::Missing(format!("segments for the requested targets in {}", spk.name())));
        }
        self.add(spk)
    }

    /// Add an already opened SPK to the pool (it takes precedence over earlier ones).
    pub fn add(&mut self, spk: Spk) -> Result<()> {
        if !self.options.allow_ssb_mixing
            && defines_ssb(&spk)
            && let Some(other) = self.spks.iter().find(|s| defines_ssb(s))
        {
            return Err(Error::Other(format!(
                "{} and {} both define barycentric planetary segments: refusing to mix planetary ephemerides \
                 (load satellite kernels with load_targets, or set allow_ssb_mixing)",
                other.name(),
                spk.name()
            )));
        }
        self.spks.push(spk);
        Ok(())
    }

    /// The loaded SPK files in load order.
    pub fn spks(&self) -> &[Spk] {
        &self.spks
    }

    /// Replace/extend the GM set from a NAIF text PCK (e.g. `gm_de431.tpc` when DE430 is loaded),
    /// so that GMs stay consistent with the planetary ephemeris in use.
    pub fn load_gm(&mut self, tpc_text: &str) -> Result<()> {
        self.gm.extend(parse_gm(tpc_text)?);
        Ok(())
    }

    /// Geometric state [m, m/s] of `target` relative to `center` in ICRF/J2000 axes at `tdb`,
    /// chaining segments through their common ancestor (no light-time or aberration corrections).
    pub fn state(&self, target: Body, center: Body, tdb: Epoch<Tdb>) -> Result<State> {
        let tdb = if self.options.legacy_single_f64_jd { single_f64_jd(tdb) } else { tdb };
        // Two chains climb toward the SSB, from the target and from the center, one link at a time
        // and alternately, until one reaches a node the other has visited. Each entry is (node, state
        // of the chain's origin relative to that node). A chain that cannot climb (no segment) is
        // parked: the other one may still reach it.
        let mut chains = [vec![(target, State::default())], vec![(center, State::default())]];
        let mut stuck: [Option<Error>; 2] = [None, None];
        let mut turn = 0;
        loop {
            for i in 0..2 {
                let (node, mine) = *chains[i].last().unwrap();
                if let Some(&(_, other)) = chains[1 - i].iter().find(|(b, _)| *b == node) {
                    let (t, c) = if i == 0 { (mine, other) } else { (other, mine) };
                    return Ok(State { pos: t.pos - c.pos, vel: t.vel - c.vel });
                }
            }
            let mut climbed = false;
            for i in [turn, 1 - turn] {
                let (node, acc) = *chains[i].last().unwrap();
                if node == Body::SSB || stuck[i].is_some() {
                    continue;
                }
                match self.parent(node, tdb) {
                    Ok((parent, s)) => {
                        chains[i].push((parent, add(acc, s)));
                        (climbed, turn) = (true, 1 - i);
                        break;
                    }
                    Err(e) => stuck[i] = Some(e),
                }
            }
            if chains[0].len() + chains[1].len() > 32 {
                return Err(Error::Other(format!("cyclic SPK chain between {target} and {center}")));
            }
            if !climbed {
                let [a, b] = stuck;
                return Err(a
                    .or(b)
                    .unwrap_or_else(|| Error::Other(format!("no SPK chain connects {target} and {center}"))));
            }
        }
    }

    /// One link of a chain: the center of the segment in force for `body` and the state relative to it.
    fn parent(&self, body: Body, tdb: Epoch<Tdb>) -> Result<(Body, State)> {
        for spk in self.spks.iter().rev() {
            if let Some((center, state)) = spk.state(body, tdb)? {
                if center == Body::SSB && !is_planetary(body) && !self.options.allow_ssb_mixing {
                    return Err(Error::Other(format!(
                        "{}: {body} is given relative to the solar-system barycenter; barycenters of different \
                         planetary ephemerides differ by ~100 km, so this is refused unless allow_ssb_mixing is set",
                        spk.name()
                    )));
                }
                return Ok((center, state));
            }
        }
        let planet_center = (199..=999).contains(&body.0) && body.0 % 100 == 99;
        if self.options.legacy_planet_center_is_barycenter && planet_center {
            return Ok((Body(body.0 / 100), State::default()));
        }
        if self.spks.iter().any(|k| k.segments().iter().any(|s| s.target == body)) {
            Err(Error::out_of_range("ephemeris", format!("no loaded SPK segment covers {body} at {tdb}")))
        } else {
            Err(Error::Missing(format!("ephemeris of {body} (no loaded SPK has a segment for it)")))
        }
    }

    /// TT - TDB (s) at the geocenter from a loaded time-ephemeris segment (e.g. `de440t.bsp`),
    /// evaluated at `tdb`; `None` if no loaded kernel has such a segment covering the epoch.
    pub fn tt_minus_tdb_kernel(&self, tdb: Epoch<Tdb>) -> Result<Option<f64>> {
        for spk in self.spks.iter().rev() {
            if let Some(seg) = spk.find(TIME_EPHEMERIS, tdb)
                && seg.center == TIME_EPHEMERIS_CENTER
            {
                return Ok(Some(spk.raw(seg, tdb)?[0]));
            }
        }
        Ok(None)
    }
}

fn add(a: State, b: State) -> State {
    State { pos: a.pos + b.pos, vel: a.vel + b.vel }
}

/// Round an epoch to what survives a single-f64 Julian date (ulp of 2.45e6 d = 40.2 us).
fn single_f64_jd(t: Epoch<Tdb>) -> Epoch<Tdb> {
    let jd = 2_400_000.5 + t.day() as f64 + t.sec() / DAY;
    Epoch::from_mjd(jd - 2_400_000.5)
}

/// Geocentric TDB - TT (s) from the Fairhead & Bretagnon (1990) series as implemented in
/// SOFA/ERFA `dtdb` (787 terms, a few ns against numerically integrated time ephemerides over
/// 1950-2050), with the topocentric terms set to zero.
pub fn tdb_minus_tt_fb(tt: Epoch<Tt>) -> f64 {
    let (d1, d2) = tt.jd2();
    sofars::ts::dtdb(d1, d2, 0.0, 0.0, 0.0, 0.0)
}

impl Ephemeris for Kernels {
    fn state(&self, body: Body, tdb: Epoch<Tdb>) -> Result<State> {
        Kernels::state(self, body, Body::SSB, tdb)
    }

    fn gm(&self, body: Body) -> Result<f64> {
        self.gm.get(&body).copied().ok_or_else(|| Error::Missing(format!("GM of {body}")))
    }

    /// From the time-ephemeris segment if one is loaded and covers the epoch, otherwise the
    /// Fairhead-Bretagnon series. The trait method cannot fail, so an evaluation error or a gap in
    /// the segment falls back to the series (they agree at the ns level; see the tests).
    fn tdb_minus_tt(&self, tt: Epoch<Tt>) -> f64 {
        let series = tdb_minus_tt_fb(tt);
        // the segment's argument is TDB; d(TDB-TT)/dt < 2e-8, so the series value is a sufficient first guess
        match self.tt_minus_tdb_kernel(tt.to_tdb(series)) {
            Ok(Some(tt_minus_tdb)) => -tt_minus_tdb,
            _ => series,
        }
    }
}
