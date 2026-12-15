//! Observation-level API: one delay, one Doppler prediction, one pointing, one uvw at a time,
//! each returned as a struct that reports every contribution separately.
//!
//! Conventions (see `docs/ARCHITECTURE.md`): a delay is `tau = t2 - t1` for the wavefront that
//! reaches station 1 at the given UTC; per-station terms are arrival-time increments at that
//! station, so a baseline term is `term(station 2) - term(station 1)`. Dispersive terms are
//! reported with the GROUP sign in delays and applied with the PHASE sign in Doppler.

use std::f64::consts::TAU;
use std::sync::Arc;

use doppio_core::constants::{C, OMEGA_EARTH};
use doppio_core::{Body, Epoch, Error, GroundSite, Ramp, Result, State, Tt, Utc, Vec3, Worldline};
use doppio_media::troposphere::{TropoModel, TropoSource, Troposphere, troposphere};
use doppio_media::vmf_grid::GridSite;
use doppio_media::vmf_site::Meteo;
use doppio_media::{
    AzEl, Geodetic, Observable, dispersive_delay, iono_delay, slant_tec, solar_plasma, solar_plasma_far,
};
use doppio_model::doppler::one_way_averaged;
use doppio_model::farfield::{FarFieldInput, consensus_delay};
use doppio_model::{
    Clock, DelayPartials, FarFieldDelay, LightTime, NearFieldDelay, Terrestrial, Uplink, aberrate, delay_partials,
    near_field_delay, one_way, point_at, point_at_source, received_frequency, three_way, three_way_averaged,
};
use doppio_station::geodesy::az_el_gcrs;
use doppio_station::{Site, antenna};

use crate::config::FarField;
use crate::context::{Context, site_product_name};

/// A place that receives (or transmits): a ground station with all its site displacements, or
/// the geocentre.
#[derive(Clone)]
pub struct Observer {
    /// Canonical station name, or `GEOCENTR`.
    pub name: String,
    pub(crate) site: Option<Arc<Site>>,
    /// The troposphere of a station that the site product lacks: the gridded product at its place.
    pub(crate) tropo_grid: Option<Arc<GridSite>>,
    /// Station clock minus UTC: (offset [s], rate [s/s], reference epoch), e.g. from VEX `$CLOCK`.
    pub clock: Option<(f64, f64, Epoch<Utc>)>,
}

impl Observer {
    pub(crate) fn geocentre() -> Observer {
        Observer { name: "GEOCENTR".into(), site: None, tropo_grid: None, clock: None }
    }
    pub(crate) fn station(site: Site, tropo_grid: Option<Arc<GridSite>>) -> Observer {
        Observer { name: site.station().name.clone(), site: Some(Arc::new(site)), tropo_grid, clock: None }
    }
    /// Attach a clock model: `clock - UTC = offset + rate * (t - epoch)`. The offset enters
    /// [`Delay::clock`], the rate also the Doppler of this station (fractional frequency offset).
    pub fn with_clock(mut self, offset: f64, rate: f64, epoch: Epoch<Utc>) -> Observer {
        self.clock = Some((offset, rate, epoch));
        self
    }
    pub fn is_geocentre(&self) -> bool {
        self.site.is_none()
    }
    /// The bound station (catalogue entry, displacement options, geodetic position); `None` for
    /// the geocentre.
    pub fn site(&self) -> Option<&Site> {
        self.site.as_deref()
    }
    /// The observer as a `GroundSite`, for direct calls into `doppio_model`.
    pub fn ground(&self) -> &dyn GroundSite {
        match &self.site {
            Some(site) => site.as_ref(),
            None => &doppio_model::Geocentre,
        }
    }
    fn clock_offset(&self, utc: Epoch<Utc>) -> f64 {
        self.clock.map_or(0.0, |(offset, rate, epoch)| offset + rate * utc.since(epoch))
    }
}

/// What is observed: a body with a BCRS worldline (near field: light-time model) or a natural
/// radio source at infinity (far field: consensus model).
#[derive(Clone)]
pub enum Target {
    Body { name: String, worldline: Arc<dyn Worldline> },
    Source { name: String, k: Vec3 },
}

impl Target {
    /// A near-field target from any BCRS worldline.
    pub fn body(name: &str, worldline: Arc<dyn Worldline>) -> Target {
        Target::Body { name: name.to_string(), worldline }
    }
    /// A far-field source at ICRS right ascension and declination [rad].
    pub fn source(name: &str, ra: f64, dec: f64) -> Target {
        Target::Source { name: name.to_string(), k: Vec3::from_lon_lat(ra, dec) }
    }
    pub fn name(&self) -> &str {
        match self {
            Target::Body { name, .. } | Target::Source { name, .. } => name,
        }
    }
    pub fn is_near_field(&self) -> bool {
        matches!(self, Target::Body { .. })
    }
}

/// Per-station terms of a delay: arrival-time increments [s] at that station and the direction
/// they were evaluated for. `None` = not modelled (model switched off, no frequency given,
/// antenna parameters unknown, source at or below the horizon, geocentre); such a term counts
/// as zero in the baseline sums.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct StationTerms {
    /// Azimuth (from north through east) and elevation [rad] of the aberrated vacuum direction;
    /// NaN at the geocentre.
    pub az: f64,
    pub el: f64,
    /// Slant tropospheric delay: hydrostatic, wet, gradient, total.
    pub troposphere: Option<Troposphere>,
    /// What the troposphere was computed from (site product, gridded product or GPT3 climatology).
    pub troposphere_source: Option<TropoSource>,
    /// Ionospheric GROUP delay at the given frequency (the phase delay is its negative).
    pub ionosphere: Option<f64>,
    /// Slant TEC [electrons/m^2].
    pub stec: Option<f64>,
    /// Solar-plasma GROUP delay at the given frequency.
    pub solar_plasma: Option<f64>,
    pub axis_offset: Option<f64>,
    /// Antenna thermal deformation (temperature from the troposphere source).
    pub thermal: Option<f64>,
    /// Antenna gravitational deformation (surveyed antennas only).
    pub antenna_gravity: Option<f64>,
    /// Station clock minus UTC [s] (0 without a clock model).
    pub clock: f64,
}

/// The relativistic model behind a delay, with its own anatomy.
#[derive(Clone, Debug)]
pub enum DelayModel {
    FarField(FarFieldDelay),
    NearField(Box<NearFieldDelay>),
}

/// One delay with every contribution separate. All values in seconds, `station 2 - station 1`.
#[derive(Clone, Debug)]
pub struct Delay {
    /// Arrival of the wavefront at station 1 (UTC on that station's clock).
    pub utc: Epoch<Utc>,
    /// Relativistic geometric delay (TT interval): `[model] far_field` choice for sources, the
    /// light-time solution for bodies. Gravitational terms are inside (see `model`).
    pub geometric: f64,
    pub model: DelayModel,
    pub troposphere: f64,
    /// IERS (2010) eq. 11.10: station 2 moves while the troposphere holds the wavefront up at
    /// station 1, `t_atm1 * k.(w2 - w1)/c`.
    pub atmosphere_coupling: f64,
    /// Ionosphere, GROUP sign.
    pub ionosphere: f64,
    /// Solar plasma, GROUP sign.
    pub solar_plasma: f64,
    pub axis_offset: f64,
    pub thermal: f64,
    pub antenna_gravity: f64,
    /// Clock offsets (station 2 - station 1). NOT part of `total`: correlators apply clocks themselves.
    pub clock: f64,
    /// Sum of everything but `clock`: the group delay a correlator model needs.
    pub total: f64,
    pub station1: StationTerms,
    pub station2: StationTerms,
    /// (u, v, w) [m]. Far field: baseline `x2 - x1` (GCRS) projected on east, north and the
    /// source direction. Near field: `u = -d(c tau)/d(RA cos Dec)`, `v = -d(c tau)/d(Dec)` of the
    /// target as seen from the geocentre (which tend to the far-field u, v), `w = -c * geometric`.
    pub uvw: Vec3,
    /// Near field only: the analytic Jacobian of `c tau` with respect to the target position.
    pub partials: Option<DelayPartials>,
}

impl Delay {
    /// The total with the dispersive terms at the PHASE sign (carrier phase, phase referencing).
    pub fn phase_delay(&self) -> f64 {
        self.total - 2.0 * (self.ionosphere + self.solar_plasma)
    }
    /// `total + clock`: what the two station clocks would actually read.
    pub fn with_clock(&self) -> f64 {
        self.total + self.clock
    }
}

/// The radio link of a Doppler observable.
#[derive(Clone, Copy)]
pub enum Link<'a> {
    /// Spacecraft -> station; `frequency` is the proper transmitted frequency [Hz].
    OneWay { frequency: f64 },
    /// Station -> spacecraft -> the same station. `uplink` is the transmitted frequency on the
    /// station's UTC clock (constant: `Ramp::constant`), `turnaround` the transponder ratio.
    TwoWay { uplink: &'a Ramp, turnaround: f64 },
    /// Station `tx` -> spacecraft -> receiving station.
    ThreeWay { tx: &'a Observer, uplink: &'a Ramp, turnaround: f64 },
}

/// Media and antenna terms of one leg of a link, as frequency shifts [Hz] of the RECEIVED signal
/// (`-f d(delay)/dt`, dispersive terms with the phase sign). `None` = not modelled.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct LegTerms {
    /// Carrier frequency of this leg at the station [Hz].
    pub carrier: f64,
    /// Direction of the spacecraft at the station [rad] and its rate [rad/s].
    pub az: f64,
    pub el: f64,
    pub az_rate: f64,
    pub el_rate: f64,
    pub troposphere: Option<f64>,
    pub ionosphere: Option<f64>,
    pub solar_plasma: Option<f64>,
    /// Antenna axis offset: the phase centre moves along the line of sight as the antenna tracks
    /// (2 mHz at X band for a 1.5 m offset). `None` without a mount type and offset on record.
    pub axis_offset: Option<f64>,
    /// Light time of the leg [s].
    pub light_time: f64,
}

impl LegTerms {
    /// Sum of the modelled media and antenna terms [Hz].
    pub fn total(&self) -> f64 {
        self.troposphere.unwrap_or(0.0)
            + self.ionosphere.unwrap_or(0.0)
            + self.solar_plasma.unwrap_or(0.0)
            + self.axis_offset.unwrap_or(0.0)
    }
}

/// One Doppler prediction: the frequency a receiver sees, and what it is made of.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Doppler {
    /// Reception epoch on the receiver's UTC clock (mid-count for an averaged prediction).
    pub utc: Epoch<Utc>,
    /// Count interval [s]; `None` = instantaneous.
    pub count: Option<f64>,
    /// Predicted received frequency [Hz]: `vacuum + downlink.total() + uplink.total()`.
    pub frequency: f64,
    /// The relativistic prediction without propagation media [Hz] (averaged over the count
    /// interval if one was given).
    pub vacuum: f64,
    /// Instantaneous received/transmitted frequency ratio at `utc`, without the turnaround ratio
    /// (1-way: against the spacecraft's proper frequency).
    pub ratio: f64,
    /// Media of the down leg (at the receiver, reception epoch).
    pub downlink: LegTerms,
    /// Media of the up leg (at the transmitter, transmission epoch), scaled to the received
    /// frequency by the turnaround ratio. `None` for a one-way link.
    pub uplink: Option<LegTerms>,
    /// Transmission epoch on the transmitter's UTC clock (2/3-way).
    pub utc_tx: Option<Epoch<Utc>>,
}

/// Where a station must point.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pointing {
    pub utc: Epoch<Utc>,
    /// Astrometric (light-time corrected) ICRS right ascension and declination [rad].
    pub ra: f64,
    pub dec: f64,
    /// Apparent direction on the GCRS axes: astrometric plus annual and diurnal aberration.
    pub ra_apparent: f64,
    pub dec_apparent: f64,
    /// Vacuum azimuth and elevation [rad] of the apparent direction (NaN at the geocentre).
    pub az: f64,
    pub el: f64,
    /// Tropospheric bending [rad]: the antenna points at `el + refraction`. `None` unless asked
    /// for, or when the target is below the horizon.
    pub refraction: Option<f64>,
    /// Down-leg light time [s] (bodies only).
    pub light_time: Option<f64>,
}

/// A frequency, ratio or count interval from the caller: finite and positive, or an error that
/// names it (0, NaN and infinity used to come back as NaN rows or as unrelated errors).
fn positive(what: &str, x: f64) -> Result<f64> {
    if x.is_finite() && x > 0.0 {
        Ok(x)
    } else {
        Err(Error::out_of_range(what, format!("{x} is not a positive number")))
    }
}

/// What `site_media` returns besides the public struct: the rates Doppler needs.
struct SiteMedia {
    terms: StationTerms,
    tropo_rate: Option<f64>,
    stec_rate: Option<f64>,
    /// d(axis-offset delay)/dt [s/s] along the track.
    axis_rate: Option<f64>,
    az_rate: f64,
    el_rate: f64,
    meteo: Option<Meteo>,
}

impl Context {
    /// The observer lifted to the BCRS with the run's ephemeris and options.
    pub fn terrestrial<'a>(&'a self, obs: &'a Observer) -> Terrestrial<'a> {
        let clock = Clock { model: self.config.model.clock_model(), rate_offset: obs.clock.map_or(0.0, |c| c.1) };
        Terrestrial::new(obs.ground(), self.eph.as_ref(), &self.opts).with_clock(clock)
    }

    /// Direction-dependent terms at one station. `dir` is the aberrated GCRS unit vector towards
    /// the source, `ddir` its time derivative (zero when only delays are wanted).
    fn site_media(
        &self,
        obs: &Observer,
        utc: Epoch<Utc>,
        dir: Vec3,
        ddir: Vec3,
        freq: Option<f64>,
    ) -> Result<SiteMedia> {
        let clock = obs.clock_offset(utc);
        let Some(site) = &obs.site else {
            let terms = StationTerms { az: f64::NAN, el: f64::NAN, clock, ..Default::default() };
            return Ok(SiteMedia {
                terms,
                tropo_rate: None,
                stec_rate: None,
                axis_rate: None,
                az_rate: 0.0,
                el_rate: 0.0,
                meteo: None,
            });
        };
        let tt = utc.to_tt();
        let rot = self.earth.rotation(tt)?;
        let (az, el) = az_el_gcrs(site.enu(), rot.m, dir);
        // local east, north, up components and their rates
        let e = site.enu() * (rot.m.transpose() * dir);
        let de = site.enu() * (rot.dm.transpose() * dir + rot.m.transpose() * ddir);
        let horizontal = e.x * e.x + e.y * e.y;
        let (az_rate, el_rate) = if horizontal > 1e-12 {
            ((de.x * e.y - de.y * e.x) / horizontal, de.z / horizontal.sqrt())
        } else {
            (0.0, 0.0)
        };
        let mut terms = StationTerms { az, el, clock, ..Default::default() };
        let mut out =
            SiteMedia { terms, tropo_rate: None, stec_rate: None, axis_rate: None, az_rate, el_rate, meteo: None };
        let station = site.station();
        let g = site.geodetic();
        let geodetic = Geodetic { lat: g.lat, lon: g.lon, height: g.height };
        let azel = AzEl { az, el, az_rate, el_rate };
        let up = el > 0.0;

        if let (Some(t), true) = (&self.tropo, up) {
            // the site product where it has the station and epoch; else the gridded product, if
            // this station was given one; else the GPT3 climatology
            let model = match (&t.site, &obs.tropo_grid) {
                (Some(product), Some(gridded)) => TropoModel::SiteGridOrGpt3(product, gridded, &t.gpt3),
                (Some(product), None) => TropoModel::SiteOrGpt3(product, &t.gpt3),
                (None, _) => TropoModel::Gpt3(&t.gpt3),
            };
            let name = t.site.as_ref().and_then(|product| site_product_name(product, station));
            let r = troposphere(&model, name.unwrap_or(&station.name), &geodetic, utc, &azel)?;
            terms.troposphere = Some(r.delay);
            terms.troposphere_source = Some(r.source);
            out.tropo_rate = Some(r.rate.total);
            out.meteo = Some(r.meteo);
        }
        let meteo = out.meteo;
        if let (Some(maps), Some(f), true) = (&self.ionex, freq, up) {
            let opts = self.config.media.iono_options();
            let (stec, stec_rate) = match slant_tec(maps, &geodetic, &azel, utc, &opts) {
                Ok(tec) => (tec.stec, tec.stec_rate),
                // LEGACY iono-pierce-point: pypride's formula has no solution at low latitudes and
                // gave NaN there; so does this (the term and every total it enters)
                Err(Error::OutOfRange { what, .. }) if opts.legacy_pierce_point && what == "legacy pierce point" => {
                    (f64::NAN, f64::NAN)
                }
                Err(e) => return Err(e),
            };
            terms.ionosphere = Some(iono_delay(stec, f, Observable::Group, &opts));
            terms.stec = Some(stec);
            out.stec_rate = Some(stec_rate);
        }
        if let (Some(mount), Some(offset)) = (station.mount, station.axis_offset) {
            // vacuum elevation at vacuum speed: the antenna points at the refracted direction, but the
            // offset path lies in air of index n and n cos(el_apparent) = cos(el_vacuum) (Snell), so
            // bending and refractive index cancel. Calc 10/11 agree with this to 1 ppm.
            terms.axis_offset = Some(antenna::axis_offset_delay(mount, offset, g.lat, az, el));
            // its rate along the track, for Doppler (central difference over +-1 s: exact to 1e-8)
            // ponytail: the thermal and gravitational deformation rates are left out of Doppler:
            // millimetres times the elevation rate, < 0.02 mHz at X band
            let ao = |dt: f64| antenna::axis_offset_delay(mount, offset, g.lat, az + az_rate * dt, el + el_rate * dt);
            out.axis_rate = Some(0.5 * (ao(1.0) - ao(-1.0)));
            // ponytail: the structure temperature is the air temperature of the troposphere source at
            // the epoch itself (no 2 h / 6 h lag of steel and concrete): a few K, i.e. < 1 mm
            if let (Some(th), Some(m)) = (&station.thermal, &meteo) {
                let sign = self.config.stations.legacy_thermal_sign;
                terms.thermal =
                    Some(antenna::thermal_delay(th, mount, offset, g.lat, az, el, m.temperature, m.temperature, sign));
            }
        }
        // an elevation outside the surveyed table is "no model", like an unsurveyed antenna
        terms.antenna_gravity = station.gravity_delay(el, tt).ok().flatten();
        out.terms = terms;
        Ok(out)
    }

    /// Solar-plasma electron column [electrons/m^2] between a station and the target.
    fn plasma_tec(
        &self,
        observer: Vec3,
        emitter: Option<Vec3>,
        dir: Vec3,
        tdb: Epoch<doppio_core::Tdb>,
    ) -> Result<Option<f64>> {
        let Some(model) = &self.plasma else { return Ok(None) };
        let sun = self.eph.state(Body::SUN, tdb)?.pos;
        let path = match emitter {
            Some(x0) => solar_plasma(model, observer, x0, sun)?,
            None => solar_plasma_far(model, observer, dir, sun)?,
        };
        Ok(Some(path.tec))
    }

    /// The delay `t2 - t1` between two observers for the wavefront of `target` that reaches
    /// `obs1` at `utc`, with every contribution separate. `frequency` [Hz] is needed for the
    /// dispersive terms (ionosphere, solar plasma); without it they are not modelled.
    pub fn delay(
        &self,
        obs1: &Observer,
        obs2: &Observer,
        target: &Target,
        utc: Epoch<Utc>,
        frequency: Option<f64>,
    ) -> Result<Delay> {
        let frequency = frequency.map(|f| positive("frequency of the dispersive terms [Hz]", f)).transpose()?;
        let tt = utc.to_tt();
        let (s1, s2) = (self.terrestrial(obs1), self.terrestrial(obs2));
        // per case: geometric delay, model, directions at the two stations (GCRS axes, vacuum),
        // BCRS states of the stations, emitter position, uvw, partials
        let (geometric, model, dirs, bcrs, emitter, uvw, partials, tdb);
        match target {
            Target::Source { k, .. } => {
                let e1 = s1.at_tt(tt)?;
                let g2 = obs2.ground().gcrs_state(tt)?;
                // ponytail: station 2's acceleration as centripetal about the GCRS z axis (the CIP is
                // within 0.4 deg of it until 2030): 1e-2 of a 0.03 ps term, and two site evaluations saved
                let a2 = Vec3::new(g2.pos.x, g2.pos.y, 0.0) * -(OMEGA_EARTH * OMEGA_EARTH);
                let bodies = self
                    .opts
                    .bodies
                    .iter()
                    .map(|&b| Ok((b, self.eph.gm(b)?, self.eph.state(b, e1.tdb)?)))
                    .collect::<Result<_>>()?;
                let ff = consensus_delay(&FarFieldInput {
                    k: *k,
                    x1: e1.gcrs.pos,
                    x2: g2.pos,
                    w2: g2.vel,
                    a2,
                    earth: e1.earth,
                    bodies,
                    gamma: self.opts.gamma,
                    legacy_earth_shapiro: self.opts.legacy_earth_shapiro,
                });
                geometric = match self.config.model.far_field {
                    FarField::Total => ff.total,
                    FarField::Consensus => ff.consensus,
                };
                let x1 = e1.state();
                let x2 = State { pos: e1.earth.pos + g2.pos, vel: e1.earth.vel + g2.vel };
                (dirs, bcrs, emitter, tdb) = ([*k, *k], [x1, x2], None, e1.tdb);
                uvw = doppio_model::uvw(g2.pos - e1.gcrs.pos, *k);
                (model, partials) = (DelayModel::FarField(ff), None);
            }
            Target::Body { worldline, .. } => {
                let nf = near_field_delay(worldline.as_ref(), &s1, &s2, tt)?;
                geometric = nf.total;
                let x0 = nf.leg1.emitter.pos;
                let (x1, x2) = (nf.leg1.receiver, nf.station2);
                dirs = [(x0 - x1.pos).unit(), (x0 - x2.pos).unit()];
                (bcrs, emitter, tdb) = ([x1, x2], Some(x0), nf.leg1.t_recv);
                let p = delay_partials(&nf, self.eph.state(Body::EARTH, tdb)?.pos);
                uvw = Vec3::new(-p.d_ra_cosdec, -p.d_dec, -C * geometric);
                (model, partials) = (DelayModel::NearField(Box::new(nf)), Some(p));
            }
        }
        let mut st = [StationTerms::default(); 2];
        for (i, obs) in [obs1, obs2].into_iter().enumerate() {
            // the 20 ms between the two arrivals do not matter for directions and media
            let apparent = aberrate(dirs[i], bcrs[i].vel);
            st[i] = self.site_media(obs, utc, apparent, Vec3::default(), frequency)?.terms;
            if let (Some(f), false) = (frequency, obs.is_geocentre())
                && let Some(tec) = self.plasma_tec(bcrs[i].pos, emitter, dirs[i], tdb)?
            {
                st[i].solar_plasma = Some(dispersive_delay(tec, f, Observable::Group));
            }
        }
        let diff = |f: fn(&StationTerms) -> Option<f64>| f(&st[1]).unwrap_or(0.0) - f(&st[0]).unwrap_or(0.0);
        let troposphere = diff(|s| s.troposphere.map(|t| t.total));
        // BCRS velocity differences stand in for the GCRS ones (relative error 1e-6 of a 0.1 ps term)
        let atmosphere_coupling =
            st[0].troposphere.map_or(0.0, |t| t.total) * dirs[0].dot(bcrs[1].vel - bcrs[0].vel) / C;
        let ionosphere = diff(|s| s.ionosphere);
        let solar_plasma = diff(|s| s.solar_plasma);
        let axis_offset = diff(|s| s.axis_offset);
        let thermal = diff(|s| s.thermal);
        let antenna_gravity = diff(|s| s.antenna_gravity);
        let total = geometric
            + troposphere
            + atmosphere_coupling
            + ionosphere
            + solar_plasma
            + axis_offset
            + thermal
            + antenna_gravity;
        Ok(Delay {
            utc,
            geometric,
            model,
            troposphere,
            atmosphere_coupling,
            ionosphere,
            solar_plasma,
            axis_offset,
            thermal,
            antenna_gravity,
            clock: st[1].clock - st[0].clock,
            total,
            station1: st[0],
            station2: st[1],
            uvw,
            partials,
        })
    }

    /// (u, v, w) [m] of the baseline `obs1 -> obs2` for `target` at `utc` (see [`Delay::uvw`]),
    /// without any media computation.
    pub fn uvw(&self, obs1: &Observer, obs2: &Observer, target: &Target, utc: Epoch<Utc>) -> Result<Vec3> {
        let tt = utc.to_tt();
        match target {
            Target::Source { k, .. } => {
                Ok(doppio_model::uvw(obs2.ground().gcrs_state(tt)?.pos - obs1.ground().gcrs_state(tt)?.pos, *k))
            }
            Target::Body { worldline, .. } => {
                let nf = near_field_delay(worldline.as_ref(), &self.terrestrial(obs1), &self.terrestrial(obs2), tt)?;
                let p = delay_partials(&nf, self.eph.state(Body::EARTH, nf.leg1.t_recv)?.pos);
                Ok(Vec3::new(-p.d_ra_cosdec, -p.d_dec, -C * nf.total))
            }
        }
    }

    /// Media and antenna terms of one leg at its ground end, as shifts of the received frequency [Hz].
    /// `leg` runs spacecraft -> station for the down leg and station -> spacecraft for the up
    /// leg; `scale` converts a shift of the leg's carrier into a shift of the received frequency.
    fn leg_terms(&self, obs: &Observer, leg: &LightTime, down: bool, carrier: f64, scale: f64) -> Result<LegTerms> {
        let (station, craft, t_station) =
            if down { (leg.receiver, leg.emitter, leg.t_recv) } else { (leg.emitter, leg.receiver, leg.t_emit) };
        let d = craft.pos - station.pos;
        let rho = d.norm();
        let dir = d / rho;
        // ponytail: the light-time rate (1e-4) is ignored in the direction rate: 1e-4 of a mHz term
        let rel = craft.vel - station.vel;
        let ddir = (rel - dir * dir.dot(rel)) / rho;
        let utc = self.eph.tt(t_station).to_utc();
        // down: `dir` points at where the light comes from. Up: it is the way the ray leaves, and a
        // ray leaving along n is, in the station's frame, minus the apparent place of a source at
        // -n: -aberrate(-n, v) = aberrate(n, -v)
        let apparent = aberrate(dir, if down { station.vel } else { -station.vel });
        let m = self.site_media(obs, utc, apparent, ddir, Some(carrier))?;
        let shift = |rate: f64| -carrier * rate * scale;
        let opts = self.config.media.iono_options();
        let solar_plasma = match &self.plasma {
            Some(model) if !obs.is_geocentre() => {
                let sun = self.eph.state(Body::SUN, t_station)?;
                let (_, tec_rate) = doppio_media::solar_plasma_rate(model, station, craft, sun)?;
                Some(shift(dispersive_delay(tec_rate, carrier, Observable::Phase)))
            }
            _ => None,
        };
        Ok(LegTerms {
            carrier,
            az: m.terms.az,
            el: m.terms.el,
            az_rate: m.az_rate,
            el_rate: m.el_rate,
            troposphere: m.tropo_rate.map(shift),
            ionosphere: m.stec_rate.map(|r| shift(iono_delay(r, carrier, Observable::Phase, &opts))),
            solar_plasma,
            axis_offset: m.axis_rate.map(shift),
            light_time: leg.total,
        })
    }

    /// Predicted received frequency of `target` at `rx` for reception at `utc` on the receiver's
    /// clock: instantaneous (`count = None`) or the mean over the count interval centred on `utc`.
    /// Closed-loop receivers (DSN ODF, ESA IFMS) deliver count means; PRIDE frequency detections
    /// are instantaneous values at their time tag (a phase polynomial evaluated at mid-window:
    /// measured on GR035, docs/verification/gr035_doppler.md), so they take `count = None`.
    /// Media terms are evaluated at mid-count. The receiver may be the geocentre, which has no media
    /// (the transmitter of a two- or three-way link is a ground station). Fails for a far-field source.
    pub fn doppler(
        &self,
        rx: &Observer,
        target: &Target,
        link: &Link,
        utc: Epoch<Utc>,
        count: Option<f64>,
    ) -> Result<Doppler> {
        let Target::Body { worldline, name } = target else {
            return Err(Error::Other(format!(
                "Doppler needs a body with a worldline, {} is a radio source",
                target.name()
            )));
        };
        let count = count.map(|t| positive("count interval [s]", t)).transpose()?;
        match *link {
            Link::OneWay { frequency } => positive("transmitted frequency [Hz]", frequency)?,
            Link::TwoWay { turnaround, .. } | Link::ThreeWay { turnaround, .. } => {
                positive("turnaround ratio", turnaround)?
            }
        };
        let sc = worldline.as_ref();
        let tt: Epoch<Tt> = utc.to_tt();
        let station = self.terrestrial(rx);
        const NODES: usize = 4;
        let (tx, ramp, turnaround) = match *link {
            Link::OneWay { frequency } => {
                let now = one_way(sc, &station, tt)?;
                let mean = match count {
                    Some(t) => one_way_averaged(sc, &station, tt, t, NODES)?,
                    None => now.ratio,
                };
                let vacuum = frequency * mean;
                let downlink = self.leg_terms(rx, &now.down, true, vacuum, 1.0)?;
                return Ok(Doppler {
                    utc,
                    count,
                    frequency: vacuum + downlink.total(),
                    vacuum,
                    ratio: now.ratio,
                    downlink,
                    uplink: None,
                    utc_tx: None,
                });
            }
            Link::TwoWay { uplink, turnaround } => (rx, uplink, turnaround),
            Link::ThreeWay { tx, uplink, turnaround } => (tx, uplink, turnaround),
        };
        // the geocentre can receive (no media there: the frequency a correlator's phase centre sees)
        if tx.is_geocentre() {
            return Err(Error::Other(format!("2/3-way Doppler of {name} needs a ground station that transmits")));
        }
        let transmitter = self.terrestrial(tx);
        let up = Uplink { ramp, turnaround };
        let now = three_way(&transmitter, sc, &station, tt)?;
        let vacuum = match count {
            Some(t) => three_way_averaged(&transmitter, sc, &station, tt, t, NODES, &up)?,
            None => received_frequency(&now, &up)?,
        };
        let utc_tx = now.utc_tx();
        let f_up = positive("uplink frequency [Hz]", ramp.freq(utc_tx)?)?;
        let downlink = self.leg_terms(rx, &now.down, true, vacuum, 1.0)?;
        // a shift of the uplink carrier comes back multiplied by the turnaround ratio
        let uplink = self.leg_terms(tx, &now.up, false, f_up, turnaround)?;
        Ok(Doppler {
            utc,
            count,
            frequency: vacuum + downlink.total() + uplink.total(),
            vacuum,
            ratio: now.ratio,
            downlink,
            uplink: Some(uplink),
            utc_tx: Some(utc_tx),
        })
    }

    /// Where `obs` sees `target` at `utc`: astrometric and apparent RA/Dec, azimuth/elevation and,
    /// on request, the tropospheric bending (needs `[media] troposphere` for the meteorology).
    pub fn pointing(&self, obs: &Observer, target: &Target, utc: Epoch<Utc>, refraction: bool) -> Result<Pointing> {
        let tt = utc.to_tt();
        let station = self.terrestrial(obs);
        let p = match target {
            Target::Body { worldline, .. } => point_at(worldline.as_ref(), &station, tt)?,
            Target::Source { k, .. } => point_at_source(*k, &station, tt)?,
        };
        let m = self.site_media(obs, utc, p.apparent, Vec3::default(), None)?;
        if refraction && self.tropo.is_none() && !obs.is_geocentre() {
            return Err(Error::Missing(
                "surface meteorology for refraction: set [media] troposphere to vmf3 or gpt3".into(),
            ));
        }
        let bending = m.meteo.filter(|_| refraction).map(|meteo| doppio_media::refraction::bending(m.terms.el, &meteo));
        let ((ra, dec), (ra_apparent, dec_apparent)) = (p.astrometric_radec(), p.apparent_radec());
        Ok(Pointing {
            utc,
            ra: ra.rem_euclid(TAU),
            dec,
            ra_apparent: ra_apparent.rem_euclid(TAU),
            dec_apparent,
            az: m.terms.az,
            el: m.terms.el,
            refraction: bending,
            light_time: p.leg.map(|l| l.total),
        })
    }
}
