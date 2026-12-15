//! The result classes: frozen Python objects with one read-only attribute per contribution, and the
//! same numbers as columns of the vectorised calls. Each class is declared once (`record!`), so
//! the attributes of a scalar result and the keys of a vectorised one cannot drift apart.

use std::collections::BTreeMap;

use doppio::doppio_media::TropoSource;
use doppio::{DelayModel, legacy};
use pyo3::prelude::*;

use crate::mjd_sec;

/// What a field of a result class contributes to `repr()` and to the vectorised calls.
pub trait Field {
    fn repr(&self) -> String;
    /// Names of the float columns this field becomes (`prefix` is its attribute path), in the
    /// order of [`Field::values`]. Fields that are not numbers have none.
    fn names(_prefix: &str, _out: &mut Vec<String>) {}
    fn values(&self, _out: &mut Vec<f64>) {}
}

impl Field for f64 {
    fn repr(&self) -> String {
        if self.is_nan() { "nan".into() } else { format!("{self:?}") }
    }
    fn names(prefix: &str, out: &mut Vec<String>) {
        out.push(prefix.to_string());
    }
    fn values(&self, out: &mut Vec<f64>) {
        out.push(*self);
    }
}

/// `None` (not modelled) is NaN in a column.
impl<T: Field> Field for Option<T> {
    fn repr(&self) -> String {
        self.as_ref().map_or("None".into(), T::repr)
    }
    fn names(prefix: &str, out: &mut Vec<String>) {
        T::names(prefix, out);
    }
    fn values(&self, out: &mut Vec<f64>) {
        match self {
            Some(x) => x.values(out),
            None => {
                let mut names = Vec::new();
                T::names("", &mut names);
                out.extend(std::iter::repeat_n(f64::NAN, names.len()));
            }
        }
    }
}

impl Field for bool {
    fn repr(&self) -> String {
        if *self { "True".into() } else { "False".into() }
    }
}
impl Field for String {
    fn repr(&self) -> String {
        format!("{self:?}")
    }
}
/// An epoch as (MJD day, seconds of day).
impl Field for (i32, f64) {
    fn repr(&self) -> String {
        format!("({}, {:?})", self.0, self.1)
    }
}
impl Field for (f64, f64, f64) {
    fn repr(&self) -> String {
        format!("{self:?}")
    }
}
impl Field for BTreeMap<String, f64> {
    fn repr(&self) -> String {
        let items: Vec<String> = self.iter().map(|(k, v)| format!("{k:?}: {}", v.repr())).collect();
        format!("{{{}}}", items.join(", "))
    }
}

/// One result class: the struct, its Python face and its columns.
macro_rules! record {
    ($(#[$doc:meta])* $name:ident { $($(#[$fdoc:meta])* $field:ident: $ty:ty,)* }) => {
        $(#[$doc])*
        #[pyclass(frozen, get_all, module = "doppio")]
        #[derive(Clone)]
        pub struct $name { $($(#[$fdoc])* pub $field: $ty,)* }

        impl Field for $name {
            fn repr(&self) -> String {
                let fields = [$(format!("{}={}", stringify!($field), Field::repr(&self.$field))),*];
                format!("{}({})", stringify!($name), fields.join(", "))
            }
            fn names(prefix: &str, out: &mut Vec<String>) {
                let path = |field: &str| if prefix.is_empty() { field.to_string() } else { format!("{prefix}_{field}") };
                $(<$ty as Field>::names(&path(stringify!($field)), out);)*
            }
            fn values(&self, out: &mut Vec<f64>) {
                $(Field::values(&self.$field, out);)*
            }
        }

        #[pymethods]
        impl $name {
            fn __repr__(&self) -> String {
                self.repr()
            }
        }
    };
}

record! {
    /// Per-station terms of a delay: arrival-time increments [s] at that station. `None` = not
    /// modelled (counts as zero in the baseline sums).
    StationTerms {
        /// Azimuth (from north through east) and elevation [rad] of the aberrated vacuum direction;
        /// NaN at the geocentre.
        az: f64,
        el: f64,
        /// Slant tropospheric delay and its parts (`hydrostatic + wet + gradient`).
        troposphere: Option<f64>,
        troposphere_hydrostatic: Option<f64>,
        troposphere_wet: Option<f64>,
        troposphere_gradient: Option<f64>,
        /// What the troposphere was computed from: `vmf3`, `vmf1` (site product), `vmf3-grid` or
        /// `gpt3` (for a station the site product lacks), with `+gradients` if gradients were
        /// applied (a site product that carries them, and what stands in for such a product).
        troposphere_source: Option<String>,
        /// Ionospheric GROUP delay at the given frequency.
        ionosphere: Option<f64>,
        /// Slant TEC [electrons/m^2].
        stec: Option<f64>,
        /// Solar-plasma GROUP delay at the given frequency.
        solar_plasma: Option<f64>,
        axis_offset: Option<f64>,
        thermal: Option<f64>,
        antenna_gravity: Option<f64>,
        /// Station clock minus UTC (0 without a clock model).
        clock: f64,
    }
}

// The conversions destructure the Rust structs without `..`: a contribution added to the pipeline
// does not compile here until it is handed on to Python.

impl From<&doppio::StationTerms> for StationTerms {
    fn from(s: &doppio::StationTerms) -> Self {
        let doppio::StationTerms {
            az,
            el,
            troposphere,
            troposphere_source,
            ionosphere,
            stec,
            solar_plasma,
            axis_offset,
            thermal,
            antenna_gravity,
            clock,
        } = *s;
        let source = |s: TropoSource| match s {
            TropoSource::Site { kind, gradients } => {
                format!("{kind:?}{}", if gradients { "+gradients" } else { "" }).to_lowercase()
            }
            TropoSource::Grid { gradients } => format!("vmf3-grid{}", if gradients { "+gradients" } else { "" }),
            TropoSource::Gpt3 { gradients } => format!("gpt3{}", if gradients { "+gradients" } else { "" }),
        };
        StationTerms {
            az,
            el,
            troposphere: troposphere.map(|t| t.total),
            troposphere_hydrostatic: troposphere.map(|t| t.hydrostatic),
            troposphere_wet: troposphere.map(|t| t.wet),
            troposphere_gradient: troposphere.map(|t| t.gradient),
            troposphere_source: troposphere_source.map(source),
            ionosphere,
            stec,
            solar_plasma,
            axis_offset,
            thermal,
            antenna_gravity,
            clock,
        }
    }
}

record! {
    /// One delay with every contribution separate. Seconds, `station 2 - station 1`, for the
    /// wavefront that reaches station 1 at `utc`.
    Delay {
        /// Arrival at station 1: (MJD day, seconds of day), UTC.
        utc: (i32, f64),
        /// Sum of everything but `clock`: the group delay a correlator model needs.
        total: f64,
        /// Relativistic geometric delay (TT interval), gravitational terms included.
        geometric: f64,
        troposphere: f64,
        /// IERS (2010) eq. 11.10.
        atmosphere_coupling: f64,
        /// Ionosphere, GROUP sign.
        ionosphere: f64,
        /// Solar plasma, GROUP sign.
        solar_plasma: f64,
        axis_offset: f64,
        thermal: f64,
        antenna_gravity: f64,
        /// Clock offsets (station 2 - station 1); NOT part of `total`.
        clock: f64,
        /// `total` with the dispersive terms at the PHASE sign.
        phase_delay: f64,
        /// (u, v, w) [m]; near field: `u = -d(c tau)/d(RA cos Dec)`, `v = -d(c tau)/d(Dec)`,
        /// `w = -c * geometric`.
        u: f64,
        v: f64,
        w: f64,
        /// Near field only: `d(c tau)/d(range)` [m/m] of the target.
        d_range: Option<f64>,
        /// Near field only: `d(c tau)/d(position)` [m/m] of the target in the BCRS.
        gradient: Option<(f64, f64, f64)>,
        station1: StationTerms,
        station2: StationTerms,
        /// True for a body with a worldline (light-time model), false for a source (consensus model).
        near_field: bool,
        /// Anatomy of `geometric` [s]. Far field: `total`, `consensus`, `geometric`, `higher_order`.
        /// Near field: `total`, `tdb_delay`, `geometric`, `time_scales`, `legacy_double_shapiro`,
        /// `light_time` (target to station 1).
        model: BTreeMap<String, f64>,
        /// Gravitational delay per body [s] (name as doppio prints it).
        gravitational: BTreeMap<String, f64>,
    }
}

impl From<&doppio::Delay> for Delay {
    fn from(d: &doppio::Delay) -> Self {
        let doppio::Delay {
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
            clock,
            total,
            station1,
            station2,
            uvw,
            partials,
        } = d;
        let named = |terms: &[(&str, f64)]| terms.iter().map(|&(k, v)| (k.to_string(), v)).collect();
        let (anatomy, bodies): (BTreeMap<String, f64>, _) = match model {
            DelayModel::FarField(m) => (
                named(&[
                    ("total", m.total),
                    ("consensus", m.consensus),
                    ("geometric", m.geometric),
                    ("higher_order", m.higher_order),
                ]),
                &m.gravitational,
            ),
            DelayModel::NearField(m) => (
                named(&[
                    ("total", m.total),
                    ("tdb_delay", m.tdb_delay),
                    ("geometric", m.geometric),
                    ("time_scales", m.time_scales),
                    ("legacy_double_shapiro", m.legacy_double_shapiro),
                    ("light_time", m.leg1.total),
                ]),
                &m.shapiro,
            ),
        };
        Delay {
            utc: mjd_sec(*utc),
            total: *total,
            geometric: *geometric,
            troposphere: *troposphere,
            atmosphere_coupling: *atmosphere_coupling,
            ionosphere: *ionosphere,
            solar_plasma: *solar_plasma,
            axis_offset: *axis_offset,
            thermal: *thermal,
            antenna_gravity: *antenna_gravity,
            clock: *clock,
            phase_delay: d.phase_delay(),
            u: uvw.x,
            v: uvw.y,
            w: uvw.z,
            d_range: partials.map(|p| p.d_range),
            gradient: partials.map(|p| (p.gradient.x, p.gradient.y, p.gradient.z)),
            station1: station1.into(),
            station2: station2.into(),
            near_field: matches!(model, DelayModel::NearField(_)),
            model: anatomy,
            gravitational: bodies.iter().map(|&(body, t)| (body.to_string(), t)).collect(),
        }
    }
}

record! {
    /// (u, v, w) [m] of a baseline (see `Delay`).
    Uvw {
        u: f64,
        v: f64,
        w: f64,
    }
}

record! {
    /// Media and antenna terms of one leg of a Doppler link, as shifts [Hz] of the RECEIVED frequency
    /// (dispersive terms with the phase sign). `None` = not modelled.
    LegTerms {
        /// Carrier frequency of this leg at the station [Hz].
        carrier: f64,
        /// Direction of the spacecraft at the station [rad] and its rate [rad/s].
        az: f64,
        el: f64,
        az_rate: f64,
        el_rate: f64,
        troposphere: Option<f64>,
        ionosphere: Option<f64>,
        solar_plasma: Option<f64>,
        /// Antenna axis offset: the phase centre moves along the line of sight as the antenna tracks.
        axis_offset: Option<f64>,
        /// Sum of the modelled media and antenna terms [Hz].
        total: f64,
        /// Light time of the leg [s].
        light_time: f64,
    }
}

impl From<&doppio::LegTerms> for LegTerms {
    fn from(l: &doppio::LegTerms) -> Self {
        let doppio::LegTerms {
            carrier,
            az,
            el,
            az_rate,
            el_rate,
            troposphere,
            ionosphere,
            solar_plasma,
            axis_offset,
            light_time,
        } = *l;
        let total = l.total();
        LegTerms {
            carrier,
            az,
            el,
            az_rate,
            el_rate,
            troposphere,
            ionosphere,
            solar_plasma,
            axis_offset,
            total,
            light_time,
        }
    }
}

record! {
    /// One Doppler prediction: the frequency a receiver sees and what it is made of.
    Doppler {
        /// Reception on the receiver's clock (mid-count): (MJD day, seconds of day), UTC.
        utc: (i32, f64),
        /// Predicted received frequency [Hz]: `vacuum` plus the media of both legs.
        frequency: f64,
        /// The relativistic prediction without propagation media [Hz].
        vacuum: f64,
        /// Instantaneous received/transmitted frequency ratio, without the turnaround ratio.
        ratio: f64,
        downlink: LegTerms,
        /// `None` for a one-way link.
        uplink: Option<LegTerms>,
        /// Transmission on the transmitter's clock (2/3-way): (MJD day, seconds of day), UTC.
        utc_tx: Option<(i32, f64)>,
    }
}

impl From<&doppio::Doppler> for Doppler {
    fn from(d: &doppio::Doppler) -> Self {
        // `count` is the caller's own argument: not echoed
        let doppio::Doppler { utc, count: _, frequency, vacuum, ratio, downlink, uplink, utc_tx } = *d;
        Doppler {
            utc: mjd_sec(utc),
            frequency,
            vacuum,
            ratio,
            downlink: (&downlink).into(),
            uplink: uplink.as_ref().map(Into::into),
            utc_tx: utc_tx.map(mjd_sec),
        }
    }
}

record! {
    /// Where a station must point. Angles in radians.
    Pointing {
        /// (MJD day, seconds of day), UTC at the station.
        utc: (i32, f64),
        /// Astrometric (light-time corrected) ICRS right ascension and declination.
        ra: f64,
        dec: f64,
        /// Apparent direction on the GCRS axes (annual and diurnal aberration added).
        ra_apparent: f64,
        dec_apparent: f64,
        /// Vacuum azimuth and elevation of the apparent direction (NaN at the geocentre).
        az: f64,
        el: f64,
        /// Tropospheric bending: the antenna points at `el + refraction`. `None` unless asked for,
        /// or below the horizon.
        refraction: Option<f64>,
        /// Down-leg light time [s] (bodies only).
        light_time: Option<f64>,
    }
}

impl From<&doppio::Pointing> for Pointing {
    fn from(p: &doppio::Pointing) -> Self {
        let doppio::Pointing { utc, ra, dec, ra_apparent, dec_apparent, az, el, refraction, light_time } = *p;
        Pointing { utc: mjd_sec(utc), ra, dec, ra_apparent, dec_apparent, az, el, refraction, light_time }
    }
}

record! {
    /// One entry of the legacy-defect registry: a place where pypride deviated from correct physics
    /// (or used a superseded input) and for which doppio has a switch. Enable it with
    /// `[legacy] enable = ["<id>"]` in the configuration.
    Defect {
        id: String,
        title: String,
        /// `file:line` in pypride.
        location: String,
        /// `delay`, `doppler` or `both`.
        affects: String,
        /// Its size, as measured by the tests of the crate that owns the switch.
        effect: String,
    }
}

/// The registry, in table order.
pub fn defects() -> Vec<Defect> {
    let defect = |d: &legacy::Defect| Defect {
        id: d.id.to_string(),
        title: d.title.to_string(),
        location: d.location.to_string(),
        affects: format!("{:?}", d.affects).to_lowercase(),
        effect: d.effect.to_string(),
    };
    legacy::DEFECTS.iter().map(defect).collect()
}
