//! Feed rotation: the angle by which the feed of a station is turned against the sky.
//!
//! A feed sits fixed in its dish, and the mount decides how the dish turns about the line of
//! sight while it follows a source. For the two-axis mounts here the feed angle is the position
//! angle, from celestial north through east at the source, of the mount's fixed axis as it is
//! projected on the sky: the vertical of an alt-azimuth mount (the parallactic angle), the
//! pole of an equatorial mount (a constant, taken as 0), the horizontal east-west or
//! north-south axis of an X-Y mount. A Nasmyth focus looks along the elevation axis of an
//! alt-azimuth mount at a mirror that turns with the dish: its angle is the parallactic angle
//! plus the elevation where the mirror sends the beam to the right, minus where to the left.
//!
//! Circular feeds turn their phase with it, the two hands in opposite directions. In a
//! visibility as a FITS-IDI file has it, whose phase is that of its second station minus that of
//! its first (`doppio_fringe::antenna`), the feed angle `chi` of a station enters the phase of
//! that station as `-chi` in RR and `+chi` in LL ([`hand`]): the convention of Roberts et al.
//! (1994, ApJ 427, 718) for `R1 R2*`, and what the public EVN observation EG069F shows
//! (`docs/VERIFICATION.md`). Correlators leave it in. One hand alone does not notice between
//! a calibrator and a target next to it; the two hands of a station differ by twice the angle, and
//! by twice its change from a source to another tens of degrees away.
//!
//! Linear feeds mix their hands with the angle instead ([`response`]). The X feed of a station is
//! taken to lie along the feed angle `chi` and the Y feed a quarter turn further from north through
//! east. With the field at the source as its parts toward north and east, `(e_n, e_e)`, the feeds
//! see `X = e_n cos chi + e_e sin chi` and `Y = -e_n sin chi + e_e cos chi`, and
//!
//! `R = (X + i Y) / sqrt 2 = exp(-i chi) (e_n + i e_e) / sqrt 2`, `L = (X - i Y) / sqrt 2`
//!
//! are the circular hands with the phases above: `-chi` in R, `+chi` in L. That fixes the sign of
//! `i`: with the other one R and L change places. A source of unit flux that is not polarized so
//! gives, on a baseline of stations 1 and 2 (a visibility being the conjugate of its first station
//! times its second) with `d = chi_1 - chi_2`,
//!
//! * two linear stations: `XX = YY = cos d`, `XY = sin d`, `YX = -sin d`;
//! * a linear first and a circular second station: `XR = exp(i d) / sqrt 2`,
//!   `XL = exp(-i d) / sqrt 2`, `YR = i XR`, `YL = -i XL`.
//!
//! A Y feed that lies the other way round is a Y with the opposite sign: half a turn in the phase
//! between X and Y, which is measured anyway ([`crate::linear`]).

use doppio_core::{Epoch, Mat3, Utc, Vec3};
use doppio_earth::rotation::itrs_to_gcrs;
use doppio_image::Complex;
use doppio_station::geodesy::{enu_basis, geodetic_from_itrs};

/// Rotation rate of the Earth [rad/s] against the stars.
const EARTH_RATE: f64 = 7.292_115_146_7e-5;

/// A mount whose feed angle is computed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mount {
    AltAz,
    Equatorial,
    /// X-Y with the fixed axis horizontal, east-west (Hobart 26 m).
    XyEast,
    /// X-Y with the fixed axis horizontal, north-south.
    XyNorth,
    NasmythRight,
    NasmythLeft,
}

impl Mount {
    pub const ALL: [Mount; 6] =
        [Mount::AltAz, Mount::Equatorial, Mount::XyEast, Mount::XyNorth, Mount::NasmythRight, Mount::NasmythLeft];

    /// The mount of a `MNTSTA` code of a FITS-IDI file: 0 alt-azimuth, 1 equatorial, 3 X-Y (the
    /// fixed axis east-west), 4 and 5 Nasmyth, right and left. `None` for 2 (orbiting) and for
    /// codes that mean different mounts to different writers (6 and up).
    pub fn of_code(code: i32) -> Option<Mount> {
        match code {
            0 => Some(Mount::AltAz),
            1 => Some(Mount::Equatorial),
            3 => Some(Mount::XyEast),
            4 => Some(Mount::NasmythRight),
            5 => Some(Mount::NasmythLeft),
            _ => None,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Mount::AltAz => "altaz",
            Mount::Equatorial => "equatorial",
            Mount::XyEast => "xy-east",
            Mount::XyNorth => "xy-north",
            Mount::NasmythRight => "nasmyth-right",
            Mount::NasmythLeft => "nasmyth-left",
        }
    }

    /// The `MNTSTA` code a FITS-IDI file states the mount with; both kinds of X-Y mount are 3, as
    /// DiFX writes them.
    pub fn code(self) -> i32 {
        match self {
            Mount::AltAz => 0,
            Mount::Equatorial => 1,
            Mount::XyEast | Mount::XyNorth => 3,
            Mount::NasmythRight => 4,
            Mount::NasmythLeft => 5,
        }
    }

    /// A mount by its [`Mount::name`], whatever the case.
    pub fn parse(text: &str) -> Option<Mount> {
        Mount::ALL.into_iter().find(|m| m.name().eq_ignore_ascii_case(text.trim()))
    }
}

/// What a `MNTSTA` code says, for a message.
pub fn code_name(code: i32) -> String {
    match (Mount::of_code(code), code) {
        (Some(mount), _) => mount.name().to_string(),
        (None, 2) => "orbiting (code 2)".to_string(),
        (None, code) => format!("code {code}"),
    }
}

/// The sign of the feed angle in the phase of a station, for the Stokes code of a parallel
/// hand of circular feeds: -1 for RR (code -1), +1 for LL (code -2). `None` for anything else:
/// linear feeds mix their hands with the angle instead of turning their phase.
pub fn hand(stokes: i32) -> Option<f64> {
    match stokes {
        -1 => Some(-1.0),
        -2 => Some(1.0),
        _ => None,
    }
}

/// The kind of the feeds of a station.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Circular,
    Linear,
}

impl Kind {
    pub fn name(self) -> &'static str {
        match self {
            Kind::Circular => "circular",
            Kind::Linear => "linear",
        }
    }

    /// A kind by its [`Kind::name`], whatever the case.
    pub fn parse(text: &str) -> Option<Kind> {
        [Kind::Circular, Kind::Linear].into_iter().find(|k| k.name().eq_ignore_ascii_case(text.trim()))
    }

    /// The kind that a feed letter of a FITS-IDI file (`POLTYA`) says: `R` and `L` circular, `X`
    /// and `Y` linear.
    pub fn of_letter(letter: char) -> Option<Kind> {
        match letter.to_ascii_uppercase() {
            'R' | 'L' => Some(Kind::Circular),
            'X' | 'Y' => Some(Kind::Linear),
            _ => None,
        }
    }
}

/// Two by two complex numbers: what the two hands of a station (rows) make of two parts of a
/// signal (columns).
pub type Jones = [[Complex<f64>; 2]; 2];

/// The circular hands from the linear ones, as the module says: the rows R and L, the columns X
/// and Y, with the Y feed ahead of the X feed in phase by `xy` [rad] (its electronics), which is
/// taken out: `R = (X + i exp(-i xy) Y) / sqrt 2`, `L = (X - i exp(-i xy) Y) / sqrt 2`.
pub fn circular_from_linear(xy: f64) -> Jones {
    let (h, y) = (std::f64::consts::FRAC_1_SQRT_2, Complex::from_polar(std::f64::consts::FRAC_1_SQRT_2, -xy));
    let i = Complex::new(0.0, 1.0);
    [[Complex::new(h, 0.0), i * y], [Complex::new(h, 0.0), -i * y]]
}

/// What the two hands of feeds of `kind` at the feed angle `chi` [rad] make of the field at the
/// source: the rows the hands (X and Y, or R and L), the columns the parts of the field toward
/// north and toward east.
pub fn response(kind: Kind, chi: f64) -> Jones {
    let (sin, cos) = chi.sin_cos();
    let real = |x: f64| Complex::new(x, 0.0);
    let linear = [[real(cos), real(sin)], [real(-sin), real(cos)]];
    match kind {
        Kind::Linear => linear,
        Kind::Circular => times(&circular_from_linear(0.0), &linear),
    }
}

/// The product of two such matrices.
pub fn times(a: &Jones, b: &Jones) -> Jones {
    let cell = |p: usize, q: usize| a[p][0] * b[0][q] + a[p][1] * b[1][q];
    [[cell(0, 0), cell(0, 1)], [cell(1, 0), cell(1, 1)]]
}

/// The four products of a baseline, `[p][q]` with the hand `p` of its first and `q` of its second
/// station, from what its stations make of two parts of a signal (`first`, `second`) and how those
/// parts are correlated (`between`, `[k][l]` the conjugate of part `k` times part `l`): a
/// visibility is the conjugate of its first station times its second.
pub fn products(first: &Jones, between: &Jones, second: &Jones) -> Jones {
    let cell = |p: usize, q: usize| {
        let mut sum = Complex::new(0.0, 0.0);
        for k in 0..2 {
            for l in 0..2 {
                sum += first[p][k].conj() * between[k][l] * second[q][l];
            }
        }
        sum
    };
    [[cell(0, 0), cell(0, 1)], [cell(1, 0), cell(1, 1)]]
}

/// A source of unit flux that is not polarized, for [`products`].
pub const UNPOLARIZED: Jones =
    [[Complex::new(1.0, 0.0), Complex::new(0.0, 0.0)], [Complex::new(0.0, 0.0), Complex::new(1.0, 0.0)]];

/// A source of unit flux with the linear polarization `q` and `u` (north-south against
/// east-west, and the diagonals) and the circular polarization `v` as fractions of its flux, for
/// [`products`]: `[k][l]` the conjugate of the field toward north (0) or east (1) times the
/// other. `v` is counted positive for the hand R of [`response`]: with `v = 1` everything is in
/// RR and nothing in LL (`E_east = -i E_north`), and a linear feed has its Y a quarter turn
/// behind its X at every feed angle.
pub fn polarized(q: f64, u: f64, v: f64) -> Jones {
    [[Complex::new(1.0 + q, 0.0), Complex::new(u, -v)], [Complex::new(u, v), Complex::new(1.0 - q, 0.0)]]
}

/// The hand of a circularly polarized signal.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Hand {
    Right,
    Left,
}

impl Hand {
    pub fn name(self) -> &'static str {
        match self {
            Hand::Right => "R",
            Hand::Left => "L",
        }
    }

    /// `R` or `L`, `right` or `left`, `rcp` or `lcp`, whatever the case.
    pub fn parse(text: &str) -> Option<Hand> {
        match text.trim().to_ascii_lowercase().as_str() {
            "r" | "right" | "rcp" => Some(Hand::Right),
            "l" | "left" | "lcp" => Some(Hand::Left),
            _ => None,
        }
    }

    pub fn other(self) -> Hand {
        match self {
            Hand::Right => Hand::Left,
            Hand::Left => Hand::Right,
        }
    }

    /// A source that is all in this hand, for [`products`].
    pub fn sky(self) -> Jones {
        polarized(0.0, 0.0, if self == Hand::Right { 1.0 } else { -1.0 })
    }
}

/// Where the sky is over the Earth during a run: the celestial-to-terrestrial rotation (IAU
/// 2006/2000A; UT1 taken as UTC and no polar motion, 0.004 deg at most) at one epoch, and the
/// rotation of the Earth from there.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sky {
    to_earth: Mat3,
    /// The epoch [s since 0 h of the day the times count from].
    epoch: f64,
}

impl Sky {
    /// For times in seconds since 0 h UTC of the MJD `day0`, near `seconds`.
    pub fn new(day0: i32, seconds: f64) -> Sky {
        let utc = Epoch::<Utc>::new(day0, 0.0).shift(seconds);
        Sky { to_earth: itrs_to_gcrs(utc.to_tt(), utc.to_ut1(0.0), 0.0, 0.0, 0.0, 0.0).transpose(), epoch: seconds }
    }

    /// The unit vector to (`ra`, `dec`) [rad, ICRS] in the frame of the Earth at `seconds`.
    pub fn toward(&self, ra: f64, dec: f64, seconds: f64) -> Vec3 {
        let then = self.to_earth * Vec3::from_lon_lat(ra, dec);
        // the Earth has turned on: the sky has gone west
        let (sin, cos) = (EARTH_RATE * (seconds - self.epoch)).sin_cos();
        Vec3::new(then.x * cos + then.y * sin, -then.x * sin + then.y * cos, then.z)
    }
}

/// The feed of one station.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Feed {
    pub mount: Mount,
    /// East, north and up at the station, in the frame of the Earth.
    east: Vec3,
    north: Vec3,
    up: Vec3,
}

impl Feed {
    /// A feed on `mount` at the geocentric position `xyz` [m]; `None` at the geocenter (a file
    /// without station coordinates).
    pub fn new(mount: Mount, xyz: [f64; 3]) -> Option<Feed> {
        let place = Vec3::new(xyz[0], xyz[1], xyz[2]);
        if place.norm().is_nan() || place.norm() <= 1e3 {
            return None;
        }
        let geodetic = geodetic_from_itrs(place);
        let basis = enu_basis(geodetic.lon, geodetic.lat);
        Some(Feed { mount, east: basis.row(0), north: basis.row(1), up: basis.row(2) })
    }

    /// Elevation [rad] of the direction `toward` ([`Sky::toward`]).
    pub fn elevation(&self, toward: Vec3) -> f64 {
        self.up.dot(toward).clamp(-1.0, 1.0).asin()
    }

    /// The feed angle [rad] while the station looks at `toward`.
    pub fn angle(&self, toward: Vec3) -> f64 {
        // the position angle of a direction at the source: its parts toward east and north there
        let pole = Vec3::new(0.0, 0.0, 1.0);
        let (east, north) = (pole.cross(toward), pole - toward * pole.dot(toward));
        let angle = |axis: Vec3| axis.dot(east).atan2(axis.dot(north));
        match self.mount {
            Mount::AltAz => angle(self.up),
            Mount::Equatorial => 0.0,
            Mount::XyEast => angle(self.east),
            Mount::XyNorth => angle(self.north),
            Mount::NasmythRight => angle(self.up) + self.elevation(toward),
            Mount::NasmythLeft => angle(self.up) - self.elevation(toward),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{FRAC_PI_2, PI};

    /// A station at latitude `lat` on the meridian of longitude 0, on a sphere to 0.2 deg.
    fn feed(mount: Mount, lat: f64) -> Feed {
        Feed::new(mount, [6.371e6 * lat.cos(), 0.0, 6.371e6 * lat.sin()]).unwrap()
    }

    /// The direction at hour angle `h` and declination `dec` for that meridian.
    fn at(h: f64, dec: f64) -> Vec3 {
        Vec3::new(dec.cos() * h.cos(), -dec.cos() * h.sin(), dec.sin())
    }

    fn wrap(x: f64) -> f64 {
        (x + PI).rem_euclid(2.0 * PI) - PI
    }

    /// The textbook parallactic angle and the mounts that differ from it.
    #[test]
    fn mounts_turn_their_feeds_as_geometry_says() {
        let (lat, dec) = (50f64.to_radians(), 30f64.to_radians());
        let geodetic = |feed: &Feed| feed.up.z.asin();
        for h in [-1.2f64, -0.4, 0.3, 1.0] {
            let toward = at(h, dec);
            let altaz = feed(Mount::AltAz, lat);
            // the vertical of the ellipsoid, not of a sphere
            let phi = geodetic(&altaz);
            let parallactic = (h.sin() * phi.cos()).atan2(phi.sin() * dec.cos() - phi.cos() * dec.sin() * h.cos());
            assert!((altaz.angle(toward) - parallactic).abs() < 1e-12, "{h}");
            // west of the meridian the vertical is east of north at the source: positive
            assert_eq!(parallactic > 0.0, h > 0.0);
            assert_eq!(feed(Mount::Equatorial, lat).angle(toward), 0.0);
            let elevation = (phi.sin() * dec.sin() + phi.cos() * dec.cos() * h.cos()).asin();
            assert!((altaz.elevation(toward) - elevation).abs() < 1e-12);
            assert!((feed(Mount::NasmythRight, lat).angle(toward) - parallactic - elevation).abs() < 1e-12);
            assert!((feed(Mount::NasmythLeft, lat).angle(toward) - parallactic + elevation).abs() < 1e-12);
            // Dodson (2009): an east-west mount has arctan(cos H / (sin dec sin H))
            let east_west = h.cos().atan2(dec.sin() * h.sin());
            assert!(wrap(feed(Mount::XyEast, lat).angle(toward) - east_west).abs() < 1e-12);
            let north_south = (-phi.sin() * h.sin()).atan2(phi.cos() * dec.cos() + phi.sin() * dec.sin() * h.cos());
            assert!(wrap(feed(Mount::XyNorth, lat).angle(toward) - north_south).abs() < 1e-12);
        }
        // on the meridian south of the zenith the vertical points north at the source
        assert!(feed(Mount::AltAz, lat).angle(at(0.0, dec)).abs() < 1e-12);
        assert!((feed(Mount::XyEast, lat).angle(at(0.0, dec)) - FRAC_PI_2).abs() < 1e-12);
    }

    #[test]
    fn codes_names_and_hands() {
        assert_eq!(
            [0, 1, 3, 4, 5].map(Mount::of_code).map(Option::unwrap),
            [Mount::AltAz, Mount::Equatorial, Mount::XyEast, Mount::NasmythRight, Mount::NasmythLeft]
        );
        assert!(Mount::of_code(2).is_none() && Mount::of_code(6).is_none() && Mount::of_code(-1).is_none());
        for mount in Mount::ALL {
            assert_eq!(Mount::parse(&mount.name().to_uppercase()), Some(mount));
        }
        assert!(Mount::parse("dobsonian").is_none() && code_name(2).contains("orbiting") && code_name(0) == "altaz");
        assert_eq!([hand(-1), hand(-2), hand(-5), hand(1)], [Some(-1.0), Some(1.0), None, None]);
        assert!(Feed::new(Mount::AltAz, [0.0; 3]).is_none());
    }

    /// What the module says of linear feeds, hand by hand: the products of a source that is not
    /// polarized on baselines of two linear stations and of a linear and a circular one, and the
    /// circular hands made of linear ones. With the other sign of `i` the hands change places.
    #[test]
    fn linear_feeds_mix_their_hands_with_the_angle() {
        let (a, b) = (0.7, -0.4);
        let d: f64 = a - b;
        let near = |x: Complex<f64>, y: Complex<f64>| (x - y).norm() < 1e-12;
        let real = |x: f64| Complex::new(x, 0.0);
        let i = Complex::new(0.0, 1.0);
        let both = products(&response(Kind::Linear, a), &UNPOLARIZED, &response(Kind::Linear, b));
        assert!(near(both[0][0], real(d.cos())) && near(both[1][1], real(d.cos())));
        assert!(near(both[0][1], real(d.sin())) && near(both[1][0], real(-d.sin())));
        let mixed = products(&response(Kind::Linear, a), &UNPOLARIZED, &response(Kind::Circular, b));
        let h = std::f64::consts::FRAC_1_SQRT_2;
        assert!(near(mixed[0][0], Complex::from_polar(h, d)) && near(mixed[0][1], Complex::from_polar(h, -d)));
        assert!(near(mixed[1][0], i * mixed[0][0]) && near(mixed[1][1], -i * mixed[0][1]));
        // circular feeds: RR turns by -chi of the second station plus chi of the first, LL the
        // other way, and the cross hands of a source that is not polarized are empty
        let round = products(&response(Kind::Circular, a), &UNPOLARIZED, &response(Kind::Circular, b));
        assert!(near(round[0][0], Complex::from_polar(1.0, hand(-1).unwrap() * (b - a))));
        assert!(near(round[1][1], Complex::from_polar(1.0, hand(-2).unwrap() * (b - a))));
        assert!(round[0][1].norm() < 1e-12 && round[1][0].norm() < 1e-12);
        // linear feeds with a phase between X and Y, made circular with it: the same hands
        let xy = 1.9;
        let ahead = [[real(1.0), real(0.0)], [real(0.0), Complex::from_polar(1.0, xy)]];
        let made = times(&circular_from_linear(xy), &times(&ahead, &response(Kind::Linear, a)));
        let circular = response(Kind::Circular, a);
        assert!((0..4).all(|k| near(made[k / 2][k % 2], circular[k / 2][k % 2])));
        // with the phase half a turn off (the other sign of i) R is L and L is R
        let swapped = times(&circular_from_linear(xy + PI), &times(&ahead, &response(Kind::Linear, a)));
        assert!((0..4).all(|k| near(swapped[k / 2][k % 2], circular[1 - k / 2][k % 2])));
        assert_eq!([Kind::parse("Linear"), Kind::parse("round")], [Some(Kind::Linear), None]);
        assert_eq!(['r', 'Y', ' '].map(Kind::of_letter), [Some(Kind::Circular), Some(Kind::Linear), None]);
    }

    /// The sky turns west with the Earth, and where a source is over the Earth agrees with the
    /// sidereal time of the date to the precession since J2000.
    #[test]
    fn the_sky_turns_with_the_earth() {
        let sky = Sky::new(60000, 43200.0);
        let (ra, dec) = (1.0, 0.5);
        let (now, later) = (sky.toward(ra, dec, 43200.0), sky.toward(ra, dec, 43200.0 + 3600.0));
        let longitude = |v: Vec3| v.y.atan2(v.x);
        assert!((wrap(longitude(now) - longitude(later)) - EARTH_RATE * 3600.0).abs() < 1e-9);
        assert!((now.z - later.z).abs() < 1e-12 && (now.norm() - 1.0).abs() < 1e-12);
        let gmst = crate::image::sidereal_time(60000.5);
        assert!(wrap(longitude(now) - (ra - gmst)).abs() < 0.5f64.to_radians());
        // an hour on, from a new start or carried: the same to what nutation does in an hour
        let fresh = Sky::new(60000, 46800.0).toward(ra, dec, 46800.0);
        assert!((fresh - later).norm() < 1e-7);
    }
}
