//! Model options: the gravitating bodies, PPN gamma and the opt-in legacy (pypride) defects.

use doppio_core::Body;
use doppio_core::constants::GAMMA;

/// Options shared by every model of this crate. `Default` is the correct physics; each `legacy_*`
/// switch re-introduces one documented defect of pypride (file:line refer to
/// `src/pypride/vintlib.py` at HEAD e5b0659) so that old products can be reproduced and the size
/// of each defect measured (see `tests/legacy.rs` for the numbers quoted below).
#[derive(Clone, Debug, PartialEq)]
pub struct ModelOptions {
    /// Bodies whose gravity enters the potential at the geocentre, the relativistic light-time
    /// (Shapiro) terms and proper-time rates. The `Ephemeris` must provide a state and a GM for
    /// each of them (a missing body is an error, never a silent zero).
    pub bodies: Vec<Body>,
    /// PPN gamma (1 in general relativity).
    pub gamma: f64,
    /// Convergence threshold of the light-time Newton iteration [s]. The effective threshold is
    /// `max(light_time_tol, 2 ulp(L))`: a light time above 450 s is itself only resolved to 1e-13 s.
    pub light_time_tol: f64,

    /// vintlib.py:16923 (`delay_nf_moyer`, also 16561): the gravitational delay difference
    /// `T_g_21` of all bodies but the Earth is added to a TDB delay that already contains it.
    /// Effect on a geocentre-station baseline: diurnal, up to 480 ps at the Mars Express geometry
    /// of GR035 and 590 ps at the Venus Express geometry of EM081c (-416 / -476 ps for the
    /// station and epoch of the audit notes); equivalent to shifting the target by ~2-4 mas.
    pub legacy_double_shapiro: bool,
    /// vintlib.py:17320-17324 and 17633-17637 (`doppler_bc`): `2GM/c^2` added to the range rates
    /// instead of the distances in d(RLT)/dt, and the term applied as a factor `(1 + z_sh)`.
    /// Effect: +1.06e-13 per leg at the GR035 geometry, i.e. +1.80 mHz on 2/3-way X-band Doppler
    /// (+5.7 mHz at the EM081c geometry); the same for every station, constant over a pass.
    pub legacy_shapiro_rate_bracket: bool,
    /// vintlib.py:17318-17331 and 17631-17644 (`doppler_bc`): station clocks are ideal
    /// proper-time clocks in the potential of a point-mass Earth (no J2), instead of clocks that
    /// realise TT. Effect: `-7.55e-13 P2(sin lat) + g H/c^2` per station clock (H above the geoid,
    /// 1.09e-13 per km: 1.5e-13 at Hartebeesthoek, 4.1e-13 on Mauna Kea), seen in one-way and as
    /// the station-pair difference in three-way (sea-level stations at latitude -31 deg -> 60 deg:
    /// +4.7 mHz at X band); zero in two-way.
    pub legacy_point_mass_earth_clock: bool,
    /// vintlib.py:16622-16623 (also 15998, 16413; all Moyer-type near-field routines): station 2
    /// is taken at the GCRS epoch of the arrival at station 1 instead of the epoch that is
    /// simultaneous in the BCRS. Effect: `-(V_E.b)(K.w_2)/c^3`, up to 3.3 ps (0.7-1.1 ps at the
    /// GR035 / EM081c geometries), constant + semi-diurnal.
    pub legacy_no_simultaneity: bool,
    /// The Earth's own gravitational delay as pypride treated it: vintlib.py:15809-15810,
    /// 15867-15868 (`delay_iers`: dropped when one station is the geocentre: -18 ps at 60 deg
    /// elevation, elevation dependent), 16899 (`delay_nf_moyer`: the geocentre leg gets no Earth
    /// term, the station leg an unregularised one: +328 ps, nearly constant) and 17101
    /// (`delay_nf_fukushima`: no Earth term at all: 9 ps here).
    pub legacy_earth_shapiro: bool,
    /// vintlib.py:17172-17174 (`doppler_bc`): the receiver's BCRS velocity is scaled by
    /// `1 - 2U/c^2 - L_C` with an element-wise square of the station velocity, instead of
    /// eq. 5 of Duev et al. 2012. Effect: -1e-8 of the receiver's rotational Doppler, <= 0.13 mHz
    /// at X band, diurnal (0.06-0.10 mHz at the GR035 geometry).
    pub legacy_receiver_velocity: bool,
}

impl Default for ModelOptions {
    fn default() -> Self {
        ModelOptions {
            bodies: Body::GRAVITATING.to_vec(),
            gamma: GAMMA,
            light_time_tol: 1e-13,
            legacy_double_shapiro: false,
            legacy_shapiro_rate_bracket: false,
            legacy_point_mass_earth_clock: false,
            legacy_no_simultaneity: false,
            legacy_earth_shapiro: false,
            legacy_receiver_velocity: false,
        }
    }
}
