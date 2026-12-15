//! Tropospheric slant delay and its rate for one station, direction and epoch.
//!
//! `delay = [zhd mf_h(el) + zwd mf_w(el) + mg_h(el) (Gn_h cos az + Ge_h sin az)
//!           + mg_w(el) (Gn_w cos az + Ge_w sin az)] / c`
//!
//! with the zenith delays, `a` coefficients and gradients taken from an explicit source chain
//! ([`TropoModel`]):
//!
//! * [`TropoModel::Site`]: a TU Wien site-wise product ([`VmfSite`]: VMF3, VMF3 + gradients, or legacy
//!   VMF1), linearly interpolated in time; mapping function without height correction. A station or
//!   epoch the product does not cover is an error.
//! * [`TropoModel::Gpt3`]: the empirical GPT3 climatology: Saastamoinen hydrostatic delay from the GPT3
//!   pressure, Askne-Nordius wet delay, GPT3 `a` coefficients through VMF3 with height correction,
//!   GPT3 gradients.
//! * [`TropoModel::SiteOrGpt3`]: the site product where it covers the station and epoch, GPT3
//!   otherwise. Which one was used is reported in [`TropoResult::source`]: never a silent switch,
//!   never a silent zero. If the site product carries no gradients (`.vmf3_r`), the GPT3 fallback
//!   leaves its gradients out as well, so that all stations of a run are treated alike (a mixed
//!   baseline would otherwise carry 20-35 ps at 10 deg elevation that is bookkeeping, not weather).
//! * [`TropoModel::SiteGridOrGpt3`]: the same chain with TU Wien's gridded product, evaluated at
//!   the station ([`GridSite`]), between the two: zenith delays of the same weather model as the
//!   site product instead of a climatology. Its `ah` refers to zero height (mapping function with
//!   height correction, as for GPT3), its meteorology is that of GPT3, and it obeys the same rule
//!   on gradients.
//!
//! The gradient mapping function is Chen & Herring (1997), `mg = 1 / (sin el tan el + C)` with
//! `C = 0.0031` (hydrostatic) and `0.0007` (wet).
//!
//! # Rate
//!
//! [`TropoResult::rate`] is the analytic time derivative of the delay: the elevation and azimuth
//! partials of the mapping functions times `el_rate`, `az_rate`, plus the time derivative of the
//! site-product zenith quantities (the slope of their linear interpolation, hence piecewise
//! constant, with steps at the 6-hourly epochs of typically 1e-15 s/s at the zenith and 6e-15 s/s
//! at 10 deg elevation; worst station on 2013-12-28: 1.6e-14 and 9e-14 s/s, the latter 0.76 mHz at
//! 8.4 GHz). Not included: the seasonal drift of
//! the VMF b, c coefficients and of the GPT3 climatology (< 1e-5 Hz at 8.4 GHz at 5 deg elevation).
//! The Doppler correction of a leg is `-f d(delay)/dt`.
//!
//! # Legacy defects (pypride) that are documented here but deliberately not reproduced
//!
//! * **SPD wet delay counted twice** (`classes.py:1727-1728`, `vintlib.py:15209-15214`, pypride >=
//!   2016-10-19, default `tropo_model = petrov`): the two columns of Petrov's slant-path-delay files
//!   are *total* and *water vapour* delay; legacy stored them as "dry" and "wet" and added them.
//!   Every delay was too large by the slant wet delay: 2..40 cm (0.07..1.3 ns) at the zenith, times
//!   2.9 at 20 deg and 5.6 at 10 deg; the tropospheric Doppler too large by 3..15 %.
//! * **SPD interpolated in elevation [deg]** (`classes.py:1739-1740`): a piecewise cubic over a grid
//!   that is uniform in mapping value with only two nodes (90 and 31.4 deg) above 31 deg: errors of
//!   -0.4..-1.2 m (-1.3..-4.1 ns) for elevations of 35..70 deg at sea-level sites, and a wrong sign
//!   of the elevation derivative (hence of the tropospheric Doppler) between 55 and 85 deg.
//! * **Gridded VMF1 evaluated with radians on a degree grid** (`classes.py:1842-1853`): stations
//!   missing from the TU Wien site list (NWNORCIA, CEBREROS, MALARGUE, ...) got the values of a
//!   sea-level point in the Gulf of Guinea, without height reduction: zenith delay too large by
//!   +0.25 m (+0.84 ns, +11 %) at New Norcia, +0.45 m (+1.5 ns, +21 %) at Cebreros and +0.83 m
//!   (+2.8 ns, +47 %) at Malargue on 2013-12-28, scaling the uplink tropospheric Doppler by the same
//!   percentage (about +1.5 mHz at 30 deg and +6 mHz at 15 deg elevation for New Norcia at X band).
//! * **Silent loss of the troposphere** (`classes.py:1782-1784`, `vintlib.py:12420-12427`): several
//!   failure paths left the delay at exactly 0. Here every such path is an error.

use doppio_core::constants::C;
use doppio_core::{Epoch, Error, Result, Utc};

use crate::gpt3::Gpt3Grid;
use crate::mapping::{GRADIENT_C_HYDROSTATIC, GRADIENT_C_WET, gradient_mf, marini, niell_height, vmf1_bc, vmf3_bc};
use crate::vmf_grid::GridSite;
use crate::vmf_site::{Meteo, VmfKind, VmfSample, VmfSite, Zenith};
use crate::zenith::{askne_nordius_zwd, saastamoinen_zhd};
use crate::{AzEl, Geodetic};

/// Where the tropospheric zenith quantities come from.
#[derive(Clone, Copy, Debug)]
pub enum TropoModel<'a> {
    /// Site-wise TU Wien product only.
    Site(&'a VmfSite),
    /// GPT3 climatology only.
    Gpt3(&'a Gpt3Grid),
    /// Site-wise product, falling back to GPT3 for stations or epochs it does not cover.
    SiteOrGpt3(&'a VmfSite, &'a Gpt3Grid),
    /// Site-wise product; where it does not cover the station or epoch, the gridded product at this
    /// station; GPT3 for an epoch that neither covers.
    SiteGridOrGpt3(&'a VmfSite, &'a GridSite, &'a Gpt3Grid),
}

/// What a result was actually computed from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TropoSource {
    /// Site-wise product; `gradients` tells whether it carried gradients (`.v3gr_r`). Without them
    /// the gradient term is not modelled (reported as 0).
    Site { kind: VmfKind, gradients: bool },
    /// Gridded product at the station; `gradients` tells whether gradients were applied (the grid
    /// carries them, V3GR, and so does the site product it stands in for).
    Grid { gradients: bool },
    /// GPT3 climatology; `gradients` tells whether its empirical gradients were applied (not when
    /// it stands in for a site product without gradients: the term is then 0 for every station).
    Gpt3 { gradients: bool },
}

/// Slant tropospheric delay [s] (or, as [`TropoResult::rate`], its time derivative [s/s]).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Troposphere {
    pub hydrostatic: f64,
    pub wet: f64,
    /// Azimuthal asymmetry (north/east gradients), hydrostatic plus wet.
    pub gradient: f64,
    /// `hydrostatic + wet + gradient`.
    pub total: f64,
}

/// Result of [`troposphere`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TropoResult {
    /// Slant delay [s].
    pub delay: Troposphere,
    /// d(delay)/dt [s/s] for the given `el_rate`, `az_rate`.
    pub rate: Troposphere,
    pub source: TropoSource,
    /// Zenith quantities used.
    pub zenith: Zenith,
    /// Surface weather for thermal deformation and refraction. The grid uses GPT3 weather.
    pub meteo: Meteo,
}

/// Tropospheric slant delay and rate at `station` (IVS name, used to look up site products) with
/// geodetic coordinates `site`, at `utc`, in the vacuum direction `dir`.
/// Fails for `el <= 0` and for anything the chosen source chain cannot provide.
pub fn troposphere(
    model: &TropoModel,
    station: &str,
    site: &Geodetic,
    utc: Epoch<Utc>,
    dir: &AzEl,
) -> Result<TropoResult> {
    if dir.el.is_nan() || dir.el <= 0.0 {
        return Err(Error::out_of_range("troposphere", format!("elevation {:.3} deg", dir.el.to_degrees())));
    }
    let mjd = utc.mjd();
    let (sample, source) = match *model {
        TropoModel::Site(product) => (product.sample(station, mjd)?, site_source(product)),
        TropoModel::Gpt3(grid) => (gpt3_sample(grid, mjd, site), TropoSource::Gpt3 { gradients: true }),
        TropoModel::SiteOrGpt3(product, gpt3) => chain(product, None, gpt3, station, site, mjd)?,
        TropoModel::SiteGridOrGpt3(product, gridded, gpt3) => chain(product, Some(gridded), gpt3, station, site, mjd)?,
    };
    let (z, dz) = (sample.zenith, sample.rate);

    // ponytail: b, c are held fixed in the rate (their seasonal drift is < 1e-7 of it); upgrade =
    // differentiate the day-of-year harmonics in vmf3_bc
    let [bh, ch, bw, cw] = match source {
        TropoSource::Site { kind: VmfKind::Vmf1, .. } => vmf1_bc(mjd, site.lat),
        _ => vmf3_bc(mjd, site.lat, site.lon),
    };
    let mh = marini(z.ah, bh, ch, dir.el);
    let mw = marini(z.aw, bw, cw, dir.el);
    // `ah` of GPT3 and of the grid refers to zero height; site-wise products refer to the station height
    let (hc, dhc_del) =
        if matches!(source, TropoSource::Site { .. }) { (0.0, 0.0) } else { niell_height(site.height, dir.el) };
    let hydrostatic = z.zhd * (mh.value + hc);
    let d_hydrostatic = dz.zhd * (mh.value + hc) + z.zhd * (mh.d_a * dz.ah + (mh.d_el + dhc_del) * dir.el_rate);
    let wet = z.zwd * mw.value;
    let d_wet = dz.zwd * mw.value + z.zwd * (mw.d_a * dz.aw + mw.d_el * dir.el_rate);

    let (sin_az, cos_az) = dir.az.sin_cos();
    let (mgh, dmgh) = gradient_mf(dir.el, GRADIENT_C_HYDROSTATIC);
    let (mgw, dmgw) = gradient_mf(dir.el, GRADIENT_C_WET);
    let gh = z.gn_h * cos_az + z.ge_h * sin_az;
    let gw = z.gn_w * cos_az + z.ge_w * sin_az;
    let gradient = mgh * gh + mgw * gw;
    let d_gradient = (dmgh * gh + dmgw * gw) * dir.el_rate
        + (mgh * (z.ge_h * cos_az - z.gn_h * sin_az) + mgw * (z.ge_w * cos_az - z.gn_w * sin_az)) * dir.az_rate
        + mgh * (dz.gn_h * cos_az + dz.ge_h * sin_az)
        + mgw * (dz.gn_w * cos_az + dz.ge_w * sin_az);

    let pack = |h: f64, w: f64, g: f64| Troposphere {
        hydrostatic: h / C,
        wet: w / C,
        gradient: g / C,
        total: (h + w + g) / C,
    };
    Ok(TropoResult {
        delay: pack(hydrostatic, wet, gradient),
        rate: pack(d_hydrostatic, d_wet, d_gradient),
        source,
        zenith: z,
        meteo: sample.meteo,
    })
}

fn site_source(product: &VmfSite) -> TropoSource {
    TropoSource::Site { kind: product.kind(), gradients: product.has_gradients() }
}

/// The site product, else what stands in for it: the gridded product at the station if there is
/// one and it covers the epoch, else GPT3.
fn chain(
    product: &VmfSite,
    gridded: Option<&GridSite>,
    gpt3: &Gpt3Grid,
    station: &str,
    site: &Geodetic,
    mjd: f64,
) -> Result<(VmfSample, TropoSource)> {
    let uncovered = |e: &Error| matches!(e, Error::Missing(_) | Error::OutOfRange { .. });
    match product.sample(station, mjd) {
        Ok(sample) => return Ok((sample, site_source(product))),
        Err(e) if !uncovered(&e) => return Err(e),
        Err(_) => {}
    }
    // a stand-in carries gradients only if the site product does: all stations alike
    let gradients = product.has_gradients();
    let (mut sample, source) = match gridded.map(|g| (g.has_gradients(), g.sample(mjd))) {
        Some((false, Ok(_))) if gradients => {
            return Err(Error::Missing(
                "horizontal gradients in the grid for a V3GR site product; use a V3GR grid".into(),
            ));
        }
        Some((_, Ok(mut sample))) => {
            // ponytail: the grid has no meteorology, so the thermal term and the refraction of such
            // a station run on the climatology. Upgrade = the pressure that the gridded zhd implies.
            sample.meteo = gpt3_sample(gpt3, mjd, site).meteo;
            (sample, TropoSource::Grid { gradients })
        }
        Some((_, Err(e))) if !uncovered(&e) => return Err(e),
        _ => (gpt3_sample(gpt3, mjd, site), TropoSource::Gpt3 { gradients }),
    };
    if !gradients {
        for z in [&mut sample.zenith, &mut sample.rate] {
            (z.gn_h, z.ge_h, z.gn_w, z.ge_w) = (0.0, 0.0, 0.0, 0.0);
        }
    }
    Ok((sample, source))
}

/// GPT3 turned into zenith delays: Saastamoinen for the hydrostatic and Askne-Nordius for the wet part.
fn gpt3_sample(grid: &Gpt3Grid, mjd: f64, site: &Geodetic) -> VmfSample {
    let g = grid.eval(mjd, site);
    VmfSample {
        zenith: Zenith {
            ah: g.ah,
            aw: g.aw,
            zhd: saastamoinen_zhd(g.pressure, site.lat, site.height),
            zwd: askne_nordius_zwd(g.wvp, g.tm, g.lambda),
            gn_h: g.gn_h,
            ge_h: g.ge_h,
            gn_w: g.gn_w,
            ge_w: g.ge_w,
        },
        // ponytail: seasonal drift of the climatology ignored in the rate (<= 3e-8 m/s at the zenith,
        // < 0.01 mHz at 8.4 GHz at 5 deg); upgrade = difference Gpt3Grid::eval in time
        rate: Zenith::default(),
        meteo: Meteo { pressure: g.pressure, temperature: g.temperature, wvp: g.wvp },
    }
}
