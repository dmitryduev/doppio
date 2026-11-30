//! Zenith delays from surface meteorology.

/// Zenith hydrostatic delay [m] from the total pressure at the site, Saastamoinen (1972) as refined
/// by Davis et al. (1985): `0.0022768 p[hPa] / (1 - 0.00266 cos 2 lat - 0.28e-6 h)`.
/// `pressure` [Pa], ellipsoidal `lat` [rad], ellipsoidal `height` [m].
pub fn saastamoinen_zhd(pressure: f64, lat: f64, height: f64) -> f64 {
    0.002_276_8e-2 * pressure / (1.0 - 0.002_66 * (2.0 * lat).cos() - 0.28e-6 * height)
}

/// Zenith wet delay [m] of Askne & Nordius (1987), eq. 22, from the water-vapour pressure `wvp` [Pa]
/// at the site, the mean temperature of the vapour `tm` [K] and the vapour decrease factor `lambda`
/// (constants as in TU Wien `asknewet.f`).
pub fn askne_nordius_zwd(wvp: f64, tm: f64, lambda: f64) -> f64 {
    const K1: f64 = 77.604; // K/hPa
    const K2: f64 = 64.79; // K/hPa
    const K3: f64 = 377_600.0; // K^2/hPa
    const G_MEAN: f64 = 9.806_65; // m/s^2
    const R_DRY: f64 = 8.3143 / 28.965e-3; // J/(kg K)
    let k2p = K2 - K1 * 18.0152 / 28.9644;
    1e-6 * (k2p + K3 / tm) * R_DRY / ((lambda + 1.0) * G_MEAN) * (wvp / 100.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn documented_examples() {
        // the worked examples in the headers of TU Wien saasthyd.f ("zhd = 2.2763 m, value corrected
        // on Jan 16, 2025") and asknewet.f ("zwd = 0.1176 m"); both are printed to 0.1 mm
        let zhd = saastamoinen_zhd(1000e2, 48f64.to_radians(), 200.0);
        assert!((zhd - 2.2763).abs() < 5e-5, "{zhd}");
        let zwd = askne_nordius_zwd(10.9621e2, 273.8720, 2.8071);
        assert!((zwd - 0.1176).abs() < 5e-5, "{zwd}");
    }
}
