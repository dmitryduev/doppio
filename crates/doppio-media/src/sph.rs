//! Unnormalised surface spherical harmonics of the VMF3 `b`, `c` coefficients.

/// `v[n][m] = P_nm(sin lat) cos(m lon)`, `w[n][m] = P_nm(sin lat) sin(m lon)` for `n, m < N`, with
/// unnormalised associated Legendre functions (no Condon-Shortley phase).
///
/// The recurrences are those of the VMF3 reference routine (TU Wien `vmf3.f90`, ported with the mapping
/// functions of `mapping.rs`; origin and terms: `REFERENCES.md` at the root of the repository).
pub(crate) struct Harmonics<const N: usize> {
    v: [[f64; N]; N],
    w: [[f64; N]; N],
}

impl<const N: usize> Harmonics<N> {
    /// `lat`, `lon` [rad].
    pub(crate) fn new(lat: f64, lon: f64) -> Self {
        let (x, y, z) = (lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin());
        let mut v = [[0.0; N]; N];
        let mut w = [[0.0; N]; N];
        v[0][0] = 1.0;
        v[1][0] = z;
        for n in 2..N {
            let nf = n as f64;
            v[n][0] = ((2.0 * nf - 1.0) * z * v[n - 1][0] - (nf - 1.0) * v[n - 2][0]) / nf;
        }
        for m in 1..N {
            let mf = m as f64;
            v[m][m] = (2.0 * mf - 1.0) * (x * v[m - 1][m - 1] - y * w[m - 1][m - 1]);
            w[m][m] = (2.0 * mf - 1.0) * (x * w[m - 1][m - 1] + y * v[m - 1][m - 1]);
            if m + 1 < N {
                v[m + 1][m] = (2.0 * mf + 1.0) * z * v[m][m];
                w[m + 1][m] = (2.0 * mf + 1.0) * z * w[m][m];
            }
            for n in m + 2..N {
                let nf = n as f64;
                v[n][m] = ((2.0 * nf - 1.0) * z * v[n - 1][m] - (nf + mf - 1.0) * v[n - 2][m]) / (nf - mf);
                w[n][m] = ((2.0 * nf - 1.0) * z * w[n - 1][m] - (nf + mf - 1.0) * w[n - 2][m]) / (nf - mf);
            }
        }
        Harmonics { v, w }
    }

    /// `(v, w)` pairs in the table order `(0,0), (1,0), (1,1), (2,0), ...`.
    pub(crate) fn terms(&self) -> impl Iterator<Item = (f64, f64)> + '_ {
        (0..N).flat_map(move |n| (0..=n).map(move |m| (self.v[n][m], self.w[n][m])))
    }
}
