//! Zonal-tide variations of UT1 (periods 5 days to 18.6 years), used to regularise UT1 before the
//! daily series is interpolated (UT1R = UT1 - zonal tides) and restored afterwards.
//!
//! Model: IERS Conventions (2010) Table 8.1 (Yoder et al. 1981 elastic body tide, Wahr & Bergen
//! 1986 anelasticity, Kantha et al. 1998 ocean tides), 62 terms. Derived from the IERS Conventions
//! software routine RG_ZONT2.F ((C) IERS Conventions Center, see `LICENSE-IERS-CONVENTIONS` and
//! `REFERENCES.md` at the root of the repository):
//! the coefficient table is taken over unchanged (`tables.rs`); this evaluator differs from the
//! original by returning the analytic time derivative of the UT1 term and by not returning the
//! rotation-speed term. It is not IERS software and is not endorsed by the IERS.

use doppio_core::{Epoch, Tt};

use crate::fundarg::delaunay;
use crate::tables::ZONAL;

/// Zonal-tide terms of UT1 and LOD.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Zonal {
    /// UT1 - UT1R [s].
    pub dut1: f64,
    /// d(UT1 - UT1R)/dt [s/s] (analytic).
    pub dut1_rate: f64,
    /// LOD - LODR [s] (excess length of day; tabulated coefficients, equals `-86400 * dut1_rate`
    /// to the rounding of the table).
    pub dlod: f64,
}

/// Zonal tides at `tt`.
pub fn zonal_tides(tt: Epoch<Tt>) -> Zonal {
    let (arg, rate) = delaunay(tt.centuries());
    let mut z = Zonal::default();
    for (n, c) in &ZONAL {
        let mut p = 0.0;
        let mut dp = 0.0;
        for i in 0..5 {
            p += f64::from(n[i]) * arg[i];
            dp += f64::from(n[i]) * rate[i];
        }
        let (s, co) = p.sin_cos();
        z.dut1 += c[0] * s + c[1] * co;
        z.dut1_rate += dp * (c[0] * co - c[1] * s);
        z.dlod += c[2] * co + c[3] * s;
    }
    Zonal { dut1: z.dut1 * 1e-4, dut1_rate: z.dut1_rate * 1e-4, dlod: z.dlod * 1e-5 }
}
