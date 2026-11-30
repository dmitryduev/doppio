//! Kernel-backed worldlines.

use std::sync::Arc;

use doppio_core::{Body, Epoch, Result, State, Tdb, Worldline};

use crate::kernels::Kernels;

/// The BCRS worldline of a body (spacecraft, planet centre, barycentre...) taken from a shared
/// kernel pool: geometric state relative to the SSB, ICRF axes, [m, m/s], at TDB.
#[derive(Clone)]
pub struct KernelBody {
    pub kernels: Arc<Kernels>,
    pub body: Body,
}

/// A spacecraft whose orbit comes from SPK kernels.
pub type Spacecraft = KernelBody;

impl KernelBody {
    pub fn new(kernels: Arc<Kernels>, body: Body) -> KernelBody {
        KernelBody { kernels, body }
    }
}

impl Worldline for KernelBody {
    fn state(&self, tdb: Epoch<Tdb>) -> Result<State> {
        self.kernels.state(self.body, Body::SSB, tdb)
    }
}
