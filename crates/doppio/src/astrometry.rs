//! A single calibrated feed basis for line and continuum astrometry.
//!
//! Use the same geometry, X-Y measurements and model convention as phase
//! referencing and the FITS-IDI fringe fitter. Keep every channel and epoch
//! distinct. The carrier solver must never turn one line into a group delay.

use std::path::Path;

use doppio_core::{Error, Result};
use doppio_image::Complex;

use crate::Context;
use crate::feed::{self, Hand, Kind, Sky};
use crate::idi::{Selection, read_idi};
use crate::linear::{self, Array};
use crate::phaseref::{Combine, Data, Options, Reading};

/// Cross correlations, after removing feed rotation and, if requested,
/// replacing the correlator model. Row order is that of the IDI file.
pub struct Spectra {
    pub data: Data,
    pub stations: Vec<String>,
    pub first: Vec<usize>,
    pub second: Vec<usize>,
    pub elevation: Vec<[f64; 2]>,
    pub frequency: Vec<f64>,
    /// One parallel hand, rows by frequency.
    pub values: Vec<Complex<f32>>,
    pub weights: Vec<f32>,
}

/// Read the selected parallel hand. Explicit linear operation allows recordings
/// whose labels say circular. A supplied context maps the named pointings to
/// the requested orbit and re-references continuum sources to the same model.
pub fn read(
    path: &Path,
    opt: &Options,
    hand: Hand,
    linear_feeds: bool,
    model: Option<(&Context, &[(String, String)])>,
) -> Result<Spectra> {
    let raw = Data::read_with(path, &Reading { polarization: None, bands: &[], sources: None, apart: true })?;
    if raw.rows() == 0 {
        return Err(Error::Missing("FITS-IDI cross correlations".into()));
    }
    let array = Array::of(&raw);
    let (feeds, _) = array.feeds(&raw, &opt.mounts, "feed rotation is required").map_err(Error::Other)?;
    let mut data = if linear_feeds || linear::stated(&raw, opt) {
        let mut options = opt.clone();
        options.combine = Combine::All;
        if linear_feeds {
            options.feeds = array.names.iter().map(|s| (s.clone(), Kind::Linear)).collect();
        }
        let (mut made, report) = *linear::prepare(&raw, &options)?.map_err(Error::Other)?;
        made.warnings.extend(report.warnings);
        made
    } else {
        raw
    };
    let mut shift = vec![0.; data.rows()];
    if let Some((ctx, near)) = model {
        let selection = Selection { near_field: near.to_vec(), ..Default::default() };
        let mut idi = read_idi(path, &selection, None)?;
        idi.rereference(ctx, None)?;
        if idi.vis.baseline != data.baseline || idi.vis.source != data.source || idi.shift.len() != data.rows() {
            return Err(Error::Other("model and visibility rows disagree".into()));
        }
        shift = idi.shift;
    }
    let middle = (data.time[0] + data.time[data.rows() - 1]) / 2.;
    let sky = Sky::new(data.day0, middle);
    let h = usize::from(hand == Hand::Left);
    let sign = feed::hand(data.hands[h]).ok_or_else(|| Error::Missing("a circular hand after conversion".into()))?;
    let mut frequency = vec![];
    for band in &data.bands {
        frequency.extend((0..data.n_chan).map(|k| band.channel(k)));
    }
    let (mut first, mut second, mut elevation) = (vec![], vec![], vec![]);
    let (mut values, mut weights) = (Vec::with_capacity(data.rows() * frequency.len()), vec![]);
    for (row, delay) in shift.into_iter().enumerate() {
        let source = data
            .sources
            .iter()
            .find(|s| s.id == data.source[row])
            .ok_or_else(|| Error::Missing("source of a visibility".into()))?;
        let toward = sky.toward(source.ra, source.dec, data.time[row]);
        let (a, b) = (array.station(data.baseline[row].0), array.station(data.baseline[row].1));
        first.push(a);
        second.push(b);
        elevation.push([feeds[a].elevation(toward), feeds[b].elevation(toward)]);
        let angle = sign * (feeds[b].angle(toward) - feeds[a].angle(toward));
        for (k, f) in frequency.iter().enumerate() {
            let j = (2 * row + h) * frequency.len() + k;
            let phase = std::f64::consts::TAU * (delay * f).fract() - angle;
            values.push(data.vis[j] * Complex::<f32>::from_polar(1., phase as f32));
            weights.push(data.weight[j]);
        }
    }
    // Do not retain a second copy of the spectral data.
    (data.vis, data.weight, data.cross, data.cross_weight) = (vec![], vec![], vec![], vec![]);
    Ok(Spectra { data, stations: array.names, first, second, elevation, frequency, values, weights })
}
