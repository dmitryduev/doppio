//! A correlator's FITS-IDI output to fringes (`doppio fringe FILE.FITS`): the visibilities of every
//! baseline, source and band of the file through the fit of [`crate::fringe`], as the correlator
//! made them or re-referenced to doppio's own delay model first.
//!
//! Each source ID has its own scans, separated by a gap longer than [`SCAN_GAP`] seconds or
//! 2.5 integrations, whichever is longer. Sources that are pointings at one spacecraft (a correlator
//! gives every scan its own phase center) are fitted as one source: [`Selection::near_field`].
//!
//! Re-referencing ([`IdiData::rereference`]). A visibility carries the phase of what the
//! correlator's model left, `-2 pi nu (tau_2 - tau_1)` with `tau` the true delay of a station
//! against the geocenter minus the modeled one. With `r = (doppio - correlator)` of station 2
//! minus that of station 1, `vis * exp(2 pi i nu r)` is the visibility the correlator would have
//! made with doppio's model. Station clocks are no part of either side: the correlator's delay is
//! its polynomial with the clock put back (DiFX writes `GDELAY_1` as geometry + atmosphere -
//! clock), doppio's is [`crate::Delay::total`] without the dispersive terms. Only the phase is
//! changed: a model difference of more than a lag was also a different sample shift in the
//! correlator, and the coherence lost there does not come back.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::f64::consts::TAU;
use std::fs::File;
use std::io::Read;
use std::path::Path;

use doppio_core::{Epoch, Error, Result, Utc, Vec3};
use doppio_fringe::Spectra;
use doppio_fringe::legacy::FringeOptions;
use doppio_io::Experiment;
use doppio_io::idi::{Antenna, Idi, ModelRow, Visibilities};
use doppio_station::{Mount, Solution, Station};
use rayon::prelude::*;
use sha2::{Digest, Sha256};

use crate::context::Context;
use crate::fringe::{BaselineFringes, InputFile, fringe_scans};
use crate::observe::{Observer, Target};
use crate::products::observer_of;

/// Seconds without data that end a scan.
pub const SCAN_GAP: f64 = 5.0;

/// What to read of a file.
#[derive(Clone, Debug, Default)]
pub struct Selection {
    /// The one baseline to read, as two antenna names of the file in either order; `None`: every
    /// cross-correlation. Autocorrelations are never read.
    pub baseline: Option<(String, String)>,
    /// The one source to read, by the name it is fitted under; `None`: all.
    pub source: Option<String>,
    /// Stokes code of the polarization product (-1 RR, -2 LL, ...); `None`: the first of the file.
    pub stokes: Option<i32>,
    /// (pattern, target): sources of the file that are one near-field target and are fitted
    /// under its name, as in [`crate::Plan::near_field`]. A trailing `*` in the pattern matches
    /// any ending; case is ignored. A pattern that matches no source is an error.
    pub near_field: Vec<(String, String)>,
    /// Names of near-field targets: a source named like one is that target.
    pub spacecraft: Vec<String>,
}

/// The visibilities of a file with what the fringe fit needs to know of them.
pub struct IdiData {
    pub idi: Idi,
    pub vis: Visibilities,
    /// Per source of [`Idi::sources`]: the name it is fitted under and whether that is a
    /// near-field target.
    pub fitted_as: Vec<(String, bool)>,
    /// Scan of each visibility row, as an index into `scans`.
    pub scan: Vec<usize>,
    /// Scan names, in time order: those of the schedule where one was given, else `No0001`...
    pub scans: Vec<String>,
    /// Per row: the delay [s] its model was changed by, station 2 - station 1. Empty until
    /// [`IdiData::rereference`].
    pub shift: Vec<f64>,
    /// What each antenna was taken for in doppio's model, for the user to read.
    pub stations: Vec<String>,
}

/// One baseline on one source of a file: what [`IdiData::fringe`] fits, band by band.
#[derive(Clone, Debug, PartialEq)]
pub struct Group {
    /// Antenna numbers, first and second as in the file.
    pub baseline: (i32, i32),
    /// Their names.
    pub st1: String,
    pub st2: String,
    /// The name the source is fitted under.
    pub source: String,
}

fn matches(pattern: &str, name: &str) -> bool {
    match pattern.strip_suffix('*') {
        Some(prefix) => name.get(..prefix.len()).is_some_and(|start| start.eq_ignore_ascii_case(prefix)),
        None => name.eq_ignore_ascii_case(pattern),
    }
}

/// Read a FITS-IDI file: its tables and the selected visibilities. With a schedule, scans take
/// the names of its scans.
// ponytail: every selected visibility is held at once, 8 bytes a channel (a gigabyte for
// 2^27 of them). Fit scan by scan from the file when files outgrow memory.
pub fn read_idi(path: impl AsRef<Path>, select: &Selection, exp: Option<&Experiment>) -> Result<IdiData> {
    let path = path.as_ref();
    let named = |e: Error| Error::parse(path.display().to_string(), e.to_string());
    let mut file = File::open(path).map_err(|e| Error::Missing(format!("{}: {e}", path.display())))?;
    let idi = Idi::read(&mut file).map_err(named)?;
    let antenna = |name: &str| -> Result<i32> {
        idi.antennas.iter().find(|a| a.name.eq_ignore_ascii_case(name)).map(|a| a.no).ok_or_else(|| {
            let known: Vec<&str> = idi.antennas.iter().map(|a| a.name.as_str()).collect();
            Error::Missing(format!("FITS-IDI antenna {name}: {} has {}", path.display(), known.join(", ")))
        })
    };
    let pair = match &select.baseline {
        Some((a, b)) => Some((antenna(a)?, antenna(b)?)),
        None => None,
    };
    let fitted_as: Vec<(String, bool)> = idi
        .sources
        .iter()
        .map(|s| {
            let mapped = select.near_field.iter().find(|(pattern, _)| matches(pattern, &s.name)).map(|(_, t)| t);
            match mapped.or_else(|| select.spacecraft.iter().find(|n| n.eq_ignore_ascii_case(&s.name))) {
                Some(target) => (target.clone(), true),
                None => (s.name.clone(), false),
            }
        })
        .collect();
    if let Some((unmatched, _)) =
        select.near_field.iter().find(|(pattern, _)| !idi.sources.iter().any(|s| matches(pattern, &s.name)))
    {
        let known: Vec<&str> = idi.sources.iter().map(|s| s.name.as_str()).collect();
        return Err(Error::Missing(format!(
            "FITS-IDI source {unmatched}: {} has {}",
            path.display(),
            known.join(", ")
        )));
    }
    let wanted: HashSet<i32> = idi
        .sources
        .iter()
        .zip(&fitted_as)
        .filter(|(_, (name, _))| select.source.as_ref().is_none_or(|s| s.eq_ignore_ascii_case(name)))
        .map(|(s, _)| s.id)
        .collect();
    if wanted.is_empty() {
        let mut known: Vec<&str> = fitted_as.iter().map(|(n, _)| n.as_str()).collect();
        known.dedup();
        let source = select.source.as_deref().unwrap_or("");
        return Err(Error::Missing(format!("FITS-IDI source {source}: {} has {}", path.display(), known.join(", "))));
    }
    let keep = |a1: i32, a2: i32, source: i32| {
        a1 != a2 && pair.is_none_or(|(a, b)| (a1, a2) == (a, b) || (a1, a2) == (b, a)) && wanted.contains(&source)
    };
    let stokes = match select.stokes {
        None => 0,
        Some(code) => idi.stokes.iter().position(|s| *s == code).ok_or_else(|| {
            Error::Missing(format!("FITS-IDI polarization product {code}: {} has {:?}", path.display(), idi.stokes))
        })?,
    };
    let vis = idi.visibilities(&mut file, stokes, keep).map_err(named)?;

    // Row order can interleave several phase centers at the same times. Split
    // each physical source independently, before grouping by a spacecraft name.
    let mut order: Vec<usize> = (0..vis.rows()).collect();
    order.sort_by(|&a, &b| vis.time[a].partial_cmp(&vis.time[b]).unwrap_or(std::cmp::Ordering::Equal));
    let (mut scan, mut scans) = (vec![0; vis.rows()], Vec::new());
    let mut open: HashMap<i32, (Epoch<Utc>, usize)> = HashMap::new();
    let scheduled: HashSet<&str> = exp.into_iter().flat_map(|e| &e.scans).map(|s| s.name.as_str()).collect();
    let mut used = HashSet::new();
    let mut number = 0;
    for &i in &order {
        let (id, t) = (vis.source[i], vis.time[i]);
        let gap = SCAN_GAP.max(2.5 * f64::from(vis.inttim[i]));
        let current = if let Some(&(_, current)) = open.get(&id).filter(|(last, _)| t.since(*last) <= gap) {
            current
        } else {
            let in_schedule = exp.and_then(|exp| {
                exp.scans.iter().find(|s| {
                    let stop = s.stations.iter().map(|x| x.data_stop).fold(0.0, f64::max);
                    s.start <= t && t <= s.start.shift(stop)
                })
            });
            // A schedule scan split across phase centers or a gap names its first part only.
            // Keep the names of later scheduled scans free when numbering the rest.
            let name = if let Some(s) = in_schedule.filter(|s| used.insert(s.name.as_str())) {
                s.name.clone()
            } else {
                number = number.max(scans.len());
                loop {
                    number += 1;
                    let name = format!("No{number:04}");
                    if !scheduled.contains(name.as_str()) {
                        break name;
                    }
                }
            };
            scans.push(name);
            scans.len() - 1
        };
        scan[i] = current;
        open.insert(id, (t, current));
    }
    Ok(IdiData { idi, vis, fitted_as, scan, scans, shift: Vec::new(), stations: Vec::new() })
}

/// SHA-256 of a file that need not fit in memory.
pub fn input_file(path: impl AsRef<Path>) -> Result<InputFile> {
    let path = path.as_ref();
    let mut file = File::open(path).map_err(|e| Error::Missing(format!("{}: {e}", path.display())))?;
    let mut hash = Sha256::new();
    let mut buffer = vec![0u8; 1 << 20];
    loop {
        match file.read(&mut buffer)? {
            0 => break,
            n => hash.update(&buffer[..n]),
        }
    }
    let sha256 = hash.finalize().iter().map(|b| format!("{b:02x}")).collect();
    Ok(InputFile { path: path.display().to_string(), sha256 })
}

/// The delay model a correlator applied, by antenna and source.
pub struct CorrelatorModel<'a> {
    rdate: Epoch<Utc>,
    /// Rows of one antenna on one source, by start.
    rows: HashMap<(i32, i32), Vec<&'a ModelRow>>,
}

impl<'a> CorrelatorModel<'a> {
    /// The model tables of a DiFX file. Other correlators write the same tables with their own
    /// conventions (what the polynomial contains, the sign of the clock), which are not known here.
    pub fn new(idi: &'a Idi) -> Result<CorrelatorModel<'a>> {
        if !idi.correlator.eq_ignore_ascii_case("DIFX") {
            let who = if idi.correlator.is_empty() { "an unnamed correlator" } else { idi.correlator.as_str() };
            return Err(Error::parse(
                "FITS-IDI",
                format!("the file is from {who}: only the model tables of DiFX (CORRELAT = 'DIFX') are understood"),
            ));
        }
        if idi.model.is_empty() {
            return Err(Error::Missing("an INTERFEROMETER_MODEL table in the file: the correlator's model".into()));
        }
        let mut rows: HashMap<(i32, i32), Vec<&ModelRow>> = HashMap::new();
        for row in &idi.model {
            rows.entry((row.antenna_no, row.source_id)).or_default().push(row);
        }
        for list in rows.values_mut() {
            list.sort_by(|a, b| a.time.total_cmp(&b.time));
        }
        Ok(CorrelatorModel { rdate: idi.rdate, rows })
    }

    /// The delay [s] of `antenna` against the geocenter that the correlator applied for `source`
    /// at `t`, station clock excluded: geometry and atmosphere.
    pub fn delay(&self, antenna: i32, source: i32, t: Epoch<Utc>) -> Result<f64> {
        let days = f64::from(t.day() - self.rdate.day()) + t.sec() / 86400.0;
        let missing = || Error::Missing(format!("a model row of antenna {antenna} on source {source} for {t}"));
        let list = self.rows.get(&(antenna, source)).ok_or_else(missing)?;
        // the row in force: the last that starts before t (a visibility is stamped mid-integration)
        let row = list[..list.partition_point(|r| r.time <= days + 1e-9)].last().ok_or_else(missing)?;
        let dt = (days - row.time) * 86400.0;
        if dt > row.interval * 86400.0 + 1.0 {
            return Err(missing());
        }
        let c = row.comps.ok_or_else(|| {
            Error::Missing(format!(
                "a MODEL_COMPS row of antenna {antenna} on source {source}: the clock in the delay polynomial \
                 cannot be told from the rest"
            ))
        })?;
        Ok(row.gdelay.iter().rev().fold(0.0, |sum, coeff| sum * dt + coeff) + c.clock + c.clock_rate * dt)
    }
}

/// The station an antenna of the file is in doppio's model, and a line saying which and why:
/// that of the schedule (code or site name), else the catalog station of that name or code if
/// it stands within a kilometer of the file's position, else the file's position.
fn observer(ctx: &Context, idi: &Idi, antenna: &Antenna, exp: Option<&Experiment>) -> Result<(Observer, String)> {
    let name = antenna.name.as_str();
    let in_schedule = exp.and_then(|exp| {
        exp.stations.iter().find(|s| s.code.eq_ignore_ascii_case(name) || s.site_name.eq_ignore_ascii_case(name))
    });
    if let Some(st) = in_schedule {
        let obs = observer_of(ctx, st)?;
        let note = format!("{name} = {} (schedule)", obs.name);
        return Ok((obs, note));
    }
    let xyz = Vec3::new(antenna.xyz[0], antenna.xyz[1], antenna.xyz[2]);
    let located = xyz.norm() > 0.0;
    let tt = ctx.span().0.to_tt();
    if let Ok(known) = ctx.stations().get(name)
        && (!located || known.itrs_state(tt).is_ok_and(|s| (s.pos - xyz).norm() < 1000.0))
    {
        let obs = ctx.observer_for(known.clone())?;
        let note = format!("{name} = {} (catalog)", obs.name);
        return Ok((obs, note));
    }
    if !located {
        return Err(Error::Missing(format!(
            "station {name}: not in the catalog, and the file has no ARRAY_GEOMETRY position for it"
        )));
    }
    let v = antenna.velocity;
    let solution = Solution {
        pos: xyz,
        vel: Vec3::new(v[0], v[1], v[2]),
        epoch: idi.rdate.to_tt(),
        valid_from: None,
        valid_until: None,
    };
    let mut station = Station::new(name, solution, "FITS-IDI ARRAY_GEOMETRY (station not in the catalog)");
    // ponytail: X-Y mounts (3) are left without an axis offset: the table does not say which way
    // the fixed axis points
    station.mount = match antenna.mount {
        0 | 4 | 5 => Some(Mount::AzEl),
        1 => Some(Mount::Equatorial),
        _ => None,
    };
    station.axis_offset = station.mount.map(|_| antenna.axis_offset);
    Ok((ctx.observer_for(station)?, format!("{name}: position of the file (not in the catalog)")))
}

impl IdiData {
    /// First and last epoch of the visibilities read.
    pub fn span(&self) -> Result<(Epoch<Utc>, Epoch<Utc>)> {
        let mut times = self.vis.time.iter().copied();
        let first =
            times.next().ok_or_else(|| Error::Missing("visibilities of the selected baselines and sources".into()))?;
        Ok(times.fold((first, first), |(a, b), t| (if t < a { t } else { a }, if t > b { t } else { b })))
    }

    /// Re-reference the visibilities from the correlator's delay model to that of `ctx` (see the
    /// module documentation) and record the change per row in `shift`. Sources are taken at the
    /// coordinates of the file, near-field targets from the context by the name they are fitted
    /// under; stations as [`IdiData::stations`] then says.
    pub fn rereference(&mut self, ctx: &Context, exp: Option<&Experiment>) -> Result<()> {
        if !self.shift.is_empty() {
            return Err(Error::Other("the visibilities are re-referenced already".into()));
        }
        let (idi, vis) = (&self.idi, &self.vis);
        let model = CorrelatorModel::new(idi)?;
        let mut observers = BTreeMap::new();
        let mut targets = BTreeMap::new();
        for (i, &(a1, a2)) in vis.baseline.iter().enumerate() {
            for no in [a1, a2] {
                if let Entry::Vacant(slot) = observers.entry(no) {
                    let antenna = idi.antennas.iter().find(|a| a.no == no);
                    let antenna =
                        antenna.ok_or_else(|| Error::Missing(format!("antenna {no} in the antenna table")))?;
                    let (obs, note) = observer(ctx, idi, antenna, exp)?;
                    self.stations.push(note);
                    slot.insert(obs);
                }
            }
            let id = vis.source[i];
            if let Entry::Vacant(slot) = targets.entry(id) {
                let at = idi.sources.iter().position(|s| s.id == id);
                let at = at.ok_or_else(|| Error::Missing(format!("source {id} in the SOURCE table")))?;
                let (source, (name, near)) = (&idi.sources[at], &self.fitted_as[at]);
                let target = if *near {
                    ctx.target(name)?
                } else if source.equinox.is_empty() || source.equinox.eq_ignore_ascii_case("J2000") {
                    Target::source(&source.name, source.ra, source.dec)
                } else {
                    // ponytail: refused, not precessed, as for the sources of a schedule
                    return Err(Error::parse(
                        format!("FITS-IDI source {}", source.name),
                        format!("its equinox is {}, and only J2000 is read", source.equinox),
                    ));
                };
                slot.insert(target);
            }
        }
        // doppio - correlator of every antenna at every epoch it has data for
        let mut keys = HashSet::new();
        for (i, &(a1, a2)) in vis.baseline.iter().enumerate() {
            let t = vis.time[i];
            keys.insert((a1, vis.source[i], t.day(), t.sec().to_bits()));
            keys.insert((a2, vis.source[i], t.day(), t.sec().to_bits()));
        }
        let keys: Vec<(i32, i32, i32, u64)> = keys.into_iter().collect();
        let geocenter = ctx.geocenter();
        let differences: HashMap<(i32, i32, i32, u64), f64> = keys
            .par_iter()
            .map(|&key| {
                let (antenna, source, day, sec) = key;
                let t = Epoch::new(day, f64::from_bits(sec));
                let ours = ctx.delay(&geocenter, &observers[&antenna], &targets[&source], t, None)?.total;
                Ok((key, ours - model.delay(antenna, source, t)?))
            })
            .collect::<Result<_>>()?;
        let shift: Vec<f64> = (0..vis.rows())
            .map(|i| {
                let ((a1, a2), source, t) = (vis.baseline[i], vis.source[i], vis.time[i]);
                differences[&(a2, source, t.day(), t.sec().to_bits())]
                    - differences[&(a1, source, t.day(), t.sec().to_bits())]
            })
            .collect();
        let (bands, n_chan) = (&idi.bands, vis.n_chan);
        self.vis.data.par_chunks_mut((bands.len() * n_chan).max(1)).zip(&shift).for_each(|(row, &r)| {
            for (band, spectrum) in bands.iter().zip(row.chunks_mut(n_chan)) {
                for (k, v) in spectrum.iter_mut().enumerate() {
                    let turns = band.channel(k) * r;
                    let (sin, cos) = (TAU * (turns - turns.round())).sin_cos();
                    let (re, im) = (f64::from(v[0]), f64::from(v[1]));
                    *v = [(re * cos - im * sin) as f32, (re * sin + im * cos) as f32];
                }
            }
        });
        self.shift = shift;
        Ok(())
    }

    /// The baselines and sources read, in the order of the file.
    pub fn groups(&self) -> Vec<Group> {
        let name =
            |no: i32| self.idi.antennas.iter().find(|a| a.no == no).map_or_else(|| no.to_string(), |a| a.name.clone());
        let mut seen = HashSet::new();
        let mut out = Vec::new();
        for (i, &baseline) in self.vis.baseline.iter().enumerate() {
            let Some(at) = self.idi.sources.iter().position(|s| s.id == self.vis.source[i]) else { continue };
            if seen.insert((baseline, self.fitted_as[at].0.as_str())) {
                let source = self.fitted_as[at].0.clone();
                out.push(Group { baseline, st1: name(baseline.0), st2: name(baseline.1), source });
            }
        }
        out
    }

    /// Fit, flag and connect one baseline, source and band (see [`crate::fringe::fringe_scans`]).
    /// Delays are what the model left of station 2 - station 1, in the order of the file, and the
    /// phase is `2 pi nu` times that: the fit is given the conjugates of the visibilities, whose
    /// own phase falls with a growing delay. `opt.fit.bandwidth` is replaced by that of the band.
    pub fn fringe(
        &self,
        baseline: (i32, i32),
        source: &str,
        band: usize,
        opt: &FringeOptions,
    ) -> Result<BaselineFringes> {
        let (idi, vis) = (&self.idi, &self.vis);
        let b = *idi
            .bands
            .get(band)
            .ok_or_else(|| Error::Missing(format!("band {band}: the file has {}", idi.bands.len())))?;
        let mut scans: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for i in 0..vis.rows() {
            let fitted = idi.sources.iter().position(|s| s.id == vis.source[i]).map(|at| self.fitted_as[at].0.as_str());
            if vis.baseline[i] == baseline && fitted == Some(source) {
                scans.entry(self.scan[i]).or_default().push(i);
            }
        }
        for rows in scans.values_mut() {
            rows.sort_by(|&a, &b| vis.time[a].partial_cmp(&vis.time[b]).unwrap_or(std::cmp::Ordering::Equal));
        }
        let spectra: Vec<(String, Spectra)> = scans
            .iter()
            .map(|(&scan, rows)| {
                let mut data = Vec::with_capacity(rows.len() * vis.n_chan);
                for &i in rows {
                    let spectrum = vis.spectrum(i, band).iter().map(|v| [v[0], -v[1]]);
                    // the fit wants the lowest frequency first
                    if b.sideband < 0 { data.extend(spectrum.rev()) } else { data.extend(spectrum) }
                }
                let spec = Spectra {
                    time_mjd: rows.iter().map(|&i| vis.time[i].mjd()).collect(),
                    weight: rows.iter().map(|&i| vis.weight[i * vis.n_band + band]).collect(),
                    nf: vis.n_chan,
                    data,
                };
                (self.scans[scan].clone(), spec)
            })
            .collect();
        let name =
            |no: i32| idi.antennas.iter().find(|a| a.no == no).map_or_else(|| no.to_string(), |a| a.name.clone());
        let mut opt = opt.clone();
        opt.fit.bandwidth = b.ch_width * vis.n_chan as f64;
        let mut out = fringe_scans(&spectra, 0, &name(baseline.0), &name(baseline.1), source, &opt)?;
        out.band = Some(band);
        if !self.shift.is_empty() {
            // the change at the epoch of each fringe: between the rows of its scan
            for (scan, fit) in &out.scans {
                let at = self.scans.iter().position(|n| n == scan).and_then(|at| scans.get(&at));
                let rows = at.ok_or_else(|| Error::Other(format!("scan {scan} has no rows")))?;
                for &t in &fit.time_mjd {
                    let next = rows.partition_point(|&i| vis.time[i].mjd() < t).min(rows.len() - 1);
                    let (i0, i1) = (rows[next.saturating_sub(1)], rows[next]);
                    let (t0, t1) = (vis.time[i0].mjd(), vis.time[i1].mjd());
                    let x = if t1 > t0 { (t - t0) / (t1 - t0) } else { 0.0 };
                    out.model_shift.push(self.shift[i0] + x * (self.shift[i1] - self.shift[i0]));
                }
            }
        }
        Ok(out)
    }
}
