//! UVFITS: calibrated visibilities of one source in the random-groups format of FITS (AIPS FITTP,
//! Difmap `wobs`, CASA `exportuvfits`). What surveys publish their calibrated data in.
//!
//! The primary HDU holds one group per baseline and time: random parameters (`UU`, `VV`, `WW` in
//! seconds, `BASELINE`, two `DATE`s that add up to the Julian date, sometimes `INTTIM` and
//! `SOURCE`), then a data matrix over `COMPLEX` (real, imaginary, weight), `STOKES`, `FREQ`, `IF`.
//! The frequency of each IF is the reference frequency of the `FREQ` axis plus an offset from the
//! `AIPS FQ` table: from the row that the `FREQSEL` parameter of the groups names. Antenna names
//! are in `AIPS AN`, the sources that the `SOURCE` parameter numbers in `AIPS SU`. The data are
//! scaled by `BSCALE` and `BZERO` where the header has them.
//!
//! [`Uvfits::read`] takes the whole file into memory; [`write`] is the other direction for the same
//! content: what the tests make their files with. A weight of zero or less marks a visibility
//! that was flagged.

use std::io::{BufReader, Read, Seek, SeekFrom};

use doppio_core::{Epoch, Error, Result, Utc};

use crate::idi::{BLOCK, Band, Header, Source, Table, put_header, put_table};

fn bad(detail: impl Into<String>) -> Error {
    Error::parse("UVFITS", detail)
}

/// What a phase-referenced run said against the position of the source it wrote: `PHSREFST`, with
/// the reason in `PHSREF01`, `PHSREF02`, ... (a card holds 68 characters; the lines are joined by
/// spaces).
#[derive(Clone, Debug, PartialEq)]
pub struct Standing {
    /// [`Standing::WITHHELD`], [`Standing::DISTRUST`] or [`Standing::UNCHECKED`].
    pub status: String,
    /// Why, in one line.
    pub reason: String,
}

impl Standing {
    /// The run gave no position.
    pub const WITHHELD: &'static str = "WITHHELD";
    /// The run gave a position that is not to be trusted.
    pub const DISTRUST: &'static str = "DISTRUST";
    /// The number of turns of the phases could not be checked.
    pub const UNCHECKED: &'static str = "UNCHECKED";

    /// What to tell whoever fits a position to the file, in a sentence.
    pub fn warning(&self) -> String {
        let said = match self.status.as_str() {
            Standing::WITHHELD => {
                "the phase referencing of this file gave NO POSITION, and one fitted to it is not to be used"
            }
            Standing::DISTRUST => "DO NOT TRUST a position fitted to this file",
            Standing::UNCHECKED => "the phases of this file were NOT CHECKED",
            other => return format!("the phase referencing of this file says {other}: {}", self.reason),
        };
        format!("{said}: {}", self.reason)
    }

    /// What the FITS file `r` says, from its first header alone; `None` where it says nothing.
    pub fn read<R: Read + Seek>(r: &mut R) -> Result<Option<Standing>> {
        r.seek(SeekFrom::Start(0))?;
        Ok(Header::read(&mut BufReader::new(r))?.as_ref().and_then(Standing::of))
    }

    fn of(h: &Header) -> Option<Standing> {
        let status = h.get("PHSREFST").filter(|s| !s.is_empty())?.to_string();
        let lines: Vec<&str> = (1..100).map_while(|k| h.get(&format!("PHSREF{k:02}"))).collect();
        Some(Standing { status, reason: lines.join(" ") })
    }

    fn cards(&self) -> Vec<(String, String)> {
        // a header holds printable ASCII, and a quote in a string is doubled
        let text = |s: &str| s.replace(|c: char| !(' '..='~').contains(&c), "?");
        let quoted = |s: &str| format!("'{}'", s.replace('\'', "''"));
        let room = |line: &str| line.len() + line.matches('\'').count() <= 68;
        let mut lines = vec![String::new()];
        for word in text(&self.reason).split_whitespace() {
            let line = lines.last_mut().expect("never empty");
            let longer = if line.is_empty() { word.to_string() } else { format!("{line} {word}") };
            if room(&longer) {
                *line = longer;
            } else {
                // (no word fills a card; one that did would be cut)
                lines.push(word.chars().take(34).collect());
            }
        }
        let status = ("PHSREFST".to_string(), quoted(&text(&self.status)));
        let reason = lines.iter().take(99).enumerate().map(|(k, line)| (format!("PHSREF{:02}", k + 1), quoted(line)));
        std::iter::once(status).chain(reason).collect()
    }
}

/// The visibilities of a UVFITS file.
#[derive(Clone, Debug, PartialEq)]
pub struct Uvfits {
    /// `OBJECT`, `TELESCOP` of the header; empty when the file does not say.
    pub object: String,
    pub telescope: String,
    /// The phase center [rad]: the reference values of the `RA` and `DEC` axes.
    pub ra: f64,
    pub dec: f64,
    /// Equinox of those coordinates [yr] (`EPOCH` or `EQUINOX`: 2000 for J2000); `None` when the
    /// header does not say.
    pub equinox: Option<f64>,
    /// Stokes codes of the polarization products, in file order (1 to 4: I, Q, U, V; -1 RR, -2 LL,
    /// -3 RL, -4 LR; -5 to -8: XX, YY, XY, YX).
    pub stokes: Vec<i32>,
    /// Channels per band.
    pub n_chan: usize,
    pub bands: Vec<Band>,
    /// Antenna numbers and names of `AIPS AN`; empty without the table.
    pub antennas: Vec<(i32, String)>,
    /// Middle of each integration, in the time system of the file (AIPS writes IAT or UTC).
    pub time: Vec<Epoch<Utc>>,
    /// Antenna numbers (first, second) of each group.
    pub baseline: Vec<(i32, i32)>,
    /// Baseline projection of each group [s].
    pub uvw: Vec<[f64; 3]>,
    /// Integration time [s]; 0 where the file has none.
    pub inttim: Vec<f32>,
    /// Source number of each group; 0 in a file without the `SOURCE` parameter.
    pub source: Vec<i32>,
    /// The sources of `AIPS SU`; empty without the table. `equinox` is as [`frame_name`] writes it.
    pub sources: Vec<Source>,
    /// The calibrator the visibilities are phase-referenced to and the coordinates it was assumed
    /// at, where doppio wrote the file (`PHSREF`, `PHSREFRA`, `PHSREFDE` [deg], `PHSREFEQ`).
    pub calibrator: Option<Source>,
    /// What the run that wrote the file said against a position fitted to it.
    pub standing: Option<Standing>,
    /// Real part, imaginary part and weight, row-major `groups x bands x channels x Stokes`.
    pub data: Vec<[f32; 3]>,
}

/// The name of the frame of an equinox [yr]: `J2000`, `B1950`, `equinox 1975.5`; empty for none.
pub fn frame_name(year: f64) -> String {
    match year {
        2000.0 => "J2000".to_string(),
        1950.0 => "B1950".to_string(),
        year if year > 0.0 && year.is_finite() => format!("equinox {year}"),
        _ => String::new(),
    }
}

/// The equinox [yr] that a frame name of [`frame_name`] or of a FITS-IDI file states.
pub fn equinox_of(frame: &str) -> Option<f64> {
    let year = frame.trim().trim_start_matches("equinox").trim_start_matches(['J', 'B', 'j', 'b', ' ']);
    year.parse().ok().filter(|y: &f64| *y > 0.0 && y.is_finite())
}

/// Is this FITS file in the random-groups format? Reads the primary header. `GROUPS = T` alone
/// does not say so: the primary header of a FITS-IDI file can have it too, with no groups and sometimes one empty axis.
pub fn is_uvfits<R: Read + Seek>(r: &mut R) -> Result<bool> {
    r.seek(SeekFrom::Start(0))?;
    let primary = Header::read(&mut BufReader::new(r))?.ok_or_else(|| bad("the file is empty"))?;
    let axes = primary.get("NAXIS").and_then(|n| n.trim().parse::<usize>().ok()).unwrap_or(0);
    Ok(primary.get("SIMPLE") == Some("T")
        && primary.get("GROUPS") == Some("T")
        && axes > 0
        && primary.get("GCOUNT").and_then(|n| n.trim().parse::<usize>().ok()) != Some(0))
}

impl Uvfits {
    pub fn rows(&self) -> usize {
        self.time.len()
    }

    /// Real part, imaginary part and weight of one visibility.
    pub fn cell(&self, row: usize, band: usize, chan: usize, stokes: usize) -> [f32; 3] {
        self.data[((row * self.bands.len() + band) * self.n_chan + chan) * self.stokes.len() + stokes]
    }

    pub fn read<R: Read + Seek>(r: &mut R) -> Result<Uvfits> {
        r.seek(SeekFrom::Start(0))?;
        let mut r = BufReader::with_capacity(1 << 20, r);
        let h = Header::read(&mut r)?.ok_or_else(|| bad("the file is empty"))?;
        if h.get("SIMPLE") != Some("T") {
            return Err(bad("no SIMPLE = T: not a FITS file"));
        }
        if h.get("GROUPS") != Some("T") || h.count("NAXIS1")? != 0 {
            return Err(bad("no random groups (GROUPS = T, NAXIS1 = 0): not a UVFITS file"));
        }
        if h.float("BITPIX")? != -32.0 {
            return Err(bad(format!("BITPIX = {}: 32-bit floats (-32) are read", h.text("BITPIX")?)));
        }
        let (params, groups) = (h.count("PCOUNT")?, h.count("GCOUNT")?);
        // real value = BZERO + BSCALE * stored value, for the whole matrix: the weights too
        let scaling = |key: &str, default: f64| h.get(key).map_or(Ok(default), |_| h.float(key));
        let (bscale, bzero) = (scaling("BSCALE", 1.0)?, scaling("BZERO", 0.0)?);
        if bscale == 0.0 || !bscale.is_finite() || !bzero.is_finite() {
            return Err(bad(format!("BSCALE = {bscale}, BZERO = {bzero}: no scaling of the data")));
        }
        let scaled = |x: f32| if bscale == 1.0 && bzero == 0.0 { x } else { (f64::from(x) * bscale + bzero) as f32 };

        // the data matrix: axes 2.. of the header, the first of them fastest
        let key = |name: &str, i: usize| h.float(&format!("{name}{i}"));
        let (mut strides, mut stride) = ([0usize; 4], 1usize);
        let (mut n, mut stokes, mut ra, mut dec) = ([1usize; 4], Vec::new(), None, None);
        // reference frequency, reference pixel and spacing of the FREQ axis
        let mut freq = None;
        for i in 2..=h.count("NAXIS")? {
            let len = h.count(&format!("NAXIS{i}"))?;
            let axis = match h.text(&format!("CTYPE{i}"))? {
                "COMPLEX" => Some(0),
                "STOKES" => {
                    let (first, step) = (key("CRVAL", i)? as i32, key("CDELT", i)? as i32);
                    stokes = (0..len as i32).map(|k| first + k * step).collect();
                    Some(1)
                }
                "FREQ" => {
                    freq = Some((key("CRVAL", i)?, key("CRPIX", i)?, key("CDELT", i)?));
                    Some(2)
                }
                "IF" => Some(3),
                "RA" => {
                    ra = Some(key("CRVAL", i)?.to_radians());
                    None
                }
                "DEC" => {
                    dec = Some(key("CRVAL", i)?.to_radians());
                    None
                }
                _ => None,
            };
            match axis {
                Some(a) => (n[a], strides[a]) = (len, stride),
                None if len != 1 => return Err(bad(format!("axis {i} of the data has {len} elements, and 1 is read"))),
                None => {}
            }
            stride = stride.checked_mul(len).ok_or_else(|| bad("NAXIS overflow"))?;
        }
        let [n_complex, n_stokes, n_chan, n_band] = n;
        if strides[0] == 0 || !(2..=3).contains(&n_complex) {
            return Err(bad("the data need a COMPLEX axis of 2 or 3 elements"));
        }
        let (ref_freq, ref_pixel, spacing) = freq.ok_or_else(|| bad("the data have no FREQ axis"))?;
        if stokes.is_empty() {
            // a file of one unnamed product
            stokes = vec![1];
        }

        // the random parameters
        #[derive(Clone, Copy, PartialEq)]
        enum Param {
            Uvw(usize, bool),
            Baseline,
            Antenna(usize),
            Date,
            Inttim,
            Source,
            Freqsel,
            Other,
        }
        let mut kinds = Vec::with_capacity(params);
        let mut scale = Vec::with_capacity(params);
        for j in 1..=params {
            let name = h.text(&format!("PTYPE{j}"))?.to_string();
            let or = |key: String, default: f64| h.get(&key).map_or(Ok(default), |_| h.float(&key));
            scale.push((or(format!("PSCAL{j}"), 1.0)?, or(format!("PZERO{j}"), 0.0)?));
            // UU-L: wavelengths at the reference frequency, where UU and UU---SIN are seconds
            let in_wavelengths = name.get(2..4) == Some("-L");
            kinds.push(match name.as_str() {
                n if n.starts_with("UU") => Param::Uvw(0, in_wavelengths),
                n if n.starts_with("VV") => Param::Uvw(1, in_wavelengths),
                n if n.starts_with("WW") => Param::Uvw(2, in_wavelengths),
                "BASELINE" => Param::Baseline,
                "ANTENNA1" => Param::Antenna(0),
                "ANTENNA2" => Param::Antenna(1),
                "DATE" | "_DATE" => Param::Date,
                "INTTIM" => Param::Inttim,
                "SOURCE" => Param::Source,
                "FREQSEL" => Param::Freqsel,
                _ => Param::Other,
            });
        }
        let has = |want: fn(&Param) -> bool| kinds.iter().any(want);
        if !(0..3).all(|k| kinds.iter().any(|p| matches!(p, Param::Uvw(axis, _) if *axis == k))) {
            return Err(bad("no UU, VV and WW among the random parameters"));
        }
        if !has(|p| *p == Param::Date) {
            return Err(bad("no DATE among the random parameters"));
        }
        let two_antennas = has(|p| *p == Param::Antenna(0)) && has(|p| *p == Param::Antenna(1));
        if !(has(|p| *p == Param::Baseline) || two_antennas) {
            return Err(bad("no BASELINE (or ANTENNA1 and ANTENNA2) among the random parameters"));
        }

        let per_group = params.checked_add(stride).ok_or_else(|| bad("group size overflow"))?;
        let cells = n_band * n_chan * n_stokes;
        groups
            .checked_mul(per_group.max(cells))
            .filter(|floats| *floats <= 1 << 30)
            .ok_or_else(|| bad(format!("{groups} groups of {per_group} numbers are too many to hold")))?;
        let mut out = Uvfits {
            object: h.get("OBJECT").unwrap_or("").to_string(),
            telescope: h.get("TELESCOP").unwrap_or("").to_string(),
            ra: ra.or_else(|| h.float("OBSRA").ok().map(f64::to_radians)).ok_or_else(|| bad("no RA axis"))?,
            dec: dec.or_else(|| h.float("OBSDEC").ok().map(f64::to_radians)).ok_or_else(|| bad("no DEC axis"))?,
            equinox: h.float("EPOCH").or_else(|_| h.float("EQUINOX")).ok().filter(|year| *year > 0.0),
            calibrator: match (h.get("PHSREF"), h.float("PHSREFRA"), h.float("PHSREFDE")) {
                (Some(name), Ok(ra), Ok(dec)) => Some(Source {
                    id: 0,
                    name: name.to_string(),
                    ra: ra.to_radians(),
                    dec: dec.to_radians(),
                    equinox: h.get("PHSREFEQ").unwrap_or("").to_string(),
                }),
                _ => None,
            },
            standing: Standing::of(&h),
            stokes,
            n_chan,
            bands: Vec::new(),
            antennas: Vec::new(),
            time: Vec::with_capacity(groups),
            baseline: Vec::with_capacity(groups),
            uvw: Vec::with_capacity(groups),
            inttim: Vec::with_capacity(groups),
            source: Vec::with_capacity(groups),
            sources: Vec::new(),
            data: Vec::with_capacity(groups * cells),
        };
        // the frequency setup the groups name: one for the whole file
        let mut setup: Option<i32> = None;
        let mut group = vec![0u8; per_group * 4];
        let float = |bytes: &[u8], at: usize| f32::from_be_bytes(bytes[4 * at..4 * at + 4].try_into().unwrap());
        for _ in 0..groups {
            r.read_exact(&mut group).map_err(|_| bad("the file ends inside the visibilities"))?;
            // the Julian date, whole days and the rest apart: a sum of both would round the time
            let (mut uvw, mut days, mut rest, mut antennas) = ([0.0; 3], 0.0f64, 0.0f64, [0i32; 2]);
            let (mut inttim, mut source) = (0.0, 0);
            for (j, kind) in kinds.iter().enumerate() {
                let value = f64::from(float(&group, j)) * scale[j].0 + scale[j].1;
                match *kind {
                    Param::Uvw(axis, in_wavelengths) => {
                        uvw[axis] = if in_wavelengths { value / ref_freq } else { value }
                    }
                    Param::Baseline => {
                        // 256 a1 + a2, or 2048 a1 + a2 + 65536 for more than 255 antennas; the
                        // fraction is the subarray
                        let b = value.floor() as i32;
                        antennas =
                            if b > 65536 { [(b - 65536) / 2048, (b - 65536) % 2048] } else { [b / 256, b % 256] };
                    }
                    Param::Antenna(k) => antennas[k] = value.round() as i32,
                    Param::Date => {
                        days += value.floor();
                        rest += value - value.floor();
                    }
                    Param::Inttim => inttim = value as f32,
                    Param::Source => source = value.round() as i32,
                    Param::Freqsel => {
                        let named = value.round() as i32;
                        match setup {
                            None => setup = Some(named),
                            Some(first) if first != named => {
                                return Err(bad(format!(
                                    "the groups are of frequency setups {first} and {named} (FREQSEL): a file of one is read"
                                )));
                            }
                            Some(_) => {}
                        }
                    }
                    Param::Other => {}
                }
            }
            // MJD = JD - 2400000.5
            let (rest, carry) = (rest - 0.5 - (rest - 0.5).floor(), (rest - 0.5).floor());
            out.time.push(Epoch::new((days - 2_400_000.0 + carry) as i32, 0.0).shift(rest * 86400.0));
            out.baseline.push((antennas[0], antennas[1]));
            out.uvw.push(uvw);
            out.inttim.push(inttim);
            out.source.push(source);
            for band in 0..n_band {
                for chan in 0..n_chan {
                    for product in 0..n_stokes {
                        let at = params + strides[3] * band + strides[2] * chan + strides[1] * product;
                        let (re, im) = (scaled(float(&group, at)), scaled(float(&group, at + strides[0])));
                        let weight = if n_complex == 3 { scaled(float(&group, at + 2 * strides[0])) } else { 1.0 };
                        // blanked data must not reach a Fourier transform
                        let good = re.is_finite() && im.is_finite() && weight.is_finite();
                        out.data.push(if good { [re, im, weight] } else { [0.0; 3] });
                    }
                }
            }
        }
        let data_end = r.stream_position()?;
        r.seek(SeekFrom::Start(data_end.div_ceil(BLOCK as u64) * BLOCK as u64))?;

        // the tables: IF frequencies and antenna names
        let mut offsets: Option<Vec<(f64, f64, f64, i32)>> = None;
        while let Some(header) = Header::read(&mut r)? {
            let at = r.stream_position()?;
            let len = header.data_len()?;
            let name = header.get("EXTNAME").unwrap_or("").to_string();
            if matches!(header.get("XTENSION"), Some("BINTABLE" | "A3DTABLE")) {
                let t = Table::new(header, at)?;
                if name == "AIPS FQ" && offsets.is_none() && t.rows >= 1 {
                    let rows = t.load(&mut r)?;
                    let (off, width) = (t.numbers("IF FREQ", n_band)?, t.numbers("CH WIDTH", n_band)?);
                    let (total, side) = (t.numbers("TOTAL BANDWIDTH", n_band)?, t.numbers("SIDEBAND", n_band)?);
                    // the row of the setup the groups name. A table of one row in a file whose
                    // groups name none is that setup, whatever its number.
                    let all: Vec<&[u8]> = rows.chunks_exact(t.row_len.max(1)).collect();
                    let id = |row: &[u8]| t.find("FRQSEL").map_or(1, |c| c.num(row, 0) as i32);
                    let row = match (setup, all.as_slice()) {
                        (None, [only]) => only,
                        _ => {
                            let want = setup.unwrap_or(1);
                            all.iter().find(|row| id(row) == want).ok_or_else(|| {
                                let has: Vec<String> = all.iter().map(|row| id(row).to_string()).collect();
                                bad(format!(
                                    "frequency setup {want} (FREQSEL) is not in the AIPS FQ table, which has {}",
                                    has.join(", ")
                                ))
                            })?
                        }
                    };
                    let band =
                        |b: usize| (off.num(row, b), width.num(row, b), total.num(row, b), side.num(row, b) as i32);
                    offsets = Some((0..n_band).map(band).collect());
                } else if name == "AIPS SU" && out.sources.is_empty() {
                    // a table without these columns names no source: the header does
                    let columns =
                        (t.numbers("ID. NO.", 1), t.column("SOURCE"), t.numbers("RAEPO", 1), t.numbers("DECEPO", 1));
                    if let (Ok(id), Ok(names), Ok(ra), Ok(dec)) = columns {
                        let rows = t.load(&mut r)?;
                        let epoch = t.find("EPOCH");
                        out.sources = rows
                            .chunks_exact(t.row_len.max(1))
                            .map(|row| Source {
                                id: id.num(row, 0) as i32,
                                name: names.text(row),
                                ra: ra.num(row, 0).to_radians(),
                                dec: dec.num(row, 0).to_radians(),
                                equinox: epoch.map_or(String::new(), |c| frame_name(c.num(row, 0))),
                            })
                            .collect();
                    }
                } else if name == "AIPS AN" && out.antennas.is_empty() {
                    let rows = t.load(&mut r)?;
                    let (names, no) = (t.column("ANNAME")?, t.numbers("NOSTA", 1)?);
                    out.antennas = rows
                        .chunks_exact(t.row_len.max(1))
                        .map(|row| (no.num(row, 0) as i32, names.text(row)))
                        .collect();
                }
            }
            r.seek(SeekFrom::Start(at + len.div_ceil(BLOCK as u64) * BLOCK as u64))?;
        }
        let offsets = match offsets {
            Some(o) => o,
            None if n_band == 1 => vec![(0.0, spacing.abs(), spacing.abs() * n_chan as f64, 1)],
            None => return Err(bad(format!("{n_band} IFs and no AIPS FQ table to give their frequencies"))),
        };
        out.bands = offsets
            .into_iter()
            .map(|(offset, width, bandwidth, side)| {
                // the FREQ axis gives the spacing with its sign where the table gives none; a
                // sideband of 0 (some writers leave it so) is the upper one
                let side = if side < 0 { -1.0 } else { 1.0 };
                let step = if width != 0.0 { width.abs() * side * spacing.signum() } else { spacing };
                let sideband = if step < 0.0 { -1 } else { 1 };
                Band { freq: ref_freq + offset + (1.0 - ref_pixel) * step, ch_width: step.abs(), bandwidth, sideband }
            })
            .collect();
        Ok(out)
    }
}

/// A UVFITS file of `uv`. Random parameters and data are 32-bit floats, as the format has them:
/// a `u` of 0.03 s keeps 2 ps, a time of day 5 ms.
pub fn write(uv: &Uvfits) -> Vec<u8> {
    let num = |x: f64| format!("{x:.16E}");
    let (n_band, n_stokes) = (uv.bands.len(), uv.stokes.len());
    let first = uv.bands.first().copied().unwrap_or(Band { freq: 0.0, ch_width: 0.0, bandwidth: 0.0, sideband: 1 });
    let day0 = uv.time.first().map_or(0, |t| t.day());
    let step = uv.stokes.get(1).map_or(-1, |s| s - uv.stokes[0]);
    let mut cards: Vec<(String, String)> = vec![
        ("SIMPLE".into(), "T".into()),
        ("BITPIX".into(), "-32".into()),
        ("NAXIS".into(), "7".into()),
        ("NAXIS1".into(), "0".into()),
        ("NAXIS2".into(), "3".into()),
        ("NAXIS3".into(), n_stokes.to_string()),
        ("NAXIS4".into(), uv.n_chan.to_string()),
        ("NAXIS5".into(), n_band.to_string()),
        ("NAXIS6".into(), "1".into()),
        ("NAXIS7".into(), "1".into()),
        ("EXTEND".into(), "T".into()),
        ("GROUPS".into(), "T".into()),
        ("PCOUNT".into(), if uv.sources.is_empty() { "7" } else { "8" }.into()),
        ("GCOUNT".into(), uv.rows().to_string()),
        ("OBJECT".into(), format!("'{}'", uv.object)),
        ("TELESCOP".into(), format!("'{}'", uv.telescope)),
        ("BUNIT".into(), "'JY'".into()),
    ];
    if let Some(year) = uv.equinox {
        cards.push(("EPOCH".into(), num(year)));
    }
    if let Some(c) = &uv.calibrator {
        cards.push(("PHSREF".into(), format!("'{}'", c.name)));
        cards.push(("PHSREFRA".into(), num(c.ra.to_degrees())));
        cards.push(("PHSREFDE".into(), num(c.dec.to_degrees())));
        cards.push(("PHSREFEQ".into(), format!("'{}'", c.equinox)));
    }
    if let Some(standing) = &uv.standing {
        cards.extend(standing.cards());
    }
    let axes = [
        ("COMPLEX", 1.0, 1.0, 1.0),
        ("STOKES", f64::from(uv.stokes.first().copied().unwrap_or(1)), f64::from(step), 1.0),
        ("FREQ", first.freq, f64::from(first.sideband) * first.ch_width, 1.0),
        ("IF", 1.0, 1.0, 1.0),
        ("RA", uv.ra.to_degrees(), 1.0, 1.0),
        ("DEC", uv.dec.to_degrees(), 1.0, 1.0),
    ];
    for (i, (name, value, delta, pixel)) in axes.iter().enumerate() {
        cards.push((format!("CTYPE{}", i + 2), format!("'{name}'")));
        cards.push((format!("CRVAL{}", i + 2), num(*value)));
        cards.push((format!("CDELT{}", i + 2), num(*delta)));
        cards.push((format!("CRPIX{}", i + 2), num(*pixel)));
    }
    // a file with a source table numbers the source of every group
    let params = ["UU---SIN", "VV---SIN", "WW---SIN", "BASELINE", "DATE", "DATE", "INTTIM", "SOURCE"];
    for (j, name) in params.iter().enumerate().take(if uv.sources.is_empty() { 7 } else { 8 }) {
        cards.push((format!("PTYPE{}", j + 1), format!("'{name}'")));
        cards.push((format!("PSCAL{}", j + 1), num(1.0)));
        // the first DATE counts days from the first one of the file, the second is the time of day
        cards.push((format!("PZERO{}", j + 1), num(if j == 4 { 2_400_000.5 + f64::from(day0) } else { 0.0 })));
    }
    let mut out = Vec::new();
    put_header(&mut out, &cards);
    for i in 0..uv.rows() {
        let t = uv.time[i];
        let head = [
            uv.uvw[i][0] as f32,
            uv.uvw[i][1] as f32,
            uv.uvw[i][2] as f32,
            (uv.baseline[i].0 * 256 + uv.baseline[i].1) as f32,
            (t.day() - day0) as f32,
            (t.sec() / 86400.0) as f32,
            uv.inttim[i],
        ];
        out.extend(head.iter().flat_map(|x| x.to_be_bytes()));
        if !uv.sources.is_empty() {
            out.extend((uv.source[i] as f32).to_be_bytes());
        }
        // IF, then FREQ, then STOKES, then COMPLEX fastest: the order of `data`
        let cells = &uv.data[i * n_band * uv.n_chan * n_stokes..(i + 1) * n_band * uv.n_chan * n_stokes];
        out.extend(cells.iter().flatten().flat_map(|x| x.to_be_bytes()));
    }
    out.resize(out.len().div_ceil(BLOCK) * BLOCK, 0);

    let mut rows = 1i32.to_be_bytes().to_vec();
    rows.extend(uv.bands.iter().flat_map(|b| (b.freq - first.freq).to_be_bytes()));
    rows.extend(uv.bands.iter().flat_map(|b| (b.ch_width as f32).to_be_bytes()));
    rows.extend(uv.bands.iter().flat_map(|b| (b.bandwidth as f32).to_be_bytes()));
    rows.extend(uv.bands.iter().flat_map(|b| (b.sideband * first.sideband).to_be_bytes()));
    let columns = [
        ("FRQSEL", "1J".to_string()),
        ("IF FREQ", format!("{n_band}D")),
        ("CH WIDTH", format!("{n_band}E")),
        ("TOTAL BANDWIDTH", format!("{n_band}E")),
        ("SIDEBAND", format!("{n_band}J")),
    ];
    put_table(&mut out, "AIPS FQ", &[("NO_IF".to_string(), n_band.to_string())], &columns, &rows);
    if !uv.antennas.is_empty() {
        let mut rows = Vec::new();
        for (no, name) in &uv.antennas {
            rows.extend(format!("{name:<8.8}").into_bytes());
            rows.extend(no.to_be_bytes());
        }
        let columns = [("ANNAME", "8A".to_string()), ("NOSTA", "1J".into())];
        put_table(&mut out, "AIPS AN", &[], &columns, &rows);
    }
    if !uv.sources.is_empty() {
        let mut rows = Vec::new();
        for s in &uv.sources {
            rows.extend(s.id.to_be_bytes());
            rows.extend(format!("{:<16.16}", s.name).into_bytes());
            rows.extend(s.ra.to_degrees().to_be_bytes());
            rows.extend(s.dec.to_degrees().to_be_bytes());
            rows.extend(equinox_of(&s.equinox).unwrap_or(0.0).to_be_bytes());
        }
        let columns = [
            ("ID. NO.", "1J".to_string()),
            ("SOURCE", "16A".into()),
            ("RAEPO", "1D".into()),
            ("DECEPO", "1D".into()),
            ("EPOCH", "1D".into()),
        ];
        put_table(&mut out, "AIPS SU", &[], &columns, &rows);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn sample() -> Uvfits {
        let rows = 6;
        let day = Epoch::from_ymd(2019, 7, 19, 0.0);
        Uvfits {
            object: "0000+000".into(),
            telescope: "TEST".into(),
            equinox: Some(2000.0),
            ra: 1.25,
            dec: -0.5,
            stokes: vec![-1, -2],
            n_chan: 2,
            bands: (0..3)
                .map(|b| Band { freq: 15.2e9 + 32e6 * f64::from(b), ch_width: 16e6, bandwidth: 32e6, sideband: 1 })
                .collect(),
            antennas: vec![(1, "AA".into()), (2, "BB".into()), (3, "CC".into())],
            // times and projections that 32-bit floats hold
            time: (0..rows).map(|i| day.shift(86400.0 * (0.5 + f64::from(i / 3) / 64.0))).collect(),
            baseline: (0..rows).map(|i| [(1, 2), (1, 3), (2, 3)][i as usize % 3]).collect(),
            uvw: (0..rows).map(|i| [f64::from(i) / 1024.0, -0.25 / f64::from(1 << i), 0.0625]).collect(),
            inttim: vec![2.0; rows as usize],
            source: vec![0; rows as usize],
            sources: Vec::new(),
            calibrator: None,
            standing: None,
            data: (0..rows * 3 * 2 * 2).map(|i| [i as f32, -0.5 * i as f32, 1.0 + (i % 5) as f32]).collect(),
        }
    }

    /// Replace the card `key` of the first header by `new = value`.
    fn set(bytes: &mut [u8], key: &str, new: &str, value: &str) {
        let at = bytes.chunks(80).position(|card| card.starts_with(format!("{key:<8}=").as_bytes())).unwrap() * 80;
        bytes[at..at + 80].copy_from_slice(format!("{:<80}", format!("{new:<8}= {value:>20}")).as_bytes());
    }

    /// The file of `uv` with its seventh parameter renamed FREQSEL and an `AIPS FQ` table of the
    /// given rows in place of its own: (setup number, offset of every IF [Hz], sideband).
    fn with_setups(uv: &Uvfits, rows: &[(i32, f64, i32)]) -> Vec<u8> {
        let mut bytes = write(uv);
        set(&mut bytes, "PTYPE7", "PTYPE7", "'FREQSEL'");
        let fq = bytes.windows(18).position(|w| w == b"EXTNAME = 'AIPS FQ").unwrap() / BLOCK * BLOCK;
        bytes.truncate(fq);
        let n = uv.bands.len();
        let mut table = Vec::new();
        for (id, offset, sideband) in rows {
            table.extend(id.to_be_bytes());
            table.extend((0..n).flat_map(|b| (offset + 32e6 * b as f64).to_be_bytes()));
            table.extend((0..n).flat_map(|_| 16e6f32.to_be_bytes()));
            table.extend((0..n).flat_map(|_| 32e6f32.to_be_bytes()));
            table.extend((0..n).flat_map(|_| sideband.to_be_bytes()));
        }
        let columns = [
            ("FRQSEL", "1J".to_string()),
            ("IF FREQ", format!("{n}D")),
            ("CH WIDTH", format!("{n}E")),
            ("TOTAL BANDWIDTH", format!("{n}E")),
            ("SIDEBAND", format!("{n}J")),
        ];
        put_table(&mut bytes, "AIPS FQ", &[("NO_IF".to_string(), n.to_string())], &columns, &table);
        bytes
    }

    /// The groups say which frequency setup they are of, and that row of the table is theirs.
    #[test]
    fn takes_the_frequency_setup_the_groups_name() {
        let read = |bytes: Vec<u8>| Uvfits::read(&mut Cursor::new(bytes));
        let second = Uvfits { inttim: vec![2.0; 6], ..sample() };
        let both = read(with_setups(&second, &[(1, 0.0, 1), (2, 1e9, 1)])).unwrap();
        assert_eq!((both.bands[0].freq, both.bands[2].freq), (16.2e9, 16.264e9));
        let first = Uvfits { inttim: vec![1.0; 6], ..sample() };
        assert_eq!(read(with_setups(&first, &[(1, 0.0, 1), (2, 1e9, 1)])).unwrap().bands[0].freq, 15.2e9);
        // a setup the table does not have, and a file of two setups
        let missing = read(with_setups(&second, &[(1, 0.0, 1)])).unwrap_err().to_string();
        assert!(missing.contains("frequency setup 2") && missing.contains("which has 1"), "{missing}");
        let mixed = Uvfits { inttim: vec![1.0, 1.0, 2.0, 1.0, 1.0, 1.0], ..sample() };
        let mixed = read(with_setups(&mixed, &[(1, 0.0, 1), (2, 1e9, 1)])).unwrap_err().to_string();
        assert!(mixed.contains("frequency setups 1 and 2"), "{mixed}");
        // a sideband of 0 is the upper one: the channels keep their width
        let unsigned = read(with_setups(&first, &[(1, 0.0, 0)])).unwrap();
        assert_eq!(
            (unsigned.bands[1].ch_width, unsigned.bands[1].sideband, unsigned.bands[1].freq),
            (16e6, 1, 15.232e9)
        );
    }

    /// `BSCALE` and `BZERO` scale the data matrix, the weights with it.
    #[test]
    fn scales_the_data_by_bscale_and_bzero() {
        let uv = sample();
        let mut bytes = write(&uv);
        set(&mut bytes, "BUNIT", "BSCALE", "2.0");
        let read = Uvfits::read(&mut Cursor::new(bytes.clone())).unwrap();
        assert!(read.data.iter().zip(&uv.data).all(|(a, b)| *a == b.map(|x| 2.0 * x)));
        set(&mut bytes, "TELESCOP", "BZERO", "0.5");
        let read = Uvfits::read(&mut Cursor::new(bytes.clone())).unwrap();
        assert!(read.data.iter().zip(&uv.data).all(|(a, b)| *a == b.map(|x| 2.0 * x + 0.5)));
        set(&mut bytes, "BSCALE", "BSCALE", "0.0");
        assert!(Uvfits::read(&mut Cursor::new(bytes)).unwrap_err().to_string().contains("BSCALE = 0"));
    }

    /// A file of several sources: the `SOURCE` parameter numbers them and `AIPS SU` says where
    /// they are.
    #[test]
    fn reads_the_source_table() {
        let source = |id, name: &str, ra, equinox: &str| Source {
            id,
            name: name.into(),
            ra,
            dec: 0.25,
            equinox: equinox.into(),
        };
        let uv = Uvfits {
            source: vec![3, 3, 5, 5, 3, 5],
            sources: vec![source(3, "TARGET", 1.5, "J2000"), source(5, "CAL", 1.625, "B1950")],
            ..sample()
        };
        let read = Uvfits::read(&mut Cursor::new(write(&uv))).unwrap();
        assert_eq!(read.source, uv.source);
        for (a, b) in read.sources.iter().zip(&uv.sources) {
            assert_eq!((a.id, &a.name, &a.equinox), (b.id, &b.name, &b.equinox));
            // degrees in the file
            assert!((a.ra - b.ra).abs() < 1e-15 && (a.dec - b.dec).abs() < 1e-15);
        }
        assert_eq!(Uvfits { sources: uv.sources.clone(), ..read }, uv);
        // the calibrator of a phase-referenced file comes back; a file of anyone else has none
        let referenced = Uvfits { calibrator: Some(source(0, "J1000+30", 2.5, "J2000")), ..sample() };
        let read = Uvfits::read(&mut Cursor::new(write(&referenced))).unwrap();
        let (a, b) = (read.calibrator.unwrap(), referenced.calibrator.unwrap());
        assert_eq!((&a.name, &a.equinox), (&b.name, &b.equinox));
        assert!((a.ra - b.ra).abs() < 1e-15 && (a.dec - b.dec).abs() < 1e-15);
        assert_eq!(Uvfits::read(&mut Cursor::new(write(&sample()))).unwrap().calibrator, None);
        assert_eq!(
            (frame_name(2000.0), frame_name(1975.5), frame_name(0.0)),
            ("J2000".into(), "equinox 1975.5".into(), String::new())
        );
        assert_eq!(
            [equinox_of("J2000"), equinox_of("B1950"), equinox_of("equinox 1975.5"), equinox_of("")],
            [Some(2000.0), Some(1950.0), Some(1975.5), None]
        );
    }

    /// What a run said against its position comes back whole, over as many cards as it takes, from
    /// the file and from its header alone.
    #[test]
    fn keeps_what_was_said_against_a_position() {
        let reason = "the lobe is not certain: what the calibrator's phase can do ".repeat(6).trim().to_string();
        let standing = Standing { status: Standing::WITHHELD.into(), reason };
        let bytes = write(&Uvfits { standing: Some(standing.clone()), ..sample() });
        let cards: Vec<&[u8]> = bytes.chunks(80).filter(|c| c.starts_with(b"PHSREF")).collect();
        assert!(cards.len() > 5 && cards[0].starts_with(b"PHSREFST= 'WITHHELD'"));
        assert_eq!(Standing::read(&mut Cursor::new(&bytes)).unwrap(), Some(standing.clone()));
        let read = Uvfits::read(&mut Cursor::new(&bytes)).unwrap();
        assert_eq!((read.standing, read.data), (Some(standing.clone()), sample().data));
        assert!(standing.warning().contains("NO POSITION") && standing.warning().ends_with("can do"));
        assert_eq!(Standing::read(&mut Cursor::new(write(&sample()))).unwrap(), None);
    }

    #[test]
    fn reads_back_what_it_wrote() {
        let uv = sample();
        let bytes = write(&uv);
        assert_eq!(bytes.len() % BLOCK, 0);
        let mut file = Cursor::new(bytes);
        assert!(is_uvfits(&mut file).unwrap());
        let read = Uvfits::read(&mut file).unwrap();
        assert_eq!(read, uv);
        assert_eq!(read.cell(4, 2, 1, 0), uv.data[4 * 12 + 2 * 4 + 2]);
        assert_eq!((read.rows(), read.bands[2].freq), (6, 15.264e9));
    }

    /// A file as Difmap writes it: no INTTIM, a scaled baseline projection, the IF frequencies in
    /// the table, the first DATE holding the whole Julian date.
    #[test]
    fn reads_scaled_parameters_and_a_whole_julian_date() {
        // the seventh parameter becomes FREQSEL: setup 1, the one of the table
        let uv = Uvfits { inttim: vec![1.0; 6], ..sample() };
        let mut bytes = write(&uv);
        set(&mut bytes, "PSCAL1", "PSCAL1", "2.0");
        set(&mut bytes, "PZERO5", "PZERO5", "0.0");
        set(&mut bytes, "PTYPE7", "PTYPE7", "'FREQSEL'");
        // the first DATE of every group: the Julian date of the day, as a float holds it
        let header = bytes.chunks(80).position(|card| card.starts_with(b"END")).unwrap() * 80;
        let data = header.div_ceil(BLOCK) * BLOCK;
        let per_group = 4 * (7 + 3 * 2 * 2 * 3);
        for g in 0..uv.rows() {
            let at = data + g * per_group + 4 * 4;
            bytes[at..at + 4].copy_from_slice(&2_458_683.5f32.to_be_bytes());
        }
        let read = Uvfits::read(&mut Cursor::new(bytes)).unwrap();
        assert_eq!(read.uvw[3][0], 2.0 * uv.uvw[3][0]);
        assert_eq!(read.inttim, vec![0.0; 6]);
        assert!(read.time.iter().zip(&uv.time).all(|(a, b)| a.since(*b).abs() < 1e-9), "{:?}", read.time[0]);
    }

    #[test]
    fn empty_primary_groups_are_not_uvfits() {
        // An IDI file round-tripped through Astropy can have one zero-length axis.
        let mut primary = vec![];
        put_header(
            &mut primary,
            &[
                ("SIMPLE".into(), "T".into()),
                ("BITPIX".into(), "8".into()),
                ("NAXIS".into(), "1".into()),
                ("NAXIS1".into(), "0".into()),
                ("GROUPS".into(), "T".into()),
                ("GCOUNT".into(), "0".into()),
                ("PCOUNT".into(), "0".into()),
            ],
        );
        assert!(!is_uvfits(&mut Cursor::new(primary)).unwrap());
    }

    #[test]
    fn says_what_is_wrong_with_a_file() {
        let uv = sample();
        let bytes = write(&uv);
        let message = |bytes: &[u8]| Uvfits::read(&mut Cursor::new(bytes.to_vec())).unwrap_err().to_string();
        assert!(message(&bytes[..BLOCK * 2 + 100]).contains("ends inside"));
        assert!(message(b"").contains("empty"));
        let mut image = Vec::new();
        put_header(&mut image, &[("SIMPLE".to_string(), "T".to_string()), ("NAXIS".into(), "0".into())]);
        assert!(message(&image).contains("random groups"));
        assert!(!is_uvfits(&mut Cursor::new(image)).unwrap());
        // several IFs need their table
        let fq = bytes.windows(18).position(|w| w == b"EXTNAME = 'AIPS FQ").unwrap() / BLOCK * BLOCK;
        assert!(message(&bytes[..fq]).contains("AIPS FQ"));
    }
}
