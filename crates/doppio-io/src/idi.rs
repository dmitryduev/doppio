//! FITS-IDI correlator output (AIPS Memo 114; what DiFX's `difx2fits` writes): the binary tables a
//! fringe fit needs, and no more.
//!
//! | table | read |
//! |---|---|
//! | `ARRAY_GEOMETRY` (else `ANTENNA`) | antenna names and numbers, ITRF positions, mount, axis offset |
//! | `SOURCE` | names and coordinates of the phase centers |
//! | `FREQUENCY` | the bands of the one frequency setup |
//! | `INTERFEROMETER_MODEL` | the delay polynomials `GDELAY_1` the correlator applied |
//! | `MODEL_COMPS` | their parts at the start of each interval: `GDELAY`, `ATMOS`, `CLOCK_1`, `DCLOCK_1` |
//! | `UV_DATA` | visibilities and weights of one polarization product, baseline, source, time |
//!
//! [`Idi::read`] takes the small tables into memory and notes where the visibilities are;
//! [`Idi::visibilities`] streams them (a file is gigabytes) and keeps one polarization product of
//! the rows the caller wants. [`write`] is the other direction for the same tables: what the tests
//! make their files with.
//!
//! Times are UTC. Model times count in days from 0 h of `RDATE`.

use std::collections::HashMap;
use std::io::{BufReader, Read, Seek, SeekFrom};

use doppio_core::{Epoch, Error, Result, Utc};

pub(crate) const BLOCK: usize = 2880;

fn bad(detail: impl Into<String>) -> Error {
    Error::parse("FITS-IDI", detail)
}

/// The header tables of a FITS-IDI file.
#[derive(Clone, Debug, PartialEq)]
pub struct Idi {
    /// `CORRELAT` of the primary header (`DIFX`); empty when the file does not say.
    pub correlator: String,
    pub obscode: String,
    /// 0 h UTC of the reference date.
    pub rdate: Epoch<Utc>,
    /// Stokes codes of the polarization products, in file order (-1 RR, -2 LL, -3 RL, -4 LR,
    /// -5 XX, -6 YY, -7 XY, -8 YX).
    pub stokes: Vec<i32>,
    /// Channels per band.
    pub n_chan: usize,
    pub bands: Vec<Band>,
    pub antennas: Vec<Antenna>,
    /// What the `ANTENNA` table says of the feeds: antenna number, and the letters of `POLTYA` and
    /// `POLTYB` (`R`, `L`, `X`, `Y`; a space where the file has none). Empty without that table
    /// or those columns.
    pub feeds: Vec<(i32, [char; 2])>,
    pub sources: Vec<Source>,
    /// Rows of `INTERFEROMETER_MODEL`, each with its `MODEL_COMPS` row where the file has one.
    pub model: Vec<ModelRow>,
    uv: Vec<UvTable>,
}

/// One band of the frequency setup.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Band {
    /// Frequency of the first stored channel [Hz].
    pub freq: f64,
    /// Channel spacing [Hz], positive.
    pub ch_width: f64,
    /// `TOTAL_BANDWIDTH` [Hz].
    pub bandwidth: f64,
    /// +1: frequency rises with the channel number (upper sideband); -1: it falls.
    pub sideband: i32,
}

impl Band {
    /// Frequency of stored channel `k` [Hz].
    pub fn channel(&self, k: usize) -> f64 {
        self.freq + f64::from(self.sideband) * k as f64 * self.ch_width
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Antenna {
    /// The number baselines and model rows use.
    pub no: i32,
    pub name: String,
    /// ITRF position [m] and velocity [m/s]; zero without `ARRAY_GEOMETRY`.
    pub xyz: [f64; 3],
    pub velocity: [f64; 3],
    /// `MNTSTA`: 0 azimuth-elevation, 1 equatorial, 2 orbiting, 3 X-Y, 4 and 5 Nasmyth.
    pub mount: i32,
    /// First component of `STAXOF` [m].
    pub axis_offset: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Source {
    pub id: i32,
    pub name: String,
    /// `RAEPO`, `DECEPO` [rad].
    pub ra: f64,
    pub dec: f64,
    pub equinox: String,
}

/// The correlator's delay model of one antenna on one source over one interval.
#[derive(Clone, Debug, PartialEq)]
pub struct ModelRow {
    /// Start of the interval [days since [`Idi::rdate`]] and its length [days].
    pub time: f64,
    pub interval: f64,
    pub source_id: i32,
    pub antenna_no: i32,
    /// `GDELAY_1`: group delay [s] as a polynomial in the seconds since `time`.
    pub gdelay: Vec<f64>,
    pub comps: Option<ModelComps>,
}

/// `MODEL_COMPS` at the start of an interval [s, s/s].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ModelComps {
    pub gdelay: f64,
    pub atmos: f64,
    pub clock: f64,
    pub clock_rate: f64,
}

/// Visibilities of one polarization product, in file order.
#[derive(Clone, Debug, PartialEq)]
pub struct Visibilities {
    /// Stokes code of the product.
    pub stokes: i32,
    pub n_band: usize,
    pub n_chan: usize,
    /// Middle of each integration.
    pub time: Vec<Epoch<Utc>>,
    /// Antenna numbers (first, second) of each row.
    pub baseline: Vec<(i32, i32)>,
    /// Source id of each row.
    pub source: Vec<i32>,
    /// Integration time [s].
    pub inttim: Vec<f32>,
    /// Baseline projection `(u, v, w)` of each row [s], as the file's `UU`, `VV`, `WW` columns give
    /// it; empty when the file has none.
    pub uvw: Vec<[f64; 3]>,
    /// Row-major `rows x n_band`.
    pub weight: Vec<f32>,
    /// Row-major `rows x n_band x n_chan`, channels as stored (see [`Band::sideband`]).
    pub data: Vec<[f32; 2]>,
}

impl Visibilities {
    pub fn rows(&self) -> usize {
        self.time.len()
    }
    /// The spectrum of `row` in `band`.
    pub fn spectrum(&self, row: usize, band: usize) -> &[[f32; 2]] {
        let at = (row * self.n_band + band) * self.n_chan;
        &self.data[at..at + self.n_chan]
    }
}

/// Keywords of one header: (name, value without quotes and comment), in order.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct Header(pub(crate) Vec<(String, String)>);

impl Header {
    /// The next header of `r`, which stands at a block boundary; `None` at the end of the file.
    pub(crate) fn read(r: &mut impl Read) -> Result<Option<Header>> {
        let mut keys = Vec::new();
        let mut block = [0u8; BLOCK];
        for first in [true].into_iter().chain(std::iter::repeat(false)) {
            let mut got = 0;
            while got < BLOCK {
                match r.read(&mut block[got..])? {
                    0 => break,
                    n => got += n,
                }
            }
            if got == 0 && first {
                return Ok(None);
            }
            if got < BLOCK {
                return Err(bad("the file ends inside a header"));
            }
            for card in block.chunks_exact(80) {
                let card = std::str::from_utf8(card).map_err(|_| bad("a header card is not text"))?;
                let name = card[..8].trim_end();
                if name == "END" {
                    return Ok(Some(Header(keys)));
                }
                if &card[8..10] != "= " {
                    continue; // COMMENT, HISTORY, blank
                }
                let rest = card[10..].trim_start();
                let value = match rest.strip_prefix('\'') {
                    // a quote inside a string is doubled
                    Some(text) => {
                        let mut out = String::new();
                        let mut chars = text.chars().peekable();
                        while let Some(c) = chars.next() {
                            match (c, chars.peek()) {
                                ('\'', Some('\'')) => {
                                    chars.next();
                                    out.push('\'');
                                }
                                ('\'', _) => break,
                                _ => out.push(c),
                            }
                        }
                        out.trim_end().to_string()
                    }
                    None => rest.split('/').next().unwrap_or("").trim().to_string(),
                };
                keys.push((name.to_string(), value));
            }
        }
        unreachable!("the loop above ends by returning")
    }

    pub(crate) fn get(&self, key: &str) -> Option<&str> {
        self.0.iter().find(|(k, _)| k == key).map(|(_, v)| v.as_str())
    }
    pub(crate) fn text(&self, key: &str) -> Result<&str> {
        self.get(key).ok_or_else(|| bad(format!("no {key} in a header")))
    }
    pub(crate) fn float(&self, key: &str) -> Result<f64> {
        // Fortran writes 1.0D+03
        let text = self.text(key)?;
        text.replace(['D', 'd'], "E").parse().map_err(|_| bad(format!("{key} = {text}: not a number")))
    }
    pub(crate) fn count(&self, key: &str) -> Result<usize> {
        let text = self.text(key)?;
        text.parse().map_err(|_| bad(format!("{key} = {text}: not a count")))
    }
    /// Bytes of data after this header, without the padding to a block.
    pub(crate) fn data_len(&self) -> Result<u64> {
        let axes = self.count("NAXIS")?;
        if axes == 0 {
            return Ok(0);
        }
        // random groups (UVFITS): the first axis has no length and does not count
        let first = if self.get("GROUPS") == Some("T") && self.count("NAXIS1")? == 0 { 2 } else { 1 };
        let mut cells = 1u64;
        for i in first..=axes {
            cells = cells.checked_mul(self.count(&format!("NAXIS{i}"))? as u64).ok_or_else(|| bad("NAXIS overflow"))?;
        }
        let extra = self.get("PCOUNT").map_or(Ok(0), |_| self.count("PCOUNT"))? as u64;
        let groups = self.get("GCOUNT").map_or(Ok(1), |_| self.count("GCOUNT"))? as u64;
        let bytes = self.float("BITPIX")?.abs() as u64 / 8;
        cells
            .checked_add(extra)
            .and_then(|n| n.checked_mul(groups))
            .and_then(|n| n.checked_mul(bytes))
            .ok_or_else(|| bad("data size overflow"))
    }
}

/// Bytes of one element of a binary-table column type.
fn width(kind: char) -> Option<usize> {
    Some(match kind {
        'L' | 'B' | 'A' => 1,
        'I' => 2,
        'J' | 'E' => 4,
        'K' | 'D' | 'C' | 'P' => 8,
        'M' | 'Q' => 16,
        _ => return None,
    })
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Column {
    pub(crate) name: String,
    pub(crate) kind: char,
    pub(crate) repeat: usize,
    pub(crate) offset: usize,
}

impl Column {
    /// Element `i` of the column in `row` as a number: `E`, `D`, `I`, `J`, `K`, `B`.
    pub(crate) fn num(&self, row: &[u8], i: usize) -> f64 {
        let at = self.offset + i * width(self.kind).unwrap_or(1);
        match self.kind {
            'E' => f64::from(f32::from_be_bytes(row[at..at + 4].try_into().unwrap())),
            'D' => f64::from_be_bytes(row[at..at + 8].try_into().unwrap()),
            'I' => f64::from(i16::from_be_bytes(row[at..at + 2].try_into().unwrap())),
            'J' => f64::from(i32::from_be_bytes(row[at..at + 4].try_into().unwrap())),
            'K' => i64::from_be_bytes(row[at..at + 8].try_into().unwrap()) as f64,
            _ => f64::from(row[at]),
        }
    }
    pub(crate) fn nums(&self, row: &[u8]) -> Vec<f64> {
        (0..self.repeat).map(|i| self.num(row, i)).collect()
    }
    pub(crate) fn text(&self, row: &[u8]) -> String {
        String::from_utf8_lossy(&row[self.offset..self.offset + self.repeat]).trim_end_matches(['\0', ' ']).to_string()
    }
}

/// A binary table: its header, its columns and where its rows are.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Table {
    pub(crate) name: String,
    pub(crate) header: Header,
    pub(crate) columns: Vec<Column>,
    pub(crate) row_len: usize,
    pub(crate) rows: usize,
    pub(crate) data_at: u64,
}

impl Table {
    pub(crate) fn new(header: Header, data_at: u64) -> Result<Table> {
        let name = header.get("EXTNAME").unwrap_or("").to_string();
        let (row_len, rows) = (header.count("NAXIS1")?, header.count("NAXIS2")?);
        let mut columns = Vec::new();
        let mut offset = 0usize;
        for i in 1..=header.count("TFIELDS")? {
            let form = header.text(&format!("TFORM{i}"))?;
            let digits = form.chars().take_while(char::is_ascii_digit).count();
            let repeat = if digits == 0 { Ok(1) } else { form[..digits].parse::<usize>() };
            let kind = form[digits..].chars().next();
            let (Ok(repeat), Some(kind)) = (repeat, kind) else {
                return Err(bad(format!("{name}: TFORM{i} = {form}")));
            };
            let size = match kind {
                'X' => repeat.div_ceil(8),
                // a descriptor into the heap, whatever the count says
                'P' | 'Q' => width(kind).unwrap(),
                k => width(k)
                    .and_then(|w| w.checked_mul(repeat))
                    .ok_or_else(|| bad(format!("{name}: TFORM{i} = {form}")))?,
            };
            let column = header.get(&format!("TTYPE{i}")).unwrap_or("").to_string();
            columns.push(Column { name: column, kind, repeat, offset });
            offset = offset.checked_add(size).ok_or_else(|| bad("row size overflow"))?;
        }
        if offset != row_len {
            return Err(bad(format!("{name}: columns take {offset} bytes of a {row_len}-byte row")));
        }
        Ok(Table { name, header, columns, row_len, rows, data_at })
    }
    pub(crate) fn find(&self, name: &str) -> Option<&Column> {
        self.columns.iter().find(|c| c.name == name)
    }
    pub(crate) fn column(&self, name: &str) -> Result<&Column> {
        self.find(name).ok_or_else(|| bad(format!("{}: no column {name}", self.name)))
    }
    /// A numeric column that holds `n` values or more per row.
    pub(crate) fn numbers(&self, name: &str, n: usize) -> Result<&Column> {
        let c = self.column(name)?;
        if !"EDIJKB".contains(c.kind) || c.repeat < n {
            return Err(bad(format!("{}: column {name} is {}{}, {n} numbers expected", self.name, c.repeat, c.kind)));
        }
        Ok(c)
    }
    /// All rows, for a table that is small.
    pub(crate) fn load<R: Read + Seek>(&self, r: &mut R) -> Result<Vec<u8>> {
        let bytes = self.rows.checked_mul(self.row_len).filter(|n| *n <= 1 << 30);
        let bytes = bytes.ok_or_else(|| bad(format!("{}: {} rows are too many to hold", self.name, self.rows)))?;
        let mut data = vec![0u8; bytes];
        r.seek(SeekFrom::Start(self.data_at))?;
        r.read_exact(&mut data).map_err(|_| bad(format!("{}: the file ends inside the table", self.name)))?;
        Ok(data)
    }
}

/// Where one `UV_DATA` table keeps what [`Idi::visibilities`] reads.
#[derive(Clone, Debug, PartialEq)]
struct UvTable {
    table: Table,
    /// Floats between successive elements along the complex, Stokes, channel and band axes of `FLUX`.
    strides: [usize; 4],
    scale: f32,
    /// Without a `WEIGHT` column: whether the weights are the third complex component of `FLUX`
    /// (as the JIVE correlator writes them); else every visibility weighs 1.
    weight_in_flux: bool,
}

impl Idi {
    /// Tables to fill in for [`write`], empty.
    pub fn new(correlator: &str, obscode: &str, rdate: Epoch<Utc>) -> Idi {
        Idi {
            correlator: correlator.into(),
            obscode: obscode.into(),
            rdate,
            stokes: Vec::new(),
            n_chan: 0,
            bands: Vec::new(),
            antennas: Vec::new(),
            feeds: Vec::new(),
            sources: Vec::new(),
            model: Vec::new(),
            uv: Vec::new(),
        }
    }

    /// Read the tables of a file; the visibilities stay where they are.
    pub fn read<R: Read + Seek>(r: &mut R) -> Result<Idi> {
        r.seek(SeekFrom::Start(0))?;
        let mut r = BufReader::new(r);
        let primary = Header::read(&mut r)?.ok_or_else(|| bad("the file is empty"))?;
        if primary.get("SIMPLE") != Some("T") {
            return Err(bad("no SIMPLE = T: not a FITS file"));
        }
        let skip = |r: &mut BufReader<&mut R>, bytes: u64| -> Result<u64> {
            Ok(r.seek(SeekFrom::Current(bytes.div_ceil(BLOCK as u64) as i64 * BLOCK as i64))?)
        };
        skip(&mut r, primary.data_len()?)?;
        let mut tables = Vec::new();
        while let Some(header) = Header::read(&mut r)? {
            let at = r.stream_position()?;
            let len = header.data_len()?;
            if header.get("XTENSION") == Some("BINTABLE") {
                tables.push(Table::new(header, at)?);
            }
            skip(&mut r, len)?;
        }
        let table = |name: &str| tables.iter().find(|t| t.name == name);
        let need = |name: &str| table(name).ok_or_else(|| bad(format!("no {name} table")));

        let uv_tables: Vec<&Table> = tables.iter().filter(|t| t.name == "UV_DATA").collect();
        let first = *uv_tables.first().ok_or_else(|| bad("no UV_DATA table"))?;
        let h = &first.header;
        let (n_stokes, n_band, n_chan) = (h.count("NO_STKD")?, h.count("NO_BAND")?, h.count("NO_CHAN")?);
        let stk1 = h.float("STK_1")? as i32;
        // codes run downward from STK_1 for circular and linear feeds, upward for I, Q, U, V
        let stokes = (0..n_stokes as i32).map(|i| if stk1 < 0 { stk1 - i } else { stk1 + i }).collect();
        // the reference date: of the data table, of any table (the JIVE correlator states it with
        // the array), or the date of the observation
        let date = h
            .get("RDATE")
            .or_else(|| tables.iter().find_map(|t| t.header.get("RDATE")))
            .or_else(|| h.get("DATE-OBS"))
            .ok_or_else(|| bad("no RDATE in a header"))?;
        let mut ymd = date.get(..10).unwrap_or(date).splitn(3, '-').map(|p| p.trim().parse::<u32>().ok());
        let rdate = match (ymd.next().flatten(), ymd.next().flatten(), ymd.next().flatten()) {
            (Some(y), Some(m @ 1..=12), Some(d @ 1..=31)) => Epoch::from_ymd(y as i32, m, d, 0.0),
            _ => return Err(bad(format!("RDATE = {date}: YYYY-MM-DD expected"))),
        };
        let (ref_freq, ref_pixel) = (h.float("REF_FREQ")?, h.float("REF_PIXL")?);

        let t = need("FREQUENCY")?;
        if t.rows != 1 {
            // ponytail: one frequency setup. With more, the bands of a row follow its FREQID.
            return Err(bad(format!("{} frequency setups in FREQUENCY, and one is read", t.rows)));
        }
        let rows = t.load(&mut r)?;
        let (off, wid, tot, side) = (
            t.numbers("BANDFREQ", n_band)?,
            t.numbers("CH_WIDTH", n_band)?,
            t.numbers("TOTAL_BANDWIDTH", n_band)?,
            t.numbers("SIDEBAND", n_band)?,
        );
        let bands = (0..n_band)
            .map(|b| {
                let (ch_width, sideband) = (wid.num(&rows, b).abs(), if side.num(&rows, b) < 0.0 { -1 } else { 1 });
                let freq = ref_freq + off.num(&rows, b) + f64::from(sideband) * (1.0 - ref_pixel) * ch_width;
                Band { freq, ch_width, bandwidth: tot.num(&rows, b), sideband }
            })
            .collect();

        let antennas = match (table("ARRAY_GEOMETRY"), table("ANTENNA")) {
            (Some(t), _) => {
                let rows = t.load(&mut r)?;
                let (name, no, xyz) = (t.column("ANNAME")?, t.numbers("NOSTA", 1)?, t.numbers("STABXYZ", 3)?);
                let (vel, mount, axis) = (t.find("DERXYZ"), t.find("MNTSTA"), t.find("STAXOF"));
                let three = |c: &Column, row: &[u8]| [c.num(row, 0), c.num(row, 1), c.num(row, 2)];
                rows.chunks_exact(t.row_len.max(1))
                    .map(|row| Antenna {
                        no: no.num(row, 0) as i32,
                        name: name.text(row),
                        xyz: three(xyz, row),
                        velocity: vel.filter(|c| c.repeat >= 3).map_or([0.0; 3], |c| three(c, row)),
                        mount: mount.filter(|c| c.repeat >= 1).map_or(0, |c| c.num(row, 0) as i32),
                        axis_offset: axis.filter(|c| c.repeat >= 1).map_or(0.0, |c| c.num(row, 0)),
                    })
                    .collect()
            }
            (None, Some(t)) => {
                let rows = t.load(&mut r)?;
                let (name, no) = (t.column("ANNAME")?, t.numbers("ANTENNA_NO", 1)?);
                rows.chunks_exact(t.row_len.max(1))
                    .map(|row| Antenna {
                        no: no.num(row, 0) as i32,
                        name: name.text(row),
                        xyz: [0.0; 3],
                        velocity: [0.0; 3],
                        mount: 0,
                        axis_offset: 0.0,
                    })
                    .collect()
            }
            (None, None) => return Err(bad("no ARRAY_GEOMETRY and no ANTENNA table")),
        };
        let mut feeds = Vec::new();
        if let Some(t) = table("ANTENNA")
            && let (Some(no), Some(a), Some(b)) = (t.find("ANTENNA_NO"), t.find("POLTYA"), t.find("POLTYB"))
            && "EDIJKB".contains(no.kind)
            && a.kind == 'A'
            && b.kind == 'A'
        {
            let rows = t.load(&mut r)?;
            let letter = |c: &Column, row: &[u8]| c.text(row).trim().chars().next().unwrap_or(' ').to_ascii_uppercase();
            feeds = rows
                .chunks_exact(t.row_len.max(1))
                .map(|row| (no.num(row, 0) as i32, [letter(a, row), letter(b, row)]))
                .collect();
        }

        let t = need("SOURCE")?;
        let rows = t.load(&mut r)?;
        // ID_NO. before the 2009 revision of the format
        let id = t.numbers("SOURCE_ID", 1).or_else(|_| t.numbers("ID_NO.", 1))?;
        let (name, ra, dec) = (t.column("SOURCE")?, t.numbers("RAEPO", 1)?, t.numbers("DECEPO", 1)?);
        let equinox = t.find("EQUINOX");
        let sources = rows
            .chunks_exact(t.row_len.max(1))
            .map(|row| Source {
                id: id.num(row, 0) as i32,
                name: name.text(row),
                ra: ra.num(row, 0).to_radians(),
                dec: dec.num(row, 0).to_radians(),
                equinox: equinox.map_or(String::new(), |c| match c.kind {
                    'A' => c.text(row),
                    _ if c.repeat >= 1 => format!("{}", c.num(row, 0)),
                    _ => String::new(),
                }),
            })
            .collect();

        let mut comps = HashMap::new();
        if let Some(t) = table("MODEL_COMPS") {
            let rows = t.load(&mut r)?;
            let (time, src, ant) = (t.numbers("TIME", 1)?, t.numbers("SOURCE_ID", 1)?, t.numbers("ANTENNA_NO", 1)?);
            let (geo, atm) = (t.numbers("GDELAY", 1)?, t.numbers("ATMOS", 1)?);
            let (clock, rate) = (t.numbers("CLOCK_1", 1)?, t.numbers("DCLOCK_1", 1)?);
            for row in rows.chunks_exact(t.row_len.max(1)) {
                let key = (time.num(row, 0).to_bits(), src.num(row, 0) as i32, ant.num(row, 0) as i32);
                let c = ModelComps {
                    gdelay: geo.num(row, 0),
                    atmos: atm.num(row, 0),
                    clock: clock.num(row, 0),
                    clock_rate: rate.num(row, 0),
                };
                comps.entry(key).or_insert(c);
            }
        }
        let mut model = Vec::new();
        if let Some(t) = table("INTERFEROMETER_MODEL") {
            let rows = t.load(&mut r)?;
            let (time, span) = (t.numbers("TIME", 1)?, t.numbers("TIME_INTERVAL", 1)?);
            let (src, ant) = (t.numbers("SOURCE_ID", 1)?, t.numbers("ANTENNA_NO", 1)?);
            let poly = t.numbers("GDELAY_1", 1)?;
            for row in rows.chunks_exact(t.row_len.max(1)) {
                let (time, source_id, antenna_no) = (time.num(row, 0), src.num(row, 0) as i32, ant.num(row, 0) as i32);
                model.push(ModelRow {
                    time,
                    interval: span.num(row, 0),
                    source_id,
                    antenna_no,
                    gdelay: poly.nums(row),
                    comps: comps.get(&(time.to_bits(), source_id, antenna_no)).copied(),
                });
            }
        }

        let mut uv = Vec::new();
        for t in uv_tables {
            let h = &t.header;
            if (h.count("NO_STKD")?, h.count("NO_BAND")?, h.count("NO_CHAN")?) != (n_stokes, n_band, n_chan) {
                return Err(bad("UV_DATA tables of different shapes"));
            }
            // The returned data share a single polarization and frequency grid.
            // Equal dimensions alone would silently relabel a different hand or band.
            for (key, expected) in [("STK_1", f64::from(stk1)), ("REF_FREQ", ref_freq), ("REF_PIXL", ref_pixel)] {
                let actual = h.float(key)?;
                if actual != expected {
                    return Err(bad(format!("UV_DATA tables disagree on {key}: {actual} instead of {expected}")));
                }
            }
            let (mut strides, mut stride, mut complex) = ([0usize; 4], 1usize, 2);
            for i in 1..=h.count("MAXIS")? {
                let n = h.count(&format!("MAXIS{i}"))?;
                let (axis, expect) = match h.text(&format!("CTYPE{i}"))? {
                    "COMPLEX" => (0, n.clamp(2, 3)),
                    "STOKES" => (1, n_stokes),
                    "FREQ" => (2, n_chan),
                    "BAND" => (3, n_band),
                    _ => (4, 1),
                };
                if n != expect {
                    return Err(bad(format!("UV_DATA: MAXIS{i} = {n}, and {expect} expected")));
                }
                if axis < 4 {
                    strides[axis] = stride;
                }
                if axis == 0 {
                    complex = n;
                }
                stride = stride.checked_mul(n).ok_or_else(|| bad("MAXIS overflow"))?;
            }
            if strides.contains(&0) {
                return Err(bad("UV_DATA: FLUX needs COMPLEX, STOKES, FREQ and BAND axes"));
            }
            let flux = t.column("FLUX")?;
            if flux.kind != 'E' || flux.repeat != stride {
                return Err(bad(format!("UV_DATA: FLUX is {}{}, {stride}E expected", flux.repeat, flux.kind)));
            }
            if let Some(weight) = t.find("WEIGHT")
                && (weight.kind != 'E' || weight.repeat != n_stokes * n_band)
            {
                return Err(bad(format!("UV_DATA: WEIGHT is {}{}", weight.repeat, weight.kind)));
            }
            for name in ["DATE", "TIME", "BASELINE", "INTTIM"] {
                t.numbers(name, 1)?;
            }
            t.numbers("SOURCE", 1).or_else(|_| t.numbers("SOURCE_ID", 1))?;
            let scale = h.get("VIS_SCAL").map_or(Ok(1.0), |_| h.float("VIS_SCAL"))? as f32;
            let weight_in_flux = t.find("WEIGHT").is_none() && complex == 3;
            uv.push(UvTable { table: t.clone(), strides, scale, weight_in_flux });
        }
        Ok(Idi {
            correlator: primary.get("CORRELAT").unwrap_or("").to_string(),
            obscode: h.get("OBSCODE").unwrap_or("").to_string(),
            rdate,
            stokes,
            n_chan,
            bands,
            antennas,
            feeds,
            sources,
            model,
            uv,
        })
    }

    /// Visibility rows in the file, all baselines and sources.
    pub fn rows(&self) -> usize {
        self.uv.iter().map(|u| u.table.rows).sum()
    }

    /// Read polarization product `stokes` (an index into [`Idi::stokes`]) of the rows that `keep`
    /// wants: it is asked with the two antenna numbers and the source id of each row.
    pub fn visibilities<R: Read + Seek>(
        &self,
        r: &mut R,
        stokes: usize,
        mut keep: impl FnMut(i32, i32, i32) -> bool,
    ) -> Result<Visibilities> {
        let (n_band, n_chan, n_stokes) = (self.bands.len(), self.n_chan, self.stokes.len());
        let code = *self.stokes.get(stokes).ok_or_else(|| bad(format!("no polarization product {stokes}")))?;
        let mut out = Visibilities {
            stokes: code,
            n_band,
            n_chan,
            time: Vec::new(),
            baseline: Vec::new(),
            source: Vec::new(),
            inttim: Vec::new(),
            uvw: Vec::new(),
            weight: Vec::new(),
            data: Vec::new(),
        };
        // UU, VV, WW, or UU---SIN and the like
        let uvw_of = |t: &Table| -> Option<[Column; 3]> {
            let find = |axis: &str| {
                t.columns.iter().find(|c| c.name.starts_with(axis) && "ED".contains(c.kind) && c.repeat >= 1)
            };
            Some([find("UU")?.clone(), find("VV")?.clone(), find("WW")?.clone()])
        };
        let with_uvw = self.uv.iter().all(|uv| uvw_of(&uv.table).is_some());
        let mut r = BufReader::with_capacity(1 << 20, r);
        for uv in &self.uv {
            let t = &uv.table;
            let (date, time, baseline) = (t.column("DATE")?, t.column("TIME")?, t.column("BASELINE")?);
            let source = t.column("SOURCE").or_else(|_| t.column("SOURCE_ID"))?;
            let (inttim, weight, flux) = (t.column("INTTIM")?, t.find("WEIGHT"), t.column("FLUX")?);
            let uvw = uvw_of(t).filter(|_| with_uvw);
            let [s_complex, s_stokes, s_chan, s_band] = uv.strides;
            let float = |row: &[u8], at: usize| f32::from_be_bytes(row[at..at + 4].try_into().unwrap());
            r.seek(SeekFrom::Start(t.data_at))?;
            let mut row = vec![0u8; t.row_len];
            for _ in 0..t.rows {
                r.read_exact(&mut row).map_err(|_| bad("the file ends inside UV_DATA"))?;
                let b = baseline.num(&row, 0) as i32;
                let (a1, a2, src) = (b / 256, b % 256, source.num(&row, 0) as i32);
                if !keep(a1, a2, src) {
                    continue;
                }
                // DATE is the Julian date of 0 h, TIME the days since
                let day = date.num(&row, 0) - 2_400_000.5;
                out.time.push(Epoch::new(day.floor() as i32, 0.0).shift((day.fract() + time.num(&row, 0)) * 86400.0));
                out.baseline.push((a1, a2));
                out.source.push(src);
                out.inttim.push(inttim.num(&row, 0) as f32);
                if let Some(columns) = &uvw {
                    out.uvw.push([0, 1, 2].map(|k| columns[k].num(&row, 0)));
                }
                for band in 0..n_band {
                    let first = s_band * band + s_stokes * stokes;
                    // weights in the matrix: those of the channels that have one, and their mean
                    let (mut sum, mut filled) = (0.0f32, 0u32);
                    for chan in 0..n_chan {
                        let at = flux.offset + 4 * (first + s_chan * chan);
                        let (re, im) = (uv.scale * float(&row, at), uv.scale * float(&row, at + 4 * s_complex));
                        let own = if uv.weight_in_flux { float(&row, at + 8 * s_complex) } else { 1.0 };
                        // blanked data must not reach a Fourier transform
                        let good = re.is_finite() && im.is_finite() && own > 0.0 && own.is_finite();
                        out.data.push(if good { [re, im] } else { [0.0, 0.0] });
                        if good {
                            (sum, filled) = (sum + own, filled + 1);
                        }
                    }
                    out.weight.push(match weight {
                        Some(weight) => float(&row, weight.offset + 4 * (band * n_stokes + stokes)),
                        None if filled > 0 => sum / filled as f32,
                        None => 0.0,
                    });
                }
            }
        }
        Ok(out)
    }
}

/// One binary table being written: `columns` are (name, TFORM), `rows` its bytes.
pub(crate) fn put_table(
    out: &mut Vec<u8>,
    name: &str,
    keys: &[(String, String)],
    columns: &[(&str, String)],
    rows: &[u8],
) {
    let row_len: usize = columns
        .iter()
        .map(|(_, form)| {
            let digits = form.chars().take_while(char::is_ascii_digit).count();
            form[..digits].parse::<usize>().unwrap_or(1) * width(form[digits..].chars().next().unwrap()).unwrap()
        })
        .sum();
    let mut cards = vec![
        ("XTENSION".to_string(), "'BINTABLE'".to_string()),
        ("BITPIX".into(), "8".into()),
        ("NAXIS".into(), "2".into()),
        ("NAXIS1".into(), row_len.to_string()),
        ("NAXIS2".into(), rows.len().checked_div(row_len).unwrap_or(0).to_string()),
        ("PCOUNT".into(), "0".into()),
        ("GCOUNT".into(), "1".into()),
        ("TFIELDS".into(), columns.len().to_string()),
        ("EXTNAME".into(), format!("'{name}'")),
    ];
    for (i, (column, form)) in columns.iter().enumerate() {
        cards.push((format!("TTYPE{}", i + 1), format!("'{column}'")));
        cards.push((format!("TFORM{}", i + 1), format!("'{form}'")));
    }
    cards.extend(keys.iter().cloned());
    put_header(out, &cards);
    out.extend(rows);
    out.resize(out.len().div_ceil(BLOCK) * BLOCK, 0);
}

pub(crate) fn put_header(out: &mut Vec<u8>, cards: &[(String, String)]) {
    for (key, value) in cards {
        if key == "HISTORY" {
            out.extend(format!("{:<80.80}", format!("HISTORY {value}")).as_bytes());
            continue;
        }
        // a string starts in column 11, a number ends in column 30
        let value = if value.starts_with('\'') { format!("{value:<20}") } else { format!("{value:>20}") };
        out.extend(format!("{:<80}", format!("{key:<8}= {value}")).as_bytes());
    }
    out.extend(format!("{:<80}", "END").as_bytes());
    let len = out.len().div_ceil(BLOCK) * BLOCK;
    out.resize(len, b' ');
}

/// A FITS-IDI file of the tables this module reads, with `vis` as its only polarization product.
/// Doubles are written with 17 significant digits, so that [`Idi::read`] gives `idi` back.
pub fn write(idi: &Idi, vis: &Visibilities) -> Vec<u8> {
    write_products(idi, std::slice::from_ref(vis))
}

/// The same with several polarization products, which have the same rows: `RR` and `LL`, in the
/// order of their codes (-1, -2, ...).
///
/// # Panics
/// Without a product, or with products whose rows differ in number.
pub fn write_products(idi: &Idi, products: &[Visibilities]) -> Vec<u8> {
    let vis = &products[0];
    assert!(products.iter().all(|p| p.rows() == vis.rows()), "polarization products with different rows");
    let n_stokes = products.len();
    let num = |x: f64| format!("{x:.16E}");
    let text = |s: &str, n: usize| format!("{s:<n$.n$}").into_bytes();
    let mut out = Vec::new();
    // the primary header of the FITS-IDI convention: random groups, none of them
    let mut primary: Vec<(String, String)> = [
        ("SIMPLE", "T"),
        ("BITPIX", "8"),
        ("NAXIS", "0"),
        ("EXTEND", "T"),
        ("GROUPS", "T"),
        ("GCOUNT", "0"),
        ("PCOUNT", "0"),
    ]
    .map(|(k, v)| (k.to_string(), v.to_string()))
    .to_vec();
    if !idi.correlator.is_empty() {
        primary.push(("CORRELAT".into(), format!("'{}'", idi.correlator)));
    }
    put_header(&mut out, &primary);
    let (y, m, d) = idi.rdate.ymd();
    let first = idi.bands.first().copied().unwrap_or(Band { freq: 0.0, ch_width: 0.0, bandwidth: 0.0, sideband: 1 });
    let n_band = idi.bands.len();
    let keys: Vec<(String, String)> = vec![
        ("OBSCODE".into(), format!("'{}'", idi.obscode)),
        ("RDATE".into(), format!("'{y:04}-{m:02}-{d:02}'")),
        ("NO_STKD".into(), n_stokes.to_string()),
        ("STK_1".into(), vis.stokes.to_string()),
        ("NO_BAND".into(), n_band.to_string()),
        ("NO_CHAN".into(), idi.n_chan.to_string()),
        ("REF_FREQ".into(), num(first.freq)),
        ("CHAN_BW".into(), num(first.ch_width)),
        ("REF_PIXL".into(), num(1.0)),
    ];

    let mut rows = Vec::new();
    for a in &idi.antennas {
        rows.extend(text(&a.name, 8));
        rows.extend(a.xyz.iter().flat_map(|x| x.to_be_bytes()));
        rows.extend(a.velocity.iter().flat_map(|x| (*x as f32).to_be_bytes()));
        rows.extend(a.no.to_be_bytes());
        rows.extend(a.mount.to_be_bytes());
        rows.extend([a.axis_offset as f32, 0.0, 0.0].iter().flat_map(|x| x.to_be_bytes()));
    }
    let columns =
        [("ANNAME", "8A"), ("STABXYZ", "3D"), ("DERXYZ", "3E"), ("NOSTA", "1J"), ("MNTSTA", "1J"), ("STAXOF", "3E")]
            .map(|(n, f)| (n, f.to_string()));
    put_table(&mut out, "ARRAY_GEOMETRY", &keys, &columns, &rows);

    if !idi.feeds.is_empty() {
        let mut rows = Vec::new();
        for (no, letters) in &idi.feeds {
            let name = idi.antennas.iter().find(|a| a.no == *no).map_or("", |a| a.name.as_str());
            rows.extend(text(name, 8));
            rows.extend(no.to_be_bytes());
            rows.extend(letters.iter().flat_map(|c| text(&c.to_string(), 1)));
        }
        let columns = [("ANNAME", "8A"), ("ANTENNA_NO", "1J"), ("POLTYA", "1A"), ("POLTYB", "1A")]
            .map(|(n, f)| (n, f.to_string()));
        put_table(&mut out, "ANTENNA", &keys, &columns, &rows);
    }

    let mut rows = Vec::new();
    for s in &idi.sources {
        rows.extend(s.id.to_be_bytes());
        rows.extend(text(&s.name, 16));
        rows.extend(s.ra.to_degrees().to_be_bytes());
        rows.extend(s.dec.to_degrees().to_be_bytes());
        rows.extend(text(&s.equinox, 8));
    }
    let columns = [("SOURCE_ID", "1J"), ("SOURCE", "16A"), ("RAEPO", "1D"), ("DECEPO", "1D"), ("EQUINOX", "8A")]
        .map(|(n, f)| (n, f.to_string()));
    put_table(&mut out, "SOURCE", &keys, &columns, &rows);

    let mut rows = 1i32.to_be_bytes().to_vec();
    rows.extend(idi.bands.iter().flat_map(|b| (b.freq - first.freq).to_be_bytes()));
    rows.extend(idi.bands.iter().flat_map(|b| (b.ch_width as f32).to_be_bytes()));
    rows.extend(idi.bands.iter().flat_map(|b| (b.bandwidth as f32).to_be_bytes()));
    rows.extend(idi.bands.iter().flat_map(|b| b.sideband.to_be_bytes()));
    let columns = [
        ("FREQID", "1J".to_string()),
        ("BANDFREQ", format!("{n_band}D")),
        ("CH_WIDTH", format!("{n_band}E")),
        ("TOTAL_BANDWIDTH", format!("{n_band}E")),
        ("SIDEBAND", format!("{n_band}J")),
    ];
    put_table(&mut out, "FREQUENCY", &keys, &columns, &rows);

    if let Some(order) = idi.model.first().map(|m| m.gdelay.len()) {
        let (mut im, mut mc) = (Vec::new(), Vec::new());
        for m in &idi.model {
            im.extend(m.time.to_be_bytes());
            im.extend((m.interval as f32).to_be_bytes());
            im.extend(m.source_id.to_be_bytes());
            im.extend(m.antenna_no.to_be_bytes());
            im.extend((0..order).flat_map(|i| m.gdelay.get(i).copied().unwrap_or(0.0).to_be_bytes()));
            if let Some(c) = m.comps {
                mc.extend(m.time.to_be_bytes());
                mc.extend(m.source_id.to_be_bytes());
                mc.extend(m.antenna_no.to_be_bytes());
                mc.extend([c.gdelay, c.atmos, c.clock, c.clock_rate].iter().flat_map(|x| x.to_be_bytes()));
            }
        }
        let columns = [
            ("TIME", "1D".to_string()),
            ("TIME_INTERVAL", "1E".into()),
            ("SOURCE_ID", "1J".into()),
            ("ANTENNA_NO", "1J".into()),
            ("GDELAY_1", format!("{order}D")),
        ];
        put_table(&mut out, "INTERFEROMETER_MODEL", &keys, &columns, &im);
        if !mc.is_empty() {
            let columns = ["TIME", "SOURCE_ID", "ANTENNA_NO", "GDELAY", "ATMOS", "CLOCK_1", "DCLOCK_1"]
                .map(|n| (n, String::from(if n.ends_with("_ID") || n.ends_with("_NO") { "1J" } else { "1D" })));
            put_table(&mut out, "MODEL_COMPS", &keys, &columns, &mc);
        }
    }

    let mut rows = Vec::new();
    let with_uvw = vis.rows() > 0 && vis.uvw.len() == vis.rows();
    for i in 0..vis.rows() {
        let t = vis.time[i];
        rows.extend((2_400_000.5 + f64::from(t.day())).to_be_bytes());
        rows.extend((t.sec() / 86400.0).to_be_bytes());
        rows.extend((vis.baseline[i].0 * 256 + vis.baseline[i].1).to_be_bytes());
        rows.extend(vis.source[i].to_be_bytes());
        rows.extend(vis.inttim[i].to_be_bytes());
        if let Some(uvw) = vis.uvw.get(i).filter(|_| with_uvw) {
            rows.extend(uvw.iter().flat_map(|x| x.to_be_bytes()));
        }
        // the first axis runs fastest: complex, product, channel, band
        for band in 0..n_band {
            rows.extend(products.iter().flat_map(|p| p.weight[i * n_band + band].to_be_bytes()));
        }
        for cell in i * n_band * vis.n_chan..(i + 1) * n_band * vis.n_chan {
            rows.extend(
                products.iter().flat_map(|p| [p.data[cell][0].to_be_bytes(), p.data[cell][1].to_be_bytes()]).flatten(),
            );
        }
    }
    let mut uv = keys.clone();
    let axes = [("COMPLEX", 2), ("STOKES", n_stokes), ("FREQ", idi.n_chan), ("BAND", n_band), ("RA", 1), ("DEC", 1)];
    uv.push(("MAXIS".into(), axes.len().to_string()));
    for (i, (name, n)) in axes.iter().enumerate() {
        uv.push((format!("MAXIS{}", i + 1), n.to_string()));
        uv.push((format!("CTYPE{}", i + 1), format!("'{name}'")));
    }
    let mut columns = vec![
        ("DATE", "1D".to_string()),
        ("TIME", "1D".into()),
        ("BASELINE", "1J".into()),
        ("SOURCE", "1J".into()),
        ("INTTIM", "1E".into()),
    ];
    if with_uvw {
        columns.extend([("UU", "1D".to_string()), ("VV", "1D".into()), ("WW", "1D".into())]);
    }
    columns.extend([
        ("WEIGHT", format!("{}E", n_stokes * n_band)),
        ("FLUX", format!("{}E", 2 * n_stokes * idi.n_chan * n_band)),
    ]);
    put_table(&mut out, "UV_DATA", &uv, &columns, &rows);
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn sample() -> (Idi, Visibilities) {
        let rdate = Epoch::from_ymd(2021, 3, 4, 0.0);
        let band = |freq: f64, sideband: i32| Band { freq, ch_width: 250e3, bandwidth: 1e6, sideband };
        let antenna = |no: i32, name: &str, x: f64| Antenna {
            no,
            name: name.into(),
            xyz: [x, 2.5e6, -3.5e6],
            velocity: [0.0, 0.25, 0.0],
            mount: no - 1,
            axis_offset: 0.5 * f64::from(no),
        };
        let source = |id: i32, name: &str| Source {
            id,
            name: name.into(),
            ra: 0.1 * f64::from(id),
            dec: -0.2,
            equinox: "J2000".into(),
        };
        let row = |time: f64, antenna_no: i32, comps: bool| ModelRow {
            time,
            interval: 0.125,
            source_id: 2,
            antenna_no,
            gdelay: vec![1e-3 * f64::from(antenna_no), 2e-7, -3e-12],
            comps: comps.then_some(ModelComps { gdelay: 1e-3, atmos: 7e-9, clock: 2e-6, clock_rate: 1e-13 }),
        };
        let idi = Idi {
            correlator: "DIFX".into(),
            obscode: "TEST".into(),
            rdate,
            stokes: vec![-2],
            n_chan: 4,
            bands: vec![band(8.4e9, 1), band(8.5e9, -1)],
            antennas: vec![antenna(1, "AA", 4e6), antenna(2, "BB", 5e6)],
            feeds: vec![(1, ['X', 'Y']), (2, ['R', 'L'])],
            sources: vec![source(1, "CAL"), source(2, "TARGET-1")],
            model: vec![row(0.5, 1, true), row(0.5, 2, true), row(0.625, 1, false)],
            uv: Vec::new(),
        };
        let rows = 5;
        let vis = Visibilities {
            stokes: -2,
            n_band: 2,
            n_chan: 4,
            time: (0..rows).map(|i| rdate.shift(43200.0 + 2.0 * f64::from(i / 2))).collect(),
            baseline: (0..rows).map(|i| if i % 2 == 0 { (1, 2) } else { (1, 1) }).collect(),
            source: (0..rows).map(|i| 1 + i / 3).collect(),
            inttim: vec![2.0; rows as usize],
            uvw: (0..rows).map(|i| [1e-3 * f64::from(i), -2e-3, 0.5e-3 * f64::from(i)]).collect(),
            weight: (0..2 * rows).map(|i| 0.5 + i as f32 / 32.0).collect(),
            data: (0..8 * rows).map(|i| [i as f32, -0.5 * i as f32]).collect(),
        };
        (idi, vis)
    }

    /// Two hands in one file come back each as it was written.
    #[test]
    fn two_products_keep_apart() {
        let (mut idi, ll) = sample();
        let rr = Visibilities {
            stokes: -1,
            weight: ll.weight.iter().map(|w| 2.0 * w).collect(),
            data: ll.data.iter().map(|v| [v[0] + 0.25, -v[1]]).collect(),
            ..ll.clone()
        };
        idi.stokes = vec![-1, -2];
        let mut file = Cursor::new(write_products(&idi, &[rr.clone(), ll.clone()]));
        let read = Idi::read(&mut file).unwrap();
        assert_eq!(read.stokes, vec![-1, -2]);
        for (k, given) in [rr, ll].iter().enumerate() {
            let back = read.visibilities(&mut file, k, |_, _, _| true).unwrap();
            assert_eq!((back.stokes, &back.weight, &back.data), (given.stokes, &given.weight, &given.data));
        }
    }

    #[test]
    fn uv_extensions_must_agree_on_polarization_and_spectral_reference() {
        let (idi, vis) = sample();
        let bytes = write(&idi, &vis);
        let uv = bytes.chunks_exact(BLOCK).rposition(|block| block.starts_with(b"XTENSION")).unwrap() * BLOCK;
        let mut both = bytes.clone();
        both.extend_from_slice(&bytes[uv..]);
        let mut file = Cursor::new(&both);
        let read = Idi::read(&mut file).unwrap();
        let all = read.visibilities(&mut file, 0, |_, _, _| true).unwrap();
        assert_eq!(all.data, [vis.data.as_slice(), vis.data.as_slice()].concat());

        for (key, value) in [("STK_1", "-1"), ("REF_FREQ", "8.5E9"), ("REF_PIXL", "2")] {
            let mut mixed = both.clone();
            let card = mixed[bytes.len()..].chunks_exact_mut(80).find(|c| c.starts_with(key.as_bytes())).unwrap();
            card[10..30].copy_from_slice(format!("{value:>20}").as_bytes());
            let error = Idi::read(&mut Cursor::new(mixed)).unwrap_err();
            assert!(error.to_string().contains(key), "{error}");
        }
    }

    #[test]
    fn reads_back_what_it_wrote() {
        let (idi, vis) = sample();
        let bytes = write(&idi, &vis);
        assert_eq!(bytes.len() % BLOCK, 0);
        let mut file = Cursor::new(bytes);
        let mut read = Idi::read(&mut file).unwrap();
        assert_eq!(read.rows(), 5);
        let all = read.visibilities(&mut file, 0, |_, _, _| true).unwrap();
        for (a, b) in all.time.iter().zip(&vis.time) {
            assert!(a.since(*b).abs() < 1e-6, "{a:?} {b:?}");
        }
        assert_eq!(Visibilities { time: vis.time.clone(), ..all }, vis);
        // the cross-correlations on the second source only
        let some = read.visibilities(&mut file, 0, |a, b, source| a != b && source == 2).unwrap();
        assert_eq!((some.rows(), some.baseline[0], some.source[0]), (1, (1, 2), 2));
        assert_eq!(some.spectrum(0, 1), &vis.data[4 * 8 + 4..5 * 8]);
        assert_eq!(some.weight, vis.weight[8..10]);
        assert!(read.visibilities(&mut file, 1, |_, _, _| true).is_err());
        assert_eq!(read.bands[1].channel(2), 8.5e9 - 500e3);
        // degrees in the file
        for (a, b) in read.sources.iter_mut().zip(&idi.sources) {
            assert!((a.ra - b.ra).abs() < 1e-15 && (a.dec - b.dec).abs() < 1e-15);
            (a.ra, a.dec) = (b.ra, b.dec);
        }
        read.uv.clear();
        assert_eq!(read, idi);
    }

    /// A file as a correlator writes it: four polarization products, a third complex component, the
    /// Stokes axis before the complex one, a scale, a reference pixel, columns nobody reads.
    #[test]
    fn reads_a_general_data_matrix() {
        let (idi, _) = sample();
        let mut out = Vec::new();
        put_header(&mut out, &[("SIMPLE".to_string(), "T".to_string()), ("NAXIS".into(), "0".into())]);
        let whole = write(&idi, &Visibilities { time: vec![], baseline: vec![], source: vec![], ..sample().1 });
        // the antenna, source and frequency tables of the sample
        let uv_at = whole.windows(18).position(|w| w == b"EXTNAME = 'UV_DATA").unwrap() / BLOCK * BLOCK;
        out.extend(&whole[BLOCK..uv_at]);
        let (n_stokes, n_band, n_chan) = (4usize, 2usize, 4usize);
        let mut row = Vec::new();
        row.extend(2_459_277.5f64.to_be_bytes());
        row.extend(0.25f64.to_be_bytes());
        row.extend((2 * 256 + 3i32).to_be_bytes());
        row.extend([0u8; 3]); // a 3A column
        row.extend(7i16.to_be_bytes());
        row.extend(1.5f32.to_be_bytes());
        row.extend((0..n_stokes * n_band).flat_map(|i| (i as f32).to_be_bytes()));
        // STOKES fastest, then COMPLEX (re, im, weight), FREQ, BAND
        for band in 0..n_band {
            for chan in 0..n_chan {
                for part in 0..3 {
                    for stokes in 0..n_stokes {
                        let v =
                            if part == 2 { f32::NAN } else { (1000 * part + 100 * stokes + 10 * band + chan) as f32 };
                        row.extend(if (band, chan, stokes) == (1, 3, 2) { f32::NAN } else { v }.to_be_bytes());
                    }
                }
            }
        }
        let mut keys: Vec<(String, String)> = [
            ("RDATE", "'2021-03-04'"),
            ("NO_STKD", "4"),
            ("STK_1", "-1"),
            ("NO_BAND", "2"),
            ("NO_CHAN", "4"),
            ("REF_FREQ", "8.4D+09"),
            ("REF_PIXL", "3.0"),
            ("VIS_SCAL", "2.0"),
            ("MAXIS", "5"),
        ]
        .map(|(k, v)| (k.to_string(), v.to_string()))
        .to_vec();
        for (i, (name, n)) in [("STOKES", 4), ("COMPLEX", 3), ("FREQ", 4), ("BAND", 2), ("RA", 1)].iter().enumerate() {
            keys.push((format!("MAXIS{}", i + 1), n.to_string()));
            keys.push((format!("CTYPE{}", i + 1), format!("'{name}'")));
        }
        let columns = [
            ("DATE", "1D"),
            ("TIME", "D"),
            ("BASELINE", "1J"),
            ("JUNK", "3A"),
            ("SOURCE", "1I"),
            ("INTTIM", "1E"),
            ("WEIGHT", "8E"),
            ("FLUX", "96E"),
        ]
        .map(|(n, f)| (n, f.to_string()));
        put_table(&mut out, "UV_DATA", &keys, &columns, &row);
        let mut file = Cursor::new(out);
        let idi = Idi::read(&mut file).unwrap();
        assert_eq!(idi.stokes, [-1, -2, -3, -4]);
        // the reference pixel is the third channel: the first is two channels below (above, lower sideband)
        assert_eq!((idi.bands[0].freq, idi.bands[1].freq), (8.4e9 - 500e3, 8.4e9 + 100e6 + 500e3));
        let v = idi.visibilities(&mut file, 2, |_, _, _| true).unwrap();
        assert_eq!((v.stokes, v.baseline[0], v.source[0], v.inttim[0]), (-3, (2, 3), 7, 1.5));
        assert!(v.time[0].since(Epoch::from_ymd(2021, 3, 4, 21600.0)).abs() < 1e-9);
        assert_eq!(v.weight, [2.0, 6.0]);
        assert_eq!(v.spectrum(0, 0)[1], [2.0 * 201.0, 2.0 * 1201.0]);
        assert_eq!(v.spectrum(0, 1)[2], [2.0 * 212.0, 2.0 * 1212.0]);
        assert_eq!(v.spectrum(0, 1)[3], [0.0, 0.0]);

        // as the JIVE correlator writes it: no WEIGHT column, the weights the third complex
        // component; no RDATE with the data (the array table has it)
        let mut jive = whole[..uv_at].to_vec();
        let mut row = Vec::new();
        row.extend(2_459_277.5f64.to_be_bytes());
        row.extend(0.25f64.to_be_bytes());
        row.extend((2 * 256 + 3i32).to_be_bytes());
        row.extend(7i32.to_be_bytes());
        row.extend(1.5f32.to_be_bytes());
        // COMPLEX (re, im, weight) fastest, then STOKES, FREQ, BAND
        for band in 0..n_band {
            for chan in 0..n_chan {
                for stokes in 0..n_stokes {
                    let weight = if (band, chan) == (1, 0) { 0.0 } else { 0.5 + chan as f32 / 10.0 };
                    for v in [(100 * stokes + 10 * band + chan) as f32, 7.0, weight] {
                        row.extend(v.to_be_bytes());
                    }
                }
            }
        }
        let mut keys: Vec<(String, String)> =
            keys.into_iter().filter(|(k, _)| k != "RDATE" && k != "VIS_SCAL").collect();
        keys.retain(|(k, _)| !k.starts_with("MAXIS") && !k.starts_with("CTYPE"));
        keys.push(("MAXIS".into(), "4".into()));
        keys.push(("DATE-OBS".into(), "'1999-01-01'".into()));
        for (i, (name, n)) in [("COMPLEX", 3), ("STOKES", 4), ("FREQ", 4), ("BAND", 2)].iter().enumerate() {
            keys.push((format!("MAXIS{}", i + 1), n.to_string()));
            keys.push((format!("CTYPE{}", i + 1), format!("'{name}'")));
        }
        let columns = [
            ("DATE", "1D"),
            ("TIME", "1D"),
            ("BASELINE", "1J"),
            ("SOURCE_ID", "1J"),
            ("INTTIM", "1E"),
            ("FLUX", "96E"),
        ]
        .map(|(n, f)| (n, f.to_string()));
        put_table(&mut jive, "UV_DATA", &keys, &columns, &row);
        let mut file = Cursor::new(jive);
        let idi = Idi::read(&mut file).unwrap();
        assert_eq!(idi.rdate, sample().0.rdate);
        let v = idi.visibilities(&mut file, 1, |_, _, _| true).unwrap();
        // the weight of a band: the mean over its channels with one; a channel without is zeros
        assert!((v.weight[0] - 0.65).abs() < 1e-6 && (v.weight[1] - 0.7).abs() < 1e-6, "{:?}", v.weight);
        assert_eq!(
            (v.spectrum(0, 0)[2], v.spectrum(0, 1)[0], v.spectrum(0, 1)[1]),
            ([102.0, 7.0], [0.0, 0.0], [111.0, 7.0])
        );
    }

    #[test]
    fn refuses_what_is_not_a_fits_idi_file() {
        let (idi, vis) = sample();
        let bytes = write(&idi, &vis);
        let read = |b: &[u8]| Idi::read(&mut Cursor::new(b.to_vec())).map(|_| ()).map_err(|e| e.to_string());
        assert!(read(&bytes).is_ok());
        assert!(read(b"").unwrap_err().contains("empty"));
        assert!(read(&[b' '; BLOCK]).unwrap_err().contains("inside a header"), "no END");
        assert!(read(&bytes[..BLOCK]).unwrap_err().contains("no UV_DATA"));
        // the last table cut short is found when its rows are wanted
        let cut = &bytes[..bytes.len() - BLOCK];
        let mut file = Cursor::new(cut.to_vec());
        let short = Idi::read(&mut file).and_then(|idi| idi.visibilities(&mut file, 0, |_, _, _| true));
        assert!(short.unwrap_err().to_string().contains("ends inside UV_DATA"));
        let mut not_fits = bytes.clone();
        not_fits[..6].copy_from_slice(b"SIMPEL");
        assert!(read(&not_fits).unwrap_err().contains("not a FITS file"));
        // a row size the columns do not add up to
        let at = bytes.windows(6).position(|w| w == b"NAXIS1").unwrap();
        let mut wrong = bytes.clone();
        wrong[at + 29] = b'9';
        assert!(read(&wrong).unwrap_err().contains("bytes of a"));
    }
}
