//! Resolve a VEX channel to recorded bits. Follow station-specific links before
//! interpreting a layout. A frequency label alone has no implied disk order.
use crate::{
    Experiment, Vex,
    baseband::{Channel, Format},
    experiment::Sideband,
    vex::{Def, Statement},
};
use doppio_core::{Error, Result};

#[derive(Debug, Clone)]
pub struct Recording {
    pub rate: u32,
    pub edge: f64,
    pub bandwidth: f64,
    pub sideband: Sideband,
    pub polarization: Option<String>,
    pub channel: Channel,
    pub format: Format,
    pub channels: u16,
}
fn bad(msg: impl Into<String>) -> Error {
    Error::parse("VEX recording setup", msg)
}
fn one<'a>(mut it: impl Iterator<Item = &'a Statement>, what: &str) -> Result<&'a Statement> {
    let a = it.next().ok_or_else(|| bad(format!("missing {what}")))?;
    if it.next().is_some() {
        return Err(bad(format!("ambiguous {what}")));
    }
    Ok(a)
}
fn field(s: &Statement, n: usize) -> Result<&str> {
    s.fields
        .get(n)
        .map(|f| f.trim_start_matches('&'))
        .filter(|x| !x.is_empty())
        .ok_or_else(|| bad(format!("{} at line {}, expected field {}", s.key, s.line, n + 1)))
}
fn number(s: &Statement, n: usize) -> Result<u16> {
    field(s, n)?.parse().map_err(|_| bad(format!("invalid number at line {}", s.line)))
}
fn eq(s: &Statement, n: usize, name: &str) -> bool {
    field(s, n).is_ok_and(|v| v == name)
}

struct Links<'a> {
    tree: &'a Vex,
    mode: &'a Def,
    station: &'a str,
}
impl<'a> Links<'a> {
    fn get(&self, block: &str) -> Result<Option<&'a Def>> {
        let key = format!("ref ${block}");
        let mut refs =
            self.mode.statements.iter().filter(|s| {
                s.key == key && (s.fields.len() == 1 || s.fields.iter().skip(1).any(|v| v == self.station))
            });
        let Some(s) = refs.next() else { return Ok(None) };
        if refs.next().is_some() {
            return Err(bad(format!("multiple {key} for {}", self.station)));
        }
        let name = field(s, 0)?;
        self.tree.block(block).and_then(|x| x.def(name)).ok_or_else(|| bad(format!("missing {key} = {name}"))).map(Some)
    }
    fn pol(&self, bbc: &str) -> Result<Option<String>> {
        let (Some(bb), Some(if_block)) = (self.get("BBC")?, self.get("IF")?) else { return Ok(None) };
        let b = one(bb.all("BBC_assign").filter(|s| eq(s, 0, bbc)), "BBC_assign")?;
        let link = field(b, 2)?;
        let i = one(if_block.all("if_def").filter(|s| eq(s, 0, link)), "if_def")?;
        Ok(Some(field(i, 2)?.to_uppercase()))
    }
    fn disk(&self, id: &str, day: i32) -> Result<(Format, Channel, u16)> {
        // JIVE's VEX 1.x extension, or the numbered threads of VEX 2.
        for (key, v2) in [("DATASTREAMS", true), ("THREADS", false)] {
            let Some(d) = self.get(key)? else { continue };
            let c = one(d.all("channel").filter(|s| eq(s, if v2 { 2 } else { 0 }, id)), "channel assignment")?;
            let same_slot = |a: &Statement| {
                let slots: &[usize] = if v2 { &[0, 1, 3] } else { &[1, 2] };
                slots.iter().all(|&i| field(c, i).is_ok_and(|value| eq(a, i, value)))
            };
            one(d.all("channel").filter(|a| same_slot(a)), "channel in recording slot")?;
            let (thread, index, width, bits) = if v2 {
                let (stream, th) = (field(c, 0)?, field(c, 1)?);
                let ds = one(d.all("datastream").filter(|s| eq(s, 0, stream)), "datastream")?;
                if !matches!(field(ds, 1)?.to_ascii_uppercase().as_str(), "VDIF" | "VDIF_LEGACY") {
                    return Err(bad("expected VDIF datastream"));
                }
                let t = one(d.all("thread").filter(|s| eq(s, 0, stream) && eq(s, 1, th)), "thread")?;
                if !field(t, 6)?.eq_ignore_ascii_case("real") {
                    return Err(bad("only real VDIF supported"));
                }
                (number(t, 2)?, number(c, 3)?, number(t, 3)?, number(t, 5)?)
            } else {
                let th = field(c, 1)?;
                let t = one(d.all("thread").filter(|s| eq(s, 0, th)), "thread")?;
                (number(t, 0)?, number(c, 2)?, number(t, 4)?, number(t, 5)?)
            };
            if bits != 2 || index >= width || !width.is_power_of_two() || width > 32768 || thread > 1023 {
                return Err(bad("invalid real two-bit VDIF thread layout"));
            }
            return Ok((Format::Vdif, Channel::new(thread, index), width));
        }
        if let Some(b) = self.get("BITSTREAMS")? {
            let mut used = 0u32;
            for s in b.all("stream_def") {
                let bit = number(s, 3)?;
                if bit >= 32 || used & (1 << bit) != 0 {
                    return Err(bad("invalid or duplicate on-disk stream"));
                }
                used |= 1 << bit;
            }
            let n = used.count_ones();
            if n < 2 || !n.is_power_of_two() || used.trailing_ones() != n {
                return Err(bad("expected contiguous Mark 5B bit streams"));
            }
            let find = |what| number(one(b.all("stream_def").filter(|s| eq(s, 0, id) && eq(s, 1, what)), what)?, 3);
            let channels = (n / 2) as u16;
            return Ok((
                Format::Mark5b { channels, reference_mjd: day },
                Channel { thread: 0, sign: find("sign")?, magnitude: find("mag")? },
                channels,
            ));
        }
        if let Some(t) = self.get("TRACKS")? {
            let f = field(one(t.all("track_frame_format"), "track_frame_format")?, 0)?.to_uppercase();
            if f.starts_with("VDIF") {
                let index = |what| {
                    let s = one(t.all("fanout_def").filter(|s| eq(s, 1, id) && eq(s, 2, what)), what)?;
                    if s.fields.len() != 5 {
                        return Err(bad("unsupported fanout"));
                    }
                    number(s, 4)
                };
                let i = index("sign")?;
                let width = u16::try_from(t.all("fanout_def").filter(|s| eq(s, 2, "sign")).count())
                    .map_err(|_| bad("too many tracks"))?;
                if !width.is_power_of_two() || i == 0 || i > width || i != index("mag")? {
                    return Err(bad("ambiguous VDIF fanout"));
                }
                for other in t.all("fanout_def").filter(|s| !eq(s, 1, id)) {
                    if other.fields.len() != 5 || number(other, 4)? == i {
                        return Err(bad("ambiguous VDIF fanout"));
                    }
                }
                return Ok((Format::Vdif, Channel::new(0, i - 1), width));
            }
        }
        Err(bad(format!("no supported recording layout for {} channel {id}", self.station)))
    }
}

/// Extract the selected channel of one station in a mode. Supply a nearby MJD for Mark 5B.
pub fn resolve(tree: &Vex, exp: &Experiment, mode: &str, station: &str, id: &str, day: i32) -> Result<Recording> {
    let setup = exp.setup(mode, station)?;
    let mut freqs = setup.channels.iter().filter(|c| c.id == id);
    let freq = freqs.next().ok_or_else(|| bad(format!("{station}: no {id} in {}", setup.name)))?;
    if freqs.next().is_some() {
        return Err(bad(format!("{station}: ambiguous channel {id}")));
    }
    let m = tree.block("MODE").and_then(|x| x.def(mode)).ok_or_else(|| bad(format!("missing mode {mode}")))?;
    let links = Links { tree, mode: m, station };
    let (format, channel, channels) = links.disk(id, day)?;
    let rate = setup.sample_rate as u32;
    if rate == 0
        || (setup.sample_rate - rate as f64).abs() > 1e-6
        || !setup.sample_rate.is_finite()
        || !(freq.bandwidth > 0.
            && freq.bandwidth <= 0.5 * setup.sample_rate + 1e-6
            && freq.sky_freq.is_finite()
            && freq.sky_freq > 0.)
    {
        return Err(bad("invalid frequency or sampling rate"));
    }
    Ok(Recording {
        rate,
        edge: freq.sky_freq,
        bandwidth: freq.bandwidth,
        sideband: freq.sideband,
        polarization: links.pol(&freq.bbc)?,
        channel,
        format,
        channels,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    fn disk(text: &str) -> Result<(Format, Channel, u16)> {
        let v = Vex::parse(&format!("VEX_rev = 1.5; $MODE; def M; {text}"))?;
        Links { tree: &v, mode: v.block("MODE").unwrap().def("M").unwrap(), station: "Cm" }.disk("C", 60453)
    }
    #[test]
    fn vdif_tracks_require_a_unique_channel_per_slot() {
        let valid = "ref $TRACKS=T:Cm;enddef;$TRACKS;def T;track_frame_format=VDIF2032;
            fanout_def=:&C:sign:1:2;fanout_def=:&C:mag:1:2;
            fanout_def=:&D:sign:1:1;fanout_def=:&D:mag:1:1;enddef;";
        let (_, channel, width) = disk(valid).unwrap();
        assert_eq!((channel, width), (Channel::new(0, 1), 2));
        assert!(disk(&valid.replace(":1:1;", ":1:2;")).is_err());
    }
    #[test]
    fn links() {
        let x =
            disk("ref $THREADS = T:Cm; enddef; $THREADS; def T; channel=&C:1:0; thread=1:1:1:256:1:2:::8000;enddef;")
                .unwrap();
        assert_eq!((x.1.thread, x.1.sign, x.2), (1, 1, 1));
        assert!(
            disk(
                "ref $THREADS=T:Cm;enddef;$THREADS;def T;thread=1:1:1:256:1:2:::8000;
            channel=&C:1:0;channel=&D:1:0;enddef;"
            )
            .is_err()
        );
        let x=disk("ref $DATASTREAMS = D; enddef; $DATASTREAMS; def D;datastream=&S:VDIF;thread=&S:&T:5:2:32 Ms/sec:2:real:8000;channel=&S:&T:&C:1;enddef;").unwrap();
        assert_eq!((x.1.thread, x.1.sign, x.2), (5, 3, 2));
        let x =
            disk("ref $BITSTREAMS = B;enddef;$BITSTREAMS;def B;stream_def=&C:sign:3:0;stream_def=&C:mag:2:1;enddef;")
                .unwrap();
        assert_eq!((x.1.sign, x.1.magnitude, x.2), (0, 1, 1));
        let x=disk("ref $TRACKS = T;enddef;$TRACKS;def T;track_frame_format=VDIF8032;fanout_def=:&C:sign:1:1;fanout_def=:&C:mag:1:1;enddef;").unwrap();
        assert_eq!(x.1.thread, 0);
    }
}
