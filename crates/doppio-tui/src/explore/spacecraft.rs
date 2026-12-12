//! The Spacecraft tab: the library as a list, the card of the selected spacecraft (drawing, what the library knows,
//! the numbers at the clock time) and four views of where it is: the solar system from above (any scale from a
//! low orbit to the Voyagers, about the Sun, the Earth, the spacecraft or the body it orbits), the sky around it,
//! the sky of the selected station, and the uv coverage of the listed stations.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use doppio::library::{self, Band, Spacecraft};
use ratatui::buffer::Buffer;
use ratatui::layout::Rect;
use ratatui::style::{Modifier, Style};
use ratatui::text::{Line, Span};
use ratatui::widgets::{Paragraph, Widget, Wrap};

use super::{
    COARSE, CraftTrack, Explore, LastSeen, MAX_UV, Origin, Row, STATION_STEP, Track, art, clock_time, columns, dome,
    dome_compass, dome_xy, kv, list_panel, prose, solar_half, solar_step, status_mark,
};
use crate::app::App;
use crate::draw::{Braille, Frame2, Marks, bayer, fit, panel, put, stars};
use crate::math::{AU, C, MAS, V3, add, hhmm, norm, sample, sample_angle, sample3, sub, unit, utc_string};
use crate::real::OBLIQUITY;
use crate::screens::orrery::body_color;
use crate::theme;

pub fn view(app: &App, e: &Explore, buf: &mut Buffer, area: Rect) {
    let v = e.view();
    let (list, main, side) = columns(app, area, if v == 0 { 0 } else { 44 });
    let listed = e.listed_craft();
    let curated = e.library.iter().filter(|sc| sc.curated).count();
    let mut rows: Vec<Row> = listed
        .iter()
        .map(|&i| {
            let sc = &e.library[i];
            let agency = sc.agency.split('/').next().unwrap_or_default().to_string();
            Row { index: i, mark: status_mark(sc.status), text: sc.name.clone(), right: agency, rule: None }
        })
        .collect();
    if let Some(k) = listed.iter().position(|&i| !e.library[i].curated) {
        rows[k].rule = Some("JPL Horizons index");
    }
    let rest = e.library.len() - curated;
    let what = format!("spacecraft · {curated} curated{}", if rest > 0 { format!(" + {rest}") } else { String::new() });
    list_panel(buf, list, e, &what, e.library.len(), &rows, e.craft);
    let Some(sc) = e.library.get(e.craft) else { return };
    if side.width > 0 {
        card(e, sc, buf, side);
    }
    match v {
        0 => card(e, sc, buf, main),
        1 => solar(app, e, sc, buf, main),
        2 => sky(e, sc, buf, main),
        3 => station_sky(e, sc, buf, main),
        _ => uv(e, sc, buf, main),
    }
}

/// The track and the spacecraft in it, or the lines that say why there is none.
fn positions<'a>(e: &'a Explore, sc: &Spacecraft) -> Result<(&'a Track, &'a CraftTrack), Vec<Line<'static>>> {
    let warn = |s: &str| Line::styled(s.to_string(), theme::fg(theme::HOT));
    let hint = |s: &str| Line::styled(s.to_string(), theme::fg(theme::CREMA));
    if let Some((error, what)) = &e.problem {
        return Err(vec![warn("no positions"), Line::raw(error.clone()), hint(what)]);
    }
    let Some(track) = e.track(true) else {
        let doing = if e.status.is_empty() { "computing positions" } else { &e.status };
        return Err(vec![Line::styled(format!("{doing} …"), theme::muted())]);
    };
    track.craft.as_ref().map(|c| (track, c)).map_err(|(why, what)| {
        let mut lines =
            vec![warn(&format!("no orbit of {} for this day", sc.name)), Line::raw(why.clone()), hint(what)];
        // where it was last known to be: a mission that is not active is never continued from there
        if let Some(last) = &track.last {
            let never = if sc.status == library::Status::Active {
                ""
            } else {
                ": the mission is not active, so it is not extrapolated"
            };
            let text = format!(
                "last known position: {} from the Sun; {}{never}",
                distance(norm(last.helio)),
                apart(e.clock, last.unix, &last.source)
            );
            lines.push(Line::styled(text, theme::fg(theme::CARAMEL)));
        }
        lines
    })
}

/// How far the clock is from the real state of unix time `state`, and when and whence that is: `the clock is
/// 3.2 d past its last real state (2026-11-20 00:00 UTC, horizons:-28)`.
fn apart(clock: f64, state: f64, source: &str) -> String {
    let dt = (clock - state).abs();
    let span = match dt {
        dt if dt < 172_800.0 => format!("{:.1} h", dt / 3600.0),
        dt if dt < 2.0 * 365.25 * 86_400.0 => format!("{:.1} d", dt / 86_400.0),
        dt => format!("{:.1} yr", dt / (365.25 * 86_400.0)),
    };
    let side = if clock >= state { "past its last" } else { "before its first" };
    format!("the clock is {span} {side} real state ({} UTC, {source})", &utc_string(state)[..16])
}

/// What an orbit that is a two-body continuation says about itself, wherever its numbers are shown.
fn extrapolated(e: &Explore, c: &CraftTrack) -> Option<String> {
    let (unix, source) = c.extrapolated.as_ref()?;
    Some(format!("EXTRAPOLATED · {} · two-body about {}", apart(e.clock, *unix, source), the(c.about)))
}

/// The lines of the card under `loaded` for an extrapolated orbit.
fn beyond(e: &Explore, c: &CraftTrack, width: u16) -> Vec<Line<'static>> {
    let Some(what) = extrapolated(e, c) else { return vec![] };
    let loud = Style::new().fg(theme::BG).bg(theme::HOT).add_modifier(Modifier::BOLD);
    let mut lines = prose(&what, width, loud);
    let rest = "No manoeuvre, fly-by or perturbation since then: a guess at where it is, not an ephemeris. Every \
                number below stands on it.";
    lines.extend(prose(rest, width, theme::fg(theme::HOT)));
    lines
}

/// The lines of the card on how fresh the orbit is: the upstream revision it is from and when it was fetched, when
/// upstream was last asked (and that it has a newer one), how far the last refresh that fetched it again moved
/// the spacecraft, and what failed.
fn fresh(c: &CraftTrack, width: u16) -> Vec<Line<'static>> {
    let Some(f) = &c.fresh else { return vec![] };
    let when = |unix: u64| utc_string(unix as f64)[..16].to_string();
    let revision = if f.revision.is_empty() { "not known" } else { &f.revision };
    let fetched = if f.fetched_unix > 0 { format!(" · fetched {}", when(f.fetched_unix)) } else { String::new() };
    // (kernels are versioned by name: only a table says whether it reached into predicted time)
    let kind = match (f.fetched_unix, f.predicted) {
        (0, _) => "",
        (_, true) => " · holds predictions",
        (_, false) => " · fitted to tracking data: it stays",
    };
    let mut lines = kv("revision", &format!("{revision}{fetched}{kind}"), width);
    let newer = f.predicted && !f.upstream.is_empty() && f.upstream != f.revision;
    let asked = match (f.checked_unix, newer) {
        (0, _) => "never (r asks upstream)".to_string(),
        (t, true) => format!("{} UTC · upstream has {}: r fetches it", when(t), f.upstream),
        (t, false) => format!("{} UTC", when(t)),
    };
    lines.extend(kv("checked", &asked, width));
    if let Some(m) = &f.moved {
        let was = if m.was.is_empty() { String::new() } else { format!(" (it was of {})", m.was) };
        let text = format!(
            "fetched again {}{was}: that moved it {:.3} km, {:.4}″ from the geocentre, at {} UTC",
            when(m.fetched_unix),
            m.km,
            m.arcsec,
            when(m.at_unix)
        );
        lines.extend(prose(&text, width, theme::fg(theme::GOOD)));
    }
    if let Some(why) = &f.error {
        lines.extend(prose(&format!("not refreshed, the orbit above is in use: {why}"), width, theme::fg(theme::HOT)));
    }
    lines
}

/// A message in the middle of an empty view.
pub(super) fn message(buf: &mut Buffer, inner: Rect, lines: Vec<Line<'static>>) {
    let width = inner.width.saturating_sub(4).min(76);
    let rect = Rect { x: inner.x + 2, y: inner.y + inner.height / 3, width, height: inner.height - inner.height / 3 };
    Paragraph::new(lines).wrap(Wrap { trim: true }).render(rect, buf);
}

/// A distance [m] in the unit that suits it.
fn distance(m: f64) -> String {
    if m >= 0.01 * AU { format!("{:.5} au", m / AU) } else { format!("{:.0} km", m / 1e3) }
}

/// `12h 34m 56.7s` and `-02° 34′ 56″`.
fn hms(ra: f64) -> String {
    let s = ra.rem_euclid(TAU) / TAU * 86_400.0;
    format!("{:02}h {:02}m {:04.1}s", (s / 3600.0) as u32, (s / 60.0) as u32 % 60, s % 60.0)
}
fn dms(dec: f64) -> String {
    let s = dec.abs().to_degrees() * 3600.0;
    let sign = if dec < 0.0 { '-' } else { '+' };
    format!("{sign}{:02}° {:02}′ {:02.0}″", (s / 3600.0) as u32, (s / 60.0) as u32 % 60, (s % 60.0).floor())
}

/// The card: the drawing, what the library knows (a value it does not know is absent), and the numbers now.
fn card(e: &Explore, sc: &Spacecraft, buf: &mut Buffer, area: Rect) {
    let inner = panel(buf, area, format!(" {} ", fit(&sc.name, area.width.saturating_sub(6) as usize)));
    let class = art::class(sc);
    let w = inner.width;
    let mut lines = vec![];
    if sc.curated {
        let state = ["active", "ended", "no contact", "unknown"][sc.status as usize];
        lines.extend(prose("schematic, not to scale", w, theme::muted()));
        lines.extend(kv("agency", &sc.agency, w));
        lines.extend(kv("launch", &sc.launch, w));
        lines.extend(kv("status", &format!("{state} · {}", sc.location), w));
    } else {
        let what = format!("generic drawing ({}) · not in the curated table", class.unwrap_or("probe"));
        lines.extend(prose(&what, w, theme::muted()));
    }
    let known = |s: &str| if s.is_empty() { String::new() } else { format!(" · {s}") };
    lines.extend(kv("NAIF id", &format!("{}{}{}", sc.naif_id, known(&sc.designation), known(&sc.aliases)), w));
    if let Some(kg) = sc.mass_kg {
        lines.extend(kv("mass", &format!("{kg:.0} kg ({})", sc.mass_kind.as_deref().unwrap_or("kind not stated")), w));
    }
    if !sc.bus_m.is_empty() {
        let sides: Vec<String> = sc.bus_m.iter().map(|m| format!("{m}")).collect();
        lines.extend(kv("bus", &format!("{} m", sides.join(" × ")), w));
    }
    if let Some(d) = sc.hga_m {
        lines.extend(kv("antenna", &format!("{d} m high-gain dish"), w));
    }
    if !sc.bands.is_empty() {
        let carrier = |b: &String| match sc.downlink(b) {
            Some(f) => format!("{b} {:.3} MHz", f / 1e6),
            None => b.clone(),
        };
        lines.extend(kv("downlink", &sc.bands.iter().map(carrier).collect::<Vec<_>>().join(" · "), w));
    }
    if !sc.turnaround.is_empty() {
        // key: uplink band then downlink band; value: [downlink, uplink]
        let ratio = |(k, r): (&String, &[u32; 2])| {
            let (up, down) = k.split_at(k.len() / 2);
            format!("{}↑{}↓ {}/{}", up.to_uppercase(), down.to_uppercase(), r[0], r[1])
        };
        lines.extend(kv("turn-around", &sc.turnaround.iter().map(ratio).collect::<Vec<_>>().join(" · "), w));
    }
    lines.extend(kv("ephemeris", &sc.ephemeris.join(", "), w));

    // rows of the entry and the numbers: the drawing is as large as leaves them on the card, the notes may go
    let text;
    match positions(e, sc) {
        Ok((t, c)) => {
            let reach = t.t0 + c.ra_c.len().saturating_sub(1) as f64 * COARSE;
            let span = format!("{} · {} → {}", c.source, &utc_string(t.t0)[..16], &utc_string(reach)[5..16]);
            lines.extend(kv("loaded", &span, w));
            lines.extend(beyond(e, c, w));
            lines.extend(fresh(c, w));
            if let Some((first, last)) = &c.coverage {
                lines.extend(kv("Horizons", &format!("has {first} → {last}"), w));
            }
            lines.push(Line::raw(""));
            lines.extend(prose(&format!("from the geocentre at {} UTC", utc_string(e.clock)), w, theme::muted()));
            match t.live(e.clock) {
                Some(l) => {
                    let time = match l.light_time {
                        lt if lt < 100.0 => format!("{lt:.3} s"),
                        lt if lt < 7200.0 => format!("{lt:.1} s = {:.2} min", lt / 60.0),
                        lt => format!("{lt:.0} s = {:.2} h", lt / 3600.0),
                    };
                    let (f, band) = e.downlink();
                    let shift = match f * l.doppler {
                        hz if hz.abs() >= 1e4 => format!("{:+.3} kHz", hz / 1e3),
                        hz => format!("{hz:+.1} Hz"),
                    };
                    let rate = match l.sky_rate.to_degrees() * 3600.0 * 60.0 {
                        r if r < 3600.0 => format!("{r:.2}″/min"),
                        r => format!("{:.2}°/h", r / 60.0),
                    };
                    lines.extend(kv("range", &distance(l.range), w));
                    lines.extend(kv("light time", &time, w));
                    lines.extend(kv("range rate", &format!("{:+.3} km/s", l.range_rate / 1e3), w));
                    lines.extend(kv("Doppler", &format!("{shift} at {band}"), w));
                    lines.extend(kv("Sun angle", &format!("{:.1}° Sun–Earth–probe", l.sun_angle.to_degrees()), w));
                    lines.extend(kv("sky rate", &rate, w));
                    lines.extend(kv("RA / Dec", &format!("{}  {}", hms(l.ra), dms(l.dec)), w));
                }
                None => lines.extend(prose("the ephemeris has no state at this time", w, theme::muted())),
            }
            text = lines.len();
            t.notes.iter().for_each(|n| lines.extend(prose(n, w, theme::fg(theme::CARAMEL))));
        }
        Err(why) => {
            lines.push(Line::raw(""));
            why.iter().for_each(|l| lines.extend(prose(&l.to_string(), w, l.style)));
            text = lines.len();
        }
    }
    let top = art::draw(buf, inner, sc, text as u16);
    if let Some(radio) = &sc.radio {
        lines.push(Line::raw(""));
        lines.extend(prose(radio, w, theme::muted()));
    }
    e.notes.iter().for_each(|n| lines.extend(prose(n, w, theme::fg(theme::BORDER))));
    let rect = Rect { y: inner.y + top, height: inner.height.saturating_sub(top), ..inner };
    Paragraph::new(lines).render(rect, buf);
}

/// A round scale bar of at most `room` world units, bottom left: its length in dots goes with `fr`.
fn scale_bar(buf: &mut Buffer, inner: Rect, fr: &Frame2, room: f64, unit: (f64, &str)) {
    let steps = [5.0, 2.0, 1.0].map(|m| m * 10_f64.powf((room / unit.0).log10().floor()) * unit.0);
    let bar = steps.into_iter().find(|b| *b <= room).unwrap_or(steps[2]);
    let cells = ((bar * fr.scale / 2.0).round() as usize).clamp(2, inner.width.saturating_sub(4) as usize);
    put(buf, inner, 0, i32::from(inner.height) - 1, &format!(" ├{}┤ ", "─".repeat(cells - 2)), theme::fg(theme::CREMA));
    let label = format!("{} {} ", bar / unit.0, unit.1);
    put(buf, inner, cells as i32 + 2, i32::from(inner.height) - 1, &label, theme::muted());
}

/// Mean radii of the bodies of the solar-system view [m], for discs to scale where the view is close enough
/// (IAU WGCCRE 2015; the Sun: the IAU 2015 nominal radius).
const RADII: [(&str, f64); 10] = [
    ("Sun", 6.957e8),
    ("Mercury", 2.4394e6),
    ("Venus", 6.0518e6),
    ("Earth", 6.371e6),
    ("Moon", 1.7374e6),
    ("Mars", 3.3895e6),
    ("Jupiter", 6.9911e7),
    ("Saturn", 5.8232e7),
    ("Uranus", 2.5362e7),
    ("Neptune", 2.4622e7),
];

/// `v` to three digits, without zeros that say nothing.
fn digits(v: f64) -> String {
    let order = v.abs().max(1e-300).log10().floor() as i32;
    let whole = 10_f64.powi((order - 2).max(0));
    let text =
        format!("{:.*}", (2 - order).clamp(0, 6) as usize, if order > 2 { (v / whole).round() * whole } else { v });
    if text.contains('.') { text.trim_end_matches('0').trim_end_matches('.').to_string() } else { text }
}

/// A body in a sentence: `the Sun`, `the Moon`, `the Earth`, `Mars`.
fn the(body: &str) -> String {
    if matches!(body, "Sun" | "Moon" | "Earth") { format!("the {body}") } else { body.to_string() }
}

/// A length [m] in a caption: au, or kilometres close to a body.
fn reach(m: f64) -> String {
    if m >= 0.02 * AU { format!("{} au", digits(m / AU)) } else { format!("{} km", digits(m / 1e3)) }
}

/// What light needs for a distance, given as light time [s].
fn light(seconds: f64) -> String {
    match seconds {
        s if s < 1.0 => format!("{:.0} ms", s * 1e3),
        s if s < 100.0 => format!("{s:.1} s"),
        s if s < 6000.0 => format!("{:.1} min", s / 60.0),
        s => format!("{:.1} h", s / 3600.0),
    }
}

/// Something written on the solar-system view: (rank, cell, glyph, text, style); the lowest rank is placed first.
type Tag = (u8, (i32, i32), &'static str, String, Style);

/// The part of the segment `a`-`b` inside a `w` by `h` rectangle at the origin (Liang-Barsky).
fn clip(a: (f64, f64), b: (f64, f64), w: f64, h: f64) -> Option<((f64, f64), (f64, f64))> {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let (mut t0, mut t1) = (0.0_f64, 1.0_f64);
    for (p, q) in [(-dx, a.0), (dx, w - a.0), (-dy, a.1), (dy, h - a.1)] {
        if p == 0.0 {
            if q < 0.0 {
                return None;
            }
        } else if p < 0.0 {
            t0 = t0.max(q / p);
        } else {
            t1 = t1.min(q / p);
        }
    }
    (t0 <= t1).then_some(((a.0 + t0 * dx, a.1 + t0 * dy), (a.0 + t1 * dx, a.1 + t1 * dy)))
}

/// The solar-system view at the clock: where things are from the Sun (ecliptic axes [m]), what the view is
/// centred on and which step of its zoom it is at.
struct Solar<'a> {
    track: &'a Track,
    craft: Option<&'a CraftTrack>,
    /// Without an orbit: where the spacecraft was last known to be.
    last: Option<&'a LastSeen>,
    /// Fractional sample of the clock on the coarse grid.
    x: f64,
    earth: V3,
    /// The spacecraft now, and the body it is bound to with where that is.
    here: Option<V3>,
    about: &'static str,
    body: V3,
    origin: V3,
    zoom: usize,
}

impl Solar<'_> {
    /// Where the spacecraft is, or was last.
    fn seen(&self) -> Option<V3> {
        self.here.or(self.last.map(|l| l.helio))
    }
}

fn solar_frame(e: &Explore) -> Option<Solar<'_>> {
    let track = e.track(false)?;
    let mine = e.track(true);
    let (craft, last) = (mine.and_then(|t| t.craft.as_ref().ok()), mine.and_then(|t| t.last.as_ref()));
    let x = (e.clock - track.t0) / COARSE;
    let finite = |p: &V3| p.iter().all(|c| c.is_finite());
    let at = |name: &str| track.bodies.iter().find(|b| b.name == name).map(|b| sample3(&b.helio, x)).filter(finite);
    let earth = at("Earth")?;
    let here = craft.map(|c| sample3(&c.helio, x)).filter(finite);
    let about = craft.map(|c| c.about).or(last.map(|l| l.about)).unwrap_or("Sun");
    let body = at(about).unwrap_or([0.0; 3]);
    let seen = here.or(last.map(|l| l.helio));
    let origin = match e.origin {
        Origin::Sun => [0.0; 3],
        Origin::Earth => earth,
        Origin::Craft => seen.unwrap_or([0.0; 3]),
        Origin::Body => body,
    };
    // the fit holds the spacecraft, and with it the Earth (about the Sun) or what it orbits (about itself)
    let also = match e.origin {
        Origin::Sun => Some(earth),
        Origin::Craft => Some(if about == "Sun" { earth } else { body }),
        _ => None,
    };
    let far = seen.iter().chain(&also).map(|p| norm(sub(*p, origin))).fold(0.0, f64::max);
    let zoom = match e.fit {
        true if far > 0.0 => solar_step(1.25 * far),
        _ => e.zoom[0][1],
    };
    Some(Solar { track, craft, last, x, earth, here, about, body, origin, zoom })
}

/// The step of the zoom the solar-system view is at: the fit, or the one chosen with `z`.
pub(super) fn solar_zoom(e: &Explore) -> usize {
    solar_frame(e).map_or(e.zoom[0][1], |s| s.zoom)
}

/// What `c` centres the solar-system view on next: the Sun, the Earth, the spacecraft, the body it orbits.
pub(super) fn next_origin(e: &Explore) -> Origin {
    let s = solar_frame(e);
    let seen = s.as_ref().is_some_and(|s| s.seen().is_some());
    let orbits = s.as_ref().is_some_and(|s| s.about != "Sun" && s.about != "Earth");
    match e.origin {
        Origin::Sun => Origin::Earth,
        Origin::Earth if seen => Origin::Craft,
        Origin::Craft if orbits => Origin::Body,
        _ => Origin::Sun,
    }
}

/// The solar system from the ecliptic north at any scale: the planets and their orbits as they come into view,
/// distance rings about the centre with what light needs to cross them, the other spacecraft of the library, and
/// the selected one with the path it flies in the days loaded, the two-body orbit through its state, and the line
/// of sight from the Earth with its length and light time.
fn solar(app: &App, e: &Explore, sc: &Spacecraft, buf: &mut Buffer, area: Rect) {
    let Some(s) = solar_frame(e) else {
        let inner = panel(buf, area, " solar system from the ecliptic north ");
        stars(buf, inner, app.anim);
        return message(buf, inner, positions(e, sc).err().unwrap_or_default());
    };
    let (t, x, half) = (s.track, s.x, solar_half(s.zoom));
    let centre = match e.origin {
        Origin::Sun => the("Sun"),
        Origin::Earth => the("Earth"),
        Origin::Craft => sc.slug.to_uppercase(),
        Origin::Body => the(s.about),
    };
    let fitted = if e.fit { " · fit" } else { "" };
    // (a narrow panel does without the point of view)
    let room = usize::from(area.width.saturating_sub(4));
    let scale = format!("±{} about {centre}{fitted} ", reach(half));
    let title =
        [" solar system from the ecliptic north · ", " solar system · ", " "].map(|head| format!("{head}{scale}"));
    let title = title.iter().find(|t| t.chars().count() <= room).unwrap_or(&title[2]);
    let inner = panel(buf, area, fit(title, room));
    stars(buf, inner, app.anim);
    let mut c = Braille::new(inner);
    let fr = Frame2::fit(&c, 0.0, 0.0, half);
    let (w, h) = c.size();
    let (cols, rows) = (i32::from(inner.width), i32::from(inner.height));
    let dots = |p: V3| fr.to(p[0] - s.origin[0], p[1] - s.origin[1]);
    let cell = |p: (f64, f64)| ((p.0 / 2.0).floor() as i32, (p.1 / 4.0).floor() as i32);
    let on = |p: (f64, f64)| p.0 >= 0.0 && p.1 >= 0.0 && p.0 < w && p.1 < h;
    // what is written on the picture: (rank, cell, glyph, text, style), placed in order of rank
    let mut tags: Vec<Tag> = vec![];

    // distance rings about the centre
    let (ox, oy) = fr.to(0.0, 0.0);
    let (per, name) = if half < 0.02 * AU { (1e3, "km") } else { (AU, "au") };
    let round = 10_f64.powf((half / 2.2 / per).log10().floor());
    let step = [5.0, 2.0, 1.0].iter().map(|m| m * round).find(|v| *v <= half / 2.2 / per).unwrap_or(round) * per;
    let ring = theme::lerp(theme::PANEL, theme::BORDER, 0.8);
    for j in 1..=8 {
        let r = f64::from(j) * step;
        if r * fr.scale > w.hypot(h) / 2.0 {
            break;
        }
        c.circle(ox, oy, r * fr.scale, ring, 0, 3);
        let top = (ox, oy - r * fr.scale);
        if on(top) && top.1 >= 4.0 {
            let text = format!("{} {name} · {}", digits(r / per), light(r / C));
            tags.push((
                6,
                (cell(top).0 - text.chars().count() as i32 / 2 - 1, cell(top).1),
                "",
                text,
                theme::fg(theme::BORDER),
            ));
        }
    }

    // the Sun, the planets and the Moon, each with its orbit while that is more than a blob about its primary
    let dim = |color| theme::lerp(color, theme::PANEL, 0.55);
    for b in &t.bodies {
        let p = sample3(&b.helio, x);
        if !p[0].is_finite() {
            continue;
        }
        let (moon, sun) = (b.name == "Moon", b.name == "Sun");
        let primary = if moon { s.earth } else { [0.0; 3] };
        let apart = norm(sub(p, primary)) * fr.scale;
        if !sun && apart >= 3.0 {
            let (color, dash) = if b.name == "Earth" { (dim(body_color(b.name)), 1) } else { (theme::BORDER, 2) };
            for pair in b.orbit.windows(2) {
                let (a, q) = (dots(add(pair[0], primary)), dots(add(pair[1], primary)));
                c.line(a.0, a.1, q.0, q.1, color, 1, dash);
            }
        }
        if !sun && apart < 5.0 {
            continue; // one with its primary at this scale
        }
        let color = if moon { theme::FOAM } else { body_color(b.name) };
        let radius = RADII.iter().find(|r| r.0 == b.name).map_or(0.0, |r| r.1) * fr.scale;
        let d = dots(p);
        // (a disc to scale is a backdrop: dimmed and thinned, so that what flies in front of it shows)
        let (shade, thin) = if radius > 6.0 { (theme::lerp(color, theme::PANEL, 0.5), 0.3) } else { (color, 1.0) };
        let keep = |dx: f64, dy: f64| thin >= 1.0 || bayer((d.0 + dx) as i64, (d.1 + dy) as i64) < thin;
        c.disc(d.0, d.1, radius.max(if sun { 2.6 } else { 1.8 }), shade, 6, keep);
        if on(d) {
            let bold = if b.name == "Earth" { Modifier::BOLD } else { Modifier::empty() };
            let rank = if b.name == "Earth" || b.name == s.about { 2 } else { 4 };
            let aside = 1 + (radius / 2.0).min(f64::from(cols)) as i32;
            tags.push((
                rank,
                (cell(d).0 + aside, cell(d).1),
                "",
                b.name.to_string(),
                theme::fg(color).add_modifier(bold),
            ));
        }
    }
    if !on(dots([0.0; 3])) {
        // out of the picture: the direction to the Sun
        let d = unit([-s.origin[0], -s.origin[1], 0.0]);
        let (bx, by) = fr.to(d[0] * 4.0 * half, d[1] * 4.0 * half);
        c.line(ox, oy, bx, by, theme::ROAST, 1, 4);
        let (lx, ly) = fr.cell(d[0] * 0.8 * half, d[1] * 0.8 * half);
        tags.push((5, (lx, ly), "", "to the Sun".into(), theme::fg(theme::CARAMEL)));
    }

    // the other spacecraft of the library, where the store has their orbits
    let mut others = 0;
    if let Some(fleet) = e.fleet.as_ref().filter(|f| f.day == t.day) {
        let xf = (e.clock - fleet.t0) / COARSE;
        let rest = fleet.craft.iter().filter(|c| c.0 != sc.slug).map(|(slug, helio)| (slug, dots(sample3(helio, xf))));
        let seen: Vec<(&String, (i32, i32))> = rest.filter(|c| on(c.1)).map(|(slug, d)| (slug, cell(d))).collect();
        others = seen.len();
        for (k, (slug, at)) in seen.iter().enumerate() {
            // a name only where no other one crowds it: a cluster about a planet is marks alone
            let near = |o: &(i32, i32)| o.1 == at.1 && (o.0 - at.0).abs() <= 8;
            let alone = !seen.iter().enumerate().any(|(j, o)| j != k && near(&o.1));
            tags.push((
                if alone { 7 } else { 8 },
                *at,
                "▪",
                if alone { (*slug).clone() } else { String::new() },
                theme::muted(),
            ));
        }
    }

    // the selected spacecraft
    let guessed = s.craft.is_some_and(|c| c.extrapolated.is_some());
    // its path is drawn in the frame of the body the view rides on; about the body it orbits that is the day
    // minute by minute (an orbit of hours is a polygon on the coarse grid), else the days loaded
    let rides = match e.origin {
        Origin::Sun => "Sun",
        Origin::Earth => "Earth",
        _ => s.about,
    };
    let close = s.craft.is_some_and(|c| rides == c.about && !c.near.is_empty());
    if let (Some(craft), Some(here)) = (s.craft, s.here) {
        let carrier = t.bodies.iter().find(|b| b.name == rides);
        let now = carrier.map_or([0.0; 3], |b| sample3(&b.helio, x));
        let then = |k: usize| carrier.and_then(|b| b.helio.get(k)).copied().unwrap_or([0.0; 3]);
        let path: Vec<(f64, f64)> = match close {
            true => craft.near.iter().map(|p| dots(add(*p, now))).collect(),
            false => craft.helio.iter().enumerate().map(|(k, p)| dots(add(sub(*p, then(k)), now))).collect(),
        };
        let flown = if guessed { theme::CARAMEL } else { theme::SIGNAL };
        for pair in path.windows(2) {
            c.line(pair[0].0, pair[0].1, pair[1].0, pair[1].1, flown, 8, 1);
        }
        // the two-body orbit through its state about the body it is bound to, where that is more than a dot
        if craft.conic.iter().map(|p| norm(*p)).fold(0.0, f64::max) * fr.scale >= 4.0 {
            for pair in craft.conic.windows(2) {
                let (a, q) = (dots(add(pair[0], s.body)), dots(add(pair[1], s.body)));
                c.line(a.0, a.1, q.0, q.1, theme::SIGNAL_DIM, 7, 2);
            }
        }
        // the line of sight from the Earth, with its length and light time where it is in the picture
        let (from, to) = (dots(s.earth), dots(here));
        c.line(from.0, from.1, to.0, to.1, theme::SIGNAL_DIM, 3, 3);
        let live = e.track(true).and_then(|t| t.live(e.clock));
        let (range, time) =
            live.map_or((norm(sub(here, s.earth)), norm(sub(here, s.earth)) / C), |l| (l.range, l.light_time));
        if let Some((a, b)) = clip(from, to, w, h).filter(|(a, b)| (a.0 - b.0).hypot(a.1 - b.1) >= 12.0) {
            let mid = cell(((a.0 + b.0) / 2.0, (a.1 + b.1) / 2.0));
            tags.push((3, mid, "", format!("{} · {}", distance(range), light(time)), theme::fg(theme::SIGNAL)));
        }
        c.disc(to.0, to.1, 2.0, theme::FOAM, 9, |_, _| true);
    }
    // always marked and labelled: where it is, where it was last known to be, or which way it lies
    let call = sc.slug.to_uppercase();
    let (text, glyph, style) = match (s.here, s.last) {
        (Some(_), _) if guessed => {
            (format!("{call} extrapolated"), "", theme::fg(theme::HOT).add_modifier(Modifier::BOLD))
        }
        (Some(_), _) => (call, "", theme::strong()),
        (None, Some(last)) => {
            (format!("{call} last seen {}", &utc_string(last.unix)[..10]), "○", theme::fg(theme::CARAMEL))
        }
        (None, None) => (String::new(), "", theme::muted()),
    };
    if let Some(p) = s.seen() {
        let d = dots(p);
        if on(d) {
            let (lx, ly) = cell(d);
            let above = if glyph.is_empty() { if ly > 0 { -1 } else { 1 } } else { 0 };
            tags.push((0, (lx + i32::from(glyph.is_empty()), ly + above), glyph, text, style));
        } else if let Some((_, edge)) = clip((ox, oy), d, w - 1.0, h - 1.0) {
            const ARROWS: [&str; 8] = ["→", "↗", "↑", "↖", "←", "↙", "↓", "↘"];
            let turn = (-(d.1 - oy)).atan2(d.0 - ox) / std::f64::consts::FRAC_PI_4;
            let arrow = ARROWS[(turn.round() as i32).rem_euclid(8) as usize];
            let away = format!("{text} · {} from here", reach(norm(sub(p, s.origin))));
            tags.push((0, cell(edge), arrow, away, style));
        }
    }
    c.render(buf);

    let mut marks = Marks::new(inner);
    tags.sort_by_key(|tag| tag.0);
    for (rank, (lx, ly), glyph, text, style) in tags {
        // a label goes right of its mark; what matters also left of it or a row up or down, where there is room
        let len = text.chars().count();
        let (lx, ly) = (lx.clamp(0, cols - 1), ly.clamp(0, rows - 1));
        if !glyph.is_empty() && !marks.fits(lx - 1, ly, 1) {
            continue; // its cell belongs to something that matters more
        }
        marks.mark(buf, lx, ly, glyph, style, None);
        let places = [(lx, ly), (lx - len as i32 - 2, ly), (lx, ly - 1), (lx, ly + 1), (lx - len as i32 - 2, ly - 1)];
        let tries = if rank <= 4 { places.len() } else { 1 };
        if let Some((x, y)) = places.into_iter().take(tries).find(|(x, y)| len > 0 && marks.fits(*x, *y, len)) {
            marks.mark(buf, x, y, "", style, Some((&text, style)));
        }
    }

    // what the picture stands on, on top; the scale and what the lines are, underneath
    let loud = Style::new().fg(theme::BG).bg(theme::HOT).add_modifier(Modifier::BOLD);
    let (banner, style) = match (s.craft.and_then(|c| extrapolated(e, c)), s.craft, s.last) {
        (Some(what), ..) => (what, loud),
        (None, None, Some(last)) => {
            let never =
                if sc.status == library::Status::Active { "" } else { " · not an active mission: never extrapolated" };
            let what = format!("no orbit for this day · {}{never}", apart(e.clock, last.unix, &last.source));
            (what, theme::fg(theme::CARAMEL))
        }
        (None, None, None) => {
            let why = positions(e, sc).err().and_then(|lines| lines.first().map(Line::to_string)).unwrap_or_default();
            (why, theme::fg(theme::CARAMEL))
        }
        _ => (String::new(), theme::muted()),
    };
    // (two rows of it where one does not hold it)
    let room = (cols as usize).saturating_sub(2);
    for (row, line) in super::wrap(&banner, room).iter().filter(|line| !line.is_empty()).take(2).enumerate() {
        put(buf, inner, 0, row as i32, &format!(" {line:<room$} "), style);
    }
    scale_bar(buf, inner, &fr, half / 2.0, (per, name));
    // (as many of its parts as fit beside the scale bar, the first ones first)
    let mut parts = vec![];
    if let Some(craft) = s.craft {
        let days = if close { 1.0 } else { craft.helio.len().saturating_sub(1) as f64 * COARSE / 86_400.0 };
        let period = match craft.period {
            Some(p) if p < 2.0 * 86_400.0 => format!("{:.1} h", p / 3600.0),
            Some(p) if p < 2.0 * 365.25 * 86_400.0 => format!("{:.1} d", p / 86_400.0),
            Some(p) => format!("{:.1} yr", p / (365.25 * 86_400.0)),
            None => "open".to_string(),
        };
        parts.push(format!("━ {days:.1} d {}", if guessed { "extrapolated" } else { "flown" }));
        parts.push(format!("┄ two-body about {}, {period}", the(craft.about)));
    }
    if others > 0 {
        parts.push(format!("▪ {others} others"));
    }
    let room = (cols as usize).saturating_sub(26);
    while parts.iter().map(|p| p.chars().count() + 2).sum::<usize>() > room && parts.pop().is_some() {}
    let legend = format!(" {} ", parts.join("  "));
    put(buf, inner, cols - legend.chars().count() as i32, rows - 1, &legend, theme::fg(theme::SIGNAL));
}

/// Tangent-plane coordinates of (`ra`, `dec`) about (`ra0`, `dec0`): x to the right (east is left on the sky), y to
/// the north; `None` on the far side.
pub(super) fn tangent(ra: f64, dec: f64, (ra0, dec0): (f64, f64)) -> Option<(f64, f64)> {
    let d = ra - ra0;
    let near = dec0.sin() * dec.sin() + dec0.cos() * dec.cos() * d.cos() > 0.0;
    near.then(|| (-dec.cos() * d.sin(), dec0.cos() * dec.sin() - dec0.sin() * dec.cos() * d.cos()))
}

/// The RFC band nearest the spacecraft's downlink.
fn calibrator_band(sc: &Spacecraft) -> (Band, &'static str) {
    let has = |b: &str| sc.bands.iter().any(|x| x == b);
    match () {
        _ if has("X") || sc.bands.is_empty() => (Band::X, "X"),
        _ if has("S") => (Band::S, "S"),
        _ => (Band::K, "K"),
    }
}

/// The sky around the spacecraft: equatorial grid, the ecliptic, Sun, Moon and planets, the calibrators of the RFC
/// sized by their unresolved flux density, and the track of the spacecraft over the days loaded.
fn sky(e: &Explore, sc: &Spacecraft, buf: &mut Buffer, area: Rect) {
    let fov = [2.0_f64, 5.0, 15.0, 45.0][e.zoom().min(3)];
    let inner = panel(buf, area, format!(" sky around {} · ±{fov}° · N up, E left ", sc.name));
    let (t, craft) = match positions(e, sc) {
        Ok(found) => found,
        Err(why) => return message(buf, inner, why),
    };
    let Some(live) = t.live(e.clock) else { return };
    let centre = (live.ra, live.dec);
    let mut c = Braille::new(inner);
    let fr = Frame2::fit(&c, 0.0, 0.0, fov.to_radians().sin());
    let (w, h) = c.size();
    let on = |p: (f64, f64)| p.0 >= 0.0 && p.1 >= 0.0 && p.0 < w && p.1 < h;
    let dot_of = |ra: f64, dec: f64| tangent(ra, dec, centre).map(|(x, y)| fr.to(x, y)).filter(|p| on(*p));
    let cell = |p: (f64, f64)| ((p.0 / 2.0).floor() as i32, (p.1 / 4.0).floor() as i32);
    let mut marks = Marks::new(inner);

    // the grid: parallels and meridians at a step that suits the field
    let step = [0.5_f64, 1.0, 5.0, 15.0][e.zoom().min(3)];
    let wide = [1.0, 2.0, 5.0, 10.0, 15.0, 30.0, 45.0, 90.0];
    let ra_step = wide.into_iter().find(|s| *s >= step / live.dec.cos().max(0.01)).unwrap_or(90.0);
    let grid = theme::lerp(theme::PANEL, theme::BORDER, 0.9);
    // (the field is `fov` across the short side of the panel)
    let reach = (1.1 * fov * w.max(h) / w.min(h)).min(90.0);
    let mut ticks = vec![];
    let first = ((live.dec.to_degrees() - reach) / step).ceil() as i32;
    for k in first..=((live.dec.to_degrees() + reach) / step).floor() as i32 {
        let dec = (f64::from(k) * step).to_radians();
        if dec.abs() > FRAC_PI_2 {
            continue;
        }
        let ra = |m: i32| live.ra + f64::from(m) / 60.0 * (reach.to_radians() / dec.cos().max(0.02)).min(PI);
        for m in -60..60 {
            if let (Some(p), Some(q)) = (dot_of(ra(m), dec), dot_of(ra(m + 1), dec)) {
                c.line(p.0, p.1, q.0, q.1, grid, 0, 3);
            }
        }
        if let Some(p) = dot_of(live.ra, dec) {
            ticks.push((1, cell(p).1, format!("{}°", f64::from(k) * step)));
        }
    }
    let first = ((live.ra.to_degrees() - 180.0) / ra_step).ceil() as i32;
    for k in first..=((live.ra.to_degrees() + 180.0) / ra_step).floor() as i32 {
        let ra = (f64::from(k) * ra_step).to_radians();
        let dec = |m: i32| (live.dec + f64::from(m) / 60.0 * reach.to_radians()).clamp(-FRAC_PI_2, FRAC_PI_2);
        for m in -60..60 {
            if let (Some(p), Some(q)) = (dot_of(ra, dec(m)), dot_of(ra, dec(m + 1))) {
                c.line(p.0, p.1, q.0, q.1, grid, 0, 3);
            }
        }
        if let Some(p) = dot_of(ra, live.dec) {
            let minutes = (f64::from(k) * ra_step).rem_euclid(360.0) * 4.0;
            let label = format!("{:02}h{:02}m", (minutes / 60.0) as u32, minutes as u32 % 60);
            ticks.push((cell(p).0 - 3, i32::from(inner.height) - 2, label));
        }
    }
    // the ecliptic
    let (se, ce) = OBLIQUITY.sin_cos();
    for k in 0..2880 {
        let (sl, cl) = (f64::from(k) / 2880.0 * TAU).sin_cos();
        if let Some(p) = dot_of((sl * ce).atan2(cl), (sl * se).asin()).filter(|_| k % 3 != 2) {
            c.dot(p.0, p.1, theme::CARAMEL, 1);
        }
    }
    // the track: dim behind the spacecraft, bright ahead
    let x = (e.clock - t.t0) / COARSE;
    let point = |k: f64| dot_of(sample_angle(&craft.ra_c, k), sample(&craft.dec_c, k));
    for k in 0..craft.ra_c.len().saturating_sub(1) * 4 {
        let (a, b) = (k as f64 / 4.0, (k + 1) as f64 / 4.0);
        if let (Some(p), Some(q)) = (point(a), point(b)) {
            let ahead = a >= x;
            c.line(
                p.0,
                p.1,
                q.0,
                q.1,
                if ahead { theme::SIGNAL } else { theme::SIGNAL_DIM },
                if ahead { 4 } else { 3 },
                1,
            );
        }
    }
    c.render(buf);

    // marks, the most important first
    let here = cell(fr.to(0.0, 0.0));
    marks.mark(buf, here.0, here.1, "✦", theme::strong(), Some((&sc.slug.to_uppercase(), theme::strong())));
    for day in (48..craft.ra_c.len()).step_by(48) {
        if let Some(p) = point(day as f64) {
            let date = utc_string(t.t0 + day as f64 * COARSE)[5..10].to_string();
            marks.mark(
                buf,
                cell(p).0,
                cell(p).1,
                "┼",
                theme::fg(theme::SIGNAL),
                Some((&date, theme::fg(theme::SIGNAL))),
            );
        }
    }
    for b in t.bodies.iter().filter(|b| !b.ra.is_empty()) {
        let (glyph, color) = match b.name {
            "Sun" => ("☼", theme::CREMA),
            "Moon" => ("☾", theme::FOAM),
            name => ("●", body_color(name)),
        };
        if let Some(p) = dot_of(sample_angle(&b.ra, x), sample(&b.dec, x)) {
            marks.mark(buf, cell(p).0, cell(p).1, glyph, theme::fg(color), Some((b.name, theme::fg(color))));
        }
    }
    let (band, letter) = calibrator_band(sc);
    let radius = (fov * w.hypot(h) / w.min(h)).min(90.0).to_radians();
    let found = library::cone_search(&e.calibrators, live.ra, live.dec, radius, band, 0.0);
    let mut shown = 0;
    for (k, (cal, _)) in found.iter().enumerate().take(600) {
        let Some(p) = dot_of(cal.ra, cal.dec) else { continue };
        let jy = cal.flux(band).unresolved.unwrap_or(0.0);
        let glyph = [(1.0, "●"), (0.2, "○"), (0.05, "∘")].iter().find(|g| jy >= g.0).map_or("·", |g| g.1);
        let label = (k < 10).then_some((cal.ivs.as_str(), theme::muted()));
        marks.mark(buf, cell(p).0, cell(p).1, glyph, theme::fg(theme::CREMA), label);
        shown += 1;
    }
    for (x, y, text) in ticks {
        marks.mark(buf, x - 1, y, "", theme::muted(), Some((&text, theme::fg(theme::BORDER))));
    }
    // what is drawn, and the nearest calibrators in numbers
    let legend = match e.calibrators.is_empty() {
        true => " no calibrators: the RFC is not in the data store ".to_string(),
        false => format!(" · <0.05  ∘ <0.2  ○ <1  ● ≥1 Jy unresolved at {letter} band · {shown} of the RFC "),
    };
    put(buf, inner, 0, i32::from(inner.height) - 1, &fit(&legend, inner.width as usize), theme::muted());
    put(buf, inner, 1, 0, "┄ ecliptic", theme::fg(theme::CARAMEL));
    for (k, (cal, sep)) in found.iter().take(3).enumerate() {
        let jy = cal.flux(band).unresolved.unwrap_or(0.0);
        let line = format!("{} {} {:.2}° {jy:.2} Jy", cal.name, cal.ivs, sep.to_degrees());
        let x = i32::from(inner.width) - line.chars().count() as i32 - 1;
        put(buf, inner, x, k as i32, &line, theme::fg(theme::CREMA));
    }
}

/// The path of the spacecraft across the sky of the selected station in the next 24 hours, with rise, transit and
/// set above the station's elevation limit (the horizon where the catalogue has none).
fn station_sky(e: &Explore, sc: &Spacecraft, buf: &mut Buffer, area: Rect) {
    let Some(site) = e.sites.get(e.site) else { return };
    let inner = panel(buf, area, format!(" {} from {} · the next 24 h ", sc.name, site.name));
    let t = match positions(e, sc) {
        Ok((t, _)) => t,
        Err(why) => return message(buf, inner, why),
    };
    let Some(st) = t.station(e.site) else {
        let why = format!("{} has no position solution valid on this day", site.name);
        return message(buf, inner, vec![Line::styled(why, theme::muted())]);
    };
    let dial = Rect { y: inner.y + 1, height: inner.height.saturating_sub(3), ..inner };
    let mut c = Braille::new(dial);
    let fr = dome(&mut c, site);
    let (x0, limit) = ((e.clock - t.t0) / STATION_STEP, site.limit());
    let at = |k: f64| {
        let (az, el) = st.at(x0 + k);
        (el > 0.0).then(|| (dome_xy(az, el), el))
    };
    let n = (86_400.0 / STATION_STEP) as usize;
    for k in 0..n * 2 {
        if let (Some((a, el)), Some((b, _))) = (at(k as f64 / 2.0), at((k + 1) as f64 / 2.0)) {
            let (p, q) = (fr.to(a.0, a.1), fr.to(b.0, b.1));
            let (color, prio) = if el > limit { (theme::SIGNAL, 4) } else { (theme::SIGNAL_DIM, 3) };
            c.line(p.0, p.1, q.0, q.1, color, prio, 1);
        }
    }
    c.render(buf);
    dome_compass(buf, dial, &fr);
    let mut marks = Marks::new(dial);
    let now = st.at(x0);
    match at(0.0) {
        Some((p, _)) => {
            let (x, y) = fr.cell(p.0, p.1);
            marks.mark(buf, x, y, "✦", theme::strong(), Some((&sc.slug.to_uppercase(), theme::strong())));
        }
        None => {
            let (x, y) = fr.cell(0.0, 0.0);
            put(buf, dial, x - 8, y, "below the horizon", theme::muted());
        }
    }
    // the UTC hours along the path
    let next_hour = (e.clock / 3600.0).ceil() * 3600.0;
    for hour in 0..24 {
        let time = next_hour + f64::from(hour) * 3600.0;
        if let Some((p, _)) = at((time - e.clock) / STATION_STEP) {
            let (x, y) = fr.cell(p.0, p.1);
            let label = (hour % 3 == 0).then(|| hhmm(time));
            marks.mark(buf, x, y, "·", theme::fg(theme::FOAM), label.as_deref().map(|l| (l, theme::muted())));
        }
    }
    let pass = st.pass(t.t0, e.clock, limit);
    let state = match (now.1 > limit, now.1 > 0.0) {
        (true, _) => Span::styled("up", theme::fg(theme::GOOD)),
        (false, true) => Span::styled("below the elevation limit", theme::fg(theme::CARAMEL)),
        _ => Span::styled("down", theme::muted()),
    };
    let head = format!(" az {:.1}°  el {:.1}°  ", now.0.to_degrees().rem_euclid(360.0), now.1.to_degrees());
    Paragraph::new(Line::from(vec![Span::styled(head, theme::text()), state])).render(Rect { height: 1, ..inner }, buf);
    let mut parts = vec![];
    parts.extend(pass.rise.map(|t| format!("rise {}", clock_time(t, e.clock))));
    parts.extend(pass.transit.map(|(t, el)| format!("transit {} at {:.1}°", clock_time(t, e.clock), el.to_degrees())));
    parts.extend(pass.set.map(|t| format!("set {}", clock_time(t, e.clock))));
    parts.extend(pass.again.map(|t| format!("rise {}", clock_time(t, e.clock))));
    let above =
        if limit > 0.0 { format!("{:.0}° (its limit)", limit.to_degrees()) } else { "the horizon".to_string() };
    let text = match (pass.up, parts.is_empty()) {
        (true, true) => " up for the next 24 h".to_string(),
        (false, true) => " not up in the next 24 h".to_string(),
        (true, false) if pass.set.is_none() => format!(" {} UTC · up for the next 24 h", parts.join(" · ")),
        _ => format!(" {} UTC", parts.join(" · ")),
    };
    put(buf, inner, 0, i32::from(inner.height) - 2, &fit(&text, inner.width as usize), theme::text());
    let legend = format!(" ━ up: above {above} · dots: the UTC hours ");
    put(buf, inner, 0, i32::from(inner.height) - 1, &fit(&legend, inner.width as usize), theme::muted());
}

/// uv coverage of the listed stations over the next 24 hours: every baseline while both ends have the spacecraft
/// above their limit.
fn uv(e: &Explore, sc: &Spacecraft, buf: &mut Buffer, area: Rect) {
    let (f, band) = e.downlink();
    let lambda = C / f;
    let inner = panel(buf, area, format!(" uv · {} · next 24 h ", sc.name));
    let t = match positions(e, sc) {
        Ok((t, _)) => t,
        Err(why) => return message(buf, inner, why),
    };
    let array = e.array();
    if array.len() > MAX_UV {
        let why = format!(
            "{} stations are listed, which makes {} baselines: uv coverage is drawn for up to {MAX_UV} stations. \
             Narrow the list on the Sites tab: / filters as you type (vlba, dss, a country), n picks a network.",
            array.len(),
            array.len() * (array.len() - 1) / 2
        );
        return message(buf, inner, vec![Line::styled(why, theme::muted())]);
    }
    let tracks: Vec<_> = array.iter().filter_map(|&i| Some((i, e.sites.get(i)?, t.station(i)?))).collect();
    let x0 = (e.clock - t.t0) / STATION_STEP;
    let n = (86_400.0 / STATION_STEP) as usize;
    // (u, v) in wavelengths of baseline a -> b at step k, while both see the spacecraft
    let point = |a: usize, b: usize, k: usize| {
        let (x, (sa, sb)) = (x0 + k as f64, (&tracks[a], &tracks[b]));
        let up = |s: &(usize, &super::Site, &super::StationTrack)| s.2.at(x).1 > s.1.limit();
        (up(sa) && up(sb)).then(|| {
            ((sample(&sb.2.u, x) - sample(&sa.2.u, x)) / lambda, (sample(&sb.2.v, x) - sample(&sa.2.v, x)) / lambda)
        })
    };
    let pairs: Vec<(usize, usize)> =
        (0..tracks.len()).flat_map(|a| (a + 1..tracks.len()).map(move |b| (a, b))).collect();
    let all = pairs.iter().flat_map(|&(a, b)| (0..=n).filter_map(move |k| point(a, b, k)));
    let longest = all.map(|(u, v)| u.hypot(v)).filter(|d| d.is_finite()).fold(0.0, f64::max);
    if longest == 0.0 {
        let why = format!("no two of the {} listed stations see {} together in the next 24 h", tracks.len(), sc.name);
        return message(buf, inner, vec![Line::styled(why, theme::muted())]);
    }
    let plot = Rect { height: inner.height.saturating_sub(2), ..inner };
    let mut c = Braille::new(plot);
    let fr = Frame2::fit(&c, 0.0, 0.0, longest * 1.04);
    let ((ox, oy), (w, h)) = (fr.to(0.0, 0.0), c.size());
    c.line(0.0, oy, w, oy, theme::BORDER, 0, 4);
    c.line(ox, 0.0, ox, h, theme::BORDER, 0, 4);
    let mut live = 0;
    for &(a, b) in &pairs {
        let mine = tracks[a].0 == e.site || tracks[b].0 == e.site;
        let (color, prio) = if mine { (theme::SIGNAL, 3) } else { (theme::SIGNAL_DIM, 2) };
        live += usize::from(point(a, b, 0).is_some());
        for k in 0..n {
            if let (Some(p), Some(q)) = (point(a, b, k), point(a, b, k + 1)) {
                for sign in [1.0, -1.0] {
                    let (p, q) = (fr.to(sign * p.0, sign * p.1), fr.to(sign * q.0, sign * q.1));
                    c.line(p.0, p.1, q.0, q.1, color, prio, 1);
                }
            }
        }
        if let Some((u, v)) = point(a, b, 0) {
            for sign in [1.0, -1.0] {
                let (px, py) = fr.to(sign * u, sign * v);
                c.disc(px, py, 1.5, theme::FOAM, 5, |_, _| true);
            }
        }
    }
    c.render(buf);
    put(buf, plot, 1, 0, "v ↑  u →", theme::muted());
    let line = format!(
        " {} stations · {live} of {} baselines co-visible now · longest {:.0} Mλ = {:.0} km: λ/B = {:.2} mas ",
        tracks.len(),
        pairs.len(),
        longest / 1e6,
        longest * lambda / 1e3,
        MAS / longest,
    );
    put(buf, inner, 0, i32::from(inner.height) - 2, &fit(&line, inner.width as usize), theme::text());
    let legend =
        format!(" at {band} · ━ baselines of {} · ● now ", e.sites.get(e.site).map_or("", |s| s.name.as_str()));
    put(buf, inner, 0, i32::from(inner.height) - 1, &fit(&legend, inner.width as usize), theme::muted());
}
