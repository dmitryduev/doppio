//! The Sites tab: every station of the built-in catalogue as a list and on the globe, the card of the selected
//! station, the sky above it at the clock time, and its baseline fan to the listed stations.

use doppio::doppio_station::Mount;
use doppio::doppio_station::planning::{ESTIMATE_EFFICIENCY, ESTIMATE_TSYS};
use doppio::library;
use ratatui::buffer::Buffer;
use ratatui::layout::Rect;
use ratatui::style::{Color, Modifier};
use ratatui::text::{Line, Span};
use ratatui::widgets::{Paragraph, Widget, Wrap};

use super::{
    BANDS, COARSE, Explore, Kind, Row, STATION_STEP, Site, columns, day_of, dome, dome_compass, dome_xy, kv,
    list_panel, prose,
};
use crate::app::App;
use crate::draw::{Braille, Marks, fit, panel, put, stars};
use crate::math::{C, MAS, norm, sample, sample_angle, sub, utc_string};
use crate::screens::globe::{Ortho, earth};
use crate::screens::orrery::body_color;
use crate::theme;

pub fn view(app: &App, e: &Explore, buf: &mut Buffer, area: Rect) {
    let v = e.view();
    let (list, main, side) = columns(app, area, if v == 0 { 0 } else { 46 });
    let listed = e.listed_sites();
    let rows: Vec<Row> = listed
        .iter()
        .map(|&i| {
            let s = &e.sites[i];
            let mark = dish_mark(s);
            let right = s.diameter.map_or(String::new(), |d| format!("{d:.0} m"));
            Row { index: i, mark, text: format!("{:<2} {}", s.code, s.name), right, rule: None }
        })
        .collect();
    let what = match &e.network {
        Some(n) => format!("{n} · {} stations", listed.len()),
        None => format!("stations · {}", e.sites.len()),
    };
    list_panel(buf, list, e, &what, e.sites.len(), &rows, e.site);
    let Some(site) = e.sites.get(e.site) else { return };
    match v {
        0 => card(e, site, buf, main),
        1 => globe(app, e, site, &listed, false, buf, main),
        2 => sky(e, site, buf, main, side),
        _ => {
            globe(app, e, site, &listed, true, buf, main);
            baselines(e, site, &listed, buf, side);
        }
    }
    if side.width > 0 && v == 1 {
        card(e, site, buf, side);
    }
}

/// Marker of a station by the size of its dish.
fn dish_mark(site: &Site) -> (&'static str, Color) {
    match site.diameter {
        Some(d) if d >= 50.0 => ("●", theme::FOAM),
        Some(d) if d >= 20.0 => ("●", theme::CREMA),
        Some(_) => ("•", theme::CARAMEL),
        None => ("·", theme::MUTED),
    }
}

/// The card of a station: what the built-in catalogue has, and the planning metadata when the store has the
/// planner catalogue. A value neither knows is absent.
fn card(e: &Explore, site: &Site, buf: &mut Buffer, area: Rect) {
    let inner = panel(buf, area, format!(" {} ", site.name));
    let (info, w) = (site.info.as_ref(), inner.width);
    let mut lines = vec![Line::from(vec![
        Span::styled(format!(" {} ", site.code), theme::strong()),
        Span::styled(site.name.clone(), theme::fg(theme::CREMA)),
        Span::styled(info.map_or(String::new(), |i| format!("  {}, {}", i.full_name, i.country)), theme::muted()),
    ])];
    if !site.aliases.is_empty() {
        lines.extend(kv("also", &site.aliases.join(", "), w));
    }
    let ids = [site.domes.as_ref().map(|d| format!("DOMES {d}")), site.cdp.as_ref().map(|c| format!("CDP {c}"))];
    if ids.iter().any(Option::is_some) {
        lines.extend(kv("ids", &ids.into_iter().flatten().collect::<Vec<_>>().join(" · "), w));
    }
    let side =
        |v: f64, pos: char, neg: char| format!("{:.4}° {}", v.to_degrees().abs(), if v < 0.0 { neg } else { pos });
    lines.push(Line::raw(""));
    lines.extend(kv("latitude", &side(site.lat, 'N', 'S'), w));
    lines.extend(kv("longitude", &side(site.lon, 'E', 'W'), w));
    lines.extend(kv("height", &format!("{:.1} m above GRS80", site.height), w));
    lines.extend(kv("ITRF X", &format!("{:+.3} m", site.xyz[0]), w));
    lines.extend(kv("     Y", &format!("{:+.3} m", site.xyz[1]), w));
    lines.extend(kv("     Z", &format!("{:+.3} m", site.xyz[2]), w));
    lines.extend(kv("on", &utc_string(e.sites_at)[..10], w));
    if !site.current {
        let why = "no position solution is valid at this date: the latest one is shown as it stands";
        lines.extend(prose(why, w, theme::fg(theme::HOT)));
    }
    lines.extend(kv("source", &site.provenance, w));
    lines.push(Line::raw(""));
    if let Some(mount) = site.mount {
        let name = match mount {
            Mount::AzEl => "azimuth-elevation",
            Mount::Equatorial => "equatorial",
            Mount::XyNorth => "X-Y, fixed axis north-south",
            Mount::XyEast => "X-Y, fixed axis east-west",
            Mount::Richmond => "equatorial (Richmond)",
        };
        lines.extend(kv("mount", name, w));
    }
    if let Some(offset) = site.axis_offset {
        lines.extend(kv("axis offset", &format!("{offset:.4} m"), w));
    }
    if let Some(d) = site.diameter {
        let from =
            if info.is_some_and(|i| i.diameter.is_some()) { "planner catalogue" } else { "IVS antenna information" };
        lines.extend(kv("diameter", &format!("{d} m ({from})"), w));
    }
    if let Some(i) = info {
        lines.extend(kv("networks", &i.networks.join(", "), w));
        if i.decommissioned {
            lines.extend(prose("decommissioned", w, theme::fg(theme::HOT)));
        }
    }
    // catalogue values band by band; an estimate from the dish is the same number whatever the band
    for (band, sefd) in BANDS.iter().zip(site.sefd) {
        if let Some(sefd) = sefd.filter(|s| !s.estimated) {
            lines.extend(kv(&format!("SEFD {band}"), &format!("{:.0} Jy (catalogue)", sefd.jy), w));
        }
    }
    if let Some(sefd) = site.sefd.iter().flatten().find(|s| s.estimated) {
        let how = format!(
            "{:.0} Jy, an estimate from the dish ({ESTIMATE_TSYS:.0} K, {:.0} % efficiency) that says nothing about \
             which receivers it has",
            sefd.jy,
            ESTIMATE_EFFICIENCY * 100.0
        );
        lines.extend(kv("SEFD est.", &how, w));
    }
    if let Some(i) = info {
        let names = if i.mount == Some(Mount::AzEl) { ["azimuth", "elevation"] } else { ["axis 1", "axis 2"] };
        for (name, limits, rate) in [(names[0], i.axis1_limits, i.axis1_rate), (names[1], i.axis2_limits, i.axis2_rate)]
        {
            let travel = limits.map(|(a, b)| format!("{:.0}° to {:.0}°", a.to_degrees(), b.to_degrees()));
            let slew = rate.map(|r| format!("{:.0}°/min", r.to_degrees() * 60.0));
            let text: Vec<String> = [travel, slew].into_iter().flatten().collect();
            if !text.is_empty() {
                lines.extend(kv(name, &text.join(" at "), w));
            }
        }
        if !i.horizon.is_empty() {
            lines.extend(kv("horizon", &format!("mask of {} points", i.horizon.len()), w));
        }
    }
    lines.push(Line::raw(""));
    e.notes.iter().for_each(|n| lines.extend(prose(n, w, theme::fg(theme::BORDER))));
    Paragraph::new(lines).render(inner, buf);
}

/// Elevation of the selected spacecraft at station `i` now, where the track has it and it is above the station's
/// limit.
fn sees(e: &Explore, i: usize) -> bool {
    let Some(t) = e.track(true) else { return false };
    let el = t.station(i).map_or(f64::NAN, |st| st.at((e.clock - t.t0) / STATION_STEP).1);
    e.sites.get(i).is_some_and(|s| el > s.limit())
}

/// The Earth with the stations on it; `fan`: centred on the selected station, with great-circle arcs to the listed
/// stations, bright to those that see the selected spacecraft together with it right now.
fn globe(app: &App, e: &Explore, site: &Site, listed: &[usize], fan: bool, buf: &mut Buffer, area: Rect) {
    let zoom = [1.0, 2.0, 4.0][e.zoom().min(2)];
    let (lon0, lat0) = if e.follow || fan { (site.lon, site.lat) } else { e.centre };
    let craft = e.library.get(e.craft).map_or(String::new(), |sc| sc.slug.to_uppercase());
    let title = match fan {
        true => format!(" baselines of {} · ×{zoom} ", site.name),
        false => format!(" stations · {} ×{zoom} ", if e.follow { "centred on the selection" } else { "free view" }),
    };
    let inner = panel(buf, area, title);
    stars(buf, inner, app.anim);
    let mut c = Braille::new(inner);
    let (w, h) = c.size();
    let o = Ortho::new(lon0, lat0, w / 2.0, h / 2.0, (w.min(h) / 2.0 - 3.0).max(4.0) * zoom);
    let sun = e.track(false).and_then(|t| t.sun(e.clock));
    earth(&mut c, &o, sun);
    let here = sees(e, e.site);
    if fan {
        for &i in listed.iter().filter(|&&i| i != e.site) {
            let both = here && sees(e, i);
            let (color, prio, dash) = if both { (theme::SIGNAL, 6, 1) } else { (theme::SIGNAL_DIM, 4, 3) };
            o.arc(&mut c, site.unit(), e.sites[i].unit(), color, prio, dash);
        }
    }
    c.render(buf);

    // markers, the most important first; names where the list is short enough to read them
    let mut marks = Marks::new(inner);
    let mut mark = |buf: &mut Buffer, s: &Site, glyph: &str, style, label: Option<ratatui::style::Style>| {
        if let Some((px, py)) = o.project(s.unit()) {
            let name = if s.code.is_empty() { s.name.as_str() } else { s.code.as_str() };
            marks.mark(
                buf,
                (px / 2.0).floor() as i32,
                (py / 4.0).floor() as i32,
                glyph,
                style,
                label.map(|l| (name, l)),
            );
        }
    };
    mark(buf, site, "◉", theme::strong(), Some(theme::strong()));
    // the big dishes first: where markers share a cell the first one stays
    let mut order: Vec<usize> = listed.iter().copied().filter(|&i| i != e.site).collect();
    order.sort_by(|&a, &b| e.sites[b].diameter.unwrap_or(0.0).total_cmp(&e.sites[a].diameter.unwrap_or(0.0)));
    let named = listed.len() <= 60;
    for i in order {
        let both = fan && here && sees(e, i);
        let (glyph, color) = dish_mark(&e.sites[i]);
        let style = if both { theme::fg(theme::SIGNAL).add_modifier(Modifier::BOLD) } else { theme::fg(color) };
        mark(buf, &e.sites[i], glyph, style, named.then_some(if both { style } else { theme::text() }));
    }
    for (i, s) in e.sites.iter().enumerate() {
        if !listed.contains(&i) && i != e.site {
            mark(buf, s, "·", theme::fg(theme::BORDER), None);
        }
    }
    if let Some((px, py)) = sun.and_then(|sun| o.project(sun)) {
        let sol = theme::fg(theme::CREMA);
        marks.mark(buf, (px / 2.0).floor() as i32, (py / 4.0).floor() as i32, "☼", sol, Some(("Sun", sol)));
    }
    let legend = match (fan, sun.is_some()) {
        (true, _) if e.track(true).is_some_and(|t| t.craft.is_ok()) => {
            format!(" ━ sees {craft} with {} now  ┄ does not ", site.code)
        }
        (true, _) => format!(" ┄ baselines · no positions of {craft} "),
        (false, true) => " ◉ selected  ● dish ≥ 20 m (bright: ≥ 50 m)  • smaller  · unknown  ☼ Sun ".to_string(),
        (false, false) => {
            " ◉ selected  ● dish ≥ 20 m (bright: ≥ 50 m)  • smaller  · unknown · no ephemeris: no night ".to_string()
        }
    };
    put(buf, inner, 0, i32::from(inner.height) - 1, &fit(&legend, inner.width as usize), theme::muted());
}

/// The baselines of the selected station to the listed ones, longest first: length, fringe spacing at X band,
/// and who sees the selected spacecraft together with it now.
fn baselines(e: &Explore, site: &Site, listed: &[usize], buf: &mut Buffer, area: Rect) {
    if area.width == 0 {
        return;
    }
    let x_band = library::band_centre("x").unwrap_or(8425e6);
    let inner = panel(buf, area, format!(" baselines · λ/B at {:.0} MHz ", x_band / 1e6));
    let craft = e.library.get(e.craft).map_or(String::new(), |sc| sc.slug.to_uppercase());
    let here = sees(e, e.site);
    let mut rows: Vec<(f64, usize)> =
        listed.iter().filter(|&&i| i != e.site).map(|&i| (norm(sub(e.sites[i].xyz, site.xyz)), i)).collect();
    rows.sort_by(|a, b| b.0.total_cmp(&a.0));
    let together = rows.iter().filter(|r| here && sees(e, r.1)).count();
    let known = e.track(true).is_some_and(|t| t.craft.is_ok());
    let head = match known {
        true => format!(" {together} of {} see {craft} with {} now", rows.len(), site.code),
        false => format!(" {} baselines · no positions of {craft}", rows.len()),
    };
    put(buf, inner, 0, 0, &fit(&head, inner.width as usize), theme::text());
    put(buf, inner, 0, 1, &format!(" {:<12}{:>9}{:>10}  {craft}", "to", "km", "mas"), theme::label());
    for (y, (length, i)) in rows.iter().enumerate().take(inner.height.saturating_sub(2) as usize) {
        let s = &e.sites[*i];
        let both = here && sees(e, *i);
        let style = if both { theme::fg(theme::SIGNAL) } else { theme::text() };
        let spacing = C / x_band / length * MAS;
        let line = format!(
            " {:<2} {:<9}{:>9.0}{:>10.2}  {}",
            s.code,
            fit(&s.name, 9),
            length / 1e3,
            spacing,
            if both { "●" } else { "" }
        );
        put(buf, inner, 0, y as i32 + 2, &line, style);
    }
}

/// The sky above the selected station at the clock time: Sun, Moon, planets and every spacecraft of the library
/// that has an orbit for the day and is above the horizon; next to it the same as a table, highest first.
fn sky(e: &Explore, site: &Site, buf: &mut Buffer, area: Rect, side: Rect) {
    let inner = panel(buf, area, format!(" sky of {} at {} UTC ", site.name, utc_string(e.clock)));
    let table = (side.width > 0).then(|| panel(buf, side, " above the horizon "));
    let Some(d) = e.dome.as_ref().filter(|d| d.day == day_of(e.clock) && d.site == e.site) else {
        let why = match &e.problem {
            Some((error, hint)) => vec![
                Line::styled(error.clone(), theme::fg(theme::HOT)),
                Line::styled(hint.clone(), theme::fg(theme::CREMA)),
            ],
            None => vec![Line::styled("computing the sky …", theme::muted())],
        };
        let rect = Rect {
            x: inner.x + 2,
            y: inner.y + inner.height / 3,
            width: inner.width.saturating_sub(4),
            height: inner.height / 2,
        };
        return Paragraph::new(why).wrap(Wrap { trim: true }).render(rect, buf);
    };
    let dial = Rect { height: inner.height.saturating_sub(2), ..inner };
    let mut c = Braille::new(dial);
    let fr = dome(&mut c, site);
    c.render(buf);
    dome_compass(buf, dial, &fr);
    let x = (e.clock - d.t0) / COARSE;
    let selected = e.library.get(e.craft).map(|sc| sc.slug.as_str());
    let mut up: Vec<(f64, f64, &super::DomeObject)> =
        d.objects.iter().map(|o| (sample_angle(&o.az, x), sample(&o.el, x), o)).filter(|o| o.1 > 0.0).collect();
    // the selected spacecraft first, then Sun and Moon, the other spacecraft, the planets
    let rank = |o: &super::DomeObject| match o.kind {
        Kind::Craft if Some(o.label.as_str()) == selected => 0,
        Kind::Sun | Kind::Moon => 1,
        Kind::Craft => 2,
        Kind::Planet => 3,
    };
    up.sort_by_key(|o| rank(o.2));
    let look = |o: &super::DomeObject| match o.kind {
        Kind::Sun => ("☼", theme::fg(theme::CREMA)),
        Kind::Moon => ("☾", theme::fg(theme::FOAM)),
        Kind::Planet => ("●", theme::fg(body_color(&o.label))),
        Kind::Craft if Some(o.label.as_str()) == selected => ("✦", theme::strong()),
        Kind::Craft => ("✦", theme::fg(theme::SIGNAL)),
    };
    let mut marks = Marks::new(dial);
    for (az, el, o) in &up {
        let (wx, wy) = dome_xy(*az, *el);
        let ((cx, cy), (glyph, style)) = (fr.cell(wx, wy), look(o));
        let label = if o.kind == Kind::Craft { o.label.to_uppercase() } else { o.label.clone() };
        marks.mark(buf, cx, cy, glyph, style, Some((&fit(&label, 14), style)));
    }
    let craft = d.objects.iter().filter(|o| o.kind == Kind::Craft).count();
    let up_craft = up.iter().filter(|o| o.2.kind == Kind::Craft).count();
    let mut orbits = format!(" up: {up_craft} of {craft} spacecraft with an orbit");
    if d.fetching > 0 {
        orbits += &format!(" · fetching {} more", d.fetching);
    } else if d.missing > 0 {
        orbits += &format!(" · {} have none for this day", d.missing);
    }
    put(buf, inner, 0, i32::from(inner.height) - 2, &fit(&orbits, inner.width as usize), theme::text());
    let legend = " ☼ Sun  ☾ Moon  ● planets  ✦ spacecraft ";
    put(buf, inner, 0, i32::from(inner.height) - 1, &fit(legend, inner.width as usize), theme::muted());
    if let Some(table) = table {
        up.sort_by(|a, b| b.1.total_cmp(&a.1));
        put(buf, table, 0, 0, &format!(" {:<18}{:>8}{:>8}", "", "az", "el"), theme::label());
        for (y, (az, el, o)) in up.iter().enumerate().take(table.height.saturating_sub(1) as usize) {
            let (glyph, style) = look(o);
            put(buf, table, 1, y as i32 + 1, glyph, style);
            let line = format!(
                "{:<16}{:>7.1}°{:>7.1}°",
                fit(&if o.kind == Kind::Craft { o.label.to_uppercase() } else { o.label.clone() }, 15),
                az.to_degrees().rem_euclid(360.0),
                el.to_degrees()
            );
            put(buf, table, 3, y as i32 + 1, &line, theme::text());
        }
    }
}
