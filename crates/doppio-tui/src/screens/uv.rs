//! uv-plane: coverage tracks accumulating in time and the dirty beam they synthesize.
//!
//! The beam is a direct Fourier sum `B(l, m) = sum cos 2 pi (u l + v m)` over every uv point observed so far, on a
//! small grid. It is derived state: [`Beam`] lives in `App` and accumulates incrementally as the clock advances.

use ratatui::buffer::Buffer;
use ratatui::layout::{Constraint, Layout, Rect};
use ratatui::text::{Line, Span};
use ratatui::widgets::{Paragraph, Widget};

use crate::app::App;
use crate::draw::{Braille, Curve, Frame2, heatmap, panel, plot, put, put_centered};
use crate::math::{C, MAS};
use crate::scene::Scene;
use crate::{theme, ui};

/// Half-width of the beam image [mas] for a zoom level.
pub fn fov_mas(zoom: usize) -> f64 {
    [2.0, 4.0, 8.0, 16.0][zoom.min(3)]
}

/// Beam image grid (odd, so that the center pixel is the phase center).
const G: usize = 65;
/// Fine grid for the FWHM measurement, covering +-`FINE` mas.
const GF: usize = 65;
const FINE: f64 = 2.0;
/// Every `STRIDE`-th time sample contributes to the beam (tracks are smooth; this is ample).
const STRIDE: usize = 3;

#[derive(Default)]
pub struct Beam {
    /// Time samples `[0, upto)` are in the sums.
    upto: usize,
    fov: f64,
    img: Vec<f64>,
    fine: Vec<f64>,
    /// Sums of u^2, u v and v^2 [wavelengths^2]: the curvature of the beam at its peak.
    moments: [f64; 3],
    /// Number of uv points summed (conjugates not counted).
    pub n: usize,
}

/// Adds `cos 2 pi (u l + v m)` for one uv point [wavelengths] to a `g` x `g` grid spanning +-`fov` mas.
/// East is to the left, north up. Separable: cos(a + b) = cos a cos b - sin a sin b, with rotation recurrences.
fn accumulate(grid: &mut [f64], g: usize, fov: f64, u: f64, v: f64) {
    let pixel = 2.0 * fov / (g - 1) as f64 / MAS;
    let table = |w: f64| -> Vec<(f64, f64)> {
        // Phase of pixel k: -2 pi w pixel (k - center).
        let step = -std::f64::consts::TAU * w * pixel;
        let (ds, dc) = step.sin_cos();
        let (mut s, mut c) = (-step * ((g - 1) / 2) as f64).sin_cos();
        (0..g)
            .map(|_| {
                let r = (c, s);
                (c, s) = (c * dc - s * ds, s * dc + c * ds);
                r
            })
            .collect()
    };
    let (tu, tv) = (table(u), table(v));
    for (row, (cv, sv)) in grid.chunks_exact_mut(g).zip(tv) {
        for (p, (cu, su)) in row.iter_mut().zip(&tu) {
            *p += cu * cv - su * sv;
        }
    }
}

impl Beam {
    /// Brings the sums up to time sample `i` for a beam image of half-width `fov` mas.
    pub fn update(&mut self, scene: &Scene, i: usize, fov: f64) {
        if fov != self.fov || i + 1 < self.upto || self.img.is_empty() {
            *self = Beam { fov, img: vec![0.0; G * G], fine: vec![0.0; GF * GF], ..Beam::default() };
        }
        let lambda = C / scene.meta.downlink_freq;
        for k in (self.upto..=i.min(scene.time.n.saturating_sub(1))).filter(|k| k % STRIDE == 0) {
            for b in &scene.baselines {
                if scene.observing(b.a, k) && scene.observing(b.b, k) {
                    self.add(b.u[k] / lambda, b.v[k] / lambda);
                }
            }
        }
        self.upto = i + 1;
    }

    /// The beam of the uv points `points` [wavelengths] on an image of half-width `fov` mas.
    pub fn of(points: impl IntoIterator<Item = (f64, f64)>, fov: f64) -> Beam {
        let mut beam = Beam { fov, img: vec![0.0; G * G], fine: vec![0.0; GF * GF], ..Beam::default() };
        points.into_iter().for_each(|(u, v)| beam.add(u, v));
        beam
    }

    fn add(&mut self, u: f64, v: f64) {
        accumulate(&mut self.img, G, self.fov, u, v);
        accumulate(&mut self.fine, GF, FINE, u, v);
        self.moments = [self.moments[0] + u * u, self.moments[1] + u * v, self.moments[2] + v * v];
        self.n += 1;
    }

    /// Normalized beam (peak 1) at image coordinates `x`, `y` in [-1, 1] (right, down), bilinear.
    pub fn at(&self, x: f64, y: f64) -> f64 {
        if self.n == 0 {
            return 0.0;
        }
        let f = |t: f64| ((t + 1.0) / 2.0 * (G - 1) as f64).clamp(0.0, (G - 1) as f64 - 1e-9);
        let (gx, gy) = (f(x), f(y));
        let (ix, iy) = (gx as usize, gy as usize);
        let (fx, fy) = (gx - ix as f64, gy - iy as f64);
        let p = |dx: usize, dy: usize| self.img[(iy + dy) * G + ix + dx];
        let top = p(0, 0) * (1.0 - fx) + p(1, 0) * fx;
        let bottom = p(0, 1) * (1.0 - fx) + p(1, 1) * fx;
        (top * (1.0 - fy) + bottom * fy) / self.n as f64
    }

    /// Major and minor FWHM [mas] and position angle [deg, north through east] of the main lobe: from the second
    /// moments of its half-power region on the fine grid or, while the lobe is wider than that grid, from the
    /// Gaussian with the curvature of the beam at its peak. `None` if the coverage does not localize the source.
    pub fn fwhm(&self) -> Option<(f64, f64, f64)> {
        // Symmetric 2 x 2 matrix (xx, xy, yy) -> (larger eigenvalue, smaller, angle of the larger one's axis).
        let eigen = |xx: f64, xy: f64, yy: f64| {
            let (mean, d) = ((xx + yy) / 2.0, (((xx - yy) / 2.0).powi(2) + xy * xy).sqrt());
            (mean + d, mean - d, 0.5 * (2.0 * xy).atan2(xx - yy))
        };
        let fold = |pa: f64| (pa.to_degrees() + 90.0).rem_euclid(180.0) - 90.0;
        if let Some(region) = self.half_power_region() {
            // Covariance of a uniform ellipse is (semi-axis)^2 / 4; each pixel adds its own 1/12.
            let n = region.len() as f64;
            let m = |f: fn(&(f64, f64)) -> f64| region.iter().map(f).sum::<f64>() / n;
            let (major, minor, theta) =
                eigen(m(|p| p.0 * p.0) + 1.0 / 12.0, m(|p| p.0 * p.1), m(|p| p.1 * p.1) + 1.0 / 12.0);
            let pixel = 2.0 * FINE / (GF - 1) as f64;
            // The grid runs right and down; east is left and north is up.
            return Some((
                4.0 * major.sqrt() * pixel,
                4.0 * minor.max(0.0).sqrt() * pixel,
                fold((-theta.cos()).atan2(-theta.sin())),
            ));
        }
        // B = 1 - 2 pi^2 x.M.x near the peak, with M the mean of (u, v)(u, v)^T: as a Gaussian, the FWHM along an
        // eigenvector of M is sqrt(2 ln 2) / (pi sqrt(eigenvalue)). The beam is long where the coverage is short.
        let n = self.n.max(1) as f64;
        let (long, short, theta) = eigen(self.moments[0] / n, self.moments[1] / n, self.moments[2] / n);
        let width =
            |eigenvalue: f64| (2.0 * std::f64::consts::LN_2).sqrt() / (std::f64::consts::PI * eigenvalue.sqrt()) * MAS;
        // `theta` is the angle of the long uv axis from u (east) toward v (north); the major axis is across it.
        (short > 1e-9 * long && long > 0.0).then(|| (width(short), width(long), fold(-theta)))
    }

    /// Pixels (right, down, from the center) of the connected half-power region around the peak on the fine grid;
    /// `None` if it reaches the edge of the grid.
    fn half_power_region(&self) -> Option<Vec<(f64, f64)>> {
        let half = 0.5 * self.n as f64;
        let c = (GF - 1) / 2;
        let (mut seen, mut stack, mut region) = (vec![false; GF * GF], vec![(c, c)], vec![]);
        while let Some((x, y)) = stack.pop() {
            if self.n == 0 || seen[y * GF + x] || self.fine[y * GF + x] < half {
                continue;
            }
            if x == 0 || y == 0 || x == GF - 1 || y == GF - 1 {
                return None;
            }
            seen[y * GF + x] = true;
            region.push((x as f64 - c as f64, y as f64 - c as f64));
            stack.extend([(x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)]);
        }
        (!region.is_empty()).then_some(region)
    }

    /// Highest sidelobe as a fraction of the peak: the largest value of the image further than `radius` mas from
    /// the center.
    fn sidelobe(&self, radius: f64) -> f64 {
        let pixel = 2.0 * self.fov / (G - 1) as f64;
        let c = ((G - 1) / 2) as f64;
        let far = |k: usize| ((k % G) as f64 - c).hypot((k / G) as f64 - c) * pixel > radius;
        self.img.iter().enumerate().filter(|(k, _)| far(*k)).map(|(_, v)| v / self.n.max(1) as f64).fold(0.0, f64::max)
    }
}

pub fn view(app: &App, buf: &mut Buffer, area: Rect) {
    let s = &app.scene;
    let (i, lambda) = (app.i(), C / s.meta.downlink_freq);
    let (main, side) = ui::with_side(app, area, 36, 76);
    let [left, right] = Layout::horizontal([Constraint::Fill(1), Constraint::Fill(1)]).areas(main);
    let on = |k: usize, a: usize, b: usize| s.observing(a, k) && s.observing(b, k);
    let selected = s.baseline(app.reference, app.sel).map(|(b, _)| b);
    let only_ref = app.mode() == 1;

    // --- coverage --------------------------------------------------------------------------------------------
    // The frame holds the longest projected baseline of the whole window, so it does not breathe with time.
    let longest = s
        .baselines
        .iter()
        .flat_map(|b| (0..s.time.n).filter(|&k| on(k, b.a, b.b)).map(|k| b.u[k].hypot(b.v[k])))
        .fold(1.0, f64::max);
    let half = longest / lambda * 1.04;
    let title = format!(" uv coverage · ±{:.0} Mλ{} ", half / 1e6, if only_ref { " · reference only" } else { "" });
    let inner = panel(buf, left, title);
    let mut c = Braille::new(inner);
    let fr = Frame2::fit(&c, 0.0, 0.0, half);
    let (ox, oy) = fr.to(0.0, 0.0);
    let (w, h) = c.size();
    c.line(0.0, oy, w, oy, theme::BORDER, 0, 4);
    c.line(ox, 0.0, ox, h, theme::BORDER, 0, 4);
    for r in [100e6, 200e6, 300e6] {
        c.circle(ox, oy, r * fr.scale, theme::BORDER, 0, 5);
    }
    let (mut now, mut points) = (0, 0);
    for (bi, b) in s.baselines.iter().enumerate() {
        if only_ref && b.a != app.reference && b.b != app.reference {
            continue;
        }
        for k in (0..=i).filter(|&k| on(k, b.a, b.b)) {
            let (u, v) = (b.u[k] / lambda, b.v[k] / lambda);
            // Tracks brighten with time, and the newest points glow: this is where the array samples right now.
            let age = (i - k) as f64 / (i + 1) as f64;
            let (color, prio) = if i - k < 4 {
                (theme::FOAM, 7)
            } else if Some(bi) == selected {
                (theme::CREMA, 6)
            } else {
                (
                    theme::lerp(theme::SIGNAL, theme::lerp(theme::SIGNAL_DIM, theme::PANEL, 0.4), age),
                    5 - (age * 5.0) as u8,
                )
            };
            for sign in [1.0, -1.0] {
                let (px, py) = fr.to(sign * u, sign * v);
                c.dot(px, py, color, prio);
            }
            points += 2;
        }
        // (at the cursor, as on Mission: the tracks above take the whole step around a sample)
        now += usize::from(s.on_target_at(b.a, app.t) && s.on_target_at(b.b, app.t));
    }
    c.render(buf);
    put(buf, inner, i32::from(inner.width) - 2, i32::from(inner.height) / 2 - 1, "u", theme::muted());
    put(buf, inner, i32::from(inner.width) / 2 + 1, 0, "v", theme::muted());
    let foot = if inner.width >= 44 {
        format!("{now} baselines on target · {points} uv points")
    } else {
        format!("{now} bl · {points} pts")
    };
    put(buf, inner, 1, i32::from(inner.height) - 1, &foot, theme::muted());

    // --- dirty beam ------------------------------------------------------------------------------------------
    let fov = fov_mas(app.zoom());
    let fwhm = app.beam.fwhm();
    let inner = panel(buf, right, format!(" dirty beam · ±{fov:.0} mas · N ↑ E ← "));
    let px = inner.width.min(inner.height.saturating_sub(1) * 2);
    // Rows the square image leaves free go to two cuts through the peak; otherwise the image is centered.
    let spare = inner.height.saturating_sub(1 + px / 2);
    let cuts = if app.beam.n > 0 && spare >= 6 { spare.min(14) } else { 0 };
    let img = Rect { x: inner.x + (inner.width - px) / 2, y: inner.y + (spare - cuts) / 2, width: px, height: px / 2 };
    if app.beam.n == 0 {
        put_centered(
            buf,
            inner,
            i32::from(inner.width) / 2,
            i32::from(inner.height) / 2,
            "no baseline on target yet",
            theme::muted(),
        );
    } else {
        heatmap(buf, img, |x, y, nx, ny| {
            let f = |p: usize, n: usize| (p as f64 + 0.5) / n as f64 * 2.0 - 1.0;
            theme::beam(app.beam.at(f(x, nx), f(y, ny)))
        });
    }
    if cuts > 0 {
        let rect = Rect { y: img.bottom() + 1, height: cuts - 2, ..img };
        let mid = (G - 1) / 2;
        let n = app.beam.n as f64;
        let east_west: Vec<f64> = (0..G).map(|k| app.beam.img[mid * G + k] / n).collect();
        let north_south: Vec<f64> = (0..G).map(|k| app.beam.img[k * G + mid] / n).collect();
        let curves = [
            Curve { y: &north_south, live: None, color: theme::SIGNAL },
            Curve { y: &east_west, live: None, color: theme::CREMA },
        ];
        plot(buf, rect, &curves, (0.0, (G - 1) as f64), mid as f64);
        let row = i32::from(img.bottom() - inner.y);
        let x0 = i32::from(img.x - inner.x);
        let mut x = x0 + put(buf, inner, x0, row, "━ E–W ", theme::fg(theme::CREMA)) as i32;
        x += put(buf, inner, x, row, "━ N–S ", theme::fg(theme::SIGNAL)) as i32;
        put(buf, inner, x, row, "cuts through the peak", theme::muted());
        let axis = row + i32::from(cuts) - 1;
        put(buf, inner, x0, axis, &format!("−{fov:.0}"), theme::muted());
        put_centered(buf, inner, x0 + i32::from(px) / 2, axis, "0", theme::muted());
        put(buf, inner, x0 + i32::from(px) - 6, axis, &format!("+{fov:.0} mas"), theme::muted());
    }
    let foot = match fwhm {
        Some((a, b, pa)) => format!("FWHM {a:.2} × {b:.2} mas  PA {pa:.0}°"),
        None => "one direction only: no beam yet".into(),
    };
    put_centered(buf, inner, i32::from(inner.width) / 2, i32::from(inner.height) - 1, &foot, theme::fg(theme::CREMA));

    // --- numbers ---------------------------------------------------------------------------------------------
    if side.width > 0 {
        let inner = panel(buf, side, " synthesis ");
        let kv = |k: &str, v: String| {
            Line::from(vec![Span::styled(format!(" {k:<10}"), theme::label()), Span::styled(v, theme::text())])
        };
        let mut lines = vec![
            kv("carrier", format!("{:.3} GHz", s.meta.downlink_freq / 1e9)),
            kv("λ", format!("{:.2} cm", lambda * 100.0)),
            kv("longest", format!("{:.0} km = {:.0} Mλ", longest / 1e3, longest / lambda / 1e6)),
            kv("λ / B", format!("{:.2} mas", lambda / longest * MAS)),
            Line::raw(""),
            kv("on target", format!("{now} of {} baselines", s.baselines.len())),
            kv("uv points", format!("{points}")),
            kv("summed", format!("{} (every {STRIDE}rd sample)", app.beam.n)),
        ];
        if let Some((a, b, pa)) = fwhm {
            lines.extend([
                kv("beam", format!("{a:.2} × {b:.2} mas @ {pa:.0}°")),
                kv("sidelobes", format!("up to {:.0} % of the peak", 100.0 * app.beam.sidelobe(a))),
            ]);
        }
        if let Some(bi) = selected {
            let b = &s.baselines[bi];
            let (u, v, w) = (b.u[i], b.v[i], b.w[i]);
            let name = format!("{}–{}", s.stations[app.reference].code, s.stations[app.sel].code);
            lines.extend([
                Line::raw(""),
                Line::from(vec![
                    Span::styled(format!(" {name}"), theme::fg(theme::CREMA)),
                    Span::styled("  ↑↓ select, r swap", theme::muted()),
                ]),
                kv("u, v", format!("{:.0}, {:.0} km", u / 1e3, v / 1e3)),
                kv("w", format!("{:.0} km", w / 1e3)),
                kv("|uv|", format!("{:.1} Mλ", u.hypot(v) / lambda / 1e6)),
                kv("fringe", format!("{:.2} mas", lambda / u.hypot(v).max(1.0) * MAS)),
                kv(
                    "state",
                    if on(i, b.a, b.b) { "both observing".into() } else { "not observing together".to_string() },
                ),
            ]);
        }
        Paragraph::new(lines).render(inner, buf);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One east-west baseline of 1e8 wavelengths gives fringes of 1/u = 2.06 mas along RA; a second, crossed one
    /// of the same length localizes the lobe in both axes.
    #[test]
    fn beam_of_known_baselines() {
        let mut b = Beam { fov: 8.0, img: vec![0.0; G * G], fine: vec![0.0; GF * GF], ..Beam::default() };
        accumulate(&mut b.img, G, 8.0, 1e8, 0.0);
        b.n = 1;
        assert!((b.at(0.0, 0.0) - 1.0).abs() < 1e-9, "peak at the phase center");
        let fringe = 1.0 / 1e8 * MAS; // 2.06 mas
        assert!((b.at(fringe / 8.0, 0.3) - 1.0).abs() < 0.1, "one fringe period east is again a crest");
        assert!((b.at(fringe / 16.0, -0.5) + 1.0).abs() < 0.1, "half a period is a trough, at any declination");
        assert!(b.fwhm().is_none(), "a single baseline does not localize the source");
        for (u, v) in [(1e8, 0.0), (0.0, 1e8), (7e7, 7e7), (7e7, -7e7)] {
            accumulate(&mut b.fine, GF, FINE, u, v);
        }
        b.n = 4;
        let (major, minor, _) = b.fwhm().unwrap();
        assert!((0.5..1.5).contains(&minor) && major / minor < 1.3, "round lobe near lambda/B: {major} x {minor}");
        // Without a usable half-power region the curvature at the peak answers: 0.375 / rms(u) = 1.10 mas.
        b.fine.fill(0.0);
        b.moments = [1.98e16, 0.0, 1.98e16];
        let (major, minor, _) = b.fwhm().unwrap();
        assert!((major - 1.098).abs() < 0.01 && (minor - 1.098).abs() < 0.01, "{major} x {minor}");
    }

    /// On the demo scene the quoted main lobe is the one a direct Fourier sum has, and it is of the order of
    /// lambda / B for the longest projected baseline.
    #[test]
    fn beam_of_the_demo_scene() {
        let s = Scene::demo();
        let mut beam = Beam::default();
        beam.update(&s, s.time.n - 1, 4.0);
        let (major, minor, pa) = beam.fwhm().unwrap();
        let lambda = C / s.meta.downlink_freq;
        let on = |k: usize, a: usize, b: usize| s.observing(a, k) && s.observing(b, k);
        let uv: Vec<(f64, f64)> = s
            .baselines
            .iter()
            .flat_map(|b| (0..s.time.n).step_by(STRIDE).filter(|&k| on(k, b.a, b.b)).map(|k| (b.u[k], b.v[k])))
            .map(|(u, v)| (u / lambda, v / lambda))
            .collect();
        assert_eq!(uv.len(), beam.n);
        let resolution = MAS / uv.iter().map(|p| p.0.hypot(p.1)).fold(0.0, f64::max);
        assert!(minor > 0.7 * resolution && major < 2.0 * resolution, "{major} x {minor} against {resolution} mas");
        // Full width at half power along position angle `pa` [deg], by direct summation in steps of 5 uas.
        let width = |pa: f64| {
            let (east, north) = (pa.to_radians().sin() / MAS, pa.to_radians().cos() / MAS);
            let b = |r: f64| {
                uv.iter().map(|(u, v)| (std::f64::consts::TAU * r * (u * east + v * north)).cos()).sum::<f64>()
                    / uv.len() as f64
            };
            2.0 * (1..).map(|k| f64::from(k) * 0.005).find(|r| b(*r) < 0.5).unwrap()
        };
        assert!((width(pa) / major - 1.0).abs() < 0.15, "major {major} against {}", width(pa));
        assert!((width(pa + 90.0) / minor - 1.0).abs() < 0.15, "minor {minor} against {}", width(pa + 90.0));
    }
}
