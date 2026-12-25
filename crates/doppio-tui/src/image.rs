//! Inspection of a calibrated field. The point fit always uses the input
//! visibilities, even when the image uses a model or phase self-calibration.
use std::cell::Cell;
use std::path::Path;

use crossterm::event::KeyCode;
use doppio::doppio_image::{Algorithm, DirtyImage, ImageOptions, MAS, PositionFit};
use doppio::doppio_io::text::{format_dec_vex, format_ra_vex};
use doppio::doppio_io::uvfits::Standing;
use doppio::image::{self, FitOptions, ReconstructionRequest, Selection, VisInfo};
use ratatui::buffer::Buffer;
use ratatui::layout::Rect;
use ratatui::style::{Color, Style};
use ratatui::widgets::{Block, Widget};

use crate::draw::{fit, heatmap, panel, put, put_centered};
use crate::theme::{self, BG, CARAMEL, CREMA, FOAM, GOOD, HOT, PANEL, SIGNAL, SIGNAL_DIM};

/// Image products can contain unpublished observations. Set permissions at
/// creation time and refuse to replace a file or follow an existing symlink.
pub fn create_snapshot(path: &Path) -> std::io::Result<std::fs::File> {
    let mut options = std::fs::OpenOptions::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.mode(0o600);
    }
    options.write(true).create_new(true).open(path)
}

pub struct View {
    info: VisInfo,
    samples: usize,
    image: DirtyImage,
    original: Option<Vec<f64>>,
    position: Option<PositionFit>,
    warnings: Vec<String>,
    /// What the phase referencing that wrote the file said against a position fitted to it.
    standing: Option<Standing>,
    selected: usize,
    cursor: [usize; 2],
    zoom: usize,
    linear: bool,
    notes: bool,
    /// First line shown of the notes; the renderer holds it inside the text.
    scroll: Cell<usize>,
}

struct Plane<'a> {
    title: &'static str,
    unit: &'static str,
    data: &'a [f64],
}

impl View {
    pub fn open(
        path: &Path,
        selection: &Selection,
        options: &ImageOptions,
        request: ReconstructionRequest<'_>,
    ) -> anyhow::Result<Self> {
        let (vis, info) = image::read_visibilities(path, selection)?;
        let (image, _) = image::make_image(&vis, Some(&info), options, request)?;
        let (position, original, mut warnings) = match image::locate(&vis, options, &FitOptions::default()) {
            Ok((dirty, position)) => {
                let warnings = image::position_warnings(Some(&info), &position);
                (Some(position), image.reconstruction.is_some().then_some(dirty.image), warnings)
            }
            Err(e) => {
                let mut warnings = info.warnings.clone();
                warnings.push(format!("Position unavailable. {e}"));
                let original =
                    if image.reconstruction.is_some() { Some(image::dirty_image(&vis, options)?.image) } else { None };
                (None, original, warnings)
            }
        };
        let mut made: Vec<_> = image::reconstruction_warnings(&image).into_iter().map(str::to_owned).collect();
        // The library warns of an unfinished RML; say the same of CLEAN unless it already does.
        if let Some(sky) = &image.reconstruction
            && sky.algorithm == Algorithm::Clean
            && !sky.converged
            && !made
                .iter()
                .any(|w| w.contains("stopped at its cap") || w.contains("iteration") || w.contains("converge"))
        {
            made.push(format!(
                "CLEAN stopped at its cap of {} iterations with signal above the threshold left in the residual.",
                sky.iterations
            ));
        }
        warnings.splice(..0, made);
        let standing = Standing::read(&mut std::fs::File::open(path)?)?;
        if let Some(warning) = standing.as_ref().map(Standing::warning).filter(|w| !warnings.contains(w)) {
            warnings.insert(0, warning);
        }
        let cursor = [image.n / 2; 2];
        Ok(Self {
            info,
            samples: vis.len(),
            image,
            original,
            position,
            warnings,
            standing,
            selected: 0,
            cursor,
            zoom: 0,
            linear: false,
            notes: false,
            scroll: Cell::new(0),
        })
    }

    /// The calibrator every offset and coordinate here hangs on, or that the file names none.
    fn reference(&self) -> String {
        match &self.info.calibrator {
            Some(c) => format!("calibrator {}", safe(&c.name)),
            None => "reference not recorded".into(),
        }
    }

    fn ambiguous(&self) -> bool {
        self.position.as_ref().and_then(|p| p.lobes.as_ref()).is_some_and(|s| s.ambiguous)
    }

    /// One line that counts every warning and names the ones that decide what a position is worth.
    fn caveats(&self) -> Option<String> {
        let first = self.warnings.first()?;
        let sky = self.image.reconstruction.as_ref();
        let said = |status| self.standing.as_ref().is_some_and(|s| s.status == status);
        let named: Vec<_> = [
            (said(Standing::WITHHELD), "NO POSITION from phaseref"),
            (said(Standing::DISTRUST), "DO NOT TRUST the position"),
            (said(Standing::UNCHECKED), "turns not checked"),
            (self.position.is_none(), "no position"),
            (self.ambiguous(), "ambiguous position"),
            (sky.is_some_and(|s| !s.phases.is_empty()), "registration lost"),
            (sky.is_some_and(|s| !s.converged), "at cap"),
        ]
        .into_iter()
        .filter_map(|(holds, name)| holds.then_some(name))
        .collect();
        let count = self.warnings.len();
        let plural = if count == 1 { "" } else { "s" };
        let key = if self.notes { "w closes" } else { "w to read" };
        let what = if named.is_empty() { safe(first) } else { named.join(", ") };
        Some(format!(" {count} warning{plural}, {key}: {what} "))
    }

    fn planes(&self) -> Vec<Plane<'_>> {
        let mut out = Vec::with_capacity(5);
        if let Some(sky) = &self.image.reconstruction {
            out.extend([
                Plane { title: "RESTORED", unit: "Jy/beam", data: &self.image.image },
                Plane { title: "RESIDUAL", unit: "Jy/beam", data: &sky.residual },
                Plane { title: "MODEL", unit: "Jy/pixel", data: &sky.model },
            ]);
        }
        out.push(Plane {
            title: "DIRTY",
            unit: "Jy/beam",
            data: self.original.as_deref().unwrap_or(&self.image.image),
        });
        out.push(Plane { title: "DIRTY BEAM", unit: "relative", data: &self.image.beam });
        out
    }

    /// A bounded snapshot of visible data only. The assistant never needs
    /// a path to the observation, write access or access to a running UI.
    pub fn export_view(&self, path: &Path) -> anyhow::Result<()> {
        use serde_json::json;
        use std::io::Write;
        let map = &self.image;
        anyhow::ensure!(map.n <= 512, "--export-view supports up to 512 pixels per side");
        let mut stats = json!({
            "peak":map.peak.value, "rms":map.rms, "algorithm":"dirty",
            "beam":map.restoring.map(|b|[b.major/MAS,b.minor/MAS,b.pa.to_degrees()]),
        });
        if let Some(sky) = &map.reconstruction {
            stats["algorithm"] = json!(sky.algorithm.name());
            stats["iterations"] = json!(sky.iterations);
            stats["converged"] = json!(sky.converged);
            stats["self_cal"] = json!(!sky.phases.is_empty());
            stats["model_flux"] = json!(sky.model.iter().sum::<f64>());
            stats["residual_rms"] = json!(sky.residual_rms);
        }
        let position = self.position.as_ref().map(|p| {
            let (ra, dec) = image::sky_position(self.info.ra, self.info.dec, p.offset[0], p.offset[1]);
            json!({
                "ra":format_ra_vex(ra,7),"dec":format_dec_vex(dec,6),"frame":safe(&self.info.frame),
                "east_mas":p.offset[0]/MAS,"north_mas":p.offset[1]/MAS,
                "fisher_mas":p.fisher.sigma.map(|v|v/MAS),
                "bootstrap_mas":p.bootstrap.map(|b|b.sigma.map(|v|v/MAS)),
                "flux":p.flux,"chi2_reduced":p.chi2_reduced,
                "ambiguous":p.lobes.as_ref().is_some_and(|s|s.ambiguous)
            })
        });
        let relative_to = self.info.calibrator.as_ref().map(|c| {
            json!({
                "name":safe(&c.name),"ra":format_ra_vex(c.ra,7),"dec":format_dec_vex(c.dec,6),
                "frame":if c.equinox.trim().is_empty() { "frame not stated".into() } else { safe(c.equinox.trim()) },
            })
        });
        let mut summary = json!({
            "schema":"doppio.image.v1","source":safe(&self.info.source),
            "epoch":self.info.epoch.to_string(),"npix":map.n,"cell_mas":map.cell/MAS,
            "visibilities":self.samples,"scans":self.info.scans,"antennas":self.info.antennas.len(),
            "frequency_ghz":0.5e-9*(self.info.frequency[0]+self.info.frequency[1]),
            "map":stats, "relative_to":relative_to, "fit":position,"warnings":self.warnings,"planes":{}
        });
        for plane in self.planes() {
            let pixels: Vec<_> = plane.data.iter().map(|&v| v as f32).collect();
            anyhow::ensure!(pixels.iter().all(|v| v.is_finite()), "image plane exceeds the single precision range");
            summary["planes"][plane.title] = json!(pixels);
        }
        let mut out = std::io::BufWriter::new(create_snapshot(path)?);
        serde_json::to_writer(&mut out, &summary)?;
        out.flush()?;
        Ok(())
    }

    pub fn arrange(&mut self, mode: usize, zoom: usize, notes: bool) {
        self.selected = mode % self.planes().len();
        self.zoom = zoom.min((self.image.n / 8).ilog2() as usize);
        self.notes = notes;
    }

    /// Returns false to leave the screen.
    pub fn key(&mut self, key: KeyCode) -> bool {
        let n = self.image.n;
        let count = self.planes().len();
        let max_zoom = (n / 8).ilog2() as usize;
        match key {
            KeyCode::Char('q') | KeyCode::Esc => return false,
            KeyCode::Tab | KeyCode::Char('v') => self.selected = (self.selected + 1) % count,
            KeyCode::Char(c @ '1'..='5') if (c as usize - '1' as usize) < count => {
                self.selected = c as usize - '1' as usize
            }
            KeyCode::Left => self.cursor[0] = self.cursor[0].saturating_sub(1),
            KeyCode::Right => self.cursor[0] = (self.cursor[0] + 1).min(n - 1),
            KeyCode::Up => self.cursor[1] = (self.cursor[1] + 1).min(n - 1),
            KeyCode::Down => self.cursor[1] = self.cursor[1].saturating_sub(1),
            KeyCode::Char('z') => self.zoom = (self.zoom + 1) % (max_zoom + 1),
            KeyCode::Char('+' | '=') => self.zoom = (self.zoom + 1).min(max_zoom),
            KeyCode::Char('-') => self.zoom = self.zoom.saturating_sub(1),
            KeyCode::Char('l') => self.linear = !self.linear,
            KeyCode::Char('?' | 'w') => {
                self.notes = !self.notes;
                self.scroll.set(0);
            }
            KeyCode::Char('j') | KeyCode::PageDown if self.notes => self.scroll.set(self.scroll.get() + 1),
            KeyCode::Char('k') | KeyCode::PageUp if self.notes => self.scroll.set(self.scroll.get().saturating_sub(1)),
            KeyCode::Char('p') => {
                let plane = &self.planes()[self.selected];
                let i = plane
                    .data
                    .iter()
                    .enumerate()
                    .max_by(|(_, a), (_, b)| a.abs().total_cmp(&b.abs()))
                    .map_or(0, |(i, _)| i);
                self.cursor = [i % n, i / n];
            }
            KeyCode::Char('r') => {
                self.cursor = [n / 2; 2];
                self.zoom = 0;
                self.linear = false;
            }
            _ => {}
        }
        true
    }

    pub fn render(&self, buf: &mut Buffer, area: Rect) {
        Block::default().style(Style::new().bg(BG)).render(area, buf);
        let (w, h) = (area.width, area.height);
        if w < 64 || h < 18 {
            put(buf, area, 0, 0, "Image view needs 64 x 18", theme::strong());
            if !self.warnings.is_empty() {
                put(buf, area, 0, 1, &format!("{} warnings not shown", self.warnings.len()), theme::fg(HOT));
            }
            return;
        }
        let title = if w < 118 {
            format!(" CREMA / IMAGE    {}    {}    {} vis", safe(&self.info.source), self.info.format, self.samples)
        } else {
            format!(
                "  CREMA   /   IMAGE      {}    ·    {}    ·    {:.3}–{:.3} GHz    ·    {} antennas    ·    {} vis    ·    {} scans",
                safe(&self.info.source),
                self.info.format,
                self.info.frequency[0] * 1e-9,
                self.info.frequency[1] * 1e-9,
                self.info.antennas.len(),
                self.samples,
                self.info.scans
            )
        };
        put(buf, area, 0, 0, &title, theme::strong().bg(PANEL));
        let planes = self.planes();
        let selected = &planes[self.selected];
        let mut col = 1;
        for (i, p) in planes.iter().enumerate() {
            let style = if i == self.selected { theme::strong().fg(BG).bg(CREMA) } else { theme::muted() };
            col += put(buf, area, col, 2, &format!(" {} {} ", i + 1, p.title), style) as i32 + 1;
        }
        let side = (h - 9).min((w - 36) / 2);
        let left = Rect::new(area.x + 1, area.y + 4, side * 2 + 2, side + 2);
        let field = (self.image.n >> self.zoom) as f64 * self.image.cell / MAS;
        let label = format!(" {} · {:.2} mas · {}x ", selected.title, field, 1 << self.zoom);
        let canvas = panel(buf, left, label);
        let stretch = if self.linear { 0. } else { 500. };
        self.map(buf, canvas, selected, stretch);
        let right = Rect::new(left.right() + 1, area.y + 4, area.right() - left.right() - 2, h - 7);
        self.details(buf, right);
        let [x, y] = self.cursor;
        let (l, m) = self.image.offset(x as f64, y as f64);
        let sample = selected.data[y * self.image.n + x];
        let readout =
            format!(" E {:+.3}   N {:+.3} mas    {:+.6} {} ", l / MAS + 0., m / MAS + 0., sample, selected.unit);
        if side >= 36 {
            let bar = Rect::new(area.x + side * 2 - 23, area.y + h - 3, 22, 1);
            heatmap(buf, bar, |x, _, width, _| signal(2. * x as f64 / (width - 1) as f64 - 1.));
            put(buf, area, i32::from(side * 2) - 25, i32::from(h - 3), "−", theme::fg(SIGNAL));
            put(buf, area, i32::from(side * 2), i32::from(h - 3), "+", theme::fg(CREMA));
        }
        put(buf, area, 1, i32::from(h - 3), &readout, theme::fg(SIGNAL));
        if let Some(line) = self.caveats() {
            put(buf, area, 1, i32::from(h) - 2, &fit(&line, usize::from(w) - 2), theme::strong().fg(BG).bg(HOT));
        }
        let keys = if w < 100 {
            " Tab plane  arrows pan  +/- zoom  p peak  ? notes  q quit"
        } else {
            " TAB plane   arrows pan   +/- zoom   p peak   l scale   r reset   ? notes   q quit"
        };
        put(buf, area, 1, i32::from(h) - 1, keys, theme::fg(CREMA).bg(PANEL));
    }

    fn map(&self, buf: &mut Buffer, area: Rect, plane: &Plane<'_>, stretch: f64) {
        let n = self.image.n;
        let span = n >> self.zoom;
        let peak = plane.data.iter().map(|v| v.abs()).fold(f64::MIN_POSITIVE, f64::max);
        let [cx, cy] = self.cursor;
        heatmap(buf, area, |px, py, nx, ny| {
            // Each screen pixel gets the strongest signed sample in its bin.
            // Index y from the bottom to preserve north up on screen.
            let range = |pixel: usize, size: usize, center: usize| {
                let begin = pixel * span / size;
                let end = ((pixel + 1) * span / size).max(begin + 1);
                let index = |p: usize| (p + center).saturating_sub(span / 2).min(n);
                index(begin)..index(end)
            };
            let mut value: f64 = 0.;
            for y in range(ny - 1 - py, ny, cy) {
                for x in range(px, nx, cx) {
                    let f = plane.data[y * n + x];
                    if f.abs() > value.abs() {
                        value = f;
                    }
                }
            }
            let ratio = value / peak;
            signal(if stretch == 0. { ratio } else { (ratio * stretch).asinh() / stretch.asinh() })
        });
        if area.width >= 58 {
            let x = area.x + area.width / 2;
            buf[(x, area.y - 1)].set_char('▼').set_fg(SIGNAL);
            buf[(x, area.bottom())].set_char('▲').set_fg(SIGNAL);
        }
        buf[(area.x - 1, area.y + area.height / 2)].set_char('▶').set_fg(SIGNAL);
        buf[(area.right(), area.y + area.height / 2)].set_char('◀').set_fg(SIGNAL);
        put(buf, area, 1, 0, "← E   N ↑", theme::fg(FOAM).bg(BG));
        let scale = if self.linear { "linear" } else { "asinh" };
        put(buf, area, i32::from(area.width) - 7, 0, scale, theme::fg(CREMA).bg(BG));
    }

    fn details(&self, buf: &mut Buffer, area: Rect) {
        if self.notes {
            let a = panel(buf, area, " Warnings and notes · w closes ");
            let mut text = String::new();
            for warning in &self.warnings {
                text.push_str(&format!("! {}\n\n", safe(warning)));
            }
            text.push_str(&format!("Positions and offsets are relative to: {}.\n\n", self.reference()));
            text.push_str(
                "The cyan edge markers locate the sample. Arrows move it one pixel. Press p for the strongest absolute signal and r to reset. Colors show the strongest signal per bin. Positive samples are gold and negative samples blue.\n\nThe point fit uses the original visibility phases. Its statistical errors omit reference coordinates, structure and propagation effects.",
            );
            let lines = wrap(&text, usize::from(a.width));
            let rows = usize::from(a.height);
            let first = self.scroll.get().min(lines.len().saturating_sub(rows));
            self.scroll.set(first);
            for (y, line) in lines.iter().skip(first).take(rows).enumerate() {
                put(buf, a, 0, y as i32, line, theme::text());
            }
            if lines.len() > rows {
                let hint = format!(" j/k scroll · lines {}-{} of {} ", first + 1, first + rows, lines.len());
                put(buf, area, 2, i32::from(area.height) - 1, &hint, theme::fg(HOT).bg(PANEL));
            }
            return;
        }
        let map = &self.image;
        let first_height = if area.height >= 27 { 11 } else { 5 };
        let a = panel(buf, Rect { height: first_height, ..area }, " Map · Stokes I ");
        let row = |buf: &mut Buffer, a: Rect, y: i32, label: &str, value: String, color: Color| {
            put(buf, a, 1, y, label, theme::muted());
            put(buf, a, 13, y, &value, theme::fg(color));
        };
        // What qualifies the map or the position comes before what describes it where rows are few.
        let mut rows = vec![("Peak", format!("{:.5} Jy/beam", map.peak.value), FOAM)];
        rows.push(("Image rms", format!("{:.4} mJy/beam", map.rms * 1e3), CREMA));
        rows.push(("Cell", format!("{:.4} mas   {}² px", map.cell / MAS, map.n), FOAM));
        if let Some(b) = map.restoring {
            let beam = format!("{:.3} × {:.3} mas   PA {:+.1}°", b.major / MAS, b.minor / MAS, b.pa.to_degrees());
            rows.push(("Beam", beam, FOAM));
        }
        rows.push(("Weighting", format!("{}    {}", map.weighting, map.method), FOAM));
        if let Some(sky) = &map.reconstruction {
            let short = a.height < 9;
            let (state, color) = if sky.converged { ("converged", GOOD) } else { ("at cap", HOT) };
            let method = format!("{}   {} steps   {state}", sky.algorithm.name().to_uppercase(), sky.iterations);
            let at = if short && !sky.converged { 1 } else { rows.len() };
            rows.insert(at, ("Method", method, color));
            rows.push(("Model", format!("{:.5} Jy", sky.model.iter().sum::<f64>()), FOAM));
            rows.push(("Residual", format!("{:.4} mJy/beam rms", sky.residual_rms * 1e3), FOAM));
            if !sky.phases.is_empty() {
                let at = if short { 1 } else { rows.len() };
                rows.insert(at, ("Self-cal", "Registration lost".into(), HOT));
            }
        }
        for (y, (label, value, color)) in rows.into_iter().enumerate() {
            row(buf, a, y as i32, label, value, color);
        }
        if a.width >= 66 && a.height >= 9 {
            let psf = Rect::new(a.right() - 18, a.y, 16, 8);
            heatmap(buf, psf, |x, y, _, _| {
                let sample = |i: usize| if map.n >= 16 { map.n / 2 + i - 8 } else { i * map.n / 16 };
                theme::beam(map.beam[sample(15 - y) * map.n + sample(x)])
            });
            put_centered(buf, a, i32::from(a.width) - 10, 8, "PSF · core", theme::fg(CREMA));
        }
        let avail = area.height - first_height;
        let fit_height = avail.min(14);
        let fit_area = Rect::new(area.x, area.y + first_height, area.width, fit_height);
        let a = panel(buf, fit_area, " Point fit · original visibilities ");
        let known = if self.info.calibrator.is_some() { FOAM } else { HOT };
        let relative = ("Relative to", fit(&self.reference(), usize::from(a.width).saturating_sub(14)), known);
        if let Some(p) = &self.position {
            let (ra, dec) = image::sky_position(self.info.ra, self.info.dec, p.offset[0], p.offset[1]);
            let pair = |s: [f64; 2]| format!("{:.5}   {:.5} mas", s[0] / MAS, s[1] / MAS);
            let (y, m, d) = self.info.epoch.ymd();
            let mut rows = vec![
                ("East", format!("{:+.6} mas", p.offset[0] / MAS), SIGNAL),
                ("North", format!("{:+.6} mas", p.offset[1] / MAS), SIGNAL),
                relative,
                ("Fisher σ", pair(p.fisher.sigma), FOAM),
                ("Bootstrap", p.bootstrap.map_or("unavailable".into(), |b| pair(b.sigma)), FOAM),
                ("Flux", format!("{:.5} Jy    χ²/dof {:.3}", p.flux, p.chi2_reduced), FOAM),
                ("RA", format_ra_vex(ra, 7), FOAM),
                ("Dec", format_dec_vex(dec, 6), FOAM),
                ("Frame", safe(&self.info.frame), FOAM),
                ("UTC", format!("{y:04}-{m:02}-{d:02}"), FOAM),
            ];
            if self.ambiguous() {
                rows.insert(3, ("Search", "Ambiguous position".into(), HOT));
            } else if p.lobes.is_some() {
                rows.push(("Search", "No competing lobe".into(), GOOD));
            }
            let used = rows.len() as i32;
            for (y, (label, value, color)) in rows.into_iter().enumerate() {
                row(buf, a, y as i32, label, value, color);
            }
            put(buf, a, 1, used, "Statistical errors only · east, north", theme::label());
        } else {
            put(buf, a, 1, 0, "Position unavailable · w for the reason", theme::fg(HOT));
            row(buf, a, 1, relative.0, relative.1, relative.2);
        }
        let remain = avail - fit_height;
        if remain >= 6 {
            let third = Rect::new(area.x, fit_area.bottom(), area.width, remain);
            let a = panel(buf, third, " Intensity slice · east ← ");
            let width = a.width as usize;
            let y = self.cursor[1];
            let plane = &self.planes()[self.selected];
            let slice = &plane.data[y * map.n..(y + 1) * map.n];
            let top = slice.iter().copied().fold(0., f64::max);
            let bottom = slice.iter().copied().fold(0., f64::min);
            let range = (top - bottom).max(f64::MIN_POSITIVE);
            let mut line = crate::draw::Braille::new(Rect { height: a.height - 1, ..a });
            let (w, h) = line.size();
            let point =
                |i: usize| (i as f64 * (w - 1.) / (map.n - 1) as f64, (1. - (slice[i] - bottom) / range) * (h - 1.));
            for i in 1..map.n {
                let (x0, y0) = point(i - 1);
                let (x1, y1) = point(i);
                line.line(x0, y0, x1, y1, CREMA, 1, 1);
            }
            line.render(buf);
            let marker = self.cursor[0] * (width - 1) / (map.n - 1);
            put(buf, a, marker as i32, 0, "▼", theme::fg(SIGNAL));
            put_centered(
                buf,
                a,
                width as i32 / 2,
                i32::from(a.height) - 1,
                &format!("{:.4} to {:.4} {}", bottom, top, plane.unit),
                theme::fg(FOAM).bg(PANEL),
            );
        }
    }
}

/// `text` in lines of at most `width` characters, broken between words where there is a space.
fn wrap(text: &str, width: usize) -> Vec<String> {
    let width = width.max(1);
    let mut lines = Vec::new();
    for paragraph in text.split('\n') {
        let mut line = String::new();
        for word in paragraph.split_whitespace() {
            let mut word: Vec<char> = word.chars().collect();
            if !line.is_empty() && line.chars().count() + 1 + word.len() > width {
                lines.push(std::mem::take(&mut line));
            }
            while word.len() > width {
                let rest = word.split_off(width);
                lines.push(word.into_iter().collect());
                word = rest;
            }
            if !line.is_empty() {
                line.push(' ');
            }
            line.extend(word);
        }
        lines.push(line);
    }
    lines
}

fn safe(text: &str) -> String {
    text.chars().map(|c| if c.is_ascii_graphic() || c == ' ' { c } else { ' ' }).collect()
}

fn signal(value: f64) -> Color {
    if value < 0. {
        theme::ramp(&[BG, SIGNAL_DIM, SIGNAL], -value)
    } else {
        theme::ramp(&[BG, Color::Rgb(71, 34, 32), Color::Rgb(143, 58, 35), CARAMEL, CREMA, FOAM], value)
    }
}
