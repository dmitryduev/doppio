//! One module per screen; each exposes a pure `view(&App, &mut Buffer, Rect)`.

use ratatui::buffer::Buffer;
use ratatui::layout::Rect;

use crate::app::{App, Screen};

pub mod data;
pub mod globe;
pub mod mission;
pub mod museum;
pub mod observables;
pub mod orrery;
pub mod papers;
pub mod uv;
pub mod wavefront;

pub fn view(app: &App, buf: &mut Buffer, area: Rect) {
    if area.width < 20 || area.height < 6 {
        return;
    }
    match app.screen {
        Screen::Mission => mission::view(app, buf, area),
        Screen::Orrery => orrery::view(app, buf, area),
        Screen::Globe => globe::view(app, buf, area),
        Screen::Wavefront => wavefront::view(app, buf, area),
        Screen::Observables => observables::view(app, buf, area),
        Screen::Uv => uv::view(app, buf, area),
        Screen::Museum => museum::view(app, buf, area),
        Screen::Data => data::view(app, buf, area),
        Screen::Papers => papers::view(app, buf, area),
    }
}
