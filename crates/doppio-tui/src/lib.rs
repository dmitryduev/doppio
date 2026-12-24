//! crema: the terminal UI of doppio.
//!
//! Data flows one way: a [`scene::Scene`] (plain data, filled by the pipeline in [`real`] or synthesized by
//! `Scene::demo()`) is wrapped in an [`app::App`] (plain state, changed only by `app::update`, `App::apply` and
//! `App::tick`), which the pure functions in [`ui`] and [`screens`] turn into a frame. [`export`] renders the same
//! frames headlessly to text, ANSI or SVG. Without an experiment the app is in explore mode ([`explore`]): the
//! spacecraft library and the station catalog, with positions from a background worker.
pub mod app;
pub mod coast;
pub mod demo;
pub mod draw;
pub mod explore;
pub mod export;
pub mod image;
pub mod math;
#[rustfmt::skip]
pub mod papers_data;
pub mod real;
pub mod scene;
pub mod screens;
pub mod settings;
pub mod theme;
pub mod ui;
