//! Drawings of the spacecraft of the library: schematics, not to scale, no numbers. A curated spacecraft has its
//! own, drawn from a picture of it (bus, high-gain dish, the number of wings and of panels per wing or the RTGs,
//! and the appendages it is known by); the rest of the Horizons index gets a generic drawing by class, guessed
//! from the name.
//!
//! One view for the whole set: the arrays spread flat to the left and right, a dish in profile where it sits on
//! the edge of the bus, as a circle where it faces the viewer (Juno, Lucy), and for the craft that live behind a
//! shield the Sun at the top. A wider spacecraft is drawn wider, but there is no common scale: the long wings of
//! Rosetta and the small ESCAPADE share forty columns.
//!
//! A glyph says which part it is drawn for, and [`color`] colours by part: `▒` with `░` seams is solar array,
//! double lines are the bus and the yokes, `╲▁▁▁╱`, braille and half blocks are dishes and shields, `▬` is an
//! RTG, `▲` an engine, single lines are booms, antennas and legs, letters are captions.

use doppio::library::Spacecraft;
use ratatui::buffer::Buffer;
use ratatui::layout::Rect;
use ratatui::style::Color;

use crate::draw::put;
use crate::theme;

/// A drawing at two sizes, each a rectangle of rows of one terminal cell per character: the full one, of at most
/// 40 columns and 10 rows, for a card with room, and the compact one, of at most 34 and 6, for a small terminal.
/// The card beside a view is 42 columns wide inside and, in a 120x40 terminal, 36 rows high, of which the library
/// entry and the numbers take two dozen.
type Art = [&'static [&'static str]; 2];

/// A drawing small enough to serve at both sizes.
const fn both(rows: &'static [&'static str]) -> Art {
    [rows, rows]
}

#[rustfmt::skip]
mod rows {
    use super::{Art, both};

    /// Mars Express: two wings of four panels, the dish on one side, the MARSIS dipole along the axis of the dish.
    pub const MEX: Art = [
      &[
        "                ┆                ",
        "                │ MARSIS         ",
        "              ╔═╧═╗              ",
        "▒▒░▒▒░▒▒░▒▒═══╣   ╠═══▒▒░▒▒░▒▒░▒▒",
        "▒▒░▒▒░▒▒░▒▒═══╣   ╠═══▒▒░▒▒░▒▒░▒▒",
        "              ╚╤═╤╝              ",
        "              ╱▔▔▔╲ HGA          ",
        "                │                ",
        "                ┆                ",
      ],
      &[
        "              │ MARSIS       ",
        "            ╔═╧═╗            ",
        "▒▒░▒▒░▒▒░▒▒═╣   ╠═▒▒░▒▒░▒▒░▒▒",
        "▒▒░▒▒░▒▒░▒▒═╣   ╠═▒▒░▒▒░▒▒░▒▒",
        "            ╚╤═╤╝            ",
        "            ╱▔▔▔╲ HGA        ",
      ],
    ];

    /// ExoMars TGO: a tall bus, two wings of two panels, the dish on its boom, the main engine.
    pub const TGO: Art = [
      &[
        "               ╲▁▁▁▁▁╱ HGA           ",
        "                  │                  ",
        "               ╔══╧══╗               ",
        "               ║     ║               ",
        "▒▒▒▒▒░▒▒▒▒▒════╣     ╠════▒▒▒▒▒░▒▒▒▒▒",
        "▒▒▒▒▒░▒▒▒▒▒════╣     ╠════▒▒▒▒▒░▒▒▒▒▒",
        "               ║     ║               ",
        "               ╚══╤══╝               ",
        "                  ▲ main engine      ",
      ],
      &[
        "             ╲▁▁▁▁▁╱ HGA         ",
        "             ╔══╧══╗             ",
        "▒▒▒▒▒░▒▒▒▒▒══╣     ╠══▒▒▒▒▒░▒▒▒▒▒",
        "▒▒▒▒▒░▒▒▒▒▒══╣     ╠══▒▒▒▒▒░▒▒▒▒▒",
        "             ╚══╤══╝             ",
        "                ▲ main engine    ",
      ],
    ];

    /// BepiColombo MPO: one wing of three panels, the radiator face, dishes and magnetometer on booms.
    pub const MPO: Art = [
      &[
        "                ╲▁▁▁╱ HGA              ",
        "                  │     ╷ MGA          ",
        "▒▒▒░▒▒▒░▒▒▒   ╔═══╧═════╧╗             ",
        "▒▒▒░▒▒▒░▒▒▒═══╣ ╫╫╫╫╫╫╫╫ ╟──────┄      ",
        "▒▒▒░▒▒▒░▒▒▒   ║ ╫╫╫╫╫╫╫╫ ║ magnetometer",
        "              ╚══════════╝             ",
        "                radiator               ",
      ],
      &[
        "               ╲▁▁▁╱ HGA    ",
        "▒▒▒░▒▒▒░▒▒▒  ╔═══╧════╗     ",
        "▒▒▒░▒▒▒░▒▒▒══╣ ╫╫╫╫╫╫ ╟────┄",
        "▒▒▒░▒▒▒░▒▒▒  ╚════════╝     ",
        "               radiator     ",
      ],
    ];

    /// JUICE: two cruciform wings of five panels, the RIME dipole, the dish on one side, the magnetometer boom.
    pub const JUICE: Art = [
      &[
        "     ▒▒▒▒          ┆          ▒▒▒▒     ",
        "     ▒▒▒▒          │ RIME     ▒▒▒▒     ",
        "     ▒▒▒▒          │          ▒▒▒▒     ",
        "▒▒▒▒░▒▒▒▒░▒▒▒▒  ╔══╧══╗  ▒▒▒▒░▒▒▒▒░▒▒▒▒",
        "▒▒▒▒░▒▒▒▒░▒▒▒▒══╣     ╠══▒▒▒▒░▒▒▒▒░▒▒▒▒",
        "▒▒▒▒░▒▒▒▒░▒▒▒▒  ╚╤═══╤╝  ▒▒▒▒░▒▒▒▒░▒▒▒▒",
        "     ▒▒▒▒       ╱▔▔▔▔▔╲ HGA   ▒▒▒▒     ",
        "     ▒▒▒▒     ╱    ┆          ▒▒▒▒     ",
        "     ▒▒▒▒    ╱ magnetometer   ▒▒▒▒     ",
      ],
      &[
        "               │ RIME          ",
        "    ▒▒▒      ╔═╧═╗      ▒▒▒    ",
        "▒▒▒░▒▒▒░▒▒▒══╣   ╠══▒▒▒░▒▒▒░▒▒▒",
        "    ▒▒▒      ╚╤═╤╝      ▒▒▒    ",
        "             ╱▔▔▔╲ HGA         ",
        "               ┆               ",
      ],
    ];

    /// Solar Orbiter, the Sun above: heat shield, two wings of three panels, RPW antennas, the boom in its shadow.
    pub const SOLO: Art = [
      &[
        "                 ☼                    ",
        "           ▄▄▄▄▄▄▄▄▄▄▄▄▄ heat shield  ",
        " ┄───────────╔═══════╗───────────┄ RPW",
        "             ║       ║                ",
        "▒▒▒░▒▒▒░▒▒▒══╣       ╠══▒▒▒░▒▒▒░▒▒▒   ",
        "▒▒▒░▒▒▒░▒▒▒══╣       ╠══▒▒▒░▒▒▒░▒▒▒   ",
        "             ╚╤═════╤╝                ",
        "         HGA ╱▔╲    ┼                 ",
        "                    ┼ instrument boom ",
        "                    ┆                 ",
      ],
      &[
        "             ☼                 ",
        "        ▄▄▄▄▄▄▄▄▄▄▄ heat shield",
        "┄─────────╔═════╗─────────┄ RPW",
        "▒▒░▒▒░▒▒══╣     ╠══▒▒░▒▒░▒▒    ",
        "          ╚═══╤═╝              ",
        "              ┼ instrument boom",
      ],
    ];

    /// Hera: a cube, two wings of three panels, the dish on one face, the two CubeSats it carries.
    pub const HERA: Art = [
      &[
        "       Juventas ▫ ▫ Milani         ",
        "              ╔═╧═╧═╗              ",
        "▒▒▒░▒▒▒░▒▒▒═══╣     ╠═══▒▒▒░▒▒▒░▒▒▒",
        "▒▒▒░▒▒▒░▒▒▒═══╣     ╠═══▒▒▒░▒▒▒░▒▒▒",
        "              ╚═╤═╤═╝              ",
        "               ╱▔▔▔╲ HGA           ",
      ],
      &[
        "    Juventas ▫ ▫ Milani      ",
        "           ╔═╧═╧═╗           ",
        "▒▒░▒▒░▒▒═══╣     ╠═══▒▒░▒▒░▒▒",
        "▒▒░▒▒░▒▒═══╣     ╠═══▒▒░▒▒░▒▒",
        "           ╚═╤═╤═╝           ",
        "            ╱▔▔▔╲ HGA        ",
      ],
    ];

    /// Venus Express: the Mars Express bus with two short wings and a second, small dish.
    pub const VEX: Art = both(&[
        "             ╲▁╱ HGA2          ",
        "            ╔═╧═══╗            ",
        "▒▒▒░▒▒▒═════╣     ╠═════▒▒▒░▒▒▒",
        "▒▒▒░▒▒▒═════╣     ╠═════▒▒▒░▒▒▒",
        "            ╚╤═══╤╝            ",
        "            ╱▔▔▔▔▔╲ HGA1       ",
    ]);

    /// Rosetta: two wings of five panels, the steerable dish, Philae on the far side.
    pub const ROSETTA: Art = [
      &[
        "                 ╲▁▁▁▁▁╱ HGA           ",
        "                    │                  ",
        "                ╔═══╧═╗                ",
        "▒▒░▒▒░▒▒░▒▒░▒▒══╣     ╠══▒▒░▒▒░▒▒░▒▒░▒▒",
        "▒▒░▒▒░▒▒░▒▒░▒▒══╣     ╠══▒▒░▒▒░▒▒░▒▒░▒▒",
        "                ╚══╤══╝                ",
        "                   ▣ Philae            ",
      ],
      &[
        "              ╲▁▁▁╱ HGA          ",
        "               ╔╧╗               ",
        "▒▒░▒▒░▒▒░▒▒░▒▒═╣ ╠═▒▒░▒▒░▒▒░▒▒░▒▒",
        "▒▒░▒▒░▒▒░▒▒░▒▒═╣ ╠═▒▒░▒▒░▒▒░▒▒░▒▒",
        "               ╚╤╝               ",
        "                ▣ Philae         ",
      ],
    ];

    /// Huygens on its way down: the main parachute, the descent module with its fore dome, the HASI booms.
    pub const HUYGENS: Art = [
      &[
        "  ⢀⣠⠤⠖⠒⠋⠉⠉⠉⠉⠙⠒⠲⠤⣄⡀             ",
        "⢀⡴⠋              ⠙⢦⡀           ",
        "⡎⡀⡀⡀⡀⡀⡀⡀⡀⡀⡀⡀⡀⡀⡀⡀⡀⡀⡀⣱ parachute ",
        " ╲        │        ╱           ",
        "   ╲      │      ╱             ",
        "     ╲    │    ╱               ",
        "      ╔╧══╧══╧╗                ",
        " ─────╢       ╟───── HASI booms",
        "       ╲▁▁▁▁▁╱                 ",
      ],
      &[
        " ⣠⠴⠒⠋⠉⠉⠉⠉⠙⠒⠦⣄             ",
        "⡞⡁⡀⡀⡀⡀⡀⡀⡀⡀⡀⡀⡈⣳ parachute  ",
        "  ╲    │    ╱             ",
        "   ╔╧══╧══╧╗              ",
        "───╢       ╟─── HASI booms",
        "    ╲▁▁▁▁▁╱               ",
      ],
    ];

    /// Cassini: the dish on top of the stack, magnetometer boom, Huygens on the side, three RTGs, two engines.
    pub const CASSINI: Art = [
      &[
        "                ┬               ",
        "        ╲▁▁▁▁▁▁▁│▁▁▁▁▁▁▁╱ HGA   ",
        "magnetometer ╔══╧══╗            ",
        "┄────────────╢     ║            ",
        "             ║     ╠═◗ Huygens  ",
        "             ║     ║            ",
        "          ▬▬▬╢     ╟▬▬▬ RTG     ",
        "             ╚╤═══╤╝            ",
        "              ▲   ▲ main engines",
      ],
      &[
        "      ╲▁▁▁▁▁▁▁▁▁▁▁╱ HGA  ",
        "          ╔═══╗          ",
        "┄─────────╢   ╠═◗ Huygens",
        "        ▬▬╢   ╟▬▬ RTG    ",
        "          ╚╤═╤╝          ",
        "           ▲ ▲           ",
      ],
    ];

    /// Voyager: the dish over the ten-sided bus, RTGs on one boom, the scan platform on the other, the long
    /// magnetometer boom and the two whip antennas.
    pub const VOYAGER: Art = [
      &[
        "                  ┬                     ",
        "          ╲▁▁▁▁▁▁▁│▁▁▁▁▁▁▁╱ HGA         ",
        "              ╔═══╧═══╗                 ",
        "▬▬▬▬▬▬────────╢       ╟───────▣         ",
        " RTG          ╚╤═════╤╝    scan platform",
        "              ╱       ╲╲                ",
        "             ╱         ╲ ╲ antennas     ",
        "            ╱                           ",
        "           ╱ magnetometer boom          ",
        "          ┄                             ",
      ],
      &[
        "        ╲▁▁▁▁▁▁▁▁▁▁▁╱ HGA        ",
        "▬▬▬▬▬─────╔═════╗──────▣         ",
        " RTG      ╚╤═══╤╝   scan platform",
        "          ╱     ╲╲ antennas      ",
        "         ╱ magnetometer boom     ",
      ],
    ];

    /// New Horizons: the dish on the flat bus, the RTG out of one corner, LORRI looking out of the side.
    pub const NEW_HORIZONS: Art = [
      &[
        "              ┬             ",
        "        ╲▁▁▁▁▁│▁▁▁▁▁╱ HGA   ",
        "        ╔═════╧═════╗       ",
        "▬▬▬▬▬▬══╣           ╟◎ LORRI",
        " RTG    ╚═══════════╝       ",
      ],
      &[
        "       ╲▁▁▁▁▁▁▁▁▁▁▁╱ HGA  ",
        "        ╔═════════╗       ",
        "▬▬▬▬▬▬══╣         ╟◎ LORRI",
        " RTG    ╚═════════╝       ",
      ],
    ];

    /// Juno seen along its spin axis: three wings at 120 degrees, one of them shorter with the magnetometer boom at
    /// its tip, the dish over the bus.
    pub const JUNO: Art = [
      &[
        "▒▒▒▒░                ░▒╱ MAG",
        " ░▒▒▒▒▒░          ░▒▒▒▒     ",
        "    ░▒▒▒▒▒░⡔⠉⠉⢢░▒▒▒▒▒░      ",
        "       ░▒▒▒⠣⣀⣀⠜▒▒▒░ HGA     ",
        "           ▒▒▒▒             ",
        "           ▒▒▒▒             ",
        "           ▒▒▒▒             ",
        "           ▒▒▒▒             ",
        "           ▒▒▒▒             ",
        "           ▒▒▒▒             ",
      ],
      &[
        "▒▒▒░           ░▒▒▒",
        "  ░▒▒▒░     ░▒▒▒░  ",
        "     ░▒▒⡔⠉⢢▒▒░ HGA ",
        "        ⠣⣀⠜        ",
        "        ▒▒▒        ",
        "        ▒▒▒        ",
      ],
    ];

    /// MRO: the dish above the bus, two wings of two panels, the SHARAD dipole behind them, HiRISE looking down.
    pub const MRO: Art = [
      &[
        "             ╲▁▁▁▁▁▁▁▁▁╱ HGA         ",
        "                  │         SHARAD   ",
        " ┄─────────────╔══╧══╗─────────────┄ ",
        "▒▒▒▒▒░▒▒▒▒▒════╣     ╠════▒▒▒▒▒░▒▒▒▒▒",
        "▒▒▒▒▒░▒▒▒▒▒════╣     ╠════▒▒▒▒▒░▒▒▒▒▒",
        "▒▒▒▒▒░▒▒▒▒▒    ╚══╤══╝    ▒▒▒▒▒░▒▒▒▒▒",
        "                 ╔╧╗                 ",
        "                 ╚═╝ HiRISE          ",
      ],
      &[
        "         ╲▁▁▁▁▁▁▁╱ HGA            ",
        "┄──────────╔═╧═╗──────────┄ SHARAD",
        "▒▒▒▒░▒▒▒▒══╣   ╠══▒▒▒▒░▒▒▒▒       ",
        "▒▒▒▒░▒▒▒▒══╣   ╠══▒▒▒▒░▒▒▒▒       ",
        "           ╚═╤═╝                  ",
        "             ◎ HiRISE             ",
      ],
    ];

    /// Mars Odyssey: one wing of three panels, the dish on its mast, the gamma-ray sensor at the end of its boom.
    pub const ODYSSEY: Art = [
      &[
        "                    ╲▁▁▁╱ HGA           ",
        "                      │                 ",
        "                  ╔═══╧╗                ",
        "◘─────────────────╢    ╠══▒▒▒▒░▒▒▒▒░▒▒▒▒",
        "GRS               ║    ╠══▒▒▒▒░▒▒▒▒░▒▒▒▒",
        "                  ╚════╝                ",
      ],
      &[
        "              ╲▁▁▁╱ HGA        ",
        "            ╔═══╧╗             ",
        "◘───────────╢    ╠══▒▒▒░▒▒▒░▒▒▒",
        "GRS         ║    ╠══▒▒▒░▒▒▒░▒▒▒",
        "            ╚════╝             ",
      ],
    ];

    /// Parker Solar Probe, the Sun above: heat shield, the cooling system narrowing to the bus, two small arrays
    /// that fold into the shadow, four FIELDS antennas, the magnetometer boom behind.
    pub const PSP: Art = [
      &[
        "               ☼                      ",
        "        ▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄ heat shield   ",
        "┄─────────╲         ╱─────────┄ FIELDS",
        "           ╲╔═════╗╱                  ",
        "     ▒▒▒▒═══╣     ╠═══▒▒▒▒            ",
        "            ║     ╟─◖ HGA             ",
        "            ╚══╤══╝                   ",
        "               │                      ",
        "               ┆ magnetometer         ",
      ],
      &[
        "             ☼                    ",
        "      ▄▄▄▄▄▄▄▄▄▄▄▄▄▄▄ heat shield ",
        "┄───────╲         ╱───────┄ FIELDS",
        "   ▒▒▒▒═══╔═════╗═══▒▒▒▒          ",
        "          ╚══╤══╝─◖ HGA           ",
        "             ┆ magnetometer       ",
      ],
    ];

    /// Lucy: two round fan arrays, the dish on the bus between them, the instrument pointing platform on top.
    pub const LUCY: Art = [
      &[
        "   ░▒▒▒▒▒░                ░▒▒▒▒▒░   ",
        " ░▒▒▒▒▒▒▒▒▒░      ▣ IPP ░▒▒▒▒▒▒▒▒▒░ ",
        "▒▒▒▒▒▒▒▒▒▒▒▒▒  ╔══╧═╗  ▒▒▒▒▒▒▒▒▒▒▒▒▒",
        "▒▒▒▒▒▒◦▒▒▒▒▒▒══╣⡔⠉⠉⢢╠══▒▒▒▒▒▒◦▒▒▒▒▒▒",
        "▒▒▒▒▒▒▒▒▒▒▒▒▒  ║⠣⣀⣀⠜║  ▒▒▒▒▒▒▒▒▒▒▒▒▒",
        " ░▒▒▒▒▒▒▒▒▒░   ╚════╝   ░▒▒▒▒▒▒▒▒▒░ ",
        "   ░▒▒▒▒▒░      HGA       ░▒▒▒▒▒░   ",
      ],
      &[
        "  ░▒▒▒▒░              ░▒▒▒▒░  ",
        "░▒▒▒▒▒▒▒▒░   ╔══╗   ░▒▒▒▒▒▒▒▒░",
        "▒▒▒▒▒▒▒▒▒▒═══╣⢎⡱╠═══▒▒▒▒▒▒▒▒▒▒",
        "░▒▒▒▒▒▒▒▒░   ╚══╝   ░▒▒▒▒▒▒▒▒░",
        "  ░▒▒▒▒░     HGA      ░▒▒▒▒░  ",
      ],
    ];

    /// Psyche: two cruciform wings of five panels, the dish and the magnetometer boom on top, Hall thrusters.
    pub const PSYCHE: Art = [
      &[
        "                   ┆ magnetometer      ",
        "     ▒▒▒▒       ╲▁▁│▁▁╱ HGA   ▒▒▒▒     ",
        "     ▒▒▒▒       ╔══╧══╗       ▒▒▒▒     ",
        "▒▒▒▒░▒▒▒▒░▒▒▒▒══╣     ╠══▒▒▒▒░▒▒▒▒░▒▒▒▒",
        "▒▒▒▒░▒▒▒▒░▒▒▒▒══╣     ╠══▒▒▒▒░▒▒▒▒░▒▒▒▒",
        "     ▒▒▒▒       ║     ║       ▒▒▒▒     ",
        "     ▒▒▒▒       ╚══╤══╝       ▒▒▒▒     ",
        "                   ▲ Hall thruster     ",
      ],
      &[
        "              ╲▁▁▁╱ HGA          ",
        "    ▒▒▒       ╔═══╗       ▒▒▒    ",
        "▒▒▒░▒▒▒░▒▒▒═══╣   ╠═══▒▒▒░▒▒▒░▒▒▒",
        "    ▒▒▒       ╚═╤═╝       ▒▒▒    ",
        "                ▲ Hall thruster  ",
      ],
    ];

    /// Europa Clipper: two wings of five panels, a REASON antenna across each, the dish, the magnetometer boom.
    pub const EUROPA_CLIPPER: Art = [
      &[
        "                      ┆ magnetometer   ",
        "        ┆    HGA ╲▁▁▁╱│       ┆        ",
        "        │       ╔═════╗       │        ",
        "▒▒░▒▒░▒▒│▒▒░▒▒══╣     ╠══▒▒░▒▒│▒▒░▒▒░▒▒",
        "▒▒░▒▒░▒▒│▒▒░▒▒══╣     ╠══▒▒░▒▒│▒▒░▒▒░▒▒",
        "        │       ╚══╤══╝       │        ",
        "        ┆          ▲          ┆ REASON ",
      ],
      &[
        "              ╲▁▁▁╱ HGA          ",
        "        ┆     ╔═══╗     ┆        ",
        "▒▒░▒▒░▒▒│▒▒░▒▒╣   ╠▒▒░▒▒│▒▒░▒▒░▒▒",
        "        ┆     ╚═╤═╝     ┆ REASON ",
        "                ▲                ",
      ],
    ];

    /// OSIRIS-APEX: two square arrays, the dish, the TAGSAM arm with its sampler head (the capsule has gone home).
    pub const OSIRIS_APEX: Art = [
      &[
        "          ╲▁▁▁▁▁╱ HGA      ",
        "          ╔═════╗          ",
        "▒▒▒▒▒▒▒   ║     ║   ▒▒▒▒▒▒▒",
        "▒▒▒▒▒▒▒═══╣     ╠═══▒▒▒▒▒▒▒",
        "▒▒▒▒▒▒▒   ╚══╤══╝   ▒▒▒▒▒▒▒",
        "              ╲            ",
        "               ╲           ",
        "               ╱           ",
        "              ◍ TAGSAM     ",
      ],
      &[
        "          ╲▁▁▁▁▁╱ HGA      ",
        "▒▒▒▒▒▒    ╔═════╗    ▒▒▒▒▒▒",
        "▒▒▒▒▒▒════╣     ╠════▒▒▒▒▒▒",
        "          ╚══╤══╝          ",
        "              ╲            ",
        "               ◍ TAGSAM    ",
      ],
    ];

    /// LRO: one wing of three panels, the dish on a long boom, the two LROC narrow-angle cameras.
    pub const LRO: Art = [
      &[
        "                      ╲▁╱ HGA",
        "                       │     ",
        "                       │     ",
        "▒▒▒░▒▒▒░▒▒▒        ╔═══╧═╗   ",
        "▒▒▒░▒▒▒░▒▒▒════════╣     ║   ",
        "▒▒▒░▒▒▒░▒▒▒        ║     ║   ",
        "                   ╚╤═╤══╝   ",
        "                    ◎ ◎ LROC ",
      ],
      &[
        "                 ╲▁╱ HGA",
        "                  │     ",
        "▒▒▒░▒▒▒░▒▒▒   ╔═══╧═╗   ",
        "▒▒▒░▒▒▒░▒▒▒═══╣     ║   ",
        "              ╚╤═╤══╝   ",
        "               ◎ ◎ LROC ",
      ],
    ];

    /// Hayabusa2: two wings of three panels, two flat antennas (X and Ka band) on top, the sampler horn below.
    pub const HAYABUSA2: Art = both(&[
        "          X ▁▁▁ ▁▁▁ Ka         ",
        "            ╔╧═══╧╗            ",
        "▒▒░▒▒░▒▒════╣     ╠════▒▒░▒▒░▒▒",
        "▒▒░▒▒░▒▒════╣     ╠════▒▒░▒▒░▒▒",
        "            ╚═╤═╤═╝            ",
        "               ╲╱ sampler horn ",
    ]);

    /// MMX: return, exploration and propulsion modules in a stack, two wings of three panels, landing legs.
    pub const MMX: Art = [
      &[
        "         HGA ╲▁▁╱  ╔═══╗ return module ",
        "               │   ║   ║               ",
        "  exploration ╔╧═══╩═══╩╗              ",
        "▒▒▒░▒▒▒░▒▒▒═══╣         ╠═══▒▒▒░▒▒▒░▒▒▒",
        "▒▒▒░▒▒▒░▒▒▒═══╣         ╠═══▒▒▒░▒▒▒░▒▒▒",
        "▒▒▒░▒▒▒░▒▒▒  ╱╚══╦═══╦══╝╲  ▒▒▒░▒▒▒░▒▒▒",
        "            ╱    ║   ║    ╲            ",
        "propulsion ╱     ╚═▲═╝     ╲ legs      ",
      ],
      &[
        "            ╔═══╗ return module",
        "           ╔╩═══╩╗             ",
        "▒▒▒░▒▒▒░▒▒▒╣     ╠▒▒▒░▒▒▒░▒▒▒  ",
        "▒▒▒░▒▒▒░▒▒▒╣     ╠▒▒▒░▒▒▒░▒▒▒  ",
        "          ╱╚╦═══╦╝╲            ",
        "         ╱  ╚═▲═╝  ╲ legs      ",
      ],
    ];

    /// Tianwen-1 orbiter: two wings of three panels, the dish, the main engine; the entry capsule it carried to Mars
    /// as an outline.
    pub const TIANWEN1: Art = [
      &[
        "       capsule  ⢀⠔⠋⠉⠉⠙⠢⡀                ",
        "      released ⡠⠋      ⠙⢄               ",
        "               ╔════════╗               ",
        "▒▒▒░▒▒▒░▒▒▒════╣        ╠════▒▒▒░▒▒▒░▒▒▒",
        "▒▒▒░▒▒▒░▒▒▒════╣        ╠════▒▒▒░▒▒▒░▒▒▒",
        "               ╚╤═══╤══╤╝               ",
        "           HGA ╱▔▔▔▔▔╲ ▲ main engine    ",
      ],
      &[
        "             ╔══════╗             ",
        "▒▒▒░▒▒▒░▒▒▒══╣      ╠══▒▒▒░▒▒▒░▒▒▒",
        "▒▒▒░▒▒▒░▒▒▒══╣      ╠══▒▒▒░▒▒▒░▒▒▒",
        "             ╚╤══╤═╤╝             ",
        "         HGA ╱▔▔▔╲ ▲ main engine  ",
      ],
    ];

    /// Chandrayaan-2 orbiter: one array of two panels, the dish on the other side, the adapter the lander sat on.
    pub const CHANDRAYAAN2: Art = both(&[
        "           ╔═══╗ lander adapter ",
        "         ╔═╩═══╩═╗              ",
        "         ║       ╠═══▒▒▒▒▒░▒▒▒▒▒",
        "HGA ◗────╢       ╠═══▒▒▒▒▒░▒▒▒▒▒",
        "         ║       ║              ",
        "         ╚═══▲═══╝              ",
    ]);

    /// Aditya-L1, the Sun above: two telescopes on the deck that faces it, two single-panel wings, the long boom.
    pub const ADITYA_L1: Art = [
      &[
        "                ☼                     ",
        "          VELC ║ ║ SUIT               ",
        "             ╔═╩═╩═╗                  ",
        "▒▒▒▒▒▒═══════╣     ╠═══════▒▒▒▒▒▒     ",
        "▒▒▒▒▒▒═══════╣     ╠═══════▒▒▒▒▒▒     ",
        "▒▒▒▒▒▒       ║     ║       ▒▒▒▒▒▒     ",
        "             ╚═══╤═╝                  ",
        "                  ╲                   ",
        "                   ╲ magnetometer boom",
        "                    ┄                 ",
      ],
      &[
        "       VELC ║ ║ SUIT              ",
        "          ╔═╩═╩═╗                 ",
        "▒▒▒▒▒═════╣     ╠═════▒▒▒▒▒       ",
        "▒▒▒▒▒═════╣     ╠═════▒▒▒▒▒       ",
        "          ╚═══╤═╝                 ",
        "               ╲ magnetometer boom",
      ],
    ];

    /// Hope: the dish on top, two wings of two panels, thrusters below.
    pub const EMM: Art = [
      &[
        "              ╲▁▁▁▁▁╱ HGA          ",
        "              ╔══╧══╗              ",
        "▒▒▒▒░▒▒▒▒═════╣     ╠═════▒▒▒▒░▒▒▒▒",
        "▒▒▒▒░▒▒▒▒═════╣     ╠═════▒▒▒▒░▒▒▒▒",
        "              ║     ║              ",
        "              ╚╤═══╤╝              ",
        "               ▲   ▲ thrusters     ",
      ],
      &[
        "            ╲▁▁▁▁▁╱ HGA        ",
        "            ╔══╧══╗            ",
        "▒▒▒░▒▒▒═════╣     ╠═════▒▒▒░▒▒▒",
        "▒▒▒░▒▒▒═════╣     ╠═════▒▒▒░▒▒▒",
        "            ╚╤═══╤╝            ",
        "             ▲   ▲ thrusters   ",
      ],
    ];

    /// Danuri: the dish on a boom, two wings of two panels, the magnetometer boom.
    pub const DANURI: Art = [
      &[
        "                 ╲▁▁╱ HGA          ",
        "                   │               ",
        "              ╔════╧╗              ",
        "▒▒▒▒░▒▒▒▒═════╣     ╠═════▒▒▒▒░▒▒▒▒",
        "▒▒▒▒░▒▒▒▒═════╣     ╠═════▒▒▒▒░▒▒▒▒",
        "              ╚╤════╝              ",
        "              ╱                    ",
        "             ╱ magnetometer boom   ",
      ],
      &[
        "              ╲▁▁╱ HGA        ",
        "           ╔════╧╗            ",
        "▒▒▒░▒▒▒════╣     ╠════▒▒▒░▒▒▒ ",
        "▒▒▒░▒▒▒════╣     ╠════▒▒▒░▒▒▒ ",
        "           ╚╤════╝            ",
        "           ╱ magnetometer boom",
      ],
    ];

    /// ESCAPADE (Blue and Gold are twins): a small bus, two wings, a small dish, the magnetometer boom, the engine.
    pub const ESCAPADE: Art = [
      &[
        "     ╲                  ",
        "      ╲ magnetometer    ",
        "       ╲   ╲▁╱ HGA      ",
        "        ╔═══╧═╗         ",
        "▒▒▒░▒▒▒═╣     ╠═▒▒▒░▒▒▒ ",
        "▒▒▒░▒▒▒═╣     ╠═▒▒▒░▒▒▒ ",
        "        ╚══╤══╝         ",
        "           ▲ main engine",
      ],
      &[
        "    ╲ magnetometer    ",
        "     ╲   ╲▁╱ HGA      ",
        "      ╔═══╧═╗         ",
        "▒▒░▒▒═╣     ╠═▒▒░▒▒   ",
        "      ╚══╤══╝         ",
        "         ▲ main engine",
      ],
    ];

    /// Any other probe: a bus, a dish, two wings, an engine.
    pub const PROBE: Art = both(&[
        "             ╲▁▁▁▁▁╱             ",
        "             ╔══╧══╗             ",
        "▒▒▒░▒▒▒░▒▒▒══╣     ╠══▒▒▒░▒▒▒░▒▒▒",
        "▒▒▒░▒▒▒░▒▒▒══╣     ╠══▒▒▒░▒▒▒░▒▒▒",
        "             ╚══╤══╝             ",
        "                ▲                ",
    ]);

    /// Anything that stands on a surface.
    pub const LANDER: Art = both(&[
        "        ╲▁▁╱           ",
        "       ╔═╧═════╗       ",
        "▒▒▒▒▒══╣       ╠══▒▒▒▒▒",
        "      ╱╚═══▲═══╝╲      ",
        "     ╱           ╲     ",
        "   ━━━           ━━━   ",
    ]);

    /// A telescope: an open tube, its array on top.
    pub const OBSERVATORY: Art = both(&[
        "     ▒▒▒▒░▒▒▒▒░▒▒▒▒               ",
        "  ╔══╧════════════╧══════         ",
        "◗─╢                       aperture",
        "  ╚══════════════════════         ",
    ]);

    /// A spent rocket stage.
    pub const STAGE: Art = both(&[
        "╔════════════════════╗ ",
        "║                    ╠◀",
        "╚════════════════════╝ ",
    ]);
}

/// The drawing of `sc` and what it is: `None` for a spacecraft's own drawing, else the class it was guessed to be.
fn art(sc: &Spacecraft) -> (Art, Option<&'static str>) {
    use rows::*;
    let own = match sc.slug.as_str() {
        "mex" => MEX,
        "tgo" => TGO,
        "mpo" => MPO,
        "juice" => JUICE,
        "solo" => SOLO,
        "hera" => HERA,
        "vex" => VEX,
        "rosetta" => ROSETTA,
        "huygens" => HUYGENS,
        "cassini" => CASSINI,
        "voyager1" | "voyager2" => VOYAGER,
        "new-horizons" => NEW_HORIZONS,
        "juno" => JUNO,
        "mro" => MRO,
        "odyssey" => ODYSSEY,
        "psp" => PSP,
        "lucy" => LUCY,
        "psyche" => PSYCHE,
        "europa-clipper" => EUROPA_CLIPPER,
        "osiris-apex" => OSIRIS_APEX,
        "lro" => LRO,
        "hayabusa2" => HAYABUSA2,
        "mmx" => MMX,
        "tianwen1" => TIANWEN1,
        "chandrayaan2" => CHANDRAYAAN2,
        "aditya-l1" => ADITYA_L1,
        "emm" => EMM,
        "danuri" => DANURI,
        "escapade-blue" | "escapade-gold" => ESCAPADE,
        _ => {
            // ponytail: the class is guessed from the words of the name; a class column in the Horizons index
            // entries of the library once a wrong guess matters
            let name = sc.name.to_lowercase();
            let has = |words: &[&str]| name.split(|c: char| !c.is_alphanumeric()).any(|w| words.contains(&w));
            return if has(&["stage", "booster", "centaur", "ivb", "rb", "icps"]) {
                (STAGE, Some("rocket stage"))
            } else if has(&["lander", "rover", "lm", "phoenix", "insight", "opportunity", "spirit", "slim", "mars2020"])
            {
                (LANDER, Some("lander"))
            } else if has(&[
                "telescope",
                "observatory",
                "jwst",
                "gaia",
                "euclid",
                "spitzer",
                "kepler",
                "tess",
                "hubble",
                "wise",
                "wmap",
                "iue",
                "galex",
                "nustar",
                "spherex",
                "integral",
                "xmm",
            ]) {
                (OBSERVATORY, Some("observatory"))
            } else {
                (PROBE, Some("probe"))
            };
        }
    };
    (own, None)
}

/// `None` for a spacecraft with a drawing of its own, else the class its generic drawing was guessed to be.
pub fn class(sc: &Spacecraft) -> Option<&'static str> {
    art(sc).1
}

/// The colour of the glyph at `x` of a row: the glyph says which part of the spacecraft it is.
// ponytail: the part is read off the glyph, with one rule about its neighbours for the slashes; a mask beside each
// drawing once one glyph has to serve two parts
fn color(row: &[char], x: usize) -> Color {
    let beside = |set: &str| [x.wrapping_sub(1), x + 1].iter().any(|&i| row.get(i).is_some_and(|c| set.contains(*c)));
    match row[x] {
        c if c.is_alphanumeric() => theme::MUTED,
        '▒' | '░' => theme::lerp(theme::SIGNAL_DIM, theme::SIGNAL, 0.45),
        // every double line and every junction of one, U+2550 to U+256C
        '═'..='╬' => theme::CREMA,
        '▬' => theme::HOT,
        '▲' | '◀' => theme::MARS,
        // a slash is the rim of a dish where it touches one, else a boom
        '╱' | '╲' if beside("▁▔") => theme::FOAM,
        '▁' | '▔' | '▄' | '◖' | '◗' | '☼' | '\u{2800}'..='\u{28ff}' => theme::FOAM,
        _ => theme::CARAMEL,
    }
}

/// Draws `sc` at the top of the card and returns the rows that took, margins included: the full drawing where the
/// `text` rows the card has to show still fit under it, else the compact one where the card is high enough for a
/// drawing at all, else nothing.
pub fn draw(buf: &mut Buffer, inner: Rect, sc: &Spacecraft, text: u16) -> u16 {
    let ([full, compact], _) = art(sc);
    let fits = |rows: &[&str], room: usize| {
        usize::from(inner.height) >= rows.len() + room && usize::from(inner.width) >= rows[0].chars().count()
    };
    let rows = if fits(full, 2 + usize::from(text)) {
        full
    } else if fits(compact, 13) {
        compact
    } else {
        return 0;
    };
    let left = (i32::from(inner.width) - rows[0].chars().count() as i32) / 2;
    for (y, row) in rows.iter().enumerate() {
        let row: Vec<char> = row.chars().collect();
        for (x, ch) in row.iter().enumerate().filter(|(_, ch)| **ch != ' ') {
            put(buf, inner, left + x as i32, 1 + y as i32, ch.encode_utf8(&mut [0; 4]), theme::fg(color(&row, x)));
        }
    }
    rows.len() as u16 + 2
}

#[cfg(test)]
mod tests {
    use ratatui::text::Line;

    use super::*;

    /// The most columns and rows of a full and of a compact drawing.
    const FULL: (usize, usize) = (40, 10);
    const COMPACT: (usize, usize) = (34, 6);

    /// Every curated spacecraft has a drawing of its own and anything else one by class; every drawing, at both
    /// sizes, is a tight rectangle of rows of the same number of terminal cells within the size it declares, and
    /// its captions keep a space from the glyphs. `cargo test -p doppio-tui art -- --nocapture` prints them all.
    #[test]
    fn every_spacecraft_is_drawn() {
        fn blank(mut cells: impl Iterator<Item = char>) -> bool {
            cells.all(|c| c == ' ')
        }
        let other = |name: &str| art(&Spacecraft { name: name.into(), ..Default::default() });
        let mut drawn = vec![];
        for sc in doppio::library::spacecraft().unwrap() {
            let (art, class) = art(&sc);
            assert!(class.is_none(), "{} has no drawing", sc.slug);
            drawn.push((sc.slug, art));
        }
        for (name, class) in [
            ("Pioneer 10", "probe"),
            ("Chandrayaan-3 (LANDER spacecraft)", "lander"),
            ("James Webb Space Telescope", "observatory"),
            ("Kepler Booster (Third Stage)", "rocket stage"),
            ("Apollo 12 S-IVB", "rocket stage"),
            ("Atlas-Agena_RB", "rocket stage"),
            ("LISA Pathfinder", "probe"),
        ] {
            let (art, guess) = other(name);
            assert_eq!(guess, Some(class), "{name}");
            drawn.push((class.into(), art));
        }
        for (name, art) in &drawn {
            for (rows, (columns, most), size) in [(art[0], FULL, "full"), (art[1], COMPACT, "compact")] {
                println!("{name}, {size}: {} x {}", rows[0].chars().count(), rows.len());
                rows.iter().for_each(|row| println!("{row}"));
                let width = rows[0].chars().count();
                assert!(width <= columns && rows.len() <= most, "{name} {size} is too big");
                assert!(!blank(rows[0].chars()) && !blank(rows[rows.len() - 1].chars()), "{name} {size}: blank row");
                for column in [0, width - 1] {
                    let cells = rows.iter().filter_map(|row| row.chars().nth(column));
                    assert!(!blank(cells), "{name} {size}: blank column {column}");
                }
                for row in rows {
                    let cells: Vec<char> = row.chars().collect();
                    // one cell per character is what `draw` relies on
                    assert_eq!((Line::raw(*row).width(), cells.len()), (width, width), "{name} {size}: ragged `{row}`");
                    for (x, c) in cells.iter().enumerate().filter(|(_, c)| c.is_alphanumeric()) {
                        let apart = |i: usize| cells.get(i).is_none_or(|n| n.is_alphanumeric() || *n == ' ');
                        assert!(apart(x.wrapping_sub(1)) && apart(x + 1), "{name} {size}: `{c}` touches a glyph");
                    }
                }
            }
        }
    }
}
