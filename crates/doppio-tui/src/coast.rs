//! Coastlines for the globe: the Natural Earth 110 m set (public domain), 5125 points in 84 rings. ratatui's
//! `canvas::Map` draws the same points but keeps its table private and unordered-for-us, so `assets/coast110.bin`
//! carries them as little-endian `i16` pairs (longitude, latitude in units of 0.01 deg), rings separated by
//! (`i16::MIN`, `i16::MIN`). Natural Earth (naturalearthdata.com) puts its map data in the public domain and asks
//! for no credit. The points are those of ratatui's table (`ratatui-widgets`, MIT), in its order; ratatui names
//! gnuplotting.org's conversion of the Natural Earth 1:110m coastline as its source. Origin and terms of both
//! assets are recorded in `REFERENCES.md` at the root of the repository.

use std::sync::OnceLock;

use crate::math::{V3, lonlat};

/// The Natural Earth 1:110m coastline (public domain), as ratatui's world map table has it (see the module
/// documentation and `REFERENCES.md`).
static DATA: &[u8] = include_bytes!("../assets/coast110.bin");

/// Coastline rings as unit vectors in the Earth-fixed frame.
pub fn rings() -> &'static [Vec<V3>] {
    static RINGS: OnceLock<Vec<Vec<V3>>> = OnceLock::new();
    RINGS.get_or_init(|| {
        let mut rings = vec![vec![]];
        for p in DATA.chunks_exact(4) {
            let (lon, lat) = (i16::from_le_bytes([p[0], p[1]]), i16::from_le_bytes([p[2], p[3]]));
            if lon == i16::MIN {
                rings.push(vec![]);
            } else if let Some(ring) = rings.last_mut() {
                ring.push(lonlat((f64::from(lon) / 100.0).to_radians(), (f64::from(lat) / 100.0).to_radians()));
            }
        }
        rings.retain(|r| r.len() > 1);
        rings
    })
}

/// Land mask on a 0.5 deg grid, 360 rows from the north pole of 720 bits from the antimeridian, built from the
/// coastlines by `assets/make_land.py`.
static LAND: &[u8] = include_bytes!("../assets/land.bin");

/// True where the Earth-fixed unit vector `p` is over land.
pub fn is_land(p: V3) -> bool {
    let col = (((p[1].atan2(p[0]).to_degrees() + 180.0) * 2.0) as usize).min(719);
    let row = (((90.0 - p[2].clamp(-1.0, 1.0).asin().to_degrees()) * 2.0) as usize).min(359);
    LAND[(row * 720 + col) / 8] & (0x80 >> (col % 8)) != 0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn land_mask_knows_the_continents() {
        let at = |lon: f64, lat: f64| is_land(lonlat(lon.to_radians(), lat.to_radians()));
        // Wettzell, Hartebeesthoek, Alice Springs, the South Pole; mid-Pacific, mid-Atlantic, the Mediterranean.
        assert!(at(12.9, 49.1) && at(27.7, -25.9) && at(133.9, -23.7) && at(0.0, -89.9));
        assert!(!at(-150.0, 0.0) && !at(-30.0, 0.0) && !at(18.0, 35.0) && !at(0.0, 89.9));
        assert_eq!(LAND.len(), 720 * 360 / 8);
    }

    #[test]
    fn coastline_table_decodes() {
        let rings = rings();
        assert_eq!(rings.len(), 84);
        assert_eq!(rings.iter().map(Vec::len).sum::<usize>(), 5125);
        assert!(rings.iter().flatten().all(|p| (crate::math::norm(*p) - 1.0).abs() < 1e-12));
    }
}
