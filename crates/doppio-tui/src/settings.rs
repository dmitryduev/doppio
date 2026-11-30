//! The settings of crema: `~/.doppio/crema.toml` (`$CREMA_SETTINGS` names another file). A file that is not there
//! is the defaults; a key that is not one is an error that names it. The command line overrides the file, and
//! `crema --settings` prints what is in force.

use std::path::{Path, PathBuf};

use doppio::doppio_data::orbits::Refresh;
use serde::Deserialize;

use crate::explore::Tab;

/// Every key with what it does; [`Settings::KEYS`] is the same for a reader.
#[derive(Clone, Debug, PartialEq, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Settings {
    /// Explore mode fetches in the background what the data store lacks or may have newer: orbits, the Horizons
    /// index, Earth orientation. Off: only what the store has is used.
    pub auto_update: bool,
    /// When upstream is asked whether the orbit of the selected spacecraft was revised (a table that held predictions
    /// is then fetched again): `daily`, at most once a day per spacecraft; `never`, only when `r` is pressed;
    /// `always`, every time the spacecraft or the day changes. Nothing is asked while `auto_update` is off.
    pub orbit_refresh: String,
    /// An active mission whose orbit does not reach the clock is continued from its last real state as a two-body
    /// orbit, badged EXTRAPOLATED. Off: its last known position is shown instead, with its date.
    pub extrapolate: bool,
    /// The station selected at start: name, code or alias.
    pub station: String,
    /// The network the Sites list and the array of the Plan tab start as; empty: every station, and the EVN.
    pub network: String,
    /// The tab explore mode starts on: spacecraft, sites or plan.
    pub tab: String,
}

impl Default for Settings {
    fn default() -> Self {
        Settings {
            auto_update: true,
            orbit_refresh: "daily".into(),
            extrapolate: true,
            station: "EFLSBERG".into(),
            network: String::new(),
            tab: "spacecraft".into(),
        }
    }
}

impl Settings {
    /// The keys with one line each, in the order they are printed.
    pub const KEYS: [(&str, &str); 6] = [
        ("auto_update", "explore mode fetches missing or newer orbits and Earth orientation in the background"),
        ("orbit_refresh", "upstream is asked whether an orbit was revised: daily, never (only the r key), always"),
        ("extrapolate", "an active mission beyond its orbit is continued as a two-body orbit, badged EXTRAPOLATED"),
        ("station", "the station selected at start: name, code or alias"),
        ("network", "the network the Sites list and the Plan array start as (\"\": all stations, and the EVN)"),
        ("tab", "the tab explore mode starts on: spacecraft, sites, plan"),
    ];

    /// Where the settings are read from: `$CREMA_SETTINGS`, else `~/.doppio/crema.toml`.
    pub fn path() -> Option<PathBuf> {
        let named = std::env::var_os("CREMA_SETTINGS").map(PathBuf::from);
        named.or_else(|| Some(std::env::home_dir()?.join(".doppio").join("crema.toml")))
    }

    /// The settings a file's text gives.
    pub fn parse(text: &str) -> Result<Settings, String> {
        let s: Settings = toml::from_str(text).map_err(|e| e.message().to_string())?;
        if Refresh::parse(&s.orbit_refresh).is_none() {
            return Err(format!("orbit_refresh = {:?}: not one of {}", s.orbit_refresh, Refresh::NAMES.join(", ")));
        }
        match Tab::from_slug(&s.tab) {
            Some(_) => Ok(s),
            None => Err(format!("tab = {:?}: not one of spacecraft, sites, plan", s.tab)),
        }
    }
    /// The `orbit_refresh` key as the policy of the data store.
    pub fn refresh(&self) -> Refresh {
        Refresh::parse(&self.orbit_refresh).unwrap_or_default()
    }

    /// The settings of the file at `path`; the defaults when there is no such file.
    pub fn load(path: &Path) -> Result<Settings, String> {
        match std::fs::read_to_string(path) {
            Ok(text) => Settings::parse(&text).map_err(|e| format!("{}: {e}", path.display())),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(Settings::default()),
            Err(e) => Err(format!("cannot read {}: {e}", path.display())),
        }
    }

    /// The settings as the file that says the same, every key with its comment.
    pub fn to_toml(&self) -> String {
        let values = [
            self.auto_update.to_string(),
            format!("{:?}", self.orbit_refresh),
            self.extrapolate.to_string(),
            format!("{:?}", self.station),
            format!("{:?}", self.network),
            format!("{:?}", self.tab),
        ];
        let line = |((key, what), value): (&(&str, &str), &String)| format!("# {what}\n{key} = {value}\n");
        Settings::KEYS.iter().zip(&values).map(line).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_file_overrides_defaults_and_a_typo_is_named() {
        assert_eq!(Settings::parse("").unwrap(), Settings::default());
        let s = Settings::parse("auto_update = false\nstation = \"Hh\"\ntab = \"plan\"\n").unwrap();
        assert!(!s.auto_update && s.extrapolate && s.station == "Hh" && s.tab == "plan" && s.network.is_empty());
        // what is printed reads back as the same settings, and says every key
        assert_eq!(Settings::parse(&s.to_toml()).unwrap(), s);
        assert!(Settings::KEYS.iter().all(|(key, what)| s.to_toml().contains(&format!("# {what}\n{key} = "))));
        let typo = Settings::parse("auto_updat = false").unwrap_err();
        assert!(typo.contains("auto_updat") && typo.contains("auto_update"), "{typo}");
        assert!(Settings::parse("tab = \"orrery\"").unwrap_err().contains("orrery"));
        assert_eq!(Settings::parse("orbit_refresh = \"never\"").unwrap().refresh(), Refresh::Never);
        assert!(Settings::parse("orbit_refresh = \"weekly\"").unwrap_err().contains("daily, never, always"));
        assert!(Settings::parse("extrapolate = \"yes\"").is_err(), "a string is not a switch");
        // no file is the defaults; a file that cannot be read as settings names itself
        let dir = std::env::temp_dir().join(format!("crema-settings-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        assert_eq!(Settings::load(&dir.join("none.toml")).unwrap(), Settings::default());
        std::fs::write(dir.join("crema.toml"), "extrapolat = true").unwrap();
        let e = Settings::load(&dir.join("crema.toml")).unwrap_err();
        assert!(e.contains("crema.toml") && e.contains("extrapolat"), "{e}");
        std::fs::remove_dir_all(dir).unwrap();
    }
}
