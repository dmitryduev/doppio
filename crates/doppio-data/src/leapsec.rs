//! Parser for the IERS / IETF `leap-seconds.list` (the NTP leap-second file).

use doppio_core::{Epoch, Error, Result, Utc};

/// MJD of 1900-01-01, the NTP epoch (stated in the file: `MJD = X/86400 + 15020`).
const MJD_NTP_EPOCH: i32 = 15_020;

/// Content of a `leap-seconds.list`.
#[derive(Clone, Debug, PartialEq)]
pub struct LeapSeconds {
    /// (first UTC MJD day of validity, TAI-UTC in seconds), ascending: the form expected by
    /// [`doppio_core::time::set_leap_seconds`].
    pub table: Vec<(i32, f64)>,
    /// When the file was last updated (`#$` line).
    pub updated: Epoch<Utc>,
    /// The table is guaranteed complete only before this epoch (`#@` line).
    pub expires: Epoch<Utc>,
}

fn ntp_epoch(seconds: u64) -> Epoch<Utc> {
    Epoch::new(MJD_NTP_EPOCH + (seconds / 86_400) as i32, (seconds % 86_400) as f64)
}

/// Parse `leap-seconds.list`: `#$ <NTP s>` (update), `#@ <NTP s>` (expiry), other `#` lines are
/// comments, data lines are `<NTP s> <TAI-UTC> [# comment]`.
pub fn parse_leap_seconds(text: &str) -> Result<LeapSeconds> {
    let bad = |detail: String| Error::parse("leap-seconds.list", detail);
    // NTP seconds; bounded (a million days is the year 4638) so that the MJD fits an i32
    let number = |s: &str| {
        let n = s.trim().parse::<u64>().ok().filter(|n| n / 86_400 < 1_000_000);
        n.ok_or_else(|| bad(format!("bad number {s:?}")))
    };
    let (mut table, mut updated, mut expires) = (Vec::new(), None, None);
    for line in text.lines() {
        if let Some(rest) = line.strip_prefix("#$") {
            updated = Some(ntp_epoch(number(rest)?));
        } else if let Some(rest) = line.strip_prefix("#@") {
            expires = Some(ntp_epoch(number(rest)?));
        } else if !line.starts_with('#') && !line.trim().is_empty() {
            let mut fields = line.split('#').next().unwrap_or("").split_whitespace();
            let (Some(ntp), Some(dtai), None) = (fields.next(), fields.next(), fields.next()) else {
                return Err(bad(format!("bad line {line:?}")));
            };
            let ntp = number(ntp)?;
            if ntp % 86_400 != 0 {
                return Err(bad(format!("leap second not at 0h UTC: {line:?}")));
            }
            let dtai: i32 = dtai.parse().map_err(|_| bad(format!("bad TAI-UTC in {line:?}")))?;
            table.push((MJD_NTP_EPOCH + (ntp / 86_400) as i32, dtai as f64));
        }
    }
    // One second at a time, either sign: UT1-UTC has been falling since 2020, so a negative
    // leap second is possible. ponytail: the `#h` SHA-1 line is not verified (HTTPS plus these
    // structural checks are the guard); add the sha1 crate if the file ever comes over plain FTP.
    if table.is_empty() || !table.windows(2).all(|w| w[0].0 < w[1].0 && (w[1].1 - w[0].1).abs() == 1.0) {
        return Err(bad("table empty, not ascending or not in steps of one second".into()));
    }
    let expires = expires.ok_or_else(|| bad("no expiry line (#@)".into()))?;
    let updated = updated.ok_or_else(|| bad("no update line (#$)".into()))?;
    Ok(LeapSeconds { table, updated, expires })
}

impl LeapSeconds {
    /// Make this table the one used by every `Epoch<Utc>` conversion in the process.
    pub fn install(&self) -> Result<()> {
        doppio_core::time::set_leap_seconds(self.table.clone())
    }

    /// TAI-UTC in seconds on a UTC MJD day according to this table (10 s before 1972, as in doppio-core).
    pub fn tai_minus_utc(&self, mjd_day: i32) -> f64 {
        let i = self.table.partition_point(|&(d, _)| d <= mjd_day);
        self.table[i.saturating_sub(1)].1
    }

    /// Fail if `utc` is at or beyond the expiry of the table: a leap second may have been
    /// announced since the file was written, so a fresh copy is needed.
    pub fn ensure_covers(&self, utc: Epoch<Utc>) -> Result<()> {
        if utc >= self.expires {
            return Err(Error::out_of_range(
                "leap-second table",
                format!("{utc} is not before its expiry {}: refresh leap-seconds.list", self.expires),
            ));
        }
        Ok(())
    }
}
