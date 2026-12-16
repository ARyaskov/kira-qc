mod charts;
pub mod fastqc_txt;
pub mod html;
pub mod json;
#[cfg(feature = "latex")]
pub mod latex;
pub mod summary_txt;
pub mod zip;

use std::io::{BufWriter, Write};

fn write_buffered(
    writer: impl Write,
    render: impl FnOnce(&mut dyn Write) -> anyhow::Result<()>,
) -> anyhow::Result<()> {
    let mut buffered = BufWriter::new(writer);
    render(&mut buffered)?;
    buffered.flush()?;
    Ok(())
}

pub use crate::core::analysis_plan::{
    ALL_MODULE_ANCHORS, ModuleId, active_modules, resolve_limits_key,
};

/// Report timestamp, overridable through `SOURCE_DATE_EPOCH` so that a run can
/// be reproduced byte for byte.
pub fn report_timestamp() -> u64 {
    if let Ok(v) = std::env::var("SOURCE_DATE_EPOCH")
        && let Ok(secs) = v.trim().parse::<u64>()
    {
        return secs;
    }
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0)
}

/// Civil date/time from a Unix timestamp (Howard Hinnant's algorithm).
pub fn format_timestamp(ts: u64) -> String {
    let days = (ts / 86_400) as i64;
    let secs = (ts % 86_400) as u32;
    let hour = secs / 3_600;
    let min = (secs % 3_600) / 60;
    let sec = secs % 60;

    let z = days + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = mp + if mp < 10 { 3 } else { -9 };
    let year = y + if m <= 2 { 1 } else { 0 };

    format!(
        "{:04}-{:02}-{:02} {:02}:{:02}:{:02} UTC",
        year, m, d, hour, min, sec
    )
}

/// Thousands separators for report tables.
pub fn fmt_int(v: u64) -> String {
    let mut digits = std::fmt::NumBuffer::new();
    let s = v.format_into(&mut digits);
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    let len = s.len();
    for (i, ch) in s.chars().enumerate() {
        if i != 0 && (len - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(ch);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn buffered_report_surfaces_failure_at_the_final_flush() {
        struct Full;
        impl Write for Full {
            fn write(&mut self, _data: &[u8]) -> std::io::Result<usize> {
                Err(std::io::Error::other("disk full"))
            }

            fn flush(&mut self) -> std::io::Result<()> {
                Ok(())
            }
        }
        let result = write_buffered(Full, |writer| {
            writer.write_all(b"report")?;
            Ok(())
        });
        assert_eq!(result.unwrap_err().to_string(), "disk full");
    }

    #[test]
    fn timestamp_formatting_is_stable() {
        assert_eq!(format_timestamp(0), "1970-01-01 00:00:00 UTC");
        assert_eq!(format_timestamp(1_700_000_000), "2023-11-14 22:13:20 UTC");
    }

    #[test]
    fn integers_get_separators() {
        assert_eq!(fmt_int(0), "0");
        assert_eq!(fmt_int(999), "999");
        assert_eq!(fmt_int(1_000), "1,000");
        assert_eq!(fmt_int(1_234_567), "1,234,567");
    }
}
