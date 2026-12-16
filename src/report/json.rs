//! Machine-readable report.
//!
//! `fastqc_data.txt` is a legacy format that every consumer has to parse with
//! bespoke code. This emits the same numbers as JSON so pipelines can read them
//! directly.

use crate::core::metrics::{FinalMetrics, LONG_NX_PERCENTILES, LONG_QUALITY_THRESHOLDS};
use crate::core::model::{FinalizeContext, Mode};
use crate::report::{ModuleId, active_modules, format_timestamp, report_timestamp};
use crate::{FASTQC_FORMAT_VERSION, KIRA_QC_VERSION};
use anyhow::{Context, Result};
use std::fmt::{NumBuffer, Write as FmtWrite};
use std::fs;
use std::path::Path;

mod provenance;
pub use provenance::Provenance;

/// Schema version changes independently of the binary's release version.
pub const SCHEMA_VERSION: &str = "1.0";

pub fn write(path: &Path, metrics: &FinalMetrics, ctx: &FinalizeContext) -> Result<()> {
    write_report(path, render(metrics, ctx))
}

pub fn write_with_provenance(
    path: &Path,
    metrics: &FinalMetrics,
    ctx: &FinalizeContext,
    provenance: &Provenance<'_>,
) -> Result<()> {
    write_report(path, render_with_provenance(metrics, ctx, Some(provenance)))
}

fn write_report(path: &Path, text: String) -> Result<()> {
    fs::write(path, text).with_context(|| format!("failed to write {}", path.display()))
}

pub fn render(metrics: &FinalMetrics, ctx: &FinalizeContext) -> String {
    render_with_provenance(metrics, ctx, None)
}

fn render_with_provenance(
    metrics: &FinalMetrics,
    ctx: &FinalizeContext,
    sources: Option<&Provenance<'_>>,
) -> String {
    let mut o = String::with_capacity(64 * 1024);
    let ts = report_timestamp();

    o.push_str("{\n");
    kv_str(&mut o, 1, "tool", "kira-qc", true);
    kv_str(&mut o, 1, "version", KIRA_QC_VERSION, true);
    kv_str(&mut o, 1, "schema_version", SCHEMA_VERSION, true);
    kv_str(
        &mut o,
        1,
        "fastqc_format_version",
        FASTQC_FORMAT_VERSION,
        true,
    );
    let timestamp = format_timestamp(ts).replace(" UTC", "Z").replace(' ', "T");
    kv_str(&mut o, 1, "generated_at", &timestamp, true);
    kv_str(&mut o, 1, "filename", &ctx.source_filename, true);
    kv_str(&mut o, 1, "sample_name", &ctx.sample_name, true);
    kv_str(
        &mut o,
        1,
        "mode",
        match ctx.mode {
            Mode::Short => "short",
            Mode::Long => "long",
        },
        true,
    );

    kv_str(&mut o, 1, "encoding_source", ctx.encoding_source, true);
    kv_num(
        &mut o,
        1,
        "phred_offset",
        ctx.encoding.offset() as f64,
        true,
    );
    kv_bool(
        &mut o,
        1,
        "encoding_ambiguous",
        ctx.encoding_ambiguous,
        true,
    );
    // Statuses, keyed by module anchor so they are stable identifiers.
    let modules = active_modules(metrics, ctx);
    provenance::write_analysis(&mut o, metrics, ctx, &modules, sources);
    if let Some(sources) = sources {
        provenance::write_references(&mut o, sources);
    }
    indent(&mut o, 1);
    o.push_str("\"statuses\": {\n");
    for (i, m) in modules.iter().enumerate() {
        indent(&mut o, 2);
        let _ = write!(
            o,
            "\"{}\": \"{}\"",
            m.anchor(),
            m.status(metrics).as_str_lower()
        );
        o.push_str(if i + 1 < modules.len() { ",\n" } else { "\n" });
    }
    indent(&mut o, 1);
    o.push_str("},\n");

    if modules.contains(&ModuleId::Basic) {
        // Basic statistics.
        let b = &metrics.basic;
        indent(&mut o, 1);
        o.push_str("\"basic_statistics\": {\n");
        kv_str(&mut o, 2, "file_type", b.file_type, true);
        kv_str(&mut o, 2, "encoding", b.encoding, true);
        kv_uint(&mut o, 2, "total_sequences", b.total_sequences, true);
        kv_uint(&mut o, 2, "total_bases", b.total_bases, true);
        kv_uint(
            &mut o,
            2,
            "sequences_flagged_as_poor_quality",
            b.poor_quality_sequences,
            true,
        );
        kv_uint(&mut o, 2, "min_length", b.min_len, true);
        kv_uint(&mut o, 2, "max_length", b.max_len, true);
        kv_num(&mut o, 2, "percent_gc", b.gc_percent as f64, false);
        o.push('\n');
        indent(&mut o, 1);
        o.push_str("},\n");
    }

    if modules.contains(&ModuleId::PerBaseQual) {
        array_of_objects(
            &mut o,
            1,
            "per_base_quality",
            &metrics.per_base_qual,
            |o, r| {
                let _ = writeln!(o, "      \"base\": \"{}\",", r.group);
                kv_num(o, 3, "mean", r.mean, true);
                kv_num(o, 3, "median", r.median, true);
                kv_num(o, 3, "lower_quartile", r.lower_quartile, true);
                kv_num(o, 3, "upper_quartile", r.upper_quartile, true);
                kv_num(o, 3, "percentile_10", r.p10, true);
                kv_num(o, 3, "percentile_90", r.p90, false);
            },
        );
    }

    if modules.contains(&ModuleId::PerTile) {
        array_of_objects(&mut o, 1, "per_tile_quality", &metrics.per_tile, |o, r| {
            kv_uint(o, 3, "tile", u64::from(r.tile), true);
            if let Some(group) = r.lane_group {
                kv_uint(o, 3, "lane_group", u64::from(group) + 1, true);
            }
            let _ = writeln!(o, "      \"base\": \"{}\",", r.group);
            kv_num(o, 3, "mean_deviation", r.mean_deviation, false);
        });
    }

    if modules.contains(&ModuleId::PerSeqQual) {
        array_of_objects(
            &mut o,
            1,
            "per_sequence_quality",
            &metrics.per_seq_qual,
            |o, r| {
                kv_num(o, 3, "quality", r.mean_q as f64, true);
                kv_uint(o, 3, "count", r.count, false);
            },
        );
    }

    if modules.contains(&ModuleId::PerBaseContent) {
        array_of_objects(
            &mut o,
            1,
            "per_base_content",
            &metrics.per_base_content,
            |o, r| {
                let _ = writeln!(o, "      \"base\": \"{}\",", r.group);
                kv_num(o, 3, "g", r.g, true);
                kv_num(o, 3, "a", r.a, true);
                kv_num(o, 3, "t", r.t, true);
                kv_num(o, 3, "c", r.c, false);
            },
        );
    }

    if modules.contains(&ModuleId::PerSeqQual)
        && let Some(quality) = &metrics.long_quality
    {
        indent(&mut o, 1);
        o.push_str("\"long_read_quality\": {\n");
        kv_str(&mut o, 2, "profile", quality.profile.name(), true);
        indent(&mut o, 2);
        // Write with scientific notation and full significant precision.
        let _ = writeln!(
            o,
            "\"mean_base_error_probability\": {:.16e},",
            quality.mean_error_probability
        );
        if let Some((fail, warn)) = quality.profile.median_thresholds() {
            kv_num(
                &mut o,
                2,
                "median_quality_fail_below",
                f64::from(fail),
                true,
            );
            kv_num(
                &mut o,
                2,
                "median_quality_warn_below",
                f64::from(warn),
                true,
            );
        }
        array_of_objects(
            &mut o,
            2,
            "thresholds",
            &LONG_QUALITY_THRESHOLDS,
            |o, threshold| {
                let i = LONG_QUALITY_THRESHOLDS
                    .iter()
                    .position(|q| q == threshold)
                    .unwrap();
                kv_num(o, 4, "minimum_quality", *threshold as f64, true);
                let reads = metrics
                    .per_seq_qual
                    .iter()
                    .map(|r| r.count)
                    .sum::<u64>()
                    .max(1);
                let bases = metrics.basic.total_bases.max(1);
                kv_num(
                    o,
                    4,
                    "read_fraction",
                    quality.reads_at_or_above[i] as f64 / reads as f64,
                    true,
                );
                kv_num(
                    o,
                    4,
                    "base_fraction",
                    quality.bases_at_or_above[i] as f64 / bases as f64,
                    false,
                );
            },
        );
        let mut rows = Vec::new();
        if let Some(length) = &metrics.long_length {
            for ((label, _), counts) in length.bins.iter().zip(&quality.by_length) {
                for (score, &count) in counts.iter().enumerate() {
                    if count != 0 {
                        rows.push((label, score, count));
                    }
                }
            }
        }
        array_of_objects(
            &mut o,
            2,
            "quality_by_length",
            &rows,
            |o, (label, score, count)| {
                kv_str(o, 4, "length_bin", label, true);
                kv_num(o, 4, "quality", *score as f64, true);
                kv_uint(o, 4, "read_count", *count, false);
            },
        );
        o.truncate(o.len() - 2);
        o.push_str("\n  },\n");
    }

    if modules.contains(&ModuleId::PerSeqGc) {
        array_of_objects(&mut o, 1, "per_sequence_gc", &metrics.per_seq_gc, |o, r| {
            kv_num(o, 3, "gc_percent", r.gc as f64, true);
            kv_num(o, 3, "count", r.count, false);
        });
    }

    if modules.contains(&ModuleId::PerBaseN) {
        array_of_objects(&mut o, 1, "per_base_n", &metrics.per_base_n, |o, r| {
            let _ = writeln!(o, "      \"base\": \"{}\",", r.group);
            kv_num(o, 3, "n_percent", r.n_percent, false);
        });
    }

    if modules.contains(&ModuleId::PerSeqN) {
        array_of_objects(&mut o, 1, "per_sequence_n", &metrics.per_seq_n, |o, r| {
            kv_num(o, 3, "n_percent", r.n_percent as f64, true);
            kv_uint(o, 3, "count", r.count, false);
        });
    }

    if modules.contains(&ModuleId::LengthDist) {
        if let Some(ref ll) = metrics.long_length {
            indent(&mut o, 1);
            o.push_str("\"length_summary\": {\n");
            kv_uint(&mut o, 2, "min", ll.min, true);
            kv_uint(&mut o, 2, "max", ll.max, true);
            kv_num(&mut o, 2, "mean", ll.mean, true);
            kv_num(&mut o, 2, "median", ll.median, true);
            for (percent, n) in LONG_NX_PERCENTILES.iter().zip(ll.nx) {
                kv_uint(&mut o, 2, &format!("n{percent}"), n, true);
            }
            kv_uint(&mut o, 2, "l50", ll.l50, true);
            kv_uint(&mut o, 2, "l90", ll.l90, true);
            kv_uint(&mut o, 2, "total_bases", ll.total_bases, true);
            indent(&mut o, 2);
            o.push_str("\"bins\": [\n");
            for (i, (label, count)) in ll.bins.iter().enumerate() {
                indent(&mut o, 3);
                let _ = write!(o, "{{\"range\": {}, \"count\": {}}}", quote(label), count);
                o.push_str(if i + 1 < ll.bins.len() { ",\n" } else { "\n" });
            }
            indent(&mut o, 2);
            o.push_str("]\n");
            indent(&mut o, 1);
            o.push_str("},\n");
        } else {
            array_of_objects(
                &mut o,
                1,
                "length_distribution",
                &metrics.length_dist,
                |o, r| {
                    kv_uint(o, 3, "length", r.length, true);
                    kv_uint(o, 3, "count", r.count, false);
                },
            );
        }
    }

    if modules.contains(&ModuleId::Duplication) {
        indent(&mut o, 1);
        o.push_str("\"duplication\": {\n");
        let dedup = metrics
            .duplication_summary
            .as_ref()
            .map(|s| s.total_deduplicated_percent)
            .unwrap_or(100.0);
        kv_num(&mut o, 2, "total_deduplicated_percent", dedup, true);
        kv_uint(&mut o, 2, "reads_analysed", ctx.dup_window_reads, true);
        kv_bool(&mut o, 2, "whole_file", ctx.dup_window_complete, true);
        if let Some(summary) = &metrics.duplication_summary {
            kv_str(&mut o, 2, "strategy", summary.strategy.as_str(), true);
            if let crate::core::metrics::DuplicationStrategy::Sample { percent } = summary.strategy
            {
                kv_num(&mut o, 2, "key_sample_percent", f64::from(percent), true);
            }
        }
        indent(&mut o, 2);
        o.push_str("\"levels\": [\n");
        for (i, r) in metrics.duplication.iter().enumerate() {
            indent(&mut o, 3);
            let _ = write!(
                o,
                "{{\"level\": {}, \"percent_of_deduplicated\": {}, \"percent_of_total\": {}}}",
                quote(r.level),
                num(r.percent_of_deduplicated),
                num(r.percent_of_total)
            );
            o.push_str(if i + 1 < metrics.duplication.len() {
                ",\n"
            } else {
                "\n"
            });
        }
        indent(&mut o, 2);
        o.push_str("]\n");
        indent(&mut o, 1);
        o.push_str("},\n");
    }

    if modules.contains(&ModuleId::Overrepresented) {
        kv_str(
            &mut o,
            1,
            "contaminant_database",
            &metrics.contaminant_database,
            true,
        );
        array_of_objects(
            &mut o,
            1,
            "overrepresented_sequences",
            &metrics.overrepresented,
            |o, r| {
                kv_str(o, 3, "sequence", &r.sequence, true);
                kv_uint(o, 3, "count", r.count, true);
                kv_num(o, 3, "percent", r.percent, true);
                kv_str(o, 3, "possible_source", &r.source, true);
                indent(o, 3);
                o.push_str("\"matches\": [");
                for (i, hit) in r.contaminant_matches.iter().enumerate() {
                    if i > 0 {
                        o.push_str(", ");
                    }
                    let _ = write!(
                        o,
                        "{{\"name\": {}, \"reverse_complement\": {}, \"overlap_bp\": {}, \"mismatches\": {}, \"identity_percent\": {}, \"reference_coverage_percent\": {}}}",
                        quote(&hit.name),
                        hit.reverse_complement,
                        hit.overlap,
                        hit.mismatches,
                        num(hit.identity_percent()),
                        num(hit.reference_coverage_percent()),
                    );
                }
                o.push_str("]\n");
            },
        );
    }

    if modules.contains(&ModuleId::AdapterContent) {
        write_adapter_rows(
            &mut o,
            "adapter_content",
            &metrics.adapter_content,
            &metrics.adapter_names,
        );
        if ctx.mode == Mode::Short {
            write_adapter_rows(
                &mut o,
                "fastqc_adapter_content",
                &metrics.fastqc_adapter_content,
                &metrics.adapter_names,
            );
            kv_str(
                &mut o,
                1,
                "fastqc_adapter_status",
                metrics.fastqc_adapter_status.as_str_lower(),
                true,
            );
            indent(&mut o, 1);
            o.push_str("\"adapter_position_coverage\": [");
            for (i, coverage) in metrics.adapter_position_coverage.iter().enumerate() {
                if i > 0 {
                    o.push_str(", ");
                }
                let _ = write!(o, "{coverage}");
            }
            o.push_str("],\n");
        }
    }

    if modules.contains(&ModuleId::KmerContent) {
        kv_str(&mut o, 1, "kmer_model", "one_window_per_read", true);
        kv_uint(
            &mut o,
            1,
            "kmer_sampled_windows",
            metrics.kmer_sampled_windows,
            true,
        );
        array_of_objects(&mut o, 1, "kmer_content", &metrics.kmer_rows, |o, r| {
            kv_str(o, 3, "sequence", &r.sequence, true);
            kv_uint(o, 3, "count", r.count, true);
            kv_num(o, 3, "adjusted_probability_bound", r.p_value, true);
            kv_num(o, 3, "obs_exp_max", r.obs_exp, true);
            kv_num(
                o,
                3,
                "relative_position_percent",
                f64::from(r.max_pos),
                false,
            );
        });
    }

    // Every top-level field, including statuses, ends with a comma and newline.
    o.truncate(o.len() - 2);
    o.push_str("\n}\n");
    o
}

fn write_adapter_rows(
    out: &mut String,
    key: &str,
    rows: &[crate::core::metrics::AdapterRow],
    names: &[String],
) {
    array_of_objects(out, 1, key, rows, |o, row| {
        let _ = writeln!(o, "      \"position\": \"{}\",", row.group);
        indent(o, 3);
        o.push_str("\"adapters\": {");
        for (i, (name, value)) in names.iter().zip(&row.values).enumerate() {
            if i > 0 {
                o.push_str(", ");
            }
            let _ = write!(o, "{}: {}", quote(name), num(*value));
        }
        o.push_str("}\n");
    });
}

fn indent(o: &mut String, level: usize) {
    for _ in 0..level {
        o.push_str("  ");
    }
}

fn kv_str(o: &mut String, level: usize, key: &str, value: &str, comma: bool) {
    indent(o, level);
    let _ = write!(o, "\"{}\": {}", key, quote(value));
    if comma {
        o.push(',');
    }
    o.push('\n');
}

// Keep integral counters exact above the f64 integer precision limit.
fn kv_uint(o: &mut String, level: usize, key: &str, value: u64, comma: bool) {
    indent(o, level);
    o.push('"');
    o.push_str(key);
    o.push_str("\": ");
    o.push_str(value.format_into(&mut NumBuffer::new()));
    o.push_str(if comma { ",\n" } else { "\n" });
}

fn kv_num(o: &mut String, level: usize, key: &str, value: f64, comma: bool) {
    indent(o, level);
    let _ = write!(o, "\"{}\": {}", key, num(value));
    if comma {
        o.push(',');
    }
    o.push('\n');
}

fn kv_bool(o: &mut String, level: usize, key: &str, value: bool, comma: bool) {
    indent(o, level);
    let _ = write!(o, "\"{}\": {}", key, value);
    if comma {
        o.push(',');
    }
    o.push('\n');
}

fn array_of_objects<T, F>(o: &mut String, level: usize, key: &str, rows: &[T], mut body: F)
where
    F: FnMut(&mut String, &T),
{
    array_of_objects_inner(o, level, key, rows, &mut body);
    o.push_str(",\n");
}

fn array_of_objects_inner<T, F>(o: &mut String, level: usize, key: &str, rows: &[T], body: &mut F)
where
    F: FnMut(&mut String, &T),
{
    indent(o, level);
    let _ = write!(o, "\"{}\": [", key);
    if rows.is_empty() {
        o.push(']');
        return;
    }
    o.push('\n');
    for (i, r) in rows.iter().enumerate() {
        indent(o, level + 1);
        o.push_str("{\n");
        body(o, r);
        indent(o, level + 1);
        o.push('}');
        if i + 1 < rows.len() {
            o.push(',');
        }
        o.push('\n');
    }
    indent(o, level);
    o.push(']');
}

/// JSON string literal with the escapes the spec requires.
pub fn quote(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            '\u{08}' => out.push_str("\\b"),
            '\u{0c}' => out.push_str("\\f"),
            c if (c as u32) < 0x20 => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

/// JSON numbers must be finite; NaN and infinities become `null`.
fn num(v: f64) -> impl std::fmt::Display {
    std::fmt::from_fn(move |f| {
        if !v.is_finite() {
            f.write_str("null")
        } else if v == v.trunc() && v.abs() < 1e15 {
            f.write_str((v as i64).format_into(&mut NumBuffer::new()))
        } else if v.abs() < 1e-6 {
            write!(f, "{v:.6e}")
        } else {
            write!(f, "{v:.6}")
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strings_are_escaped() {
        assert_eq!(quote("a\"b"), "\"a\\\"b\"");
        assert_eq!(quote("a\\b"), "\"a\\\\b\"");
        assert_eq!(quote("a\nb"), "\"a\\nb\"");
        assert_eq!(quote("\u{1}"), "\"\\u0001\"");
    }

    #[test]
    fn integer_counters_do_not_round_through_floating_point() {
        let mut text = String::new();
        kv_uint(&mut text, 1, "reads", (1u64 << 53) + 1, true);
        kv_uint(&mut text, 1, "bases", u64::MAX, false);
        assert_eq!(
            text,
            "  \"reads\": 9007199254740993,\n  \"bases\": 18446744073709551615\n"
        );
    }

    #[test]
    fn numbers_are_finite() {
        assert_eq!(num(f64::NAN).to_string(), "null");
        assert_eq!(num(f64::INFINITY).to_string(), "null");
        assert_eq!(num(3.0).to_string(), "3");
        assert_eq!(num(2.5).to_string(), "2.500000");
        assert_eq!(num(1e-10).to_string(), "1.000000e-10");
    }
}
