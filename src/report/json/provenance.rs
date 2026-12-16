use super::{array_of_objects, kv_bool, kv_num, kv_str, quote};
use crate::KIRA_QC_VERSION;
use crate::core::metrics::{Agg, DuplicationStrategy, FinalMetrics};
use crate::core::model::{FinalizeContext, Mode};
use crate::report::{ALL_MODULE_ANCHORS, ModuleId};
use std::fmt::Write;
use xxhash_rust::xxh3::Xxh3;

/// Configuration and reference data used by the CLI to compute a report.
pub struct Provenance<'a> {
    pub aggregate: &'a Agg,
    pub custom_adapters: bool,
    pub memory_limit_mib: u64,
    pub stdin: bool,
}

pub(super) fn write_analysis(
    out: &mut String,
    metrics: &FinalMetrics,
    ctx: &FinalizeContext,
    modules: &[ModuleId],
    provenance: Option<&Provenance<'_>>,
) {
    out.push_str("  \"analysis\": {\n");
    kv_str(out, 2, "format", "fastq", true);
    kv_str(
        out,
        2,
        "profile",
        if metrics.fastqc_compatible {
            "fastqc-compatible"
        } else if let Some(quality) = &metrics.long_quality {
            quality.profile.name()
        } else {
            "short"
        },
        true,
    );
    kv_str(out, 2, "report_sample_key", &ctx.file_name, true);
    kv_str(
        out,
        2,
        "position_grouping",
        if ctx.nogroup {
            "per-cycle"
        } else {
            "fastqc-style"
        },
        true,
    );

    if let Some(provenance) = provenance {
        let agg = provenance.aggregate;
        kv_str(
            out,
            2,
            "input_source",
            if provenance.stdin { "stdin" } else { "file" },
            true,
        );
        let _ = writeln!(
            out,
            "    \"memory_limit_mib\": {},",
            provenance.memory_limit_mib
        );
        if ctx.mode == Mode::Short
            && (agg.cfg.plan.enabled(ModuleId::Duplication)
                || agg.cfg.plan.enabled(ModuleId::Overrepresented))
        {
            out.push_str("    \"duplication_sampling\": {\n");
            kv_str(
                out,
                3,
                "strategy",
                agg.cfg.duplication_strategy.as_str(),
                true,
            );
            kv_num(
                out,
                3,
                "comparison_bases",
                f64::from(agg.cfg.dup_length),
                true,
            );
            match agg.cfg.duplication_strategy {
                DuplicationStrategy::Prefix => {
                    let _ = writeln!(out, "      \"prefix_reads\": {},", agg.cfg.dup_window);
                }
                DuplicationStrategy::Sample { percent } => {
                    kv_num(out, 3, "key_sample_percent", f64::from(percent), true);
                }
                DuplicationStrategy::Exact => {}
                DuplicationStrategy::FastQc => {
                    kv_num(out, 3, "unique_key_freeze_limit", 100_000.0, true);
                }
            }
            let _ = writeln!(out, "      \"reads_retained\": {},", ctx.dup_window_reads);
            let _ = writeln!(out, "      \"total_reads\": {},", agg.total_reads);
            kv_num(
                out,
                3,
                "retained_read_fraction",
                ctx.dup_window_reads as f64 / agg.total_reads.max(1) as f64,
                true,
            );
            kv_bool(out, 3, "whole_file", ctx.dup_window_complete, false);
            out.push_str("    },\n");
        } else {
            out.push_str("    \"duplication_sampling\": null,\n");
        }
    }

    out.push_str("    \"kmer_sampling\": ");
    if modules.contains(&ModuleId::KmerContent) {
        out.push_str("{\n");
        kv_str(out, 3, "method", "one_window_per_read", true);
        kv_num(
            out,
            3,
            "k",
            crate::core::metrics::kmer_content::K as f64,
            true,
        );
        kv_num(
            out,
            3,
            "relative_bins",
            crate::core::metrics::kmer_content::BINS as f64,
            true,
        );
        let _ = writeln!(
            out,
            "      \"valid_windows\": {}",
            metrics.kmer_sampled_windows
        );
        out.push_str("    },\n");
    } else {
        out.push_str("null,\n");
    }
    write_module_availability(out, ctx, modules, provenance);
    write_thresholds(out, metrics, ctx.mode, modules);
    out.truncate(out.len() - 2);
    out.push_str("\n  },\n");
}

pub(super) fn write_references(out: &mut String, provenance: &Provenance<'_>) {
    let cfg = &provenance.aggregate.cfg;
    let adapters = cfg
        .adapters
        .adapters()
        .iter()
        .map(|a| (a.name.as_bytes(), a.probe.as_bytes()));
    out.push_str("  \"provenance\": {\n    \"adapters\": {\n");
    kv_str(
        out,
        3,
        "source",
        if provenance.custom_adapters {
            "custom"
        } else {
            "builtin"
        },
        true,
    );
    if !provenance.custom_adapters {
        kv_str(out, 3, "database_version", KIRA_QC_VERSION, true);
    }
    kv_num(out, 3, "entries", cfg.adapters.len() as f64, true);
    kv_bool(
        out,
        3,
        "scan_reverse_complement",
        cfg.mode == Mode::Long,
        true,
    );
    write_fingerprint(out, adapters);
    out.push_str("    },\n    \"contaminants\": {\n");
    let database = cfg.contaminants.database();
    kv_str(
        out,
        3,
        "source",
        if database.starts_with("custom-") {
            "custom"
        } else {
            "builtin"
        },
        true,
    );
    kv_str(out, 3, "database_version", database, true);
    kv_num(out, 3, "entries", cfg.contaminants.len() as f64, true);
    write_fingerprint(out, cfg.contaminants.provenance_entries());
    out.push_str("    }\n  },\n");
}

fn write_fingerprint<'a>(out: &mut String, records: impl Iterator<Item = (&'a [u8], &'a [u8])>) {
    let mut hash = Xxh3::new();
    for (name, sequence) in records {
        for field in [name, sequence] {
            hash.update(&(field.len() as u64).to_le_bytes());
            hash.update(field);
        }
    }
    kv_str(
        out,
        3,
        "fingerprint_algorithm",
        "xxh3-128-length-prefixed-v1",
        true,
    );
    kv_str(
        out,
        3,
        "fingerprint",
        &format!("{:032x}", hash.digest128()),
        false,
    );
    out.push('\n');
}

fn write_module_availability(
    out: &mut String,
    ctx: &FinalizeContext,
    modules: &[ModuleId],
    provenance: Option<&Provenance<'_>>,
) {
    let active: Vec<_> = modules.iter().map(|module| module.anchor()).collect();
    write_strings(out, "active_modules", active.iter().copied());
    write_strings(
        out,
        "ignored_modules",
        ALL_MODULE_ANCHORS
            .into_iter()
            .filter(|module| ctx.is_ignored(module)),
    );
    let unavailable: Vec<_> = ALL_MODULE_ANCHORS
        .into_iter()
        .filter(|module| !active.contains(module) && !ctx.is_ignored(module))
        .collect();
    array_of_objects(
        out,
        2,
        "unavailable_modules",
        &unavailable,
        |out, &module| {
            let reason = match (ctx.mode, module) {
                (Mode::Short, "per_tile_sequence_quality")
                    if provenance.is_some_and(|p| p.aggregate.per_tile.overflowed()) =>
                {
                    "tile_budget_exceeded"
                }
                (Mode::Short, "per_tile_sequence_quality") if provenance.is_some() => {
                    "no_usable_tile_data"
                }
                (Mode::Short, "per_tile_sequence_quality") => "tile_data_unavailable",
                (Mode::Short, "kmer_content") if cfg!(feature = "no-kmer") => {
                    "disabled_at_build_time"
                }
                (_, "kmer_content") if ctx.mode == Mode::Short => "not_requested",
                _ => "not_supported_by_profile",
            };
            kv_str(out, 4, "module", module, true);
            kv_str(out, 4, "reason", reason, false);
        },
    );
}

fn write_strings<'a>(out: &mut String, name: &str, values: impl Iterator<Item = &'a str>) {
    let _ = write!(out, "    \"{name}\": [");
    for (index, value) in values.enumerate() {
        if index > 0 {
            out.push_str(", ");
        }
        out.push_str(&quote(value));
    }
    out.push_str("],\n");
}

#[derive(Clone, Copy)]
struct Threshold {
    module: ModuleId,
    metric: &'static str,
    operator: &'static str,
    warn: Option<f64>,
    fail: f64,
}

fn write_thresholds(out: &mut String, metrics: &FinalMetrics, mode: Mode, modules: &[ModuleId]) {
    use ModuleId::*;
    let rule = |module, metric, operator, warn, fail| Threshold {
        module,
        metric,
        operator,
        warn: Some(warn),
        fail,
    };
    let mut rules = vec![
        Threshold {
            module: LengthDist,
            metric: "empty_reads",
            operator: ">",
            warn: None,
            fail: 0.0,
        },
        rule(AdapterContent, "max_adapter_percent", ">", 5.0, 10.0),
    ];
    if mode == Mode::Short {
        rules.extend([
            Threshold {
                module: LengthDist,
                metric: "distinct_lengths",
                operator: ">",
                warn: Some(1.0),
                fail: f64::NAN,
            },
            rule(PerBaseQual, "lower_quartile_q", "<", 10.0, 5.0),
            rule(PerBaseQual, "median_q", "<", 25.0, 20.0),
            rule(PerTile, "absolute_mean_deviation_q", ">", 5.0, 10.0),
            rule(PerSeqQual, "modal_mean_read_q", "<=", 27.0, 20.0),
            rule(
                PerBaseContent,
                "max_complementary_base_imbalance_percent",
                ">",
                10.0,
                20.0,
            ),
            rule(PerSeqGc, "model_deviation_percent", ">", 15.0, 30.0),
            rule(PerBaseN, "max_n_percent", ">", 5.0, 20.0),
            rule(Duplication, "deduplicated_percent", "<", 70.0, 50.0),
            rule(
                Overrepresented,
                "largest_sequence_frequency_percent",
                ">",
                0.1,
                1.0,
            ),
            rule(
                KmerContent,
                "significant_observed_expected_ratio",
                ">=",
                3.0,
                5.0,
            ),
            rule(
                KmerContent,
                "adjusted_probability_bound_required_for_ratio_rule",
                "<=",
                0.05,
                0.05,
            ),
        ]);
    } else {
        rules.extend([
            Threshold {
                module: PerSeqN,
                metric: "reads_above_10_percent_n_percent",
                operator: ">",
                warn: Some(5.0),
                fail: f64::NAN,
            },
            Threshold {
                module: PerSeqN,
                metric: "reads_above_20_percent_n_percent",
                operator: ">",
                warn: None,
                fail: 5.0,
            },
        ]);
        if let Some((fail, warn)) = metrics
            .long_quality
            .as_ref()
            .and_then(|quality| quality.profile.median_thresholds())
        {
            rules.push(rule(
                PerSeqQual,
                "median_rounded_read_q",
                "<",
                f64::from(warn),
                f64::from(fail),
            ));
        }
    }
    rules.retain(|threshold| modules.contains(&threshold.module));
    array_of_objects(out, 2, "thresholds", &rules, |out, rule| {
        kv_str(out, 4, "module", rule.module.anchor(), true);
        kv_str(out, 4, "metric", rule.metric, true);
        kv_str(out, 4, "operator", rule.operator, true);
        kv_num(out, 4, "warn", rule.warn.unwrap_or(f64::NAN), true);
        kv_num(out, 4, "fail", rule.fail, false);
    });
}
