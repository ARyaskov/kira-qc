use crate::core::metrics::{FinalMetrics, LONG_NX_PERCENTILES, LONG_QUALITY_THRESHOLDS};
use crate::core::model::{FinalizeContext, Mode, Status};
use crate::report::{ModuleId, active_modules, fmt_int, format_timestamp, report_timestamp};
use crate::{KIRA_QC_VERSION, core::metrics::BasicStats};
use anyhow::{Context, Result};
use std::fmt::Write as FmtWrite;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

pub use super::charts::esc;
use super::charts::{
    PLOT_H, PLOT_W, auto_range, svg_adapter_lines, svg_bars, svg_bars_xbands, svg_base_content,
    svg_boxplot, svg_category_bars, svg_category_lines, svg_line_ybands, svg_tile_heatmap,
};

pub fn write(path: &Path, metrics: &FinalMetrics, ctx: &FinalizeContext) -> Result<()> {
    let html = render(metrics, ctx)?;
    let file =
        File::create(path).with_context(|| format!("failed to create {}", path.display()))?;
    let mut w = BufWriter::new(file);
    w.write_all(html.as_bytes())?;
    w.flush()?;
    Ok(())
}

pub fn render(metrics: &FinalMetrics, ctx: &FinalizeContext) -> Result<String> {
    let mut html = String::with_capacity(256 * 1024);
    let ts = report_timestamp();
    let modules = active_modules(metrics, ctx);

    writeln!(html, "<!DOCTYPE html>")?;
    writeln!(html, "<html lang=\"en\">")?;
    writeln!(html, "<head>")?;
    writeln!(html, "<meta charset=\"utf-8\"/>")?;
    writeln!(
        html,
        "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\"/>"
    )?;
    writeln!(
        html,
        "<title>kira-qc report: {}</title>",
        esc(&ctx.sample_name)
    )?;
    write_style(&mut html)?;
    writeln!(html, "</head>")?;
    writeln!(html, "<body>")?;

    let mode_label = match ctx.mode {
        Mode::Short => "Short-read (Illumina)",
        Mode::Long => "Long-read (ONT / PacBio)",
    };

    writeln!(html, "<div class=\"page\">")?;
    writeln!(html, "<aside class=\"sidebar\">")?;
    writeln!(html, "<h2 id=\"summary\">Summary</h2>")?;
    writeln!(html, "<ul>")?;
    for m in &modules {
        writeln!(
            html,
            "<li>{} <a href=\"#{}\">{}</a></li>",
            status_icon_svg(m.status(metrics), 14),
            m.anchor(),
            esc(m.title())
        )?;
    }
    writeln!(html, "</ul>")?;
    writeln!(html, "</aside>")?;

    writeln!(html, "<main class=\"main\">")?;
    writeln!(html, "<h1>kira-qc report</h1>")?;
    writeln!(
        html,
        "<div class=\"meta\">File: {}<br/>Mode: {}<br/>kira-qc {}<br/>Generated: {}</div>",
        esc(&ctx.file_name),
        mode_label,
        esc(KIRA_QC_VERSION),
        esc(&format_timestamp(ts))
    )?;

    writeln!(
        html,
        "<p>Phred+{} ({})</p>",
        ctx.encoding.offset(),
        esc(ctx.encoding_source)
    )?;
    if ctx.encoding_ambiguous {
        note(
            &mut html,
            "Ambiguous quality encoding. Verify the offset against run metadata and use --phred-offset to override it.",
        )?;
    }
    for m in &modules {
        section_header(&mut html, m.status(metrics), m.title(), m.anchor())?;
        section_body(&mut html, *m, metrics, ctx)?;
        section_footer(&mut html)?;
    }

    writeln!(html, "<div class=\"meta\">Produced by kira-qc</div>")?;
    writeln!(html, "</main>")?;
    writeln!(html, "</div>")?;
    writeln!(html, "</body></html>")?;
    Ok(html)
}

fn write_style(html: &mut String) -> Result<()> {
    writeln!(html, "<style>")?;
    writeln!(
        html,
        "body{{font-family:Arial,Helvetica,sans-serif;margin:0;background:#eee;color:#222;}}"
    )?;
    writeln!(
        html,
        ".page{{display:flex;align-items:flex-start;gap:16px;padding:16px;}}"
    )?;
    writeln!(
        html,
        ".sidebar{{width:260px;position:sticky;top:16px;align-self:flex-start;background:#f6f6f6;border:1px solid #ddd;border-radius:4px;padding:10px;}}"
    )?;
    writeln!(html, ".sidebar h2{{margin:4px 0 8px 0;font-size:16px;}}")?;
    writeln!(html, ".sidebar ul{{list-style:none;margin:0;padding:0;}}")?;
    writeln!(
        html,
        ".sidebar li{{display:flex;align-items:center;gap:8px;padding:4px 0;font-size:13px;}}"
    )?;
    writeln!(html, ".sidebar a{{color:#003366;text-decoration:none;}}")?;
    writeln!(html, ".sidebar a:hover{{text-decoration:underline;}}")?;
    writeln!(
        html,
        ".main{{flex:1;min-width:0;background:#fff;border:1px solid #ddd;border-radius:4px;box-shadow:0 1px 3px rgba(0,0,0,0.08);padding:16px 20px;}}"
    )?;
    writeln!(html, "h1{{margin:0 0 6px 0;font-size:22px;}}")?;
    writeln!(html, "h2{{margin:20px 0 6px 0;font-size:18px;}}")?;
    writeln!(
        html,
        ".meta{{color:#555;font-size:12px;margin-bottom:12px;}}"
    )?;
    writeln!(
        html,
        ".module{{padding:8px 0 14px 0;border-bottom:1px solid #eee;}}"
    )?;
    writeln!(html, ".module:last-child{{border-bottom:none;}}")?;
    writeln!(
        html,
        ".module h2{{display:flex;align-items:center;gap:8px;}}"
    )?;
    writeln!(html, ".plot{{margin:8px 0 6px 0;overflow-x:auto;}}")?;
    writeln!(
        html,
        ".desc{{color:#444;font-size:13px;max-width:1000px;margin:4px 0 10px 0;}}"
    )?;
    writeln!(
        html,
        ".note{{color:#666;font-size:12px;font-style:italic;margin:4px 0 8px 0;}}"
    )?;
    writeln!(html, ".tablewrap{{overflow-x:auto;max-height:520px;}}")?;
    writeln!(
        html,
        ".table{{border-collapse:collapse;width:100%;max-width:1000px;font-size:12px;}}"
    )?;
    writeln!(
        html,
        ".table th,.table td{{border:1px solid #ddd;padding:4px 6px;text-align:right;}}"
    )?;
    writeln!(
        html,
        ".table th:first-child,.table td:first-child{{text-align:left;}}"
    )?;
    writeln!(
        html,
        ".table td.seq{{font-family:monospace;text-align:left;}}"
    )?;
    writeln!(
        html,
        ".bs-table{{border-collapse:collapse;font-size:12px;width:420px;}}"
    )?;
    writeln!(
        html,
        ".bs-table th{{background:#3b6ea5;color:#fff;text-align:left;padding:4px 6px;border:1px solid #2f5a86;}}"
    )?;
    writeln!(
        html,
        ".bs-table td{{border:1px solid #ddd;padding:4px 6px;text-align:left;}}"
    )?;
    writeln!(html, "details{{margin:6px 0 0 0;}}")?;
    writeln!(
        html,
        ".back{{font-size:12px;margin-top:6px;display:inline-block;}}"
    )?;
    writeln!(
        html,
        "section:target{{outline:2px solid #99c;outline-offset:4px;border-radius:4px;}}"
    )?;
    writeln!(html, "svg{{background:#fafafa;border:1px solid #e5e5e5;}}")?;
    writeln!(html, "</style>")?;
    Ok(())
}

fn section_body(
    out: &mut String,
    module: ModuleId,
    metrics: &FinalMetrics,
    ctx: &FinalizeContext,
) -> Result<()> {
    match module {
        ModuleId::Basic => basic_stats(out, metrics, ctx),
        ModuleId::PerBaseQual => per_base_quality(out, metrics),
        ModuleId::PerTile => per_tile(out, metrics),
        ModuleId::PerSeqQual => per_seq_quality(out, metrics, ctx),
        ModuleId::PerBaseContent => per_base_content(out, metrics),
        ModuleId::PerSeqGc => per_seq_gc(out, metrics),
        ModuleId::PerBaseN => per_base_n(out, metrics),
        ModuleId::PerSeqN => per_seq_n(out, metrics),
        ModuleId::LengthDist => length_dist(out, metrics),
        ModuleId::Duplication => duplication(out, metrics, ctx),
        ModuleId::Overrepresented => overrep(out, metrics, ctx),
        ModuleId::AdapterContent => adapter_content(out, metrics, ctx),
        ModuleId::KmerContent => kmer_content(out, metrics),
    }
}

fn module_desc(out: &mut String, text: &str) -> Result<()> {
    writeln!(out, "<p class=\"desc\">{}</p>", esc(text))?;
    Ok(())
}

fn note(out: &mut String, text: &str) -> Result<()> {
    writeln!(out, "<p class=\"note\">{}</p>", esc(text))?;
    Ok(())
}

fn status_icon_svg(status: Status, size: u32) -> String {
    let (fill, mark) = match status {
        Status::Pass => ("#2e8b57", "M6 10 L10 14 L18 6"),
        Status::Warn => ("#e6a400", "M11 5 L11 13 M11 16 L11 18"),
        Status::Fail => ("#c00000", "M6 6 L18 18 M18 6 L6 18"),
    };
    format!(
        "<svg width=\"{s}\" height=\"{s}\" viewBox=\"0 0 24 24\" role=\"img\" aria-label=\"{a}\"><circle cx=\"12\" cy=\"12\" r=\"11\" fill=\"{f}\"/><path d=\"{p}\" stroke=\"#fff\" stroke-width=\"2\" fill=\"none\" stroke-linecap=\"round\" stroke-linejoin=\"round\"/></svg>",
        s = size,
        a = status.as_str_upper(),
        f = fill,
        p = mark
    )
}

fn section_header(out: &mut String, status: Status, title: &str, id: &str) -> Result<()> {
    writeln!(out, "<section id=\"{}\" class=\"module\">", id)?;
    writeln!(
        out,
        "<h2>{} {}</h2>",
        status_icon_svg(status, 16),
        esc(title)
    )?;
    Ok(())
}

fn section_footer(out: &mut String) -> Result<()> {
    writeln!(
        out,
        "<a class=\"back\" href=\"#summary\">Back to Summary</a>"
    )?;
    writeln!(out, "</section>")?;
    Ok(())
}

/// Collapsible data table.
fn table<F>(out: &mut String, summary: &str, f: F) -> Result<()>
where
    F: FnOnce(&mut String) -> Result<()>,
{
    writeln!(
        out,
        "<details><summary>{}</summary><div class=\"tablewrap\"><table class=\"table\">",
        esc(summary)
    )?;
    f(out)?;
    writeln!(out, "</table></div></details>")?;
    Ok(())
}

fn basic_stats(out: &mut String, metrics: &FinalMetrics, ctx: &FinalizeContext) -> Result<()> {
    module_desc(
        out,
        "Summary of input size, read counts, length range and GC%. A wide length range or unusual GC can indicate mixed libraries or contamination.",
    )?;
    let b = &metrics.basic;
    writeln!(out, "<table class=\"bs-table\">")?;
    writeln!(out, "<tr><th>Measure</th><th>Value</th></tr>")?;
    writeln!(
        out,
        "<tr><td>Filename</td><td>{}</td></tr>",
        esc(&ctx.file_name)
    )?;
    writeln!(
        out,
        "<tr><td>File type</td><td>{}</td></tr>",
        esc(b.file_type)
    )?;
    writeln!(
        out,
        "<tr><td>Encoding</td><td>{}</td></tr>",
        esc(b.encoding)
    )?;
    writeln!(
        out,
        "<tr><td>Total Sequences</td><td>{}</td></tr>",
        fmt_int(b.total_sequences)
    )?;
    writeln!(
        out,
        "<tr><td>Total Bases</td><td>{}</td></tr>",
        esc(&BasicStats::format_bases(b.total_bases))
    )?;
    writeln!(
        out,
        "<tr><td>Sequences flagged as poor quality</td><td>{}</td></tr>",
        fmt_int(b.poor_quality_sequences)
    )?;
    writeln!(
        out,
        "<tr><td>Sequence length</td><td>{}</td></tr>",
        esc(&b.length_range())
    )?;
    writeln!(out, "<tr><td>%GC</td><td>{}</td></tr>", b.gc_percent)?;
    writeln!(out, "</table>")?;
    Ok(())
}

fn per_base_quality(out: &mut String, metrics: &FinalMetrics) -> Result<()> {
    module_desc(
        out,
        "Quality score distribution at each base position. Systematic drops toward read ends usually reflect sequencing chemistry degradation or adapter read-through.",
    )?;
    let max_q = metrics
        .per_base_qual
        .iter()
        .map(|r| r.p90.max(r.mean))
        .fold(40.0, f64::max);
    svg_boxplot(out, &metrics.per_base_qual, PLOT_W, PLOT_H, max_q)?;
    table(out, "Data", |o| {
        writeln!(
            o,
            "<tr><th>Base</th><th>Mean</th><th>Median</th><th>Lower Quartile</th><th>Upper Quartile</th><th>10th Percentile</th><th>90th Percentile</th></tr>"
        )?;
        for r in &metrics.per_base_qual {
            writeln!(
                o,
                "<tr><td>{}</td><td>{:.1}</td><td>{}</td><td>{}</td><td>{}</td><td>{}</td><td>{}</td></tr>",
                esc(&r.group.label()),
                r.mean,
                r.median,
                r.lower_quartile,
                r.upper_quartile,
                r.p10,
                r.p90
            )?;
        }
        Ok(())
    })
}

fn per_tile(out: &mut String, metrics: &FinalMetrics) -> Result<()> {
    module_desc(
        out,
        "Deviation of each flowcell tile from the average quality at that position. Cold spots point at a physical problem on the flowcell rather than at the library.",
    )?;
    svg_tile_heatmap(out, metrics, PLOT_W, PLOT_H)?;
    table(out, "Data", |o| {
        writeln!(
            o,
            "<tr><th>Tile</th><th>Base</th><th>Mean deviation</th></tr>"
        )?;
        for r in &metrics.per_tile {
            writeln!(
                o,
                "<tr><td>{}</td><td>{}</td><td>{:.3}</td></tr>",
                r.tile_label(),
                esc(&r.group.label()),
                r.mean_deviation
            )?;
        }
        Ok(())
    })
}

fn per_seq_quality(out: &mut String, metrics: &FinalMetrics, ctx: &FinalizeContext) -> Result<()> {
    module_desc(
        out,
        "Distribution of mean quality per read. A left-shifted distribution indicates a globally low-quality run or a mixture of good and bad reads.",
    )?;
    if ctx.mode == Mode::Long {
        note(
            out,
            "Long-read mode averages error probabilities before converting back to a Phred score, which is the convention used by NanoPlot and related tools.",
        )?;
    }
    if let Some(quality) = &metrics.long_quality {
        note(
            out,
            &format!(
                "Profile {}. Mean base error probability {:.6e}.",
                quality.profile.name(),
                quality.mean_error_probability
            ),
        )?;
        let reads = metrics
            .per_seq_qual
            .iter()
            .map(|r| r.count)
            .sum::<u64>()
            .max(1);
        let bases = metrics.basic.total_bases.max(1);
        table(out, "Quality thresholds", |o| {
            writeln!(
                o,
                "<tr><th>Minimum Q</th><th>Reads (%)</th><th>Bases (%)</th></tr>"
            )?;
            for (i, threshold) in LONG_QUALITY_THRESHOLDS.iter().enumerate() {
                writeln!(
                    o,
                    "<tr><td>{threshold}</td><td>{:.2}</td><td>{:.2}</td></tr>",
                    quality.reads_at_or_above[i] as f64 * 100.0 / reads as f64,
                    quality.bases_at_or_above[i] as f64 * 100.0 / bases as f64
                )?;
            }
            Ok(())
        })?;
    }
    let data: Vec<(f64, f64)> = metrics
        .per_seq_qual
        .iter()
        .map(|r| (r.mean_q as f64, r.count as f64))
        .collect();
    svg_bars(out, &data, PLOT_W, PLOT_H, "Mean Q", "Count")?;
    table(out, "Data", |o| {
        writeln!(o, "<tr><th>Quality</th><th>Count</th></tr>")?;
        for r in &metrics.per_seq_qual {
            writeln!(
                o,
                "<tr><td>{}</td><td>{}</td></tr>",
                r.mean_q,
                fmt_int(r.count)
            )?;
        }
        Ok(())
    })
}

fn per_base_content(out: &mut String, metrics: &FinalMetrics) -> Result<()> {
    module_desc(
        out,
        "Percentage of each base at each position. The module flags |A-T| and |G-C| imbalance, so a GC-rich genome is not reported as bias.",
    )?;
    legend_base_content(out)?;
    svg_base_content(out, &metrics.per_base_content, PLOT_W, PLOT_H)?;
    table(out, "Data", |o| {
        writeln!(
            o,
            "<tr><th>Base</th><th>G</th><th>A</th><th>T</th><th>C</th></tr>"
        )?;
        for r in &metrics.per_base_content {
            writeln!(
                o,
                "<tr><td>{}</td><td>{:.1}</td><td>{:.1}</td><td>{:.1}</td><td>{:.1}</td></tr>",
                esc(&r.group.label()),
                r.g,
                r.a,
                r.t,
                r.c
            )?;
        }
        Ok(())
    })
}

fn per_seq_gc(out: &mut String, metrics: &FinalMetrics) -> Result<()> {
    module_desc(
        out,
        "Distribution of GC% across reads, compared against a fitted normal distribution. Broad or multi-modal shapes suggest contamination or mixed libraries.",
    )?;
    let data: Vec<(f64, f64)> = metrics
        .per_seq_gc
        .iter()
        .map(|r| (r.gc as f64, r.count))
        .collect();
    svg_bars_xbands(
        out,
        &data,
        PLOT_W,
        PLOT_H,
        0.0,
        100.0,
        &[(40.0, 60.0, "#cdeccf")],
        "GC%",
        "Count",
    )?;
    table(out, "Data", |o| {
        writeln!(o, "<tr><th>GC%</th><th>Count</th></tr>")?;
        for r in &metrics.per_seq_gc {
            writeln!(o, "<tr><td>{}</td><td>{}</td></tr>", r.gc, r.count)?;
        }
        Ok(())
    })
}

fn per_base_n(out: &mut String, metrics: &FinalMetrics) -> Result<()> {
    module_desc(
        out,
        "Proportion of Ns at each position. Spikes suggest base-calling failures or low-complexity regions.",
    )?;
    let data: Vec<(f64, f64)> = metrics
        .per_base_n
        .iter()
        .map(|r| (r.group.mid(), r.n_percent))
        .collect();
    let (y_min, y_max) = auto_range(data.iter().map(|(_, y)| *y), 0.0, 100.0);
    svg_line_ybands(
        out,
        &data,
        PLOT_W,
        PLOT_H,
        y_min,
        y_max,
        "#555",
        &[
            (0.0, 5.0, "#cdeccf"),
            (5.0, 20.0, "#ffe5b4"),
            (20.0, 100.0, "#f4c7c3"),
        ],
        "Position",
        "% N",
    )?;
    table(out, "Data", |o| {
        writeln!(o, "<tr><th>Base</th><th>N%</th></tr>")?;
        for r in &metrics.per_base_n {
            writeln!(
                o,
                "<tr><td>{}</td><td>{:.1}</td></tr>",
                esc(&r.group.label()),
                r.n_percent
            )?;
        }
        Ok(())
    })
}

fn per_seq_n(out: &mut String, metrics: &FinalMetrics) -> Result<()> {
    module_desc(
        out,
        "Distribution of N% per read. Excess high-N reads indicate poor base-calling or unresolved segments.",
    )?;
    let data: Vec<(f64, f64)> = metrics
        .per_seq_n
        .iter()
        .map(|r| (r.n_percent as f64, r.count as f64))
        .collect();
    svg_bars_xbands(
        out,
        &data,
        PLOT_W,
        PLOT_H,
        0.0,
        100.0,
        &[
            (0.0, 10.0, "#cdeccf"),
            (10.0, 20.0, "#ffe5b4"),
            (20.0, 100.0, "#f4c7c3"),
        ],
        "N%",
        "Count",
    )?;
    table(out, "Data", |o| {
        writeln!(o, "<tr><th>N%</th><th>Count</th></tr>")?;
        for r in &metrics.per_seq_n {
            writeln!(
                o,
                "<tr><td>{}</td><td>{}</td></tr>",
                r.n_percent,
                fmt_int(r.count)
            )?;
        }
        Ok(())
    })
}

fn length_dist(out: &mut String, metrics: &FinalMetrics) -> Result<()> {
    if let Some(ref ll) = metrics.long_length {
        module_desc(
            out,
            "Read length frequencies in log-scaled bins. N50 and N90 are computed from the full length distribution, not from bin midpoints.",
        )?;
        let labels: Vec<String> = ll.bins.iter().map(|(l, _)| l.clone()).collect();
        let values: Vec<f64> = ll.bins.iter().map(|(_, c)| *c as f64).collect();
        svg_category_bars(out, &labels, &values, PLOT_W, PLOT_H, "Length bin", "Count")?;
        table(out, "Data", |o| {
            writeln!(o, "<tr><th>Metric</th><th>Value</th></tr>")?;
            writeln!(o, "<tr><td>Min</td><td>{}</td></tr>", fmt_int(ll.min))?;
            writeln!(o, "<tr><td>Max</td><td>{}</td></tr>", fmt_int(ll.max))?;
            writeln!(o, "<tr><td>Mean</td><td>{:.1}</td></tr>", ll.mean)?;
            writeln!(o, "<tr><td>Median</td><td>{}</td></tr>", ll.median)?;
            for (percent, n) in LONG_NX_PERCENTILES.iter().zip(ll.nx) {
                writeln!(o, "<tr><td>N{percent}</td><td>{}</td></tr>", fmt_int(n))?;
            }
            writeln!(o, "<tr><td>L50</td><td>{}</td></tr>", fmt_int(ll.l50))?;
            writeln!(o, "<tr><td>L90</td><td>{}</td></tr>", fmt_int(ll.l90))?;
            writeln!(
                o,
                "<tr><td>Total bases</td><td>{}</td></tr>",
                fmt_int(ll.total_bases)
            )?;
            for (label, count) in &ll.bins {
                writeln!(
                    o,
                    "<tr><td>{}</td><td>{}</td></tr>",
                    esc(label),
                    fmt_int(*count)
                )?;
            }
            Ok(())
        })
    } else {
        module_desc(
            out,
            "Read length frequencies. Multiple peaks or long tails may indicate trimming or mixed read sources.",
        )?;
        let data: Vec<(f64, f64)> = metrics
            .length_dist
            .iter()
            .map(|r| (r.length as f64, r.count as f64))
            .collect();
        svg_bars(out, &data, PLOT_W, PLOT_H, "Length", "Count")?;
        table(out, "Data", |o| {
            writeln!(o, "<tr><th>Length</th><th>Count</th></tr>")?;
            for r in &metrics.length_dist {
                writeln!(
                    o,
                    "<tr><td>{}</td><td>{}</td></tr>",
                    r.length,
                    fmt_int(r.count)
                )?;
            }
            Ok(())
        })
    }
}

fn duplication(out: &mut String, metrics: &FinalMetrics, ctx: &FinalizeContext) -> Result<()> {
    module_desc(
        out,
        "Duplication levels reflect repeated sequence keys. Library complexity, biology, and amplification can all affect this metric.",
    )?;
    if let Some(ref s) = metrics.duplication_summary {
        writeln!(
            out,
            "<p class=\"desc\"><b>Total deduplicated percentage:</b> {:.2}%</p>",
            s.total_deduplicated_percent
        )?;
        duplication_scope(out, s.strategy, ctx)?;
    }

    let labels: Vec<String> = metrics
        .duplication
        .iter()
        .map(|r| r.level.to_string())
        .collect();
    let dedup: Vec<f64> = metrics
        .duplication
        .iter()
        .map(|r| r.percent_of_deduplicated)
        .collect();
    let total: Vec<f64> = metrics
        .duplication
        .iter()
        .map(|r| r.percent_of_total)
        .collect();
    svg_category_lines(
        out,
        &labels,
        &[
            ("% Deduplicated", &dedup, "#1f77b4"),
            ("% Total", &total, "#d62728"),
        ],
        PLOT_W,
        PLOT_H,
        "Duplication level",
        "%",
    )?;

    table(out, "Data", |o| {
        writeln!(
            o,
            "<tr><th>Duplication Level</th><th>Percentage of deduplicated</th><th>Percentage of total</th></tr>"
        )?;
        for r in &metrics.duplication {
            writeln!(
                o,
                "<tr><td>{}</td><td>{:.2}</td><td>{:.2}</td></tr>",
                esc(r.level),
                r.percent_of_deduplicated,
                r.percent_of_total
            )?;
        }
        Ok(())
    })
}

fn duplication_scope(
    out: &mut String,
    strategy: crate::core::metrics::DuplicationStrategy,
    ctx: &FinalizeContext,
) -> Result<()> {
    use crate::core::metrics::DuplicationStrategy::*;
    let scope = match strategy {
        Prefix if !ctx.dup_window_complete => format!(
            "Estimated from the first {} reads of the file.",
            fmt_int(ctx.dup_window_reads)
        ),
        FastQc if !ctx.dup_window_complete => format!(
            "FastQC model with observations of {} reads whose keys appeared before the distinct sequence limit.",
            fmt_int(ctx.dup_window_reads)
        ),
        Sample { percent } if percent < 100 => format!(
            "Estimated from a deterministic {}% sample of distinct sequence keys ({} reads retained).",
            percent,
            fmt_int(ctx.dup_window_reads)
        ),
        _ => "Sequence keys counted across the entire file.".to_string(),
    };
    note(out, &scope)
}

fn overrep(out: &mut String, metrics: &FinalMetrics, ctx: &FinalizeContext) -> Result<()> {
    module_desc(
        out,
        "Sequences occurring far more often than expected. Common sources are adapters, primers and contamination.",
    )?;
    if let Some(summary) = &metrics.duplication_summary {
        duplication_scope(out, summary.strategy, ctx)?;
    }
    if metrics.overrepresented.is_empty() {
        writeln!(
            out,
            "<p class=\"desc\">No sequences accounted for more than 0.1% of reads.</p>"
        )?;
        return Ok(());
    }
    table(out, "Data", |o| {
        writeln!(
            o,
            "<tr><th>Sequence</th><th>Count</th><th>Percentage</th><th>Possible Source</th></tr>"
        )?;
        for r in &metrics.overrepresented {
            writeln!(
                o,
                "<tr><td class=\"seq\">{}</td><td>{}</td><td>{:.4}</td><td>{}</td></tr>",
                esc(&r.sequence),
                fmt_int(r.count),
                r.percent,
                esc(&r.source)
            )?;
        }
        Ok(())
    })
}

fn adapter_content(out: &mut String, metrics: &FinalMetrics, ctx: &FinalizeContext) -> Result<()> {
    if ctx.mode == Mode::Long {
        module_desc(
            out,
            "Fraction of reads containing a known adapter motif, searched on both strands. Elevated values suggest residual adapters or chimeric reads.",
        )?;
        table(out, "Data", |o| {
            writeln!(o, "<tr><th>Adapter</th><th>% of reads</th></tr>")?;
            if let Some(row) = metrics.adapter_content.first() {
                for (i, name) in metrics.adapter_names.iter().enumerate() {
                    writeln!(
                        o,
                        "<tr><td>{}</td><td>{:.2}</td></tr>",
                        esc(name),
                        row.values.get(i).copied().unwrap_or(0.0)
                    )?;
                }
            }
            Ok(())
        })?;
        return Ok(());
    }

    let (rows, description) = if metrics.fastqc_compatible {
        (
            &metrics.fastqc_adapter_content,
            "Cumulative adapter match rate relative to the entire library at each valid start position.",
        )
    } else {
        (
            &metrics.adapter_content,
            "Cumulative adapter match rate among reads reaching each position. A rising curve toward read ends can indicate adapter read-through.",
        )
    };
    module_desc(out, description)?;
    svg_adapter_lines(out, metrics, PLOT_W, PLOT_H)?;
    table(out, "Data", |o| {
        write!(o, "<tr><th>Position</th>")?;
        for name in &metrics.adapter_names {
            write!(o, "<th>{}</th>", esc(name))?;
        }
        writeln!(o, "</tr>")?;
        for r in rows {
            write!(o, "<tr><td>{}</td>", esc(&r.group.label()))?;
            for v in &r.values {
                write!(o, "<td>{:.2}</td>", v)?;
            }
            writeln!(o, "</tr>")?;
        }
        Ok(())
    })
}

fn kmer_content(out: &mut String, metrics: &FinalMetrics) -> Result<()> {
    module_desc(
        out,
        "Positional k-mer enrichment from one deterministically sampled window per read.",
    )?;
    note(
        out,
        &format!(
            "{} valid windows. The adjusted probability bound assumes independent reads with a stable background across positional bins.",
            fmt_int(metrics.kmer_sampled_windows)
        ),
    )?;
    if metrics.kmer_rows.is_empty() {
        writeln!(
            out,
            "<p class=\"desc\">No k-mer met both the enrichment and adjusted probability criteria.</p>"
        )?;
        return Ok(());
    }
    table(out, "Data", |o| {
        writeln!(
            o,
            "<tr><th>Sequence</th><th>Sampled Count</th><th>Adjusted Probability Bound</th><th>Obs/Exp Max</th><th>Relative Position (%)</th></tr>"
        )?;
        for r in &metrics.kmer_rows {
            writeln!(
                o,
                "<tr><td class=\"seq\">{}</td><td>{}</td><td>{:.3e}</td><td>{:.2}</td><td>{}</td></tr>",
                esc(&r.sequence),
                fmt_int(r.count),
                r.p_value,
                r.obs_exp,
                r.max_pos
            )?;
        }
        Ok(())
    })
}

// ---------------------------------------------------------------- plotting --

fn legend_base_content(out: &mut String) -> Result<()> {
    writeln!(
        out,
        "<div class=\"desc\"><b>Legend:</b> <span style=\"display:inline-block;width:18px;height:4px;background:#882255;margin:0 6px 2px 6px;vertical-align:middle;\"></span><b>G</b> <span style=\"display:inline-block;width:18px;height:4px;background:#332288;margin:0 6px 2px 10px;vertical-align:middle;\"></span><b>A</b> <span style=\"display:inline-block;width:18px;height:4px;background:#117733;margin:0 6px 2px 10px;vertical-align:middle;\"></span><b>T</b> <span style=\"display:inline-block;width:18px;height:4px;background:#DDCC77;margin:0 6px 2px 10px;vertical-align:middle;\"></span><b>C</b></div>"
    )?;
    Ok(())
}
