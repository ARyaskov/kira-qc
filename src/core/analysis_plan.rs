use crate::core::metrics::FinalMetrics;
use crate::core::model::{FinalizeContext, Mode, Status};
/// Modules the report writers know about, in FastQC's order.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ModuleId {
    Basic,
    PerBaseQual,
    PerTile,
    PerSeqQual,
    PerBaseContent,
    PerSeqGc,
    PerBaseN,
    PerSeqN,
    LengthDist,
    Duplication,
    Overrepresented,
    AdapterContent,
    KmerContent,
}

impl ModuleId {
    /// FastQC's module title, used verbatim in `fastqc_data.txt` and `summary.txt`.
    pub fn title(self) -> &'static str {
        match self {
            ModuleId::Basic => "Basic Statistics",
            ModuleId::PerBaseQual => "Per base sequence quality",
            ModuleId::PerTile => "Per tile sequence quality",
            ModuleId::PerSeqQual => "Per sequence quality scores",
            ModuleId::PerBaseContent => "Per base sequence content",
            ModuleId::PerSeqGc => "Per sequence GC content",
            ModuleId::PerBaseN => "Per base N content",
            ModuleId::PerSeqN => "Per sequence N content",
            ModuleId::LengthDist => "Sequence Length Distribution",
            ModuleId::Duplication => "Sequence Duplication Levels",
            ModuleId::Overrepresented => "Overrepresented sequences",
            ModuleId::AdapterContent => "Adapter Content",
            ModuleId::KmerContent => "Kmer Content",
        }
    }

    /// Anchor used by the HTML report.
    pub fn anchor(self) -> &'static str {
        match self {
            ModuleId::Basic => "basic_statistics",
            ModuleId::PerBaseQual => "per_base_sequence_quality",
            ModuleId::PerTile => "per_tile_sequence_quality",
            ModuleId::PerSeqQual => "per_sequence_quality_scores",
            ModuleId::PerBaseContent => "per_base_sequence_content",
            ModuleId::PerSeqGc => "per_sequence_gc_content",
            ModuleId::PerBaseN => "per_base_n_content",
            ModuleId::PerSeqN => "per_sequence_n_content",
            ModuleId::LengthDist => "sequence_length_distribution",
            ModuleId::Duplication => "sequence_duplication_levels",
            ModuleId::Overrepresented => "overrepresented_sequences",
            ModuleId::AdapterContent => "adapter_content",
            ModuleId::KmerContent => "kmer_content",
        }
    }

    pub fn status(self, metrics: &FinalMetrics) -> Status {
        let s = &metrics.statuses;
        match self {
            ModuleId::Basic => s.basic,
            ModuleId::PerBaseQual => s.per_base_qual,
            ModuleId::PerTile => s.per_tile,
            ModuleId::PerSeqQual => s.per_seq_qual,
            ModuleId::PerBaseContent => s.per_base_content,
            ModuleId::PerSeqGc => s.per_seq_gc,
            ModuleId::PerBaseN => s.per_base_n,
            ModuleId::PerSeqN => s.per_seq_n,
            ModuleId::LengthDist => s.length_dist,
            ModuleId::Duplication => s.duplication,
            ModuleId::Overrepresented => s.overrepresented,
            ModuleId::AdapterContent => s.adapter_content,
            ModuleId::KmerContent => s.kmer_content,
        }
    }
}

/// The modules this run actually reports, honouring mode, per-tile
/// availability, the K-mer switch and any `ignore` directives from a limits
/// file. Every writer walks this list so the text, summary, HTML and JSON
/// outputs can never disagree about which modules exist.
pub fn active_modules(metrics: &FinalMetrics, ctx: &FinalizeContext) -> Vec<ModuleId> {
    let plan = AnalysisPlan::new(ctx.mode, ctx.kmer_enabled, &ctx.ignored_modules);
    candidates(ctx.mode)
        .iter()
        .copied()
        .filter(|&module| {
            plan.enabled(module) && (module != ModuleId::PerTile || metrics.per_tile_available)
        })
        .collect()
}

/// Resolved once per run. Collectors may share input even if one output is hidden.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct AnalysisPlan(u16);
impl AnalysisPlan {
    pub fn new(mode: Mode, kmers: bool, ignored: &[String]) -> Self {
        let mut mask = 0;
        for &module in candidates(mode) {
            if (module != ModuleId::KmerContent || kmers)
                && !ignored.iter().any(|name| name == module.anchor())
            {
                mask |= 1 << module as u8;
            }
        }
        Self(mask)
    }

    pub fn enabled(self, module: ModuleId) -> bool {
        self.0 & (1 << module as u8) != 0
    }

    pub fn position_bases(self) -> bool {
        self.enabled(ModuleId::PerBaseContent) || self.enabled(ModuleId::PerBaseN)
    }
}

fn candidates(mode: Mode) -> &'static [ModuleId] {
    match mode {
        Mode::Short => &[
            ModuleId::Basic,
            ModuleId::PerBaseQual,
            ModuleId::PerTile,
            ModuleId::PerSeqQual,
            ModuleId::PerBaseContent,
            ModuleId::PerSeqGc,
            ModuleId::PerBaseN,
            ModuleId::LengthDist,
            ModuleId::Duplication,
            ModuleId::Overrepresented,
            ModuleId::AdapterContent,
            ModuleId::KmerContent,
        ],
        Mode::Long => &[
            ModuleId::Basic,
            ModuleId::LengthDist,
            ModuleId::PerSeqQual,
            ModuleId::PerSeqGc,
            ModuleId::PerSeqN,
            ModuleId::AdapterContent,
        ],
    }
}

/// Every module anchor, for validating limits files.
pub const ALL_MODULE_ANCHORS: [&str; 13] = [
    "basic_statistics",
    "per_base_sequence_quality",
    "per_tile_sequence_quality",
    "per_sequence_quality_scores",
    "per_base_sequence_content",
    "per_sequence_gc_content",
    "per_base_n_content",
    "per_sequence_n_content",
    "sequence_length_distribution",
    "sequence_duplication_levels",
    "overrepresented_sequences",
    "adapter_content",
    "kmer_content",
];

/// Translate a FastQC limits-file module key into a module anchor.
///
/// FastQC's `limits.txt` uses short keys (`duplication`, `kmer`, `tile`), not
/// module titles, so matching on the title alone silently ignored every
/// directive. Module titles and anchors are accepted too.
pub fn resolve_limits_key(key: &str) -> Option<&'static str> {
    let normalized = crate::core::model::normalize_module_name(key);
    let anchor = match normalized.as_str() {
        "quality_base" | "quality_base_lower" | "quality_base_median" => {
            "per_base_sequence_quality"
        }
        "tile" => "per_tile_sequence_quality",
        "quality_sequence" => "per_sequence_quality_scores",
        "sequence" => "per_base_sequence_content",
        "gc_sequence" => "per_sequence_gc_content",
        "n_content" => "per_base_n_content",
        "sequence_length" => "sequence_length_distribution",
        "duplication" => "sequence_duplication_levels",
        "overrepresented" => "overrepresented_sequences",
        "adapter" => "adapter_content",
        "kmer" => "kmer_content",
        "basic" => "basic_statistics",
        other => {
            // Also accept the module title or anchor verbatim.
            return ALL_MODULE_ANCHORS.iter().copied().find(|a| *a == other);
        }
    };
    Some(anchor)
}
