use crate::core::model::MAX_Q;

pub const LONG_QUALITY_THRESHOLDS: [usize; 4] = [7, 10, 20, 30];
pub const LONG_NX_PERCENTILES: [u64; 6] = [10, 25, 50, 75, 90, 95];

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum LongReadProfile {
    #[default]
    GenericLong,
    Ont,
    PacBioHiFi,
}

impl LongReadProfile {
    pub fn name(self) -> &'static str {
        match self {
            Self::GenericLong => "generic-long",
            Self::Ont => "ont",
            Self::PacBioHiFi => "pacbio-hifi",
        }
    }

    /// Review thresholds on the median of the displayed read-quality histogram.
    pub fn median_thresholds(self) -> Option<(u8, u8)> {
        match self {
            Self::GenericLong => None,
            Self::Ont => Some((7, 10)),
            Self::PacBioHiFi => Some((20, 25)),
        }
    }
}

#[derive(Clone, Debug)]
pub struct LongQualitySummary {
    pub profile: LongReadProfile,
    pub mean_error_probability: f64,
    pub reads_at_or_above: [u64; LONG_QUALITY_THRESHOLDS.len()],
    pub bases_at_or_above: [u64; LONG_QUALITY_THRESHOLDS.len()],
    /// One array of counts per length bin, indexed by rounded read Q.
    pub by_length: Vec<[u64; MAX_Q + 1]>,
}

#[derive(Clone, Debug)]
pub struct LengthDistRow {
    pub length: u64,
    pub count: u64,
}

/// Long-read length summary. N50/N90 are computed exactly from the full length
/// histogram rather than from log-bin midpoints.
#[derive(Clone, Debug)]
pub struct LongLengthSummary {
    pub bins: Vec<(String, u64)>,
    pub mean: f64,
    pub median: f64,
    pub n50: u64,
    pub n90: u64,
    /// Values ordered by LONG_NX_PERCENTILES.
    pub nx: [u64; LONG_NX_PERCENTILES.len()],
    pub l50: u64,
    pub l90: u64,
    pub min: u64,
    pub max: u64,
    pub total_bases: u64,
}
