//! Independent, mergeable long-read quality histograms.
use super::*;

#[derive(Clone, Debug)]
pub(super) struct LongQuality {
    pub(super) profile: LongReadProfile,
    base_q: [u64; MAX_Q + 1],
    reads_at_or_above: [u64; LONG_QUALITY_THRESHOLDS.len()],
    quality_by_length: Vec<[u64; MAX_Q + 1]>,
}
impl LongQuality {
    pub(super) fn new(mode: Mode) -> Self {
        Self {
            profile: LongReadProfile::default(),
            base_q: [0; MAX_Q + 1],
            reads_at_or_above: [0; LONG_QUALITY_THRESHOLDS.len()],
            quality_by_length: if mode == Mode::Long {
                vec![[0; MAX_Q + 1]; LONG_LENGTH_LABELS.len()]
            } else {
                Vec::new()
            },
        }
    }

    pub(super) fn observe(&mut self, quality: &[u8], phred_offset: u8) -> usize {
        let len = quality.len();
        let mut qhist = [0u32; MAX_Q + 1];
        for &q in quality {
            qhist[(q.saturating_sub(phred_offset) as usize).min(MAX_Q)] += 1;
        }
        let table = error_probability_table();
        let mut error_sum = 0.0f64;
        for (q, &count) in qhist.iter().enumerate() {
            if count > 0 {
                self.base_q[q] += u64::from(count);
                error_sum += table[q] * count as f64;
            }
        }
        let mean_q = mean_q_from_error_sum(error_sum, len as u64);
        let rounded_q = (mean_q.round() as usize).min(MAX_Q);

        self.quality_by_length[long_len_bin(len as u64)][rounded_q] += 1;
        for (i, &threshold) in LONG_QUALITY_THRESHOLDS.iter().enumerate() {
            if error_sum <= len as f64 * table[threshold] {
                self.reads_at_or_above[i] += 1;
            }
        }

        rounded_q
    }

    pub(super) fn merge(&mut self, other: &Self) {
        for (target, &value) in self.base_q.iter_mut().zip(&other.base_q) {
            *target += value;
        }
        for (target, &value) in self
            .reads_at_or_above
            .iter_mut()
            .zip(&other.reads_at_or_above)
        {
            *target += value;
        }
        for (dst, src) in self
            .quality_by_length
            .iter_mut()
            .zip(&other.quality_by_length)
        {
            for (target, &value) in dst.iter_mut().zip(src) {
                *target += value;
            }
        }
    }

    pub(super) fn finish(&self, total_bases: u64) -> LongQualitySummary {
        let error_sum = self
            .base_q
            .iter()
            .zip(error_probability_table())
            .map(|(&count, &probability)| count as f64 * probability)
            .sum::<f64>();
        LongQualitySummary {
            profile: self.profile,
            mean_error_probability: error_sum / total_bases.max(1) as f64,
            reads_at_or_above: self.reads_at_or_above,
            bases_at_or_above: LONG_QUALITY_THRESHOLDS.map(|q| self.base_q[q..].iter().sum()),
            by_length: self.quality_by_length.clone(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn long_quality_reduction_matches_one_pass() {
        let mut all = LongQuality::new(Mode::Long);
        let mut first = all.clone();
        let mut second = all.clone();
        for (acc, read) in [
            (&mut first, b"III".as_slice()),
            (&mut second, b"!!".as_slice()),
        ] {
            acc.observe(read, 33);
            all.observe(read, 33);
        }
        first.merge(&second);
        let (lhs, rhs) = (first.finish(5), all.finish(5));
        assert_eq!(lhs.by_length, rhs.by_length);
        assert_eq!(lhs.mean_error_probability, rhs.mean_error_probability);
        assert_eq!(lhs.bases_at_or_above, rhs.bases_at_or_above);
    }
}
