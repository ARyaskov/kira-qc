use crate::core::model::{Encoding, Mode, error_probability_table, mean_q_from_error_sum};
use anyhow::{Context, Result, bail, ensure};
use kira_fastq::{FastqReader, FastqRecord, InterleavedFastqReader, PairedFastqReader};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

pub(super) struct ValidatedPairInput {
    _temporary: tempfile::TempDir,
    pub paths: [PathBuf; 2],
    pub summary: PairSummary,
}

pub(super) fn validate(
    inputs: &[PathBuf],
    interleaved: bool,
    mode: Mode,
) -> Result<ValidatedPairInput> {
    let expected = if interleaved { 1 } else { 2 };
    ensure!(
        inputs.len() == expected,
        "paired input requires {expected} FASTQ input(s)"
    );
    ensure!(
        inputs.iter().filter(|path| path.as_os_str() == "-").count() <= 1,
        "stdin can only be read once"
    );
    if !interleaved && inputs.iter().all(|path| path.as_os_str() != "-") {
        let first = inputs[0].canonicalize()?;
        let second = inputs[1].canonicalize()?;
        ensure!(first != second, "R1 and R2 must be different files");
    }

    let temporary = tempfile::Builder::new()
        .prefix("kira-qc-paired-")
        .tempdir()?;
    let paths = ["R1.fastq", "R2.fastq"].map(|name| temporary.path().join(name));
    let mut first = BufWriter::new(File::create(&paths[0])?);
    let mut second = BufWriter::new(File::create(&paths[1])?);
    let mut summary = PairSummary::default();
    let mut handle = |r1: FastqRecord<'_>, r2: FastqRecord<'_>| -> Result<()> {
        summary.observe(r1, r2, mode)?;
        write_record(&mut first, r1).context("cannot spool R1")?;
        write_record(&mut second, r2).context("cannot spool R2")
    };
    let reader = open(&inputs[0])?;
    if interleaved {
        let mut reader = InterleavedFastqReader::new(reader);
        while let Some((r1, r2)) = reader.next().context("cannot read interleaved FASTQ")? {
            handle(r1, r2)?;
        }
    } else {
        let mut reader = PairedFastqReader::new(reader, open(&inputs[1])?);
        while let Some((r1, r2)) = reader.next().context("cannot read R1 and R2")? {
            handle(r1, r2)?;
        }
    }
    ensure!(summary.pairs > 0, "no complete FASTQ pairs found");
    first.flush().context("cannot finish spooling R1")?;
    second.flush().context("cannot finish spooling R2")?;
    Ok(ValidatedPairInput {
        _temporary: temporary,
        paths,
        summary,
    })
}

fn open(path: &Path) -> Result<FastqReader> {
    if path.as_os_str() == "-" {
        FastqReader::from_reader_auto(BufReader::new(std::io::stdin()))
            .context("cannot open paired FASTQ from stdin")
    } else {
        FastqReader::from_path_auto(path)
            .with_context(|| format!("cannot open paired FASTQ {}", path.display()))
    }
}

fn write_record(writer: &mut impl Write, record: FastqRecord<'_>) -> std::io::Result<()> {
    for part in [
        b"@".as_slice(),
        record.header(),
        b"\n",
        record.seq(),
        b"\n+\n",
        record.qual(),
        b"\n",
    ] {
        writer.write_all(part)?;
    }
    Ok(())
}

fn parse_mate(record: FastqRecord<'_>, expected: u8, pair: u64) -> Result<&[u8]> {
    let id = record.id();
    let (fragment, suffix) = match id.split_last() {
        Some((&mate @ (b'1' | b'2'), prefix)) if prefix.ends_with(b"/") => {
            (&prefix[..prefix.len() - 1], Some(mate))
        }
        Some((&mate @ (b'1' | b'2'), prefix)) if prefix.ends_with(b".") => {
            let canonical = kira_fastq::canonical_read_id(id);
            (canonical, (canonical != id).then_some(mate))
        }
        _ => (id, None),
    };
    ensure!(!fragment.is_empty(), "empty fragment ID at pair {pair}");
    if let Some(mate) = suffix {
        ensure!(
            mate == expected,
            "unexpected mate designation at pair {pair}: expected R{}",
            expected as char
        );
    }
    // CASAVA includes the mate number, filter flag, control number and index in
    // the first description token. Leave other descriptions uninterpreted.
    let description = record
        .description()
        .split(|byte| byte.is_ascii_whitespace())
        .next()
        .unwrap_or_default();
    let mut fields = description.splitn(4, |&byte| byte == b':');
    if let (Some(mate), Some(b"Y" | b"N"), Some(control), Some(_)) =
        (fields.next(), fields.next(), fields.next(), fields.next())
        && !control.is_empty()
        && control.iter().all(u8::is_ascii_digit)
    {
        ensure!(
            mate == [expected],
            "unexpected CASAVA mate designation at pair {pair}: expected R{}",
            expected as char
        );
    }
    Ok(fragment)
}

#[derive(Default)]
pub(super) struct PairSummary {
    pairs: u64,
    length: BTreeMap<[u32; 2], u64>,
    quality: BTreeMap<[u8; 2], u64>,
}

impl PairSummary {
    fn observe(
        &mut self,
        first: FastqRecord<'_>,
        second: FastqRecord<'_>,
        mode: Mode,
    ) -> Result<()> {
        let pair = self.pairs + 1;
        let id1 = parse_mate(first, b'1', pair)?;
        let id2 = parse_mate(second, b'2', pair)?;
        if id1 != id2 {
            bail!(
                "fragment ID mismatch at pair {pair}: R1 {:?}, R2 {:?}",
                String::from_utf8_lossy(id1),
                String::from_utf8_lossy(id2)
            );
        }
        let first_q = quality_index(first, mode).with_context(|| format!("R1 at pair {pair}"))?;
        let second_q = quality_index(second, mode).with_context(|| format!("R2 at pair {pair}"))?;
        *self
            .length
            .entry([length_bin(first.len()), length_bin(second.len())])
            .or_default() += 1;
        *self.quality.entry([first_q, second_q]).or_default() += 1;
        self.pairs = pair;
        Ok(())
    }

    pub(super) fn write(&self, mut output: impl Write, encodings: [Encoding; 2]) -> Result<()> {
        writeln!(output, "Metric\tR1_min\tR1_max\tR2_min\tR2_max\tPairs")?;
        writeln!(output, "Total\tNA\tNA\tNA\tNA\t{}", self.pairs)?;
        for (&[first, second], &pairs) in &self.length {
            let (low1, high1) = length_bounds(first);
            let (low2, high2) = length_bounds(second);
            writeln!(output, "Length\t{low1}\t{high1}\t{low2}\t{high2}\t{pairs}")?;
        }
        for (&[first, second], &pairs) in &self.quality {
            let q1 = quality_label(first, encodings[0]);
            let q2 = quality_label(second, encodings[1]);
            writeln!(output, "Quality\t{q1}\t{q1}\t{q2}\t{q2}\t{pairs}")?;
        }
        Ok(())
    }
}

fn length_bin(length: usize) -> u32 {
    length.bit_width()
}

fn length_bounds(bin: u32) -> (usize, usize) {
    if bin == 0 {
        (0, 0)
    } else {
        let low = 1 << (bin - 1);
        (low, low | (low - 1))
    }
}

fn quality_index(record: FastqRecord<'_>, mode: Mode) -> Result<u8> {
    ensure!(
        record.seq().len() == record.qual().len(),
        "sequence and quality lengths differ"
    );
    if record.is_empty() {
        return Ok(0);
    }
    let mut sum = 0u64;
    let mut errors = 0.0;
    let probabilities = error_probability_table();
    for &byte in record.qual() {
        ensure!(
            (33..=126).contains(&byte),
            "invalid FASTQ quality byte {byte}"
        );
        match mode {
            Mode::Short => sum += u64::from(byte),
            Mode::Long => errors += probabilities[usize::from(byte - 33)],
        }
    }
    // The mate QC runs determine the encoding. Translating the histogram keys
    // after those runs applies the same offset without buffering per-read scores.
    Ok(match mode {
        Mode::Short => (sum / record.len() as u64) as u8,
        Mode::Long => 33 + mean_q_from_error_sum(errors, record.len() as u64).round() as u8,
    })
}

fn quality_label(index: u8, encoding: Encoding) -> String {
    if index == 0 {
        "NA".into()
    } else {
        index.saturating_sub(encoding.offset()).to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn paired_length_bins_cover_zero_and_word_boundaries() {
        assert_eq!(length_bounds(length_bin(0)), (0, 0));
        for bit in 0..usize::BITS {
            let lo = 1usize << bit;
            let hi = lo.saturating_add(lo - 1);
            assert_eq!(length_bounds(length_bin(lo)), (lo, hi));
            assert_eq!(length_bin(hi), length_bin(lo));
        }
    }
}
