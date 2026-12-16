//! Per tile sequence quality.
//!
//! Reports, for every flowcell tile and base position, how far the mean quality
//! deviates from the mean across all tiles. Localised drops point at a physical
//! problem on the flowcell (bubbles, smudges, a bad edge) rather than at the
//! library.

use crate::core::model::{BaseGroup, Status};
use rustc_hash::FxHashMap;

/// Beyond this many distinct tiles the module is dropped rather than allowed to
/// grow without bound; patterned flowcells stay well below it.
pub const MAX_TILES: usize = 4096;

#[derive(Clone, Debug, Default)]
pub(super) struct TileAcc {
    sum: Vec<u64>,
    count: Vec<u64>,
}

impl TileAcc {
    pub(super) fn observe(&mut self, cycle: usize, quality: u64) {
        self.sum[cycle] += quality;
        self.count[cycle] += 1;
    }

    fn ensure(&mut self, len: usize) {
        if self.sum.len() < len {
            self.sum.resize(len, 0);
            self.count.resize(len, 0);
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct PerTileQual {
    tiles: FxHashMap<u64, TileAcc>,
    /// Set when the tile budget was exceeded; the module is then not reported.
    overflowed: bool,
    /// Set once any read carried a parseable tile.
    saw_tile: bool,
}

#[derive(Clone, Debug)]
pub struct PerTileRow {
    pub tile: u32,
    pub group: BaseGroup,
    pub lane_group: Option<u32>,
    pub mean_deviation: f64,
}

impl PerTileRow {
    pub fn tile_label(&self) -> String {
        self.display_tile().to_string()
    }

    pub(crate) fn display_tile(&self) -> impl std::fmt::Display {
        std::fmt::from_fn(move |f| {
            if let Some(lane) = self.lane_group {
                write!(f, "{}:", lane + 1)?;
            }
            write!(f, "{}", self.tile)
        })
    }
}

impl PerTileQual {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn is_available(&self) -> bool {
        self.saw_tile && !self.overflowed && !self.tiles.is_empty()
    }

    pub fn overflowed(&self) -> bool {
        self.overflowed
    }

    pub fn tile_count(&self) -> usize {
        self.tiles.len()
    }

    /// Accumulate one read's qualities under its tile.
    pub fn add(&mut self, tile: u32, qual: &[u8], phred_offset: u8) {
        self.add_key(u64::from(tile), qual, phred_offset);
    }

    pub(crate) fn add_key(&mut self, tile: u64, qual: &[u8], phred_offset: u8) {
        if let Some(acc) = self.prepare(tile, qual.len()) {
            for (cycle, &q) in qual.iter().enumerate() {
                acc.observe(cycle, q.saturating_sub(phred_offset) as u64);
            }
        }
    }

    pub(super) fn prepare(&mut self, tile: u64, len: usize) -> Option<&mut TileAcc> {
        if self.overflowed || len == 0 {
            return None;
        }
        self.saw_tile = true;
        if self.tiles.len() >= MAX_TILES && !self.tiles.contains_key(&tile) {
            self.mark_overflowed();
            return None;
        }
        let acc = self.tiles.entry(tile).or_default();
        acc.ensure(len);
        Some(acc)
    }

    pub(crate) fn mark_overflowed(&mut self) {
        self.overflowed = true;
        self.tiles.clear();
    }

    pub fn merge(&mut self, other: &PerTileQual) {
        if other.saw_tile {
            self.saw_tile = true;
        }
        if self.overflowed || other.overflowed {
            self.overflowed = true;
            self.tiles.clear();
            return;
        }
        for (&tile, acc) in &other.tiles {
            if !self.tiles.contains_key(&tile) && self.tiles.len() >= MAX_TILES {
                self.overflowed = true;
                self.tiles.clear();
                return;
            }
            let target = self.tiles.entry(tile).or_default();
            target.ensure(acc.sum.len());
            for i in 0..acc.sum.len() {
                target.sum[i] += acc.sum[i];
                target.count[i] += acc.count[i];
            }
        }
    }

    /// Deviation of each covered tile from the mean at the same cycle.
    pub fn rows(&self, groups: &[BaseGroup]) -> (Vec<PerTileRow>, Status) {
        self.rows_with_missing_policy(groups, false)
    }

    /// Optionally reproduce FastQC's zero fill for uncovered groups.
    pub fn rows_with_missing_policy(
        &self,
        groups: &[BaseGroup],
        zero_fill: bool,
    ) -> (Vec<PerTileRow>, Status) {
        if !self.is_available() || groups.is_empty() {
            return (Vec::new(), Status::Pass);
        }

        let mut tile_ids: Vec<u64> = self.tiles.keys().copied().collect();
        tile_ids.sort_unstable();
        let mut lanes = tile_ids.chunk_by(|a, b| a >> 32 == b >> 32);
        let first_lane = lanes.next().unwrap();
        if !zero_fill {
            let multiple_lanes = first_lane.len() != tile_ids.len();
            let (mut rows, mut status) = self.covered_rows(groups, first_lane, multiple_lanes);
            for lane in lanes {
                let (lane_rows, lane_status) = self.covered_rows(groups, lane, true);
                rows.extend(lane_rows);
                status.escalate(lane_status);
            }
            return (rows, status);
        }
        if first_lane.len() != tile_ids.len() {
            let mut collapsed = Self::new();
            collapsed.saw_tile = true;
            for (tile, acc) in &self.tiles {
                let numeric = u64::from(*tile as u32);
                let dst = collapsed.tiles.entry(numeric).or_default();
                dst.ensure(acc.sum.len());
                for i in 0..acc.sum.len() {
                    dst.sum[i] += acc.sum[i];
                    dst.count[i] += acc.count[i];
                }
            }
            return collapsed.rows_with_missing_policy(groups, true);
        }

        let mut rows = Vec::new();
        let mut status = Status::Pass;
        let mut group_means = vec![0.0; groups.len()];
        for tile in tile_ids {
            let acc = &self.tiles[&tile];
            for (i, &group) in groups.iter().enumerate() {
                let mut sum = 0.0;
                let mut covered = 0;
                for position in group.range().take_while(|&pos| pos < acc.sum.len()) {
                    let count = acc.count[position];
                    if count > 0 {
                        sum += acc.sum[position] as f64 / count as f64;
                        covered += 1;
                    }
                }
                let mean = if covered == 0 {
                    0.0
                } else {
                    sum / covered as f64
                };
                group_means[i] += mean;
                rows.push(PerTileRow {
                    tile: tile as u32,
                    group,
                    lane_group: None,
                    mean_deviation: mean,
                });
            }
        }
        for (row, total) in rows.iter_mut().zip(group_means.iter().cycle()) {
            row.mean_deviation -= total / self.tiles.len() as f64;
            if row.mean_deviation.abs() > 10.0 {
                status = Status::Fail;
            } else if row.mean_deviation.abs() > 5.0 && status != Status::Fail {
                status = Status::Warn;
            }
        }

        (rows, status)
    }

    fn covered_rows(
        &self,
        groups: &[BaseGroup],
        tile_ids: &[u64],
        multiple_lanes: bool,
    ) -> (Vec<PerTileRow>, Status) {
        let width = tile_ids
            .iter()
            .map(|id| self.tiles[id].sum.len())
            .max()
            .unwrap_or(0);
        let mut cycle_means = vec![(0.0, 0u32); width];
        for id in tile_ids {
            let acc = &self.tiles[id];
            for ((total, tiles), (&sum, &count)) in
                cycle_means.iter_mut().zip(acc.sum.iter().zip(&acc.count))
            {
                if count > 0 {
                    *total += sum as f64 / count as f64;
                    *tiles += 1;
                }
            }
        }
        let mut rows = Vec::new();
        let mut status = Status::Pass;
        for &tile in tile_ids {
            let acc = &self.tiles[&tile];
            for &group in groups {
                let mut sum = 0.0;
                let mut covered = 0;
                for cycle in group.range().take_while(|&cycle| cycle < acc.sum.len()) {
                    let count = acc.count[cycle];
                    let (total, tiles) = cycle_means[cycle];
                    if count > 0 {
                        sum += acc.sum[cycle] as f64 / count as f64 - total / tiles as f64;
                        covered += 1;
                    }
                }
                if covered == 0 {
                    continue;
                }
                let mean_deviation = sum / covered as f64;
                if mean_deviation.abs() > 10.0 {
                    status = Status::Fail;
                } else if mean_deviation.abs() > 5.0 {
                    status.escalate(Status::Warn);
                }
                rows.push(PerTileRow {
                    tile: tile as u32,
                    group,
                    lane_group: multiple_lanes.then_some((tile >> 32) as u32),
                    mean_deviation,
                });
            }
        }
        (rows, status)
    }
}

/// Extract the tile number from an Illumina read header.
///
/// Casava 1.8+: `@instrument:run:flowcell:lane:tile:x:y ...` (tile is field 4).
/// Older Casava: `@instrument:lane:tile:x:y#index/1` (tile is field 2).
/// Anything else (ONT, PacBio, SRA-renamed reads) has no tile.
pub fn parse_tile(header: &[u8]) -> Option<u32> {
    parse_tile_key(header).map(|(_, number)| number)
}

pub(crate) fn parse_tile_key(header: &[u8]) -> Option<(&[u8], u32)> {
    // Stop at the first whitespace: the description after it may contain colons.
    let end = header
        .iter()
        .position(|&b| b == b' ' || b == b'\t')
        .unwrap_or(header.len());
    let name = header[..end].trim_prefix(b"@");
    // Only the first seven fields distinguish legacy and modern headers.
    let mut fields = name.splitn(7, |&b| b == b':');
    let legacy_tile = fields.nth(2)?;
    let modern_tile = fields.nth(1)?;
    let field = match (fields.next(), fields.next()) {
        (None, None) => legacy_tile,
        (Some(_), Some(_)) => modern_tile,
        _ => return None,
    };
    if field.is_empty() {
        return None;
    }
    // Use the selected field's position, even if its digits also occur in the prefix.
    let start = name.subslice_range(field)?.start;
    let namespace = &name[..start - 1];
    let tile = field.iter().try_fold(0u32, |value, &byte| {
        let digit = byte.wrapping_sub(b'0');
        if digit > 9 {
            return None;
        }
        value.checked_mul(10)?.checked_add(u32::from(digit))
    })?;
    Some((namespace, tile))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_casava_18_header() {
        let h = b"@M01234:55:000000000-A1B2C:1:1101:15589:1338 1:N:0:ATCACG";
        assert_eq!(parse_tile(h), Some(1101));
    }

    #[test]
    fn parses_legacy_header() {
        let h = b"@HWUSI-EAS100R:6:73:941:1973#0/1";
        assert_eq!(parse_tile(h), Some(73));
    }

    #[test]
    fn tile_namespace_uses_field_position_and_accepts_only_decimal_u32() {
        for &header in &[
            b"@1101:1:1101:2:1101:3:4 extra:tag".as_slice(),
            b"1101:1:1101:2:1101:3:4",
        ] {
            assert_eq!(
                parse_tile_key(header),
                Some((b"1101:1:1101:2".as_slice(), 1101))
            );
        }
        assert_eq!(
            parse_tile_key(b"@x:1:0007:8:9"),
            Some((b"x:1".as_slice(), 7))
        );
        assert_eq!(parse_tile(b"x:1:4294967295:8:9"), Some(u32::MAX));
        for field in ["", "+1", "-1", "1a", "4294967296"] {
            assert_eq!(parse_tile(format!("x:1:{field}:8:9").as_bytes()), None);
        }
    }

    #[test]
    fn rejects_nanopore_header() {
        let h =
            b"@a9ef233c-5db5-4199-9623-63c7dc060a94 runid=d841 sampleid=rbclA read=19309 ch=104";
        assert_eq!(parse_tile(h), None);
    }

    #[test]
    fn rejects_non_numeric_tile() {
        let h = b"@a:b:c:d:tile:f:g";
        assert_eq!(parse_tile(h), None);
    }

    #[test]
    fn parses_extended_headers_and_rejects_six_field_names() {
        assert_eq!(parse_tile(b"@a:b:c:d:101:42:43:extra"), Some(101));
        assert_eq!(parse_tile(b"@a:b:100:d:101:42"), None);
        assert_eq!(parse_tile(b"@a:b:c:d:4294967296:42:43"), None);
    }

    #[test]
    fn deviation_is_relative_to_all_tiles() {
        let mut p = PerTileQual::new();
        // tile 1 is 10 points worse than tile 2 at every position
        p.add(1, &[b'!' + 20, b'!' + 20], 33);
        p.add(2, &[b'!' + 30, b'!' + 30], 33);
        let groups = vec![
            BaseGroup { start: 1, end: 1 },
            BaseGroup { start: 2, end: 2 },
        ];
        let (rows, status) = p.rows(&groups);
        assert_eq!(rows.len(), 4);
        assert!((rows[0].mean_deviation + 5.0).abs() < 1e-9);
        assert!((rows[2].mean_deviation - 5.0).abs() < 1e-9);
        assert_eq!(status, Status::Pass);
        p.add(1, &[b'!' + 14, b'!' + 14], 33);
        assert_eq!(p.rows(&groups).1, Status::Warn);
    }

    #[test]
    fn a_badly_lagging_tile_fails() {
        let mut p = PerTileQual::new();
        p.add(1, &[b'!' + 10], 33);
        p.add(2, &[b'!' + 35], 33);
        p.add(2, &[b'!' + 35], 33);
        let groups = vec![BaseGroup { start: 1, end: 1 }];
        let (_, status) = p.rows(&groups);
        assert_eq!(status, Status::Fail);
    }

    #[test]
    fn merge_is_order_independent() {
        let mut a = PerTileQual::new();
        a.add(1, &[b'!' + 30], 33);
        let mut b = PerTileQual::new();
        b.add(2, &[b'!' + 30], 33);

        let groups = vec![BaseGroup { start: 1, end: 1 }];
        let mut ab = a.clone();
        ab.merge(&b);
        let mut ba = b.clone();
        ba.merge(&a);
        let ra = ab.rows(&groups).0;
        let rb = ba.rows(&groups).0;
        assert_eq!(ra.len(), rb.len());
        for (x, y) in ra.iter().zip(rb.iter()) {
            assert_eq!(x.tile, y.tile);
            assert!((x.mean_deviation - y.mean_deviation).abs() < 1e-12);
        }
    }

    #[test]
    fn module_disabled_without_tiles() {
        let p = PerTileQual::new();
        assert!(!p.is_available());
    }
}
