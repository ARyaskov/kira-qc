/// Zero-copy view of one FASTQ record.
///
/// The header itself is dropped during packing; the only thing needed
/// downstream is the flowcell tile, which the producer parses once.
#[derive(Clone, Copy, Debug)]
pub struct ReadView<'a> {
    pub(crate) seq: &'a [u8],
    pub(crate) qual: &'a [u8],
    pub(crate) tile: Option<u32>,
}

impl<'a> ReadView<'a> {
    pub fn new(seq: &'a [u8], qual: &'a [u8]) -> Self {
        Self::try_new(seq, qual).expect("sequence and quality lengths must agree")
    }

    pub fn try_new(seq: &'a [u8], qual: &'a [u8]) -> anyhow::Result<Self> {
        anyhow::ensure!(
            seq.len() == qual.len(),
            "sequence and quality lengths differ"
        );
        Ok(Self {
            seq,
            qual,
            tile: None,
        })
    }

    pub fn with_tile(mut self, tile: u32) -> Self {
        self.tile = Some(tile);
        self
    }

    pub fn seq(&self) -> &'a [u8] {
        self.seq
    }
    pub fn qual(&self) -> &'a [u8] {
        self.qual
    }
    pub fn tile(&self) -> Option<u32> {
        self.tile
    }
}
