//! Streaming of blocks (§4) and decoding of records (§5, §6).

use super::bytes::{
    decode_payload, parse_ulebs, read_string, read_uleb, read_uleb_entry, read_uleb_usize,
    read_zigzag, CrcReader,
};
use super::data::{AlignmentAlphabets, Alphabet, BPAFRecordV1, RecordTag, TagType, TagValue};
use super::tail::Tail;
use crate::alignment::Strand;
use crate::formats::bpaf::data::{BPAFError, BPAFRecord};
use crate::formats::bpaf::utils::read_le_from_array;
use crate::formats::SeekableReader;
use crate::uleb::{self, Cigar, CigarIterator, CigarSegment};
use std::io::{Read, SeekFrom};

mod flag_bits {
    pub const ORIENT_C: u64 = 0x01;
    pub const HAS_SCORE: u64 = 0x02;
    pub const HAS_EVAL: u64 = 0x04;
    pub const HAS_DIV: u64 = 0x08;
    pub const HAS_BITSCORE: u64 = 0x10;
    pub const SCORE_INT: u64 = 0x20;
    pub const HAS_TAGS: u64 = 0x40;
    pub const KNOWN: u64 = 0x7F;
}

mod delta_bits {
    pub const QIDX: u8 = 0x01;
    pub const Q_START: u8 = 0x02;
    pub const TIDX: u8 = 0x04;
    pub const T_START: u8 = 0x08;
    pub const KNOWN: u8 = 0x0F;
}

const MAX_BLOCK_RAW_LEN: u64 = 1 << 30;

/// Header fields of a block (§4), read without its payload.
pub(super) struct BlockHeader {
    pub codec: u8,
    pub delta: u8,
    pub n_records: u64,
    pub raw_len: u64,
    pub stored_len: u64,
    /// Bytes from `codec` to the end of `stored_len`.
    pub header_len: u64,
}

impl BlockHeader {
    /// Total size of the block on disk, including its CRC.
    pub fn total_len(&self) -> u64 {
        self.header_len
            .saturating_add(self.stored_len)
            .saturating_add(4)
    }
}

fn read_block_header<R: Read>(crc_reader: &mut CrcReader<'_, R>) -> Result<BlockHeader, BPAFError> {
    let codec = crc_reader.read_u8()?;
    let delta = crc_reader.read_u8()?;
    let n_records = crc_reader.read_uleb()?;
    let raw_len = crc_reader.read_uleb()?;
    let stored_len = crc_reader.read_uleb()?;
    Ok(BlockHeader {
        codec,
        delta,
        n_records,
        raw_len,
        stored_len,
        header_len: crc_reader.bytes_read(),
    })
}

/// Read only the header of the block at `offset` (absolute stream position).
pub(super) fn peek_block_header<R: SeekableReader>(
    reader: &mut R,
    offset: u64,
) -> Result<BlockHeader, BPAFError> {
    reader.seek(SeekFrom::Start(offset))?;
    read_block_header(&mut CrcReader::new(reader))
}

/// A block whose CRC was checked and whose payload was decompressed.
pub(super) struct DecodedBlock {
    pub delta: u8,
    pub n_records: u64,
    pub raw: Vec<u8>,
}

/// Read, check and decompress the block at `offset` (absolute stream position). `limit` is the
/// absolute position the block must not extend past.
pub(super) fn read_block<R: SeekableReader>(
    reader: &mut R,
    block_idx: usize,
    offset: u64,
    expected_records: u64,
    limit: u64,
) -> Result<DecodedBlock, BPAFError> {
    let block_err = |msg: String| BPAFError::Malformed(format!("block {block_idx}: {msg}"));

    reader.seek(SeekFrom::Start(offset))?;
    let mut crc_reader = CrcReader::new(reader);
    let header = read_block_header(&mut crc_reader)?;

    if offset.saturating_add(header.total_len()) > limit {
        return Err(block_err(format!(
            "stored length {} runs past the next block or the tail",
            header.stored_len
        )));
    }

    let mut stored = vec![0u8; header.stored_len as usize];
    crc_reader.read_exact(&mut stored)?;
    let (computed_crc, _) = crc_reader.finish();

    let mut crc_bytes = [0u8; 4];
    reader.read_exact(&mut crc_bytes)?;
    let stored_crc = u32::from_le_bytes(crc_bytes);
    if stored_crc != computed_crc {
        return Err(BPAFError::ChecksumMismatch(
            "block",
            stored_crc,
            computed_crc,
        ));
    }

    if header.delta & !delta_bits::KNOWN != 0 {
        return Err(BPAFError::InvalidDelta(block_idx, header.delta));
    }
    if header.n_records == 0 {
        return Err(block_err("block holds 0 records".to_string()));
    }
    if header.n_records != expected_records {
        return Err(block_err(format!(
            "holds {} records but the index says {expected_records}",
            header.n_records
        )));
    }
    if header.raw_len > MAX_BLOCK_RAW_LEN {
        return Err(block_err(format!(
            "raw_len {} exceeds 2^30",
            header.raw_len
        )));
    }

    let raw = decode_payload(header.codec, stored, header.raw_len, "block")?;

    Ok(DecodedBlock {
        delta: header.delta,
        n_records: header.n_records,
        raw,
    })
}

/// The leading fields of the previous record of a block (§4.2).
#[derive(Default, Clone, Copy)]
pub(super) struct LeadingState {
    qidx: u64,
    q_start: u64,
    tidx: u64,
    t_start: u64,
}

/// Resolve a leading field: `raw` is the plain value, or with `is_delta` the ZigZag-mapped
/// difference from `base` (§4.2).
fn resolve_leading(raw: u64, is_delta: bool, base: u64) -> u64 {
    if is_delta {
        base.wrapping_add(uleb::zig_zag_decode(raw) as u64)
    } else {
        raw
    }
}

fn alignment_alphabets(
    q: Alphabet,
    t: Alphabet,
    orient_c: bool,
) -> Result<(AlignmentAlphabets, u128, u128), String> {
    use Alphabet::*;
    // Returns the alphabet kind and the unit multipliers of the query and target lengths.
    match (q, t) {
        (Nucleotide | Unknown, Nucleotide | Unknown) => Ok((AlignmentAlphabets::Nucleotide, 1, 1)),
        (Protein, Protein) => {
            if orient_c {
                Err("ORIENT_C set on a protein/protein record".to_string())
            } else {
                Ok((AlignmentAlphabets::Protein, 1, 1))
            }
        }
        (Nucleotide, Protein) => Ok((AlignmentAlphabets::NucleotideTargetProteinQuery, 1, 3)),
        (Protein, Nucleotide) => Ok((AlignmentAlphabets::ProteinTargetNucleotideQuery, 3, 1)),
        (Protein, Unknown) | (Unknown, Protein) => {
            Err("record pairs a protein with a sequence of unknown alphabet".to_string())
        }
    }
}

/// Decode one record body (§5.1). `record_no` is the record's number in the file, for errors.
pub(super) fn decode_record(
    data: &[u8],
    delta: u8,
    state: &mut LeadingState,
    tail: &Tail,
    record_no: u64,
) -> Result<BPAFRecordV1, BPAFError> {
    let err = |msg: String| BPAFError::InvalidRecord(record_no, msg);

    let (
        [raw_qidx, raw_q_start, raw_tidx, raw_t_start, q_len, t_len, midx, flags],
        mut byte_offset,
    ) = parse_ulebs(&mut data.iter().copied())?;

    // Leading fields resolve in body order, so a record's own index is known before its start.
    let qidx = resolve_leading(raw_qidx, delta & delta_bits::QIDX != 0, state.qidx);
    let q_start_base = if qidx == state.qidx { state.q_start } else { 0 };
    let q_start = resolve_leading(raw_q_start, delta & delta_bits::Q_START != 0, q_start_base);
    let tidx = resolve_leading(raw_tidx, delta & delta_bits::TIDX != 0, state.tidx);
    let t_start_base = if tidx == state.tidx { state.t_start } else { 0 };
    let t_start = resolve_leading(raw_t_start, delta & delta_bits::T_START != 0, t_start_base);
    *state = LeadingState {
        qidx,
        q_start,
        tidx,
        t_start,
    };

    if flags & !flag_bits::KNOWN != 0 {
        return Err(BPAFError::InvalidRecordFlags(record_no, flags));
    }
    let has = |bit: u64| flags & bit != 0;
    if has(flag_bits::SCORE_INT) && !has(flag_bits::HAS_SCORE) {
        return Err(err("SCORE_INT set without HAS_SCORE".to_string()));
    }

    let score = if !has(flag_bits::HAS_SCORE) {
        None
    } else if has(flag_bits::SCORE_INT) {
        Some(read_zigzag(data, &mut byte_offset)? as f32)
    } else {
        Some(read_le_from_array!(data, &mut byte_offset, f32)?)
    };
    let e_value = has(flag_bits::HAS_EVAL)
        .then(|| read_le_from_array!(data, &mut byte_offset, f64))
        .transpose()?;
    let divergence = has(flag_bits::HAS_DIV)
        .then(|| read_le_from_array!(data, &mut byte_offset, u16))
        .transpose()?;
    let bit_score = has(flag_bits::HAS_BITSCORE)
        .then(|| read_le_from_array!(data, &mut byte_offset, f32))
        .transpose()?;

    let mut tags = Vec::new();
    if has(flag_bits::HAS_TAGS) {
        let count = read_uleb_usize(data, &mut byte_offset)?;
        for _ in 0..count {
            let tag_id = read_uleb_usize(data, &mut byte_offset)?;
            let def = tail
                .tags
                .get(tag_id)
                .ok_or_else(|| err(format!("tag number {tag_id} is not in the tag dictionary")))?;
            let value = match def.tag_type {
                TagType::Integer => TagValue::Integer(read_zigzag(data, &mut byte_offset)?),
                TagType::Float => {
                    TagValue::Float(read_le_from_array!(data, &mut byte_offset, f32)?)
                }
                TagType::Text => TagValue::Text(read_string(data, &mut byte_offset)?),
            };
            tags.push(RecordTag { tag_id, value });
        }
    }

    // Gap list (§6), decoded with the version 0 cigar iterator. Units are counted in BPAF terms:
    // the BPAF query (aurora target) spans aligned columns and gaps in the BPAF target row
    // (`QueryGap` in aurora terms), and vice versa.
    let cigar_pair_count = read_uleb(data, &mut byte_offset)?;
    let cigar_length = cigar_pair_count
        .checked_mul(2)
        .and_then(|v| v.checked_add(1))
        .ok_or_else(|| {
            err(format!(
                "gap list pair count {cigar_pair_count} is too large"
            ))
        })?;

    let mut query_units: u128 = 0;
    let mut target_units: u128 = 0;
    let mut segment_count: u64 = 0;
    let mut zero_gap = false;
    let mut bytes_taken = 0usize;

    let cigar: Result<Cigar, CigarSegment> = CigarIterator::new(
        data[byte_offset.min(data.len())..]
            .iter()
            .copied()
            .inspect(|_| bytes_taken += 1),
    )
    .take(cigar_length as usize)
    .map(|r| {
        if let Ok(v) = r {
            segment_count += 1;
            match v {
                CigarSegment::Aligned(c) => {
                    query_units += c as u128;
                    target_units += c as u128;
                }
                CigarSegment::QueryGap(c) => {
                    zero_gap |= c == 0;
                    query_units += c as u128;
                }
                CigarSegment::TargetGap(c) => {
                    target_units += c as u128;
                }
            }
        }
        r
    })
    .collect();
    let cigar = cigar.map_err(|e| BPAFError::InvalidULEB(i64::from(e) as u64))?;
    byte_offset += bytes_taken;

    if segment_count != cigar_length {
        return Err(err(format!(
            "gap list holds {segment_count} values, expected {cigar_length}"
        )));
    }
    if zero_gap {
        return Err(err("gap list contains an indel of 0".to_string()));
    }
    if byte_offset != data.len() {
        return Err(err(format!(
            "{} unexpected bytes after the gap list",
            data.len().saturating_sub(byte_offset)
        )));
    }

    // Cross-checks against the tail.
    let query = tail.bpaf_queries.get(qidx as usize).ok_or_else(|| {
        err(format!(
            "query index {qidx} out of bounds ({} queries)",
            tail.bpaf_queries.len()
        ))
    })?;
    let target = tail.bpaf_targets.get(tidx as usize).ok_or_else(|| {
        err(format!(
            "target index {tidx} out of bounds ({} targets)",
            tail.bpaf_targets.len()
        ))
    })?;
    if midx as usize >= tail.matrix_names.len() {
        return Err(err(format!(
            "scoring-system index {midx} out of bounds ({} names)",
            tail.matrix_names.len()
        )));
    }
    if q_start == 0 || t_start == 0 {
        return Err(err("start positions must be at least 1".to_string()));
    }
    if q_len == 0 || t_len == 0 {
        return Err(err("lengths must be at least 1".to_string()));
    }

    let orient_c = has(flag_bits::ORIENT_C);
    let (alphabets, q_mul, t_mul) =
        alignment_alphabets(query.alphabet, target.alphabet, orient_c).map_err(err)?;

    if query_units != q_len as u128 * q_mul {
        return Err(err(format!(
            "gap list spans {query_units} query units, expected {}",
            q_len as u128 * q_mul
        )));
    }
    if target_units != t_len as u128 * t_mul {
        return Err(err(format!(
            "gap list spans {target_units} target units, expected {}",
            t_len as u128 * t_mul
        )));
    }

    if target.circular {
        // Table parsing guarantees a circular target has a length.
        let length = target.length.unwrap_or(0);
        if t_start > length {
            return Err(err(format!(
                "t_start {t_start} exceeds the length {length} of circular target '{}'",
                target.name
            )));
        }
    } else if let Some(length) = target.length {
        let end = t_start as u128 + t_len as u128 - 1;
        if end > length as u128 {
            return Err(err(format!(
                "target end {end} exceeds the length {length} of target '{}'",
                target.name
            )));
        }
    }

    // Convert to the aurora orientation used by the version 0 reader: BPAF query -> aurora target.
    Ok(BPAFRecordV1 {
        record: BPAFRecord {
            query_id: tidx,
            target_id: qidx,
            query_start: t_start,
            query_length: t_len,
            target_start: q_start,
            target_length: q_len,
            matrix_id: midx,
            strand: if orient_c {
                Strand::Reverse
            } else {
                Strand::Forward
            },
            score,
            e_value,
            divergence,
            bit_score,
            cigar,
            query_wraparound: target.circular,
        },
        alphabets,
        tags,
    })
}

/// Streams the records of a file one block at a time. After an error the iterator ends.
pub struct RecordIterator<'a, R: SeekableReader> {
    reader: &'a mut R,
    tail: &'a Tail,
    file_offset: u64,
    tail_start: u64,
    next_block: usize,
    end_block: usize,
    current: Option<DecodedBlock>,
    pos: usize,
    remaining_in_block: u64,
    state: LeadingState,
    record_no: u64,
    done: bool,
}

impl<'a, R: SeekableReader> RecordIterator<'a, R> {
    pub(super) fn new(
        reader: &'a mut R,
        tail: &'a Tail,
        file_offset: u64,
        tail_start: u64,
        blocks: std::ops::Range<usize>,
    ) -> Self {
        let record_no = tail.blocks[..blocks.start]
            .iter()
            .map(|b| b.n_records)
            .sum();
        Self {
            reader,
            tail,
            file_offset,
            tail_start,
            next_block: blocks.start,
            end_block: blocks.end,
            current: None,
            pos: 0,
            remaining_in_block: 0,
            state: LeadingState::default(),
            record_no,
            done: false,
        }
    }

    fn load_next_block(&mut self) -> Result<bool, BPAFError> {
        if self.next_block >= self.end_block {
            self.current = None;
            return Ok(false);
        }
        let idx = self.next_block;
        let entry = &self.tail.blocks[idx];
        let limit = self
            .tail
            .blocks
            .get(idx + 1)
            .map_or(self.tail_start, |b| b.offset);
        let block = read_block(
            self.reader,
            idx,
            self.file_offset + entry.offset,
            entry.n_records,
            self.file_offset + limit,
        )?;
        self.remaining_in_block = block.n_records;
        self.current = Some(block);
        self.pos = 0;
        self.state = LeadingState::default();
        self.next_block += 1;
        Ok(true)
    }

    fn next_record(&mut self) -> Result<Option<BPAFRecordV1>, BPAFError> {
        while self.remaining_in_block == 0 {
            if !self.load_next_block()? {
                return Ok(None);
            }
        }
        let block = self.current.as_ref().unwrap();
        let body = read_uleb_entry(&block.raw, &mut self.pos).map_err(|_| {
            BPAFError::InvalidRecord(
                self.record_no,
                "record length runs past the end of its block".to_string(),
            )
        })?;
        let record = decode_record(
            body,
            block.delta,
            &mut self.state,
            self.tail,
            self.record_no,
        )?;
        self.remaining_in_block -= 1;
        self.record_no += 1;

        // Check the block was fully consumed once its last record is read.
        if self.remaining_in_block == 0 && self.pos != block.raw.len() {
            return Err(BPAFError::Malformed(format!(
                "block {}: {} unexpected bytes after the last record",
                self.next_block - 1,
                block.raw.len() - self.pos
            )));
        }
        Ok(Some(record))
    }
}

impl<R: SeekableReader> Iterator for RecordIterator<'_, R> {
    type Item = Result<BPAFRecordV1, BPAFError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        match self.next_record() {
            Ok(Some(r)) => Some(Ok(r)),
            Ok(None) => {
                self.done = true;
                None
            }
            Err(e) => {
                self.done = true;
                Some(Err(e))
            }
        }
    }
}
