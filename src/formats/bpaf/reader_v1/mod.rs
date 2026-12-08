//! Reader for BPAF version 1
//! (<https://github.com/Dfam-consortium/bpaf-format/blob/main/docs/bpaf-format-v1.md>).
//!
//! Opening a file reads the header, the footer and the tail (names, sequence tables, block index,
//! tag dictionary, origin, metadata). Records are then streamed one block at a time and stored
//! sequence letters one sequence at a time, so neither is ever held in memory as a whole.
//!
//! Like the version 0 reader, the public interface uses aurora naming: BPAF *queries* are aurora
//! *targets* and BPAF *targets* are aurora *queries*.

// Not yet wired into aurora's format detection.
#![allow(dead_code)]

mod bytes;
mod data;
mod letters;
mod records;
mod tail;

#[cfg(test)]
mod test_writer;
#[cfg(test)]
mod tests;

pub use data::*;
#[allow(unused_imports)] // Re-exported for integration.
pub use letters::{SequenceStretch, StoredSequence, StoredSequenceIterator};
pub use records::RecordIterator;

use super::data::{BPAFError, BPAFFooter, BPAFHeader};
use crate::formats::SeekableReader;
use bytes::{decode_payload, CrcReader};
use std::io::{Read, SeekFrom};
use tail::{RawSort, Tail};

const BPAF_MAGIC: &[u8; 5] = b"BPAF\x01";
const HEADER_LEN: u64 = 7;
const FOOTER_LEN: u64 = 13;

pub struct BPAFReaderV1<R: SeekableReader> {
    reader: R,
    header: BPAFHeader,
    footer: BPAFFooter,
    /// Stream position of the start of the BPAF file; all file offsets are relative to it.
    file_offset: u64,
    /// Offset of the tail, relative to `file_offset`.
    tail_start: u64,
    /// End of the last block (or of the header), relative to `file_offset`.
    blocks_end: u64,
    tail: Tail,
}

impl<R: SeekableReader> BPAFReaderV1<R> {
    /// Read and check the 7 byte header at the current position of `reader` (§3).
    pub fn check_header(reader: &mut R) -> Result<BPAFHeader, BPAFError> {
        let mut header_bytes = [0u8; HEADER_LEN as usize];
        reader.read_exact(&mut header_bytes)?;

        let header = BPAFHeader {
            magic: header_bytes[..5].try_into().unwrap(),
            version: header_bytes[5],
            flags: header_bytes[6],
        };

        if &header.magic != BPAF_MAGIC {
            Err(BPAFError::InvalidHeader(header))
        } else if header.version != 1 {
            Err(BPAFError::UnsupportedHeader(header))
        } else if header.flags != 0 {
            Err(BPAFError::InvalidHeader(header))
        } else {
            Ok(header)
        }
    }

    /// Read the 13 byte footer (§9). Returns the footer with `footer_offset` as a stream position.
    fn check_footer(reader: &mut R, file_offset: u64) -> Result<BPAFFooter, BPAFError> {
        let file_end = reader.seek(SeekFrom::End(0))?;
        let file_len = file_end.saturating_sub(file_offset);
        if file_len < HEADER_LEN + FOOTER_LEN {
            return Err(BPAFError::FileToSmall(file_len).into());
        }
        let footer_offset = reader.seek(SeekFrom::End(-(FOOTER_LEN as i64)))?;
        let mut footer_bytes = [0u8; FOOTER_LEN as usize];
        reader.read_exact(&mut footer_bytes)?;

        let footer = BPAFFooter {
            table_offset: u64::from_le_bytes(footer_bytes[..8].try_into().unwrap()),
            magic: footer_bytes[8..].try_into().unwrap(),
            footer_offset,
        };

        if &footer.magic != BPAF_MAGIC {
            Err(BPAFError::InvalidFooter(footer))
        } else {
            Ok(footer)
        }
    }

    /// Read, check and decode the tail (§8).
    fn read_tail(reader: &mut R, tail_pos: u64, footer_pos: u64) -> Result<Tail, BPAFError> {
        reader.seek(SeekFrom::Start(tail_pos))?;
        let mut crc_reader = CrcReader::new(reader);
        let codec = crc_reader.read_u8()?;
        let raw_len = crc_reader.read_uleb()?;
        let stored_len = crc_reader.read_uleb()?;

        let tail_end = tail_pos
            .saturating_add(crc_reader.bytes_read())
            .saturating_add(stored_len)
            .saturating_add(4);
        if tail_end != footer_pos {
            return Err(BPAFError::Malformed(format!(
                "tail ends at byte {tail_end} but the footer starts at {footer_pos}"
            )));
        }

        let mut stored = vec![0u8; stored_len as usize];
        crc_reader.read_exact(&mut stored)?;
        let (computed_crc, _) = crc_reader.finish();
        let mut crc_bytes = [0u8; 4];
        reader.read_exact(&mut crc_bytes)?;
        let stored_crc = u32::from_le_bytes(crc_bytes);
        if stored_crc != computed_crc {
            return Err(BPAFError::ChecksumMismatch(
                "tail",
                stored_crc,
                computed_crc,
            ));
        }

        let raw = decode_payload(codec, stored, raw_len, "tail")?;
        tail::parse_tail(&raw)
    }

    /// Open a version 1 file starting at the current position of `reader`. Reads the header,
    /// footer and tail; records and letters are read later, on demand.
    pub fn new(mut reader: R) -> Result<Self, BPAFError> {
        let file_offset = reader.stream_position()?;
        let header = Self::check_header(&mut reader)?;
        let footer = Self::check_footer(&mut reader, file_offset)?;
        let footer_rel = footer.footer_offset - file_offset;

        let tail_start = footer.table_offset;
        if tail_start < HEADER_LEN || tail_start >= footer_rel {
            return Err(BPAFError::Malformed(format!(
                "tail_start {tail_start} lies outside the file body"
            )));
        }

        let tail = Self::read_tail(&mut reader, file_offset + tail_start, footer.footer_offset)?;

        // Locate the end of the block area, which bounds the letters area.
        if let Some(first) = tail.blocks.first() {
            if first.offset < HEADER_LEN {
                return Err(BPAFError::Malformed(
                    "first block starts inside the header".to_string(),
                ));
            }
        }
        let blocks_end = match tail.blocks.last() {
            Some(last) => {
                if last.offset >= tail_start {
                    return Err(BPAFError::Malformed(
                        "block index points past the tail".to_string(),
                    ));
                }
                let block_header =
                    records::peek_block_header(&mut reader, file_offset + last.offset)?;
                let end = last.offset.saturating_add(block_header.total_len());
                if end > tail_start {
                    return Err(BPAFError::Malformed(
                        "last block runs into the tail".to_string(),
                    ));
                }
                end
            }
            None => HEADER_LEN,
        };

        // §8.2: letters must lie between the end of the last block and the start of the tail.
        for (table, entries) in [
            ("query", &tail.bpaf_queries),
            ("target", &tail.bpaf_targets),
        ] {
            for (i, entry) in entries.iter().enumerate() {
                if let Some(loc) = &entry.letters {
                    let end = loc.offset.checked_add(loc.byte_len);
                    if loc.offset < blocks_end || end.is_none_or(|e| e > tail_start) {
                        return Err(BPAFError::InvalidSequenceEntry(
                            table,
                            i,
                            "stored letters lie outside the letters area".to_string(),
                        ));
                    }
                }
            }
        }

        Ok(Self {
            reader,
            header,
            footer,
            file_offset,
            tail_start,
            blocks_end,
            tail,
        })
    }

    pub fn header(&self) -> &BPAFHeader {
        &self.header
    }

    /// Scoring-system names (§8.1), indexed by `BPAFRecord::matrix_id`.
    pub fn matrix_names(&self) -> &[String] {
        &self.tail.matrix_names
    }

    /// Aurora target sequences: the BPAF query table (§8.2), indexed by `BPAFRecord::target_id`.
    pub fn target_entries(&self) -> &[SequenceTableEntry] {
        &self.tail.bpaf_queries
    }

    /// Aurora query sequences: the BPAF target table (§8.2), indexed by `BPAFRecord::query_id`.
    pub fn query_entries(&self) -> &[SequenceTableEntry] {
        &self.tail.bpaf_targets
    }

    pub fn target_names(&self) -> impl Iterator<Item = &str> + '_ {
        self.tail.bpaf_queries.iter().map(|e| e.name.as_str())
    }

    pub fn query_names(&self) -> impl Iterator<Item = &str> + '_ {
        self.tail.bpaf_targets.iter().map(|e| e.name.as_str())
    }

    pub fn sort_order(&self) -> SortOrder {
        match self.tail.sort {
            RawSort::None => SortOrder::Unsorted,
            RawSort::ByBpafQuery => SortOrder::ByTarget,
            RawSort::ByBpafTarget => SortOrder::ByQuery,
        }
    }

    /// The block index (§8.3). Offsets are relative to the start of the BPAF file.
    pub fn block_index(&self) -> &[BlockIndexEntry] {
        &self.tail.blocks
    }

    /// Tag dictionary (§8.4), indexed by `RecordTag::tag_id`.
    pub fn tag_dictionary(&self) -> &[TagDefinition] {
        &self.tail.tags
    }

    pub fn origin(&self) -> &Origin {
        &self.tail.origin
    }

    pub fn metadata(&self) -> &[(String, String)] {
        &self.tail.metadata
    }

    /// Tail sections (§8.7). Version 1 defines none, so these are all unknown sections.
    pub fn sections(&self) -> &[Section] {
        &self.tail.sections
    }

    /// Total number of records, from the block index.
    pub fn record_count(&self) -> u64 {
        self.tail.blocks.iter().map(|b| b.n_records).sum()
    }

    /// Stream every record of the file, block by block.
    pub fn read_records(&mut self) -> RecordIterator<'_, R> {
        let n_blocks = self.tail.blocks.len();
        RecordIterator::new(
            &mut self.reader,
            &self.tail,
            self.file_offset,
            self.tail_start,
            0..n_blocks,
        )
    }

    /// Stream the records of the blocks in `blocks` (block index positions), for example the
    /// blocks selected by a region lookup in a sorted file (§8.3).
    pub fn read_block_records(
        &mut self,
        blocks: std::ops::Range<usize>,
    ) -> Result<RecordIterator<'_, R>, BPAFError> {
        if blocks.start > blocks.end || blocks.end > self.tail.blocks.len() {
            return Err(BPAFError::Malformed(format!(
                "block range {blocks:?} out of bounds ({} blocks)",
                self.tail.blocks.len()
            )));
        }
        Ok(RecordIterator::new(
            &mut self.reader,
            &self.tail,
            self.file_offset,
            self.tail_start,
            blocks,
        ))
    }

    /// Stream the stored letters of aurora target sequences (the BPAF query table). Sequence ids
    /// index [`Self::target_entries`].
    pub fn read_target_sequences(&mut self) -> StoredSequenceIterator<'_, R> {
        StoredSequenceIterator::new(&mut self.reader, &self.tail.bpaf_queries, self.file_offset)
    }

    /// Stream the stored letters of aurora query sequences (the BPAF target table). Sequence ids
    /// index [`Self::query_entries`].
    pub fn read_query_sequences(&mut self) -> StoredSequenceIterator<'_, R> {
        StoredSequenceIterator::new(&mut self.reader, &self.tail.bpaf_targets, self.file_offset)
    }

    pub fn into_inner(self) -> R {
        self.reader
    }
}
