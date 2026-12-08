//! Decoding of the tail (§8). Internally this module keeps BPAF naming (query/target as in the
//! specification); the reader swaps to aurora naming at its public interface.

use super::super::data::BPAFError;
use super::bytes::{read_bytes, read_string, read_uleb, read_uleb_usize};
use super::data::{
    Alphabet, BlockIndexEntry, BlockSortInfo, LettersLocation, Origin, RowCheck, Section,
    SequenceTableEntry, TagDefinition, TagType,
};
use std::collections::HashSet;

mod kind_bits {
    pub const ALPHABET: u64 = 0x03;
    pub const CIRCULAR: u64 = 0x04;
    pub const HAS_LENGTH: u64 = 0x08;
    pub const HAS_MD5: u64 = 0x10;
    pub const HAS_LETTERS: u64 = 0x20;
    pub const PARTIAL: u64 = 0x40;
    pub const LENGTH_STATED: u64 = 0x80;
    pub const KNOWN: u64 = 0xFF;
}

mod origin_bits {
    pub const QUERY_FILE: u8 = 0x01;
    pub const TARGET_FILE: u8 = 0x02;
    pub const ROW_CHECK: u8 = 0x04;
    pub const KNOWN: u8 = 0x07;
}

/// Raw sort value of the block index (§8.3).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum RawSort {
    None,
    ByBpafQuery,
    ByBpafTarget,
}

#[derive(Debug)]
pub(super) struct Tail {
    pub matrix_names: Vec<String>,
    pub bpaf_queries: Vec<SequenceTableEntry>,
    pub bpaf_targets: Vec<SequenceTableEntry>,
    pub sort: RawSort,
    pub blocks: Vec<BlockIndexEntry>,
    pub tags: Vec<TagDefinition>,
    pub origin: Origin,
    pub metadata: Vec<(String, String)>,
    pub sections: Vec<Section>,
}

fn malformed(msg: impl Into<String>) -> BPAFError {
    BPAFError::Malformed(msg.into())
}

/// Guard against counts that cannot possibly fit in the remaining bytes, so a corrupt count does
/// not trigger a huge allocation. `min_size` is the smallest encoding of one item.
fn checked_count(
    data: &[u8],
    byte_offset: &mut usize,
    min_size: usize,
    what: &str,
) -> Result<usize, BPAFError> {
    let count = read_uleb_usize(data, byte_offset)?;
    if count.saturating_mul(min_size) > (data.len() - *byte_offset) {
        return Err(malformed(format!(
            "{what}: count {count} exceeds the remaining tail bytes"
        )));
    }
    Ok(count)
}

fn parse_names(data: &[u8], byte_offset: &mut usize) -> Result<Vec<String>, BPAFError> {
    let count = checked_count(data, byte_offset, 1, "scoring-system names")?;
    Ok((0..count)
        .map(|_| read_string(data, byte_offset))
        .collect::<Result<_, _>>()?)
}

fn parse_seq_table(
    data: &[u8],
    byte_offset: &mut usize,
    table: &'static str,
    is_query_table: bool,
) -> Result<Vec<SequenceTableEntry>, BPAFError> {
    let count = checked_count(data, byte_offset, 2, table)?;
    let mut entries = Vec::with_capacity(count);
    let mut names = HashSet::with_capacity(count);

    for i in 0..count {
        let err = |msg: &str| BPAFError::InvalidSequenceEntry(table, i, msg.to_string());

        let name = read_string(data, byte_offset)?;
        let kind = read_uleb(data, byte_offset)?;

        if kind & !kind_bits::KNOWN != 0 {
            return Err(err(&format!("unknown kind bits set ({kind:#x})")));
        }
        let alphabet = match kind & kind_bits::ALPHABET {
            0 => Alphabet::Unknown,
            1 => Alphabet::Nucleotide,
            2 => Alphabet::Protein,
            _ => return Err(err("invalid alphabet 3")),
        };
        let has = |bit: u64| kind & bit != 0;

        if has(kind_bits::LENGTH_STATED) && !has(kind_bits::HAS_LENGTH) {
            return Err(err("LENGTH_STATED without HAS_LENGTH"));
        }
        if has(kind_bits::PARTIAL) && !has(kind_bits::HAS_LETTERS) {
            return Err(err("PARTIAL without HAS_LETTERS"));
        }
        if has(kind_bits::CIRCULAR) && !has(kind_bits::HAS_LENGTH) {
            return Err(err("CIRCULAR without HAS_LENGTH"));
        }
        if has(kind_bits::CIRCULAR) && is_query_table {
            return Err(err("CIRCULAR set on a query table entry"));
        }

        let length = has(kind_bits::HAS_LENGTH)
            .then(|| read_uleb(data, byte_offset))
            .transpose()?;
        let md5 = has(kind_bits::HAS_MD5)
            .then(|| read_bytes(data, byte_offset, 16).map(|b| <[u8; 16]>::try_from(b).unwrap()))
            .transpose()?;
        let letters = if has(kind_bits::HAS_LETTERS) {
            Some(LettersLocation {
                offset: read_uleb(data, byte_offset)?,
                byte_len: read_uleb(data, byte_offset)?,
                partial: has(kind_bits::PARTIAL),
            })
        } else {
            None
        };

        if !names.insert(name.clone()) {
            return Err(err(&format!("duplicate sequence name '{name}'")));
        }

        entries.push(SequenceTableEntry {
            name,
            alphabet,
            circular: has(kind_bits::CIRCULAR),
            length,
            length_stated: has(kind_bits::LENGTH_STATED),
            md5,
            letters,
        });
    }

    Ok(entries)
}

fn parse_index(
    data: &[u8],
    byte_offset: &mut usize,
) -> Result<(RawSort, Vec<BlockIndexEntry>), BPAFError> {
    let sort = match read_bytes(data, byte_offset, 1)?[0] {
        0 => RawSort::None,
        1 => RawSort::ByBpafQuery,
        2 => RawSort::ByBpafTarget,
        v => return Err(malformed(format!("unknown sort value {v}"))),
    };
    let count = checked_count(data, byte_offset, 2, "block index")?;
    let mut blocks: Vec<BlockIndexEntry> = Vec::with_capacity(count);

    for _ in 0..count {
        let offset = read_uleb(data, byte_offset)?;
        let n_records = read_uleb(data, byte_offset)?;
        let sort_info = if sort != RawSort::None {
            Some(BlockSortInfo {
                first_idx: read_uleb(data, byte_offset)?,
                first_start: read_uleb(data, byte_offset)?,
                last_idx: read_uleb(data, byte_offset)?,
                reach: read_uleb(data, byte_offset)?,
            })
        } else {
            None
        };
        if let Some(prev) = blocks.last() {
            if offset <= prev.offset {
                return Err(malformed("block index offsets must increase"));
            }
        }
        if n_records == 0 {
            return Err(malformed("block index entry with 0 records"));
        }
        blocks.push(BlockIndexEntry {
            offset,
            n_records,
            sort_info,
        });
    }

    Ok((sort, blocks))
}

fn parse_tag_dict(data: &[u8], byte_offset: &mut usize) -> Result<Vec<TagDefinition>, BPAFError> {
    let count = checked_count(data, byte_offset, 2, "tag dictionary")?;
    let mut names = HashSet::with_capacity(count);
    let mut tags = Vec::with_capacity(count);
    for _ in 0..count {
        let name = read_string(data, byte_offset)?;
        let tag_type = match read_bytes(data, byte_offset, 1)?[0] {
            0 => TagType::Integer,
            1 => TagType::Float,
            2 => TagType::Text,
            t => return Err(malformed(format!("tag '{name}' has unknown type {t}"))),
        };
        if !names.insert(name.clone()) {
            return Err(malformed(format!("duplicate tag name '{name}'")));
        }
        tags.push(TagDefinition { name, tag_type });
    }
    Ok(tags)
}

fn parse_origin(data: &[u8], byte_offset: &mut usize) -> Result<Origin, BPAFError> {
    let bits = read_bytes(data, byte_offset, 1)?[0];
    if bits & !origin_bits::KNOWN != 0 {
        return Err(malformed(format!("unknown origin bits set ({bits:#04x})")));
    }
    let bpaf_query_file = (bits & origin_bits::QUERY_FILE != 0)
        .then(|| read_string(data, byte_offset))
        .transpose()?;
    let bpaf_target_file = (bits & origin_bits::TARGET_FILE != 0)
        .then(|| read_string(data, byte_offset))
        .transpose()?;
    let row_check = if bits & origin_bits::ROW_CHECK != 0 {
        Some(RowCheck {
            matched: read_uleb(data, byte_offset)?,
            masked: read_uleb(data, byte_offset)?,
            differed: read_uleb(data, byte_offset)?,
            no_sequence: read_uleb(data, byte_offset)?,
        })
    } else {
        None
    };
    Ok(Origin {
        target_file: bpaf_query_file,
        query_file: bpaf_target_file,
        row_check,
    })
}

fn parse_metadata(
    data: &[u8],
    byte_offset: &mut usize,
) -> Result<Vec<(String, String)>, BPAFError> {
    let count = checked_count(data, byte_offset, 2, "metadata")?;
    let mut keys = HashSet::with_capacity(count);
    let mut meta = Vec::with_capacity(count);
    for _ in 0..count {
        let key = read_string(data, byte_offset)?;
        let value = read_string(data, byte_offset)?;
        if !keys.insert(key.clone()) {
            return Err(malformed(format!("duplicate metadata key '{key}'")));
        }
        meta.push((key, value));
    }
    Ok(meta)
}

fn parse_sections(data: &[u8], byte_offset: &mut usize) -> Result<Vec<Section>, BPAFError> {
    let count = checked_count(data, byte_offset, 2, "sections")?;
    let mut ids = HashSet::with_capacity(count);
    let mut sections = Vec::with_capacity(count);
    for _ in 0..count {
        let id = read_uleb(data, byte_offset)?;
        let len = read_uleb_usize(data, byte_offset)?;
        let section_data = read_bytes(data, byte_offset, len)?.to_vec();
        if !ids.insert(id) {
            return Err(malformed(format!("duplicate tail section id {id}")));
        }
        // Version 1 assigns no section ids: every section is unknown and skipped (kept raw).
        sections.push(Section {
            id,
            data: section_data,
        });
    }
    Ok(sections)
}

pub(super) fn parse_tail(raw: &[u8]) -> Result<Tail, BPAFError> {
    let data = raw;
    let mut byte_offset = 0usize;

    let matrix_names = parse_names(data, &mut byte_offset)?;
    let bpaf_queries = parse_seq_table(data, &mut byte_offset, "query", true)?;
    let bpaf_targets = parse_seq_table(data, &mut byte_offset, "target", false)?;
    let (sort, blocks) = parse_index(data, &mut byte_offset)?;
    let tags = parse_tag_dict(data, &mut byte_offset)?;
    let origin = parse_origin(data, &mut byte_offset)?;
    let metadata = parse_metadata(data, &mut byte_offset)?;
    let sections = parse_sections(data, &mut byte_offset)?;

    if byte_offset != data.len() {
        return Err(malformed(format!(
            "{} unexpected bytes after the last tail section",
            data.len() - byte_offset
        )));
    }

    Ok(Tail {
        matrix_names,
        bpaf_queries,
        bpaf_targets,
        sort,
        blocks,
        tags,
        origin,
        metadata,
        sections,
    })
}
