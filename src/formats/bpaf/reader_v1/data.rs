//! Data types produced by the BPAF version 1 reader.
//!
//! Naming follows the aurora convention used by the version 0 reader: BPAF *queries* (usually
//! genomic sequence) are aurora *targets*, and BPAF *targets* (usually repeat consensus
//! sequences) are aurora *queries*. Every public type and accessor documents which BPAF field it
//! corresponds to.

use crate::formats::bpaf::data::BPAFRecord;

/// Alphabet of a sequence table entry (§8.2).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Alphabet {
    Unknown,
    Nucleotide,
    Protein,
}

/// Location of a sequence's stored letters (§7, §8.2).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LettersLocation {
    /// Absolute byte offset of the letters entry from the start of the BPAF file.
    pub offset: u64,
    pub byte_len: u64,
    /// The letters are stored as stretches (§7.3) instead of the whole sequence.
    pub partial: bool,
}

/// One entry of a sequence table (§8.2).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SequenceTableEntry {
    pub name: String,
    pub alphabet: Alphabet,
    /// Coordinates wrap around the sequence (§5.6). Only set for aurora query (BPAF target)
    /// sequences.
    pub circular: bool,
    pub length: Option<u64>,
    /// The length was copied from an alignment report instead of counted from the sequence.
    pub length_stated: bool,
    pub md5: Option<[u8; 16]>,
    pub letters: Option<LettersLocation>,
}

/// Record order claimed by the file (§8.3), in aurora naming.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[allow(unused)]
pub enum SortOrder {
    Unsorted,
    /// BPAF `sort = 1`: ordered by BPAF query index (aurora target), then start.
    ByTarget,
    /// BPAF `sort = 2`: ordered by BPAF target index (aurora query), then start.
    ByQuery,
}

/// Region lookup fields of a block index entry of a sorted file (§8.3). Sequence indexes and
/// positions refer to the sorted side.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BlockSortInfo {
    pub first_idx: u64,
    pub first_start: u64,
    pub last_idx: u64,
    pub reach: u64,
}

/// One entry of the block index (§8.3).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BlockIndexEntry {
    /// Absolute byte offset of the block from the start of the BPAF file.
    pub offset: u64,
    pub n_records: u64,
    pub sort_info: Option<BlockSortInfo>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TagType {
    Integer,
    Float,
    Text,
}

/// An entry of the tag dictionary (§8.4).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TagDefinition {
    pub name: String,
    pub tag_type: TagType,
}

#[derive(Debug, Clone, PartialEq)]
pub enum TagValue {
    Integer(i64),
    Float(f32),
    Text(String),
}

/// A tag attached to a record (§5.4). `tag_id` indexes [`super::BPAFReaderV1::tag_dictionary`].
#[derive(Debug, Clone, PartialEq)]
pub struct RecordTag {
    pub tag_id: usize,
    pub value: TagValue,
}

/// Row check counts of the origin fields (§8.5).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RowCheck {
    pub matched: u64,
    pub masked: u64,
    pub differed: u64,
    pub no_sequence: u64,
}

/// Origin fields (§8.5), in aurora naming.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Origin {
    /// BPAF `query_file`.
    pub target_file: Option<String>,
    /// BPAF `target_file`.
    pub query_file: Option<String>,
    pub row_check: Option<RowCheck>,
}

/// A tail section (§8.7). Version 1 assigns no section ids, so every section is unknown and is
/// kept only as raw bytes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Section {
    pub id: u64,
    pub data: Vec<u8>,
}

/// The alphabets of the two sides of a record (§5.5), in aurora naming. This decides the unit of
/// the record's cigar: for the mixed kinds, the cigar counts nucleotides and every residue of the
/// protein side counts as 3.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AlignmentAlphabets {
    /// Both sides nucleotide or unknown. Reverse strand complements the aurora query.
    Nucleotide,
    /// Both sides protein. Never reverse strand.
    Protein,
    /// Aurora target (BPAF query) nucleotide, aurora query (BPAF target) protein. Reverse strand
    /// complements the aurora target.
    NucleotideTargetProteinQuery,
    /// Aurora target (BPAF query) protein, aurora query (BPAF target) nucleotide. Reverse strand
    /// complements the aurora query.
    ProteinTargetNucleotideQuery,
}

/// A decoded version 1 record.
///
/// `record` uses aurora naming exactly as the version 0 reader does: `target_*` fields hold the
/// BPAF `qidx`/`q_start`/`q_len`, `query_*` fields hold the BPAF `tidx`/`t_start`/`t_len`, and
/// `query_wraparound` is set when the BPAF target (aurora query) is circular (§5.6). An integer
/// score (`SCORE_INT`) is presented as `f32`, which is exact for the magnitudes a writer may store
/// that way.
#[derive(Debug)]
pub struct BPAFRecordV1 {
    pub record: BPAFRecord,
    pub alphabets: AlignmentAlphabets,
    #[allow(unused)]
    pub tags: Vec<RecordTag>,
}
