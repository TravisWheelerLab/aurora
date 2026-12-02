use crate::alignment::Strand;
use crate::uleb::Cigar;
use std::fmt::Display;
use std::io;
use std::num::TryFromIntError;
use std::string::FromUtf8Error;
use thiserror::Error;

#[derive(Debug)]
pub struct BPAFHeader {
    pub magic: [u8; 5],
    pub version: u8,
    pub flags: u8,
}

#[derive(Debug)]
pub struct BPAFFooter {
    pub table_offset: u64,
    pub magic: [u8; 5],
    pub footer_offset: u64,
}

pub mod bpaf_record_flags {
    pub const ORIENT_C: u8 = 0x01;
    pub const HAS_SCORE: u8 = 0x02;
    pub const HAS_EVAL: u8 = 0x04;
    pub const HAS_DIV: u8 = 0x08;
    pub const HAS_BITSCORE: u8 = 0x10;
    pub const TARGET_CIRCULAR: u8 = 0x20;
    /// Bits 5-7; must be zero in version 0.
    pub const RESERVED: u8 = 0xC0;
}

pub mod bpaf_feature_flags {
    pub const INCLUDES_SEQUENCES: u8 = 0x01;
    // TODO: Possible proposal later...
    //pub const INCLUDES_MATRICIES: u8 = 0x02;
}

#[derive(Debug)]
pub struct BPAFRecord {
    pub query_id: u64,
    pub target_id: u64,
    pub query_start: u64,
    pub query_length: u64,
    pub target_start: u64,
    pub target_length: u64,
    pub matrix_id: u64,
    pub strand: Strand,
    pub score: Option<f32>,
    pub e_value: Option<f64>,
    pub divergence: Option<u16>,
    pub bit_score: Option<f32>,
    pub cigar: Cigar,
    pub query_wraparound: bool,
}

impl Display for BPAFRecord {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{},{},{},{},{},{},{},{},{},{},{},{}",
            self.query_id,
            self.target_id,
            self.query_start,
            self.query_length,
            self.target_start,
            self.target_length,
            self.matrix_id,
            self.strand.to_string(),
            self.score.map(|v| v.to_string()).unwrap_or("".to_string()),
            self.e_value
                .map(|v| v.to_string())
                .unwrap_or("".to_string()),
            self.divergence
                .map(|v| v.to_string())
                .unwrap_or("".to_string()),
            self.bit_score
                .map(|v| v.to_string())
                .unwrap_or("".to_string()),
        )
    }
}

#[derive(Error, Debug)]
pub enum BPAFError {
    #[error("io error while reading file.")]
    IOError(#[from] io::Error),
    #[error("file of size {0} is too small to be a valid BPAF")]
    FileToSmall(u64),
    #[error("invalid BPAF header {0:?}")]
    InvalidHeader(BPAFHeader),
    #[error("unsupported BPAF header {0:?}")]
    UnsupportedHeader(BPAFHeader),
    #[error("invalid BPAF footer {0:?}")]
    InvalidFooter(BPAFFooter),
    #[error("unable to decode invalid integer.")]
    InvalidULEB(u64),
    #[error("invalid field, expected size: {0}, actual size: {1}")]
    InvalidField(u64, u64),
    #[error("Reserved bits were set for a record.")]
    InvalidRecordFlags,
    #[error("invalid cigar string, expected length is {0}, but computed length is {1}")]
    InvalidCigar(u64, u64),
    #[error("failed to decode string entry due to: {0}")]
    UTF8Error(#[from] FromUtf8Error),
    #[error("integer overflow durring conversion to 32-bit!")]
    OutOfBounds(#[from] TryFromIntError),
    #[cfg(test)]
    #[error("Invalid nucleotide code.")]
    InvalidNucleotideCode(char),
}
