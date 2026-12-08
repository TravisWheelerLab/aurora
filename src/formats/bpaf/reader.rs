use super::data::{
    bpaf_feature_flags, bpaf_record_flags, BPAFError, BPAFFooter, BPAFHeader, BPAFRecord,
};
use super::utils::read_le_from_array;
use crate::formats::bpaf::sequence_extension;
use crate::{
    alignment::Strand,
    formats::SeekableReader,
    sequence_store::SequenceStore,
    uleb::{self, Cigar, CigarIterator, CigarSegment},
};
use std::io::{self, SeekFrom};
use std::slice;

#[allow(unused)]
#[derive(Debug)]
struct ULEBEntry {
    size: u64,
    data: Vec<u8>,
}

struct ULEBEntryIterator<'a, R: SeekableReader> {
    reader: &'a mut R,
    bytes_taken: u64,
    bytes_allowed: Option<u64>,
}

impl<'a, R: SeekableReader> ULEBEntryIterator<'a, R> {
    fn new(reader: &'a mut R, bytes_allowed: Option<u64>) -> Self {
        Self {
            reader,
            bytes_taken: 0,
            bytes_allowed,
        }
    }
}

fn io_decode_next_uleb(
    bytes: &mut impl SeekableReader,
    max_to_take: Option<u64>,
    byte_counter: &mut u64,
) -> Option<Result<u64, BPAFError>> {
    let mut result_int: u64 = 0;
    let mut shift: u8 = 0;
    let mut bytes_read: u64 = 0;

    let max_bytes = 10.min(max_to_take.unwrap_or(10));

    for _ in 0..max_bytes {
        let mut b = 0u8;
        let success = bytes.read_exact(slice::from_mut(&mut b));

        match success {
            Ok(()) => {
                bytes_read += 1;
                *byte_counter += 1;
                let b_checked = b;
                result_int |= ((b_checked & 0b0111_1111) as u64) << shift;
                if (b_checked & 0b1000_0000) == 0 {
                    return Some(Ok(result_int));
                }
                shift += 7;
            }
            Err(err) => {
                if !matches!(err.kind(), io::ErrorKind::UnexpectedEof) {
                    return Some(Err(err.into()));
                }
                break;
            }
        }
    }

    if bytes_read == 0 {
        return None;
    }
    Some(Err(BPAFError::InvalidULEB(result_int)))
}

impl<R: SeekableReader> Iterator for ULEBEntryIterator<'_, R> {
    type Item = Result<ULEBEntry, BPAFError>;

    fn next(&mut self) -> Option<Self::Item> {
        let size = io_decode_next_uleb(
            self.reader,
            self.bytes_allowed
                .map(|v| v.saturating_sub(self.bytes_taken)),
            &mut self.bytes_taken,
        )?;

        match size {
            Ok(size) => {
                //let size = size as usize;
                let mut data = vec![0u8; size as usize];
                let success = self.reader.read_exact(&mut data);

                match success {
                    Ok(_) => {
                        self.bytes_taken += size;
                        let data_len = data.len() as u64;
                        if data_len != size {
                            Some(Err(BPAFError::InvalidField(size, data_len)))
                        } else {
                            Some(Ok(ULEBEntry {
                                size: size,
                                data: data,
                            }))
                        }
                    }
                    Err(err) => Some(Err(err.into())),
                }
            }
            Err(err) => Some(Err(err)),
        }
    }
}

fn parse_ulebs<const NUM: usize>(
    data: &mut impl Iterator<Item = u8>,
) -> Result<([u64; NUM], usize), BPAFError> {
    let mut first_ulebs = [0u64; NUM];
    let mut byte_offset = 0;

    for i in 0..first_ulebs.len() {
        let (val, bytes_taken) =
            uleb::decode_next_uleb(data).map_err(|e| BPAFError::InvalidULEB(e.0))?;
        first_ulebs[i] = val;
        byte_offset += bytes_taken;
    }

    Ok((first_ulebs, byte_offset))
}

// Note: BPAF as specified in repeat masker identifies target as consensus sequences and queries as whole genomes.
// In aurora we define them the exact opposite. This BPAF reader uses aurora definitions.
fn parse_bpaf_record(entry: ULEBEntry, index: usize) -> Result<BPAFRecord, BPAFError> {
    let data = entry.data;

    let (
        [target_id, query_id, target_start, target_length, query_start, query_length, matrix_id],
        mut byte_offset,
    ) = parse_ulebs(&mut data.iter().copied())?;

    let flags = read_le_from_array!(data, &mut byte_offset, u8)?;

    let strand = if (flags & bpaf_record_flags::ORIENT_C) == 0 {
        Strand::Forward
    } else {
        Strand::Reverse
    };

    let query_wraparound: bool = (flags & bpaf_record_flags::TARGET_CIRCULAR) != 0;

    if (flags & bpaf_record_flags::RESERVED) != 0 {
        return Err(BPAFError::InvalidRecordFlags(
            index as u64,
            (flags & bpaf_record_flags::RESERVED) as u64,
        ));
    }

    let score = ((flags & bpaf_record_flags::HAS_SCORE) != 0)
        .then(|| read_le_from_array!(data, &mut byte_offset, f32))
        .transpose()?;
    let e_value = ((flags & bpaf_record_flags::HAS_EVAL) != 0)
        .then(|| read_le_from_array!(data, &mut byte_offset, f64))
        .transpose()?;
    let divergence = ((flags & bpaf_record_flags::HAS_DIV) != 0)
        .then(|| read_le_from_array!(data, &mut byte_offset, u16))
        .transpose()?;
    let bit_score = ((flags & bpaf_record_flags::HAS_BITSCORE) != 0)
        .then(|| read_le_from_array!(data, &mut byte_offset, f32))
        .transpose()?;

    let (cigar_pair_count, bytes_taken) =
        uleb::decode_next_uleb(&mut data[byte_offset..].iter().copied())
            .map_err(|e| BPAFError::InvalidULEB(e.0))?;
    byte_offset += bytes_taken;

    let cigar_length = cigar_pair_count * 2 + 1;

    let mut target_count = 0;
    let mut query_count = 0;

    let cigar_iter: Result<Cigar, CigarSegment> =
        CigarIterator::new(data[byte_offset..].iter().copied())
            .take(cigar_length as usize)
            .map(|r| {
                if let Ok(v) = r {
                    match v {
                        CigarSegment::Aligned(c) => {
                            target_count += c;
                            query_count += c;
                        }
                        CigarSegment::QueryGap(c) => {
                            target_count += c;
                        }
                        CigarSegment::TargetGap(c) => {
                            query_count += c;
                        }
                    }
                }
                r
            })
            .collect();
    let cigar = cigar_iter.map_err(|e| BPAFError::InvalidULEB(i64::from(e) as u64))?;

    if target_count != target_length {
        return Err(BPAFError::InvalidCigar(target_length, target_count));
    }
    if query_count != query_length {
        return Err(BPAFError::InvalidCigar(query_length, query_count));
    }

    Ok(BPAFRecord {
        query_id,
        target_id,
        query_start,
        query_length,
        target_start,
        target_length,
        matrix_id,
        strand,
        score,
        e_value,
        divergence,
        bit_score,
        cigar,
        query_wraparound,
    })
}

fn parse_string_table_record(entry: ULEBEntry) -> Result<String, BPAFError> {
    String::from_utf8(entry.data).map_err(|e| e.into())
}

pub struct SequenceEntry {
    pub sequence_id: usize,
    pub sequence: Vec<u8>,
}

fn parse_sequence_record(index: usize, entry: ULEBEntry) -> Result<SequenceEntry, BPAFError> {
    let sequence = sequence_extension::decode_sequence(&entry.data)?;

    Ok(SequenceEntry {
        sequence_id: index,
        sequence,
    })
}

const BPAF_MAGIC: &'static [u8] = b"BPAF\x01";

pub struct BPAFReader<R: SeekableReader> {
    reader: R,
    header: BPAFHeader,
    footer: BPAFFooter,
    file_offset: u64,
    table_offsets: Vec<u64>,
}

impl<R: SeekableReader> BPAFReader<R> {
    pub fn check_header(reader: &mut R) -> Result<BPAFHeader, BPAFError> {
        let mut header_bytes = [0u8; 7];
        reader.read_exact(&mut header_bytes)?;

        let header = BPAFHeader {
            magic: header_bytes[..5].try_into().unwrap(),
            version: header_bytes[5],
            flags: header_bytes[6],
        };

        if header.magic != BPAF_MAGIC {
            Err(BPAFError::InvalidHeader(header))
        } else if header.version != 0 {
            Err(BPAFError::UnsupportedHeader(header))
        } else {
            Ok(header)
        }
    }

    fn check_footer(reader: &mut R) -> Result<BPAFFooter, BPAFError> {
        let orig_offset = reader.stream_position()?;
        let mut footer_bytes = [0u8; 13];
        let into_file = reader.seek(io::SeekFrom::End(-13))?;
        if into_file < 10 {
            return Err(BPAFError::FileToSmall(into_file + 13));
        }
        reader.read_exact(&mut footer_bytes)?;
        reader.seek(io::SeekFrom::Start(orig_offset))?;

        let footer = BPAFFooter {
            table_offset: u64::from_le_bytes(footer_bytes[..8].try_into().unwrap()),
            magic: footer_bytes[8..].try_into().unwrap(),
            footer_offset: into_file,
        };

        if footer.magic != BPAF_MAGIC {
            Err(BPAFError::InvalidFooter(footer))
        } else {
            Ok(footer)
        }
    }

    pub fn new(mut reader: R) -> Result<Self, BPAFError> {
        let file_offset = reader.stream_position()?;
        let header = Self::check_header(&mut reader)?;
        let footer = Self::check_footer(&mut reader)?;

        let first_table_offset = footer.table_offset;

        Ok(Self {
            reader: reader,
            header,
            footer,
            file_offset,
            table_offsets: vec![first_table_offset],
        })
    }

    fn skip_table(&mut self, offset: &mut u64) -> Result<(), BPAFError> {
        let entries = io_decode_next_uleb(
            &mut self.reader,
            Some(self.footer.footer_offset - *offset),
            offset,
        )
        .unwrap_or(Err(BPAFError::InvalidField(1, 0)))?;

        for _ in 0..entries {
            let entry_size = io_decode_next_uleb(
                &mut self.reader,
                Some(self.footer.footer_offset - *offset),
                offset,
            )
            .unwrap_or(Err(BPAFError::InvalidULEB(0)))?;

            if *offset + entry_size > self.footer.footer_offset {
                return Err(BPAFError::InvalidField(
                    entry_size,
                    self.footer.footer_offset - *offset,
                ));
            }
            self.reader.seek(SeekFrom::Current(entry_size as i64))?;
            *offset += entry_size;
        }

        Ok(())
    }

    fn load_table_offsets(&mut self, up_to: usize) -> Result<u64, BPAFError> {
        let mut offset = *self
            .table_offsets
            .last()
            .unwrap_or(&self.footer.table_offset);
        let start_idx = self.table_offsets.len();

        self.reader.seek(io::SeekFrom::Start(offset))?;

        for _ in start_idx..=up_to {
            self.skip_table(&mut offset)?;
            self.table_offsets.push(offset);
        }

        Ok(offset)
    }

    fn seek_to_table(&mut self, table_idx: usize) -> Result<(u64, u64), BPAFError> {
        let mut offset = if let Some(&val) = self.table_offsets.get(table_idx) {
            self.reader.seek(SeekFrom::Start(val))?;
            val
        } else {
            self.load_table_offsets(table_idx)?
        };

        let entries = io_decode_next_uleb(
            &mut self.reader,
            Some(self.footer.footer_offset - offset),
            &mut offset,
        )
        .unwrap_or(Err(BPAFError::InvalidField(1, 0)))?;

        Ok((entries, offset))
    }

    fn read_table(
        &mut self,
        offset: usize,
    ) -> impl Iterator<Item = Result<ULEBEntry, BPAFError>> + '_ {
        let res = self.seek_to_table(offset);
        let (entries, bytes_allowed) = res
            .as_ref()
            .map(|v| (v.0, self.footer.footer_offset - v.1))
            .unwrap_or((0, 0));

        // TODO: Add way of recording next table offset if iterator is fully consumed...
        res.err()
            .map(|v| Err(v.into()))
            .into_iter()
            .chain(
                ULEBEntryIterator::new(&mut self.reader, Some(bytes_allowed))
                    .take(entries as usize),
            )
            .take_while(|v| v.is_ok())
    }

    pub fn read_target_names(&mut self) -> impl Iterator<Item = Result<String, BPAFError>> + '_ {
        self.read_table(0)
            .map(|r| r.map(parse_string_table_record).flatten())
    }

    pub fn read_query_names(&mut self) -> impl Iterator<Item = Result<String, BPAFError>> + '_ {
        self.read_table(1)
            .map(|r| r.map(parse_string_table_record).flatten())
    }

    pub fn read_matrix_names(&mut self) -> impl Iterator<Item = Result<String, BPAFError>> + '_ {
        self.read_table(2)
            .map(|r| r.map(parse_string_table_record).flatten())
    }

    pub fn read_target_sequences(
        &mut self,
    ) -> Option<impl Iterator<Item = Result<SequenceEntry, BPAFError>> + '_> {
        (self.header.flags & bpaf_feature_flags::INCLUDES_SEQUENCES != 0).then(|| {
            self.read_table(3)
                .enumerate()
                .filter(|(_, r)| r.as_ref().map_or(true, |v| v.size > 0))
                .map(|(i, r)| r.map(|v| parse_sequence_record(i, v)).flatten())
        })
    }

    pub fn read_query_sequences(
        &mut self,
    ) -> Option<impl Iterator<Item = Result<SequenceEntry, BPAFError>> + '_> {
        (self.header.flags & bpaf_feature_flags::INCLUDES_SEQUENCES != 0).then(|| {
            self.read_table(4)
                .enumerate()
                .filter(|(_, r)| r.as_ref().map_or(true, |v| v.size > 0))
                .map(|(i, r)| r.map(|v| parse_sequence_record(i, v)).flatten())
        })
    }

    pub fn read_records(&mut self) -> impl Iterator<Item = Result<BPAFRecord, BPAFError>> + '_ {
        let seek_err: Option<Result<BPAFRecord, BPAFError>> = self
            .reader
            .seek(io::SeekFrom::Start(self.file_offset + 7))
            .err()
            .map(|v| Err(v.into()));
        let bytes_taken = self.footer.table_offset - 7;

        seek_err
            .into_iter()
            .chain(
                ULEBEntryIterator::new(&mut self.reader, Some(bytes_taken))
                    .enumerate()
                    .map(|(i, r)| r.map(|v| parse_bpaf_record(v, i)).flatten()),
            )
            .take_while(|r| r.is_ok())
    }
}

impl FromIterator<SequenceEntry> for SequenceStore {
    fn from_iter<T: IntoIterator<Item = SequenceEntry>>(iter: T) -> Self {
        let mut seq_store = SequenceStore::new();

        for (seq_id, entry) in iter.into_iter().enumerate() {
            seq_store.add_sequence(seq_id, 0, &entry.sequence);
        }

        seq_store
    }
}

#[cfg(test)]
mod test {
    use itertools::Itertools;

    use super::*;
    use std::io::Cursor;

    const BPAF_FILE: &'static [u8] = include_bytes!("../../../fixtures/test/human-1mb.bpaf");

    #[test]
    fn minimal_empty_file_bytes() -> anyhow::Result<()> {
        #[rustfmt::skip]
        let expected: Vec<u8> = vec![
            b'B', b'P', b'A', b'F', 0x01,   // header MAGIC
            0x00,                           // version
            0x00,                           // extensions
            0x00,                           // qids count = 0
            0x00,                           // tids count = 0
            0x00,                           // mats count = 0
            0x07, 0, 0, 0, 0, 0, 0, 0,      // tables_start = 7
            b'B', b'P', b'A', b'F', 0x01,   // footer MAGIC
        ];

        let mut r = BPAFReader::new(Cursor::new(expected))?;
        assert_eq!(r.read_records().collect_vec().len(), 0);
        assert_eq!(r.read_query_names().collect_vec().len(), 0);
        assert_eq!(r.read_target_names().collect_vec().len(), 0);
        assert_eq!(r.read_matrix_names().collect_vec().len(), 0);
        assert!(r.read_query_sequences().is_none());
        assert!(r.read_target_sequences().is_none());

        Ok(())
    }

    #[test]
    fn test_table_reading() -> anyhow::Result<()> {
        let mut reader = BPAFReader::new(Cursor::new(BPAF_FILE))?;

        let query_names =
            Result::<Vec<_>, BPAFError>::from_iter(reader.read_query_names().take(10))?;
        assert_eq!(
            query_names,
            [
                "DF0000001",
                "DF0000002",
                "DF0000003",
                "DF0000004",
                "DF0000005",
                "DF0000007",
                "DF0000016",
                "DF0000017",
                "DF0000023",
                "DF0000024"
            ]
        );

        let target_names = Result::<Vec<_>, BPAFError>::from_iter(reader.read_target_names())?;
        assert_eq!(target_names, ["Human"]);

        let matrix_names = Result::<Vec<_>, BPAFError>::from_iter(reader.read_matrix_names())?;
        assert_eq!(
            matrix_names,
            [
                "20p41g.matrix",
                "20p49g.matrix",
                "20p51g.matrix",
                "20p53g.matrix",
                "20p45g.matrix",
                "20p43g.matrix",
                "20p39g.matrix"
            ]
        );

        assert_eq!(
            Result::<Vec<_>, BPAFError>::from_iter(reader.read_records().take(10))?
                .iter()
                .map(|v| v.to_string())
                .collect_vec(),
            [
                "0,0,14,135,1802,130,0,+,493,0.00000000000000037196267569848027,,80.22068",
                "0,0,22,166,2496,160,0,-,420,0.0000000000010478045375488144,,68.76076",
                "0,0,183,74,3970,74,0,-,283,0.0000031226739722775843,,47.253777",
                "0,0,18,103,5332,103,0,-,338,0.000000007859169247470169,,55.887966",
                "0,0,108,152,17834,146,0,-,588,0.000000000000000000012051981341223158,,95.134285",
                "0,0,84,61,30825,59,0,+,239,0.00037484061777854835,,40.346428",
                "0,0,65,122,33206,106,0,+,282,0.0000034816404241435072,,47.096794",
                "0,0,29,193,62693,182,1,+,441,0.000000000000007411720003251736,,75.904106",
                "0,0,113,149,82975,134,1,-,460,0.000000000000000833618593949468,,79.05645",
                "0,0,4,222,90191,211,1,+,584,0.0000000000000000000005343299388178203,,99.62968"
            ]
        );

        Ok(())
    }
}
