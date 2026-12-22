use super::data::BPAFError;
use super::reader::BPAFReader;
use crate::alignment::{AlignmentDataBuilder, AlignmentInfo, QueryWrapMode};
use crate::formats::{AlignmentFormat, FormatCheck, FormatReader, SeekableReader};
use crate::substitution_matrix::SubstitutionMatrixCreator;
use crate::util::utf8_to_digital_nucleotides;
use anyhow::{anyhow, Ok};

pub struct BPAFFormat {}

impl AlignmentFormat for BPAFFormat {
    fn format_check<T: SeekableReader + 'static>(reader: &mut T) -> anyhow::Result<FormatCheck<T>> {
        let header = BPAFReader::check_header(reader);
        match header {
            Result::Ok(_) => Ok(FormatCheck::Valid(FormatReader {
                priority: 0,
                read: Box::new(read_bpaf_v0),
            })),
            Result::Err(e @ BPAFError::InvalidHeader(_)) => Ok(FormatCheck::Invalid(e.to_string())),
            Result::Err(e @ BPAFError::UnsupportedHeader(_)) => {
                Ok(FormatCheck::Invalid(e.to_string()))
            }
            Result::Err(v) => Err(v.into()),
        }
    }

    fn name() -> &'static str {
        "BPAF_v0"
    }
}

fn read_bpaf_v0<T: SeekableReader>(
    reader: T,
    alignment_builder: &mut AlignmentDataBuilder,
) -> anyhow::Result<()> {
    let mut reader = BPAFReader::new(reader)?;

    type StringErrorCollector = Result<Vec<String>, BPAFError>;

    let query_names = StringErrorCollector::from_iter(reader.read_query_names())?;
    let target_names = StringErrorCollector::from_iter(reader.read_target_names())?;
    let matrix_names = StringErrorCollector::from_iter(reader.read_matrix_names())?;

    // Iterate records to extract names actually used from the BPAF, we only keep those...
    for (idx, record_or_error) in reader.read_records().enumerate() {
        let error = |e| anyhow!("Record {}: {}", idx + 1, e);
        let record = record_or_error?;

        if record.target_id as usize >= target_names.len() {
            return Err(error("Target id out of bounds."));
        }
        if record.query_id as usize >= query_names.len() {
            return Err(error("Query id out of bounds."));
        }
        if record.matrix_id as usize >= matrix_names.len() {
            return Err(error("Matrix id out of bounds."));
        }

        alignment_builder.add_alignment(AlignmentInfo {
            query_name: &query_names[record.query_id as usize],
            target_name: &target_names[record.target_id as usize],
            matrix_name: &matrix_names[record.matrix_id as usize],
            matrix_creator: SubstitutionMatrixCreator::User,
            cigar: record.cigar,
            target_start: record.target_start as usize,
            query_start: record.query_start as usize,
            strand: record.strand,
            query_wrap: if record.query_wraparound {
                QueryWrapMode::End
            } else {
                QueryWrapMode::Disabled
            },
        })?;
    }

    if let Some(query_seqs) = reader.read_query_sequences() {
        for seq_res in query_seqs {
            let seq = seq_res?;
            let error = |e| anyhow!("Query sequence record {}: {}", seq.sequence_id, e);
            let query_name = query_names
                .get(seq.sequence_id)
                .ok_or(error("Sequence id out of bounds!"))?;
            alignment_builder.add_query_sequence(
                query_name,
                1,
                &utf8_to_digital_nucleotides(seq.sequence.iter().copied())?,
            )?;
            alignment_builder.add_query_length_hint(query_name, seq.sequence.len())?;
        }
    }

    if let Some(target_seqs) = reader.read_target_sequences() {
        for seq_res in target_seqs {
            let seq = seq_res?;
            let error = |e| anyhow!("Target sequence record {}: {}", seq.sequence_id, e);
            let target_name = target_names
                .get(seq.sequence_id)
                .ok_or(error("Sequence id out of bounds!"))?;
            alignment_builder.add_target_sequence(
                target_name,
                1,
                &utf8_to_digital_nucleotides(seq.sequence.iter().copied())?,
            )?;
        }
    }

    Ok(())
}
