use crate::{
    alignment::{AlignmentDataBuilder, AlignmentInfo, QueryWrapMode},
    formats::{
        bpaf::{
            data::BPAFError,
            reader_v1::{AlignmentAlphabets, Alphabet, BPAFReaderV1},
        },
        AlignmentFormat, FormatCheck, FormatReader, SeekableReader,
    },
    substitution_matrix::SubstitutionMatrixCreator,
    util::utf8_to_digital_nucleotides,
};

pub struct BPAFV1Format {}

impl AlignmentFormat for BPAFV1Format {
    fn format_check<T: SeekableReader + 'static>(reader: &mut T) -> anyhow::Result<FormatCheck<T>> {
        let header = BPAFReaderV1::check_header(reader);
        match header {
            Result::Ok(_) => Ok(FormatCheck::Valid(FormatReader {
                priority: 0,
                read: Box::new(read_bpaf_v1),
            })),
            Result::Err(e @ BPAFError::InvalidHeader(_)) => Ok(FormatCheck::Invalid(e.to_string())),
            Result::Err(e @ BPAFError::UnsupportedHeader(_)) => {
                Ok(FormatCheck::Invalid(e.to_string()))
            }
            Result::Err(v) => Err(v.into()),
        }
    }

    fn name() -> &'static str {
        "BPAF_v1"
    }
}

fn read_bpaf_v1<T: SeekableReader>(
    reader: T,
    alignment_builder: &mut AlignmentDataBuilder,
) -> anyhow::Result<()> {
    let mut reader = BPAFReaderV1::new(reader)?;

    let mut query_names = Vec::new();
    let mut target_names = Vec::new();
    let matrix_names: Vec<String> = reader.matrix_names().iter().cloned().collect();

    for query_entry_res in reader.read_full_query_entries() {
        let query_entry = query_entry_res?;

        if !matches!(query_entry.alphabet, Alphabet::Nucleotide) {
            return Err(anyhow::anyhow!(
                "Unsupported alphabet for query sequence in BPAF file: '{:?}'",
                query_entry.alphabet
            ));
        }

        if let Some(len) = query_entry.sequence_length {
            alignment_builder.add_query_length_hint(&query_entry.name, len as usize)?;
        }

        for seq_span in query_entry.stretches.iter() {
            alignment_builder.add_query_sequence(
                &query_entry.name,
                seq_span.start,
                &utf8_to_digital_nucleotides(seq_span.sequence.iter().copied())?,
            )?;
        }

        query_names.push(query_entry.name);
    }

    for target_entry_res in reader.read_full_target_entries() {
        let target_entry = target_entry_res?;

        if !matches!(target_entry.alphabet, Alphabet::Nucleotide) {
            return Err(anyhow::anyhow!(
                "Unsupported alphabet for target sequence in BPAF file: '{:?}'",
                target_entry.alphabet
            ));
        }

        for seq_span in target_entry.stretches.iter() {
            alignment_builder.add_target_sequence(
                &target_entry.name,
                seq_span.start,
                &utf8_to_digital_nucleotides(seq_span.sequence.iter().copied())?,
            )?;
        }

        target_names.push(target_entry.name);
    }

    // Iterate records to extract names actually used from the BPAF, we only keep those...
    for (idx, record_or_error) in reader.read_records().enumerate() {
        let error = |e| anyhow::anyhow!("Record {}: {}", idx + 1, e);
        let full_record = record_or_error?;

        if !matches!(full_record.alphabets, AlignmentAlphabets::Nucleotide) {
            return Err(error(
                format!(
                    "Unsupported alignment alphabet '{:?}'",
                    full_record.alphabets
                )
                .as_str(),
            ));
        }

        let record = full_record.record;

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

    Ok(())
}
