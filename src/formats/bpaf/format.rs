use super::data::BPAFError;
use super::reader::{BPAFReader, SequenceEntry};
use crate::{
    alignment::{Alignment, AlignmentSequence, Strand, TargetGroup},
    formats::{fasta, AlignmentFormat, FormatCheck, SeekableReader},
    sequence_store::SequenceStore,
    util::VecMap,
};
use anyhow::{anyhow, Context};
use std::{collections::HashMap, sync::Arc};

pub struct BPAFFormat {}

fn map_entry_id(
    new_map: &VecMap<String>,
    old_map: &Vec<String>,
    value: Result<SequenceEntry, BPAFError>,
) -> Result<Option<SequenceEntry>, anyhow::Error> {
    let unwrapped_value = value?;
    let seq_name = old_map.get(unwrapped_value.sequence_id).with_context(|| {
        format!(
            "Sequence id: {} is out of bounds!",
            unwrapped_value.sequence_id
        )
    })?;
    let new_seq_id = new_map.key(seq_name);

    if let Some(new_id) = new_seq_id {
        Ok(Some(SequenceEntry {
            sequence_id: new_id,
            sequence: unwrapped_value.sequence,
        }))
    } else {
        Ok(None)
    }
}

impl AlignmentFormat for BPAFFormat {
    fn format_check<T: SeekableReader>(readers: &mut [T]) -> anyhow::Result<FormatCheck> {
        if let Some(primary_reader) = readers.get_mut(0) {
            let header = BPAFReader::check_header(primary_reader);
            match header {
                Ok(_) => Ok(FormatCheck::Valid),
                Err(e @ BPAFError::InvalidHeader(_)) => Ok(FormatCheck::Invalid(e.to_string())),
                Err(e @ BPAFError::UnsupportedHeader(_)) => Ok(FormatCheck::Invalid(e.to_string())),
                Err(v) => Err(v.into()),
            }
        } else {
            Ok(FormatCheck::Invalid(
                "BPAF format requires at least 1 file.".to_string(),
            ))
        }
    }

    fn read<T: SeekableReader>(
        readers: Vec<T>,
        substitution_matrices: VecMap<crate::substitution_matrix::SubstitutionMatrix>,
    ) -> anyhow::Result<crate::alignment::AlignmentData> {
        let mut reader_iter = readers.into_iter();
        let primary_reader = reader_iter.next().ok_or(anyhow!("No reader passed!"))?;
        let secondary_reader = reader_iter.next();

        let mut reader = BPAFReader::new(primary_reader)?;

        let queries_old = Result::<Vec<String>, BPAFError>::from_iter(reader.read_query_names())?;
        let targets_old = Result::<Vec<String>, BPAFError>::from_iter(reader.read_target_names())?;
        let sub_matrix_names_old: Vec<String> =
            Result::<Vec<String>, BPAFError>::from_iter(reader.read_matrix_names())?;

        let mut queries_new: VecMap<String> = vec!["skip".to_string()].into_iter().collect();
        let mut targets_new = VecMap::new();
        let mut target_groups = Vec::new();

        // Iterate records to extract names actually used from the BPAF, we only keep those...
        for (idx, record_or_error) in reader.read_records().enumerate() {
            let error = |e| anyhow!("Record {}: {}", idx + 1, e);
            let record = record_or_error?;

            if record.target_id as usize >= targets_old.len() {
                return Err(error("Target id out of bounds."));
            }
            if record.query_id as usize >= queries_old.len() {
                return Err(error("Query id out of bounds."));
            }
            if record.matrix_id as usize >= sub_matrix_names_old.len() {
                return Err(error("Matrix id out of bounds."));
            }

            let target_id = targets_new.insert(targets_old[record.target_id as usize].clone());
            let query_id = queries_new.insert(queries_old[record.query_id as usize].clone());
            let matrix_id = substitution_matrices
                .key_by_name(&sub_matrix_names_old[record.matrix_id as usize])
                .with_context(|| {
                    format!(
                        "No matrix with name: {}",
                        sub_matrix_names_old[record.matrix_id as usize]
                    )
                })?;

            let target_start = record.target_start as usize;
            let target_end = (record.target_start + record.target_length - 1) as usize;

            let target_group = match target_groups.get_mut(target_id) {
                Some(group) => group,
                None => {
                    target_groups.push(TargetGroup {
                        target_id,
                        target_start,
                        target_end,
                        alignments: vec![],
                        tandem_repeats: vec![],
                    });
                    target_groups.last_mut().unwrap()
                }
            };

            let (query_start, query_end) = match record.strand {
                Strand::Forward => (
                    record.query_start as usize,
                    (record.query_start + record.query_length - 1) as usize,
                ),
                Strand::Reverse => (
                    (record.query_start + record.query_length - 1) as usize,
                    record.query_start as usize,
                ),
                _ => return Err(error("Invalid strand value!")),
            };

            let sequence = AlignmentSequence {
                query_seq: Arc::default(),
                target_seq: Arc::default(),
                cigar: record.cigar,
            };

            target_group.alignments.push(Alignment {
                sequence,
                query_id,
                target_start,
                target_end,
                query_start,
                query_end,
                strand: record.strand,
                // Set later...
                id: 0,
                substitution_matrix_id: matrix_id,
                wrap_on_query: record.query_wraparound,
            });
            target_group.target_start = target_group.target_start.min(target_start);
            target_group.target_end = target_group.target_end.max(target_end);
        }

        let mut query_lengths: HashMap<usize, usize> = HashMap::new();

        let mut query_store = match reader.read_query_sequences() {
            Some(iter) => {
                Result::<SequenceStore, anyhow::Error>::from_iter(iter.filter_map(|r| {
                    let r_new = map_entry_id(&queries_new, &queries_old, r);
                    if let Ok(Some(v)) = r_new.as_ref() {
                        query_lengths.insert(v.sequence_id, v.sequence.len());
                    }
                    r_new.transpose()
                }))?
            }
            None => SequenceStore::new(),
        };

        let mut target_store = match reader.read_target_sequences() {
            Some(iter) => Result::<SequenceStore, anyhow::Error>::from_iter(
                iter.filter_map(|v| map_entry_id(&targets_new, &targets_old, v).transpose()),
            )?,
            None => SequenceStore::new(),
        };

        match secondary_reader {
            Some(mut second_reader) => {
                if target_store.sequence_count() > 0 || query_store.sequence_count() > 0 {
                    eprintln!("BPAF already contains sequence data, extending with FASTA data...");
                }

                fasta::parse_fasta_file(
                    &mut second_reader,
                    &targets_new,
                    &queries_new,
                    &mut target_store,
                    &mut query_store,
                    Some(&mut query_lengths),
                )?;
            }
            None => {
                if target_store.sequence_count() == 0 {
                    return Err(anyhow!(
                        "BPAF contains no target sequences, please provide a fasta file!"
                    ));
                }
                if query_store.sequence_count() == 0 {
                    return Err(anyhow!(
                        "BPAF contains no query sequences, please provide a fasta file!"
                    ));
                }
            }
        }

        // Check all query sequences have lengths...
        // skip(1) skips the skip state...
        for (idx, query) in queries_new.values().enumerate().skip(1) {
            if !query_lengths.contains_key(&idx) {
                return Err(anyhow!(
                    "BPAF missing query length for sequence '{}'",
                    query
                ));
            }
        }

        let query_sequences = query_store.into_index();
        let target_sequences = target_store.into_index();

        // Get alignment references for every sequence...
        for group in target_groups.iter_mut() {
            let target_id = group.target_id;
            for al in group.alignments.iter_mut() {
                let (q_start, q_end) = al.ordered_query_range();
                let t_start = al.target_start;
                let t_end = al.target_end;

                let full_q_length = query_lengths.get(&al.query_id).copied().unwrap();

                // If it goes past end, this is a repeat element,
                let (request_q_start, request_q_end) = if al.wrap_on_query && q_end > full_q_length
                {
                    (1, full_q_length)
                } else {
                    (q_start, q_end)
                };

                al.sequence.target_seq =
                    target_sequences
                        .find(target_id, t_start, t_end)
                        .ok_or(anyhow!(
                    "Unable to find needed target sequence! (name: {}, id: {}, start: {}, end: {})",
                    targets_new
                        .get_optional(target_id)
                        .map_or("Unknown".to_string(), |v| format!("'{}'", v)),
                    target_id,
                    t_start,
                    t_end
                ))?;
                al.sequence.query_seq = query_sequences
                    .find(al.query_id, request_q_start, request_q_end)
                    .ok_or(anyhow!(
                        "Unable to find needed query sequence! (name: {}, id: {}, start: {}, end: {})",
                        queries_new
                            .get_optional(al.query_id)
                            .map_or("Unknown".to_string(), |v| format!("'{}'", v)),
                        al.query_id,
                        request_q_start,
                        request_q_end
                    ))?;
            }
        }

        Ok(crate::alignment::AlignmentData {
            target_groups,
            target_name_map: targets_new,
            query_name_map: queries_new,
            substitution_matrices,
            target_sequences,
            query_sequences,
            query_lengths,
        })
    }

    fn name() -> &'static str {
        "BPAF"
    }
}
