use crate::alignment::{
    digital_nucleotides_to_original_sequences, AlignmentDataBuilder, AlignmentInfo, QueryWrapMode,
    RawSequences, Strand,
};
use crate::alphabet::UTF8_TO_DIGITAL_NUCLEOTIDE;
use crate::formats::{AlignmentFormat, FormatCheck, FormatReader, SeekableReader};
use crate::substitution_matrix::SubstitutionMatrixCreator;
use anyhow::Ok;
use quick_xml::de::from_reader;
use serde::{Deserialize, Serialize};

// When validating or checking if the file is BLAST XML, we'll only look at the top-most tags to
// save on memory and speed.

#[derive(Debug, Serialize, Deserialize)]
enum BlastOutputValidator {
    #[serde(rename = "BlastOutput")]
    BlastOutput {
        #[serde(rename = "BlastOutput_param")]
        params: EmptyStruct,
        #[serde(rename = "BlastOutput_iterations")]
        iterations: EmptyStruct,
    },
}

#[derive(Debug, Serialize, Deserialize)]
struct EmptyStruct {}

// BLAST XML FORMAT:

// NOTE: Query mapping to target is intentional, in blast the query is actually what aurora calls the target, or the genome.
// In blast, the actual query sequences are referred to as subject or hit sequences.

#[derive(Debug, Serialize, Deserialize)]
enum BlastOutput {
    #[serde(rename = "BlastOutput")]
    BlastOutputTag {
        #[serde(rename = "BlastOutput_param")]
        params: BlastOutputParam,
        #[serde(rename = "BlastOutput_iterations")]
        iterations: BlastOutputIterations,
    },
}

#[derive(Debug, Serialize, Deserialize)]
struct BlastOutputParam {
    #[serde(rename = "Parameters")]
    value: BlastParameters,
}

#[derive(Debug, Serialize, Deserialize)]
struct BlastParameters {
    #[serde(rename = "Parameters_matrix")]
    matrix: String,
}

#[derive(Debug, Serialize, Deserialize)]
struct BlastOutputIterations {
    #[serde(rename = "Iteration")]
    value: Vec<Iteration>,
}

#[derive(Debug, Serialize, Deserialize)]
struct Iteration {
    #[serde(rename = "Iteration_query-def")]
    target_name: String,
    #[serde(rename = "Iteration_query-len")]
    target_length: String,
    #[serde(rename = "Iteration_hits")]
    hits: IterationHits,
}

#[derive(Debug, Serialize, Deserialize)]
struct IterationHits {
    #[serde(rename = "Hit")]
    value: Vec<Hit>,
}

#[derive(Debug, Serialize, Deserialize)]
struct Hit {
    #[serde(rename = "Hit_def")]
    query_name: String,
    #[serde(rename = "Hit_len")]
    query_length: usize,
    #[serde(rename = "Hit_hsps")]
    high_scoring_pairs: HighScoringPairs,
}

#[derive(Debug, Serialize, Deserialize)]
struct HighScoringPairs {
    #[serde(rename = "Hsp")]
    value: Vec<HighScoringPair>,
}

#[derive(Debug, Serialize, Deserialize)]
struct HighScoringPair {
    #[serde(rename = "Hsp_query-from")]
    target_start: usize,
    #[serde(rename = "Hsp_query-to")]
    target_end: usize,
    #[serde(rename = "Hsp_hit-from")]
    query_start: usize,
    #[serde(rename = "Hsp_hit-to")]
    query_end: usize,
    #[serde(rename = "Hsp_qseq")]
    target_sequence: String,
    #[serde(rename = "Hsp_hseq")]
    query_sequence: String,
}

pub struct BlastXMLFormat {}

fn parse_gapped_sequence_string(seq: &str) -> Result<Vec<u8>, anyhow::Error> {
    seq.as_bytes()
        .iter()
        .map(|v| {
            UTF8_TO_DIGITAL_NUCLEOTIDE
                .get(v)
                .copied()
                .ok_or_else(|| anyhow::anyhow!("Invalid nucleotide character: '{}'", *v as char))
        })
        .collect()
}

impl AlignmentFormat for BlastXMLFormat {
    fn format_check<T: SeekableReader + 'static>(reader: &mut T) -> anyhow::Result<FormatCheck<T>> {
        let blast_output: Result<BlastOutputValidator, _> = from_reader(reader);

        match blast_output {
            Result::Ok(_) => Ok(FormatCheck::Valid(FormatReader {
                priority: 0,
                read: Box::new(read_blastxml),
            })),
            Result::Err(err) => Ok(FormatCheck::Invalid(err.to_string())),
        }
    }

    fn name() -> &'static str {
        "BLAST_XML"
    }
}

fn read_blastxml<T: SeekableReader>(
    reader: T,
    alignment_builder: &mut AlignmentDataBuilder,
) -> anyhow::Result<()> {
    let BlastOutput::BlastOutputTag { params, iterations } = from_reader(reader)?;
    let matrix_name = &params.value.matrix;

    for iteration in iterations.value.iter() {
        for hit in iteration.hits.value.iter() {
            for hsp in hit.high_scoring_pairs.value.iter() {
                let strand = if hsp.query_start <= hsp.query_end {
                    Strand::Forward
                } else {
                    Strand::Reverse
                };

                let RawSequences {
                    target_seq,
                    query_seq,
                    cigar,
                } = digital_nucleotides_to_original_sequences(
                    parse_gapped_sequence_string(&hsp.target_sequence)?,
                    parse_gapped_sequence_string(&hsp.query_sequence)?,
                    strand,
                );

                if hsp.target_start > hsp.target_end {
                    return Err(anyhow::anyhow!(
                        "Alignments file has a backward target sequence. Start: {}, End: {}.",
                        hsp.target_start,
                        hsp.target_end
                    ));
                }

                alignment_builder.add_target_sequence(
                    &iteration.target_name,
                    hsp.target_start,
                    &target_seq,
                )?;
                alignment_builder.add_query_sequence(
                    &hit.query_name,
                    hsp.query_start.min(hsp.query_end),
                    &query_seq,
                )?;

                alignment_builder.add_alignment(AlignmentInfo {
                    query_name: &hit.query_name,
                    target_name: &iteration.target_name,
                    matrix_name: matrix_name,
                    matrix_creator: SubstitutionMatrixCreator::User,
                    cigar,
                    target_start: hsp.target_start,
                    query_start: hsp.query_start,
                    strand,
                    query_wrap: QueryWrapMode::Disabled,
                })?;
            }
        }
    }

    Ok(())
}
