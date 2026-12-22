use anyhow::Result;
use itertools::Itertools;
use std::collections::HashMap;
use std::mem;
use std::sync::Arc;
use std::{fmt, hash};

use serde::{ser::SerializeStruct, Serialize, Serializer};

use crate::alphabet::{
    NucleotideAlignmentType, NucleotideByteUtils, A_DIGITAL, C_DIGITAL, GAP_EXTEND_DIGITAL,
    GAP_OPEN_DIGITAL, G_DIGITAL, NUCLEOTIDE_TO_COMPLEMENT, T_DIGITAL,
};
use crate::sequence_store::{SequenceIndex, SequenceStore};
use crate::substitution_matrix::{SubstitutionMatrix, SubstitutionMatrixCreator};
use crate::uleb::{Cigar, CigarSegment};
use crate::util::{StrSliceExt, VecMap};

#[derive(Default, Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    #[default]
    Forward,
    Reverse,
}

impl Strand {
    pub fn from_str(str: &str) -> Self {
        match str {
            "+" => Self::Forward,
            "-" => Self::Reverse,
            str => panic!("unknown strand str: {}", str),
        }
    }
}

impl Serialize for Strand {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        serializer.serialize_str(&self.to_string())
    }
}

impl fmt::Display for Strand {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        match self {
            Strand::Forward => write!(f, "+"),
            Strand::Reverse => write!(f, "-"),
        }
    }
}

pub struct AlignmentSequence {
    pub target_seq: Arc<(usize, Vec<u8>)>,
    pub query_seq: Arc<(usize, Vec<u8>)>,
    pub cigar: Cigar,
}

impl Default for AlignmentSequence {
    fn default() -> Self {
        Self {
            target_seq: Arc::default(),
            query_seq: Arc::default(),
            cigar: Cigar::default(),
        }
    }
}

impl PartialEq for AlignmentSequence {
    fn eq(&self, _other: &Self) -> bool {
        true
    }
}

impl Eq for AlignmentSequence {}

#[derive(Default, Eq)]
pub struct Alignment {
    pub sequence: AlignmentSequence,
    pub target_start: usize,
    pub target_end: usize,
    pub query_start: usize,
    pub query_end: usize,
    pub strand: Strand,
    pub id: usize,
    pub query_id: usize,
    pub substitution_matrix_id: usize,
    pub wrap_query_past: Option<usize>,
    wrap_initialization: QueryWrapMode,
}

struct AlignmentIterator<'a, I: Iterator<Item = CigarSegment>, F: Fn(CigarSegment) -> bool> {
    cigar_seq: I,
    seq: &'a [u8],
    reverse: bool,
    gap_check: F,
    is_gap: bool,
    cigar_remaining: usize,
    cigar_steps: usize,
    offset: usize,
    end_offset: usize,
    wrap_around_at: usize,
}

impl<'a, I: Iterator<Item = CigarSegment>, F: Fn(CigarSegment) -> bool>
    AlignmentIterator<'a, I, F>
{
    fn new(
        cigar: I,
        seq: &'a [u8],
        reverse: bool,
        gap_check: F,
        offset: usize,
        end_offset: usize,
        wrap_around_at: Option<usize>,
    ) -> Self {
        Self {
            cigar_seq: cigar,
            seq,
            reverse,
            gap_check: gap_check,
            is_gap: false,
            cigar_remaining: 0,
            cigar_steps: 0,
            offset: offset,
            end_offset: end_offset,
            wrap_around_at: wrap_around_at.unwrap_or(seq.len()),
        }
    }
}

impl<I: Iterator<Item = CigarSegment>, F: Fn(CigarSegment) -> bool> Iterator
    for AlignmentIterator<'_, I, F>
{
    type Item = u8;

    fn next(&mut self) -> Option<Self::Item> {
        if self.offset >= self.end_offset {
            return None;
        }

        while self.cigar_remaining == 0 {
            if let Some(next_val) = self.cigar_seq.next() {
                let gap: i64 = next_val.into();
                self.cigar_remaining = gap.abs() as usize;
                self.is_gap = (self.gap_check)(next_val);
                self.cigar_steps = 0;
            } else {
                return None;
            }
        }

        let char = if self.is_gap {
            if self.cigar_steps == 0 {
                GAP_OPEN_DIGITAL
            } else {
                GAP_EXTEND_DIGITAL
            }
        } else {
            let c = if self.reverse {
                // Return reverse complement and reverse.
                NUCLEOTIDE_TO_COMPLEMENT
                    [self.seq[(self.end_offset - (self.offset + 1)) % self.wrap_around_at] as usize]
            } else {
                self.seq[self.offset % self.wrap_around_at]
            };
            self.offset += 1;
            c
        };

        self.cigar_remaining -= 1;
        self.cigar_steps += 1;

        Some(char)
    }
}

pub struct RawSequences {
    pub target_seq: Vec<u8>,
    pub query_seq: Vec<u8>,
    pub cigar: Cigar,
}

pub fn digital_nucleotides_to_original_sequences(
    target_gapped_seq: Vec<u8>,
    query_gapped_seq: Vec<u8>,
    strand: Strand,
) -> RawSequences {
    let mut target_seq = Vec::new();
    let mut query_seq = Vec::new();
    let mut cigar = Vec::new();

    for (target_val, query_val) in target_gapped_seq.iter().zip(query_gapped_seq.iter()) {
        let next_val = match (*target_val, *query_val) {
            (GAP_OPEN_DIGITAL | GAP_EXTEND_DIGITAL, GAP_OPEN_DIGITAL | GAP_EXTEND_DIGITAL) => {
                panic!("Gaps in both sequences!")
            }
            (GAP_OPEN_DIGITAL | GAP_EXTEND_DIGITAL, q_val) => {
                query_seq.push(q_val);
                CigarSegment::TargetGap(1)
            }
            (t_val, GAP_OPEN_DIGITAL | GAP_EXTEND_DIGITAL) => {
                target_seq.push(t_val);
                CigarSegment::QueryGap(1)
            }
            (t_val, q_val) => {
                target_seq.push(t_val);
                query_seq.push(q_val);
                CigarSegment::Aligned(1)
            }
        };

        if let Some(prior_val) = cigar.last_mut() {
            if mem::discriminant(prior_val) == mem::discriminant(&next_val) {
                let count = prior_val.count_mut();
                *count += *next_val.count();
                continue;
            }
        }

        // Add filler value if value will land in wrong slot in cigar string.
        // Note this can happen if there is a query gap followed immediately by a target gap
        // Alignment case should never happen but this will guarantee the encoded cigar is valid...
        match (cigar.len() % 2, next_val) {
            (1, CigarSegment::Aligned(_)) => {
                cigar.push(CigarSegment::TargetGap(0));
            }
            (0, CigarSegment::QueryGap(_) | CigarSegment::TargetGap(_)) => {
                cigar.push(CigarSegment::Aligned(0));
            }
            _ => {}
        }

        cigar.push(next_val);
    }

    // If reverse, compute reverse complement...
    if matches!(strand, Strand::Reverse) {
        query_seq.reverse();
        for code in query_seq.iter_mut() {
            *code = NUCLEOTIDE_TO_COMPLEMENT[*code as usize]
        }
    }

    query_seq.shrink_to_fit();
    target_seq.shrink_to_fit();

    RawSequences {
        target_seq,
        query_seq,
        cigar: cigar.into_iter().collect(),
    }
}

impl Alignment {
    #[allow(dead_code)]
    pub fn from_str(str: &str) -> Self {
        Self::from_str_with_target_offset(str, 1)
    }

    #[allow(dead_code)]
    pub fn from_str_with_target_offset(str: &str, target_start: usize) -> Self {
        let tokens: Vec<&str> = str.split('\n').collect();

        let target = tokens[0];
        let query = tokens[1];
        assert_eq!(target.len(), query.len());

        let seqs = digital_nucleotides_to_original_sequences(
            target.try_to_digital_nucleotides().expect("invalid bytes!"),
            query.try_to_digital_nucleotides().expect("invalid bytes!"),
            Strand::Forward,
        );

        let target_len = seqs.target_seq.len();
        let query_len = seqs.query_seq.len();

        Self {
            sequence: AlignmentSequence {
                target_seq: Arc::new((target_start, seqs.target_seq)),
                query_seq: Arc::new((1, seqs.query_seq)),
                cigar: seqs.cigar,
            },
            target_start: target_start,
            target_end: target_start + target_len - 1,
            query_start: 1,
            query_end: query_len,
            strand: Strand::Forward,
            id: 0,
            query_id: 0,
            substitution_matrix_id: 0,
            wrap_query_past: None,
            wrap_initialization: QueryWrapMode::Disabled,
        }
    }

    pub fn target_aligned_sequence(&self) -> impl Iterator<Item = u8> + '_ {
        let offset = self.sequence.target_seq.0;

        AlignmentIterator::new(
            self.sequence.cigar.iter(),
            &self.sequence.target_seq.1,
            false,
            |v| matches!(v, CigarSegment::TargetGap(_)),
            self.target_start - offset,
            self.target_end + 1 - offset,
            None,
        )
    }

    pub fn query_aligned_sequence(&self) -> impl Iterator<Item = u8> + '_ {
        let is_rev = matches!(self.strand, Strand::Reverse);
        let (start, end) = if is_rev {
            (self.query_end, self.query_start)
        } else {
            (self.query_start, self.query_end)
        };
        let offset = self.sequence.query_seq.0;

        AlignmentIterator::new(
            self.sequence.cigar.iter(),
            &self.sequence.query_seq.1,
            is_rev,
            |v| matches!(v, CigarSegment::QueryGap(_)),
            start - offset,
            end + 1 - offset,
            // If wrapping offset is typically 1...
            self.wrap_query_past.map(|v| v + 1 - offset),
        )
    }

    /// Compute the kimura80 score for a slice of the consensus sequence.
    pub fn kimura80(&self, query_start: usize, query_end: usize) -> f64 {
        let is_forward = match self.strand {
            Strand::Forward => true,
            Strand::Reverse => false,
        };

        let query_skip_count = if is_forward {
            query_start.saturating_sub(self.query_start)
        } else {
            self.query_end.saturating_sub(query_end)
        };
        let query_count = if is_forward {
            query_end - query_start + 1
        } else {
            query_start - query_end + 1
        };

        let mut aligned_positions: u64 = 0;

        // Count the CpG weighted transitions and transversions...
        let mut transitions10x: u64 = 0;
        let mut transversions: u64 = 0;

        let mut prior_pair = (GAP_OPEN_DIGITAL, GAP_EXTEND_DIGITAL);

        let valid_pair_iter = self
            .query_aligned_sequence()
            .zip(self.target_aligned_sequence())
            .filter(|&(q, _t)| !matches!(q, GAP_OPEN_DIGITAL | GAP_EXTEND_DIGITAL))
            .skip(query_skip_count)
            .take(query_count)
            .map(|(q, t)| {
                let old_prior_pair = prior_pair.clone();
                prior_pair = (q, t);
                (old_prior_pair.0, old_prior_pair.1, q, t)
            })
            .filter(|&(_q_prior, _t_prior, q, t)| {
                matches!(q, A_DIGITAL | C_DIGITAL | T_DIGITAL | G_DIGITAL)
                    && matches!(t, A_DIGITAL | C_DIGITAL | T_DIGITAL | G_DIGITAL)
            });

        for (q_p, t_p, q_c, t_c) in valid_pair_iter {
            let is_cpg_group = q_p == C_DIGITAL && q_c == G_DIGITAL;
            let current_state = NucleotideAlignmentType::from_pair(q_c, t_c);
            let prior_state = NucleotideAlignmentType::from_pair(q_p, t_p);

            aligned_positions += matches!(
                current_state,
                NucleotideAlignmentType::Match
                    | NucleotideAlignmentType::Transition
                    | NucleotideAlignmentType::Transversion
            ) as u64;

            if is_cpg_group {
                match current_state {
                    NucleotideAlignmentType::Transversion => {
                        if matches!(prior_state, NucleotideAlignmentType::Transition) {
                            // Correct prior value so it's 1/10th as expected...
                            transitions10x -= 9;
                        }
                        transversions += 1;
                    }
                    NucleotideAlignmentType::Transition => {
                        match prior_state {
                            // Don't add anything, count double as a single transition...
                            NucleotideAlignmentType::Transition => {}
                            // Add 1/10th for anything else...
                            _ => {
                                transitions10x += 1;
                            }
                        }
                    }
                    _ => {
                        if matches!(prior_state, NucleotideAlignmentType::Transition) {
                            // Correct prior value so it's 1/10th as expected...
                            transitions10x -= 9;
                        }
                    }
                }
            } else {
                match current_state {
                    NucleotideAlignmentType::Transversion => {
                        transversions += 1;
                    }
                    NucleotideAlignmentType::Transition => {
                        transitions10x += 10;
                    }
                    _ => {}
                }
            }
        }

        let p = (transitions10x as f64) / ((10 * aligned_positions) as f64);
        let q = (transversions as f64) / (aligned_positions as f64);

        (-50.0 * ((1.0 - 2.0 * p - q) * (1.0 - 2.0 * q).sqrt()).ln()).abs()
    }

    pub fn ordered_query_range(&self) -> (usize, usize) {
        if matches!(self.strand, Strand::Reverse) {
            (self.query_end, self.query_start)
        } else {
            (self.query_start, self.query_end)
        }
    }
}

impl PartialEq for Alignment {
    fn eq(&self, other: &Self) -> bool {
        self.id == other.id
    }
}

impl hash::Hash for Alignment {
    fn hash<H: hash::Hasher>(&self, state: &mut H) {
        self.id.hash(state);
    }
}

impl fmt::Debug for Alignment {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{}: T|{}-{} Q|{}-{}",
            self.query_id, self.target_start, self.target_end, self.query_start, self.query_end
        )
    }
}

impl fmt::Display for Alignment {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "#{}", self.id)?;
        writeln!(f, "#T {}..={}", self.target_start, self.target_end)?;
        writeln!(f, "#Q {}..={}", self.query_start, self.query_end)?;
        let mid_line: String = self
            .sequence
            .cigar
            .iter()
            .map(|seg| match seg {
                CigarSegment::Aligned(v) => "|".repeat(v as usize),
                CigarSegment::TargetGap(v) | CigarSegment::QueryGap(v) => " ".repeat(v as usize),
            })
            .collect();

        writeln!(
            f,
            "{}",
            self.target_aligned_sequence()
                .collect_vec()
                .to_utf8_string()
        )?;
        writeln!(f, "{mid_line}")?;
        writeln!(
            f,
            "{}",
            self.query_aligned_sequence().collect_vec().to_utf8_string()
        )
    }
}

impl Serialize for Alignment {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        let mut state = serializer.serialize_struct("Alignment", 5)?;
        state.serialize_field("query", &self.query_id)?;
        state.serialize_field("queryStart", &self.query_start)?;
        state.serialize_field("queryEnd", &self.query_end)?;
        state.serialize_field("targetStart", &self.target_start)?;
        state.serialize_field("targetEnd", &self.target_end)?;
        state.serialize_field("row", &self.query_id)?;
        state.serialize_field("strand", &self.strand.to_string())?;
        state.end()
    }
}

/// A group of alignments that share
/// the same target sequence
#[allow(dead_code)]
pub struct TargetGroup {
    pub target_id: usize,
    pub target_start: usize,
    pub target_end: usize,
    pub alignments: Vec<Alignment>,
}

/// This holds all input alignments along
/// with the maps for target names, query
/// names, and substitution matrices.
pub struct AlignmentData {
    pub target_groups: Vec<TargetGroup>,
    pub target_name_map: VecMap<String>,
    pub query_name_map: VecMap<String>,
    pub substitution_matrices: VecMap<SubstitutionMatrix>,
    pub target_sequences: SequenceIndex,
    pub query_sequences: SequenceIndex,
}

#[derive(Default, PartialEq, Eq)]
pub enum QueryWrapMode {
    #[default]
    Disabled,
    End,
    #[allow(unused)]
    // Inclusive end index... 1-based...
    PastIndex(usize),
}

#[derive(Default)]
pub struct AlignmentInfo<'a> {
    pub query_name: &'a str,
    pub target_name: &'a str,
    pub matrix_name: &'a str,
    pub matrix_creator: SubstitutionMatrixCreator,
    pub cigar: Cigar,
    pub target_start: usize,
    pub query_start: usize,
    pub strand: Strand,
    pub query_wrap: QueryWrapMode,
}

pub struct AlignmentDataBuilder {
    target_groups: Vec<TargetGroup>,
    target_name_map: VecMap<String>,
    query_name_map: VecMap<String>,
    substitution_matrices: VecMap<SubstitutionMatrix>,
    target_sequences: SequenceStore,
    query_sequences: SequenceStore,
    query_length_hints: HashMap<usize, usize>,
    fallback_matrix_id: Option<usize>,
}

impl AlignmentDataBuilder {
    pub fn new(fallback_matrix: Option<SubstitutionMatrix>) -> Self {
        let mut substitution_matrices = VecMap::new();

        let fallback_matrix_id = match fallback_matrix {
            Some(mut mat) => {
                mat.name = "".to_string();
                mat.creator = SubstitutionMatrixCreator::Internal;
                Some(substitution_matrices.insert(mat))
            }
            None => None,
        };

        Self {
            target_groups: Vec::new(),
            target_name_map: VecMap::new(),
            query_name_map: vec!["skip".to_string()].into_iter().collect(),
            substitution_matrices,
            target_sequences: SequenceStore::new(),
            query_sequences: SequenceStore::new(),
            query_length_hints: HashMap::new(),
            fallback_matrix_id,
        }
    }

    pub fn add_sequence_if_exists(
        &mut self,
        name: &str,
        start: usize,
        sequence: &[u8],
        is_full_length: bool,
    ) -> anyhow::Result<()> {
        if name == "skip" {
            return anyhow::Result::Err(anyhow::anyhow!(
                "Query sequence can't be named reserved name 'skip'!"
            ));
        }
        let name_s = name.to_string();

        if let Some(query_id) = self.query_name_map.key(&name_s) {
            self.query_sequences
                .add_sequence(query_id, start, sequence)?;
            if is_full_length {
                self.query_length_hints.insert(query_id, sequence.len());
            }
        }
        if let Some(target_id) = self.target_name_map.key(&name_s) {
            self.target_sequences
                .add_sequence(target_id, start, sequence)?;
        }

        Ok(())
    }

    pub fn add_target_sequence(
        &mut self,
        name: &str,
        start: usize,
        sequence: &[u8],
    ) -> anyhow::Result<()> {
        let target_id = self.target_name_map.insert(name.to_string());
        if target_id >= self.target_groups.len() {
            self.target_groups.push(TargetGroup {
                target_id,
                target_start: 0,
                target_end: 0,
                alignments: Vec::new(),
            });
        }
        self.target_sequences
            .add_sequence(target_id, start, sequence)?;

        Ok(())
    }

    pub fn add_query_sequence(
        &mut self,
        name: &str,
        start: usize,
        sequence: &[u8],
    ) -> anyhow::Result<()> {
        if name == "skip" {
            return anyhow::Result::Err(anyhow::anyhow!(
                "Query sequence can't be named reserved name 'skip'!"
            ));
        }

        let query_id = self.query_name_map.insert(name.to_string());
        self.query_sequences
            .add_sequence(query_id, start, sequence)?;
        Ok(())
    }

    pub fn add_query_length_hint(&mut self, name: &str, length: usize) -> anyhow::Result<()> {
        if name == "skip" {
            return anyhow::Result::Err(anyhow::anyhow!(
                "Query sequence can't be named reserved name 'skip'!"
            ));
        }

        let query_id = self.query_name_map.insert(name.to_string());
        self.query_length_hints.insert(query_id, length);

        Ok(())
    }

    pub fn add_substitution_matrix(&mut self, matrix: SubstitutionMatrix) -> anyhow::Result<()> {
        if matrix.name == "" {
            return Err(anyhow::anyhow!("Provided substitution matrix has no name!"));
        }
        self.substitution_matrices.insert(matrix);
        Ok(())
    }

    pub fn add_alignment(&mut self, alignment_info: AlignmentInfo) -> anyhow::Result<()> {
        let target_id = self
            .target_name_map
            .insert(alignment_info.target_name.to_string());
        if target_id >= self.target_groups.len() {
            self.target_groups.push(TargetGroup {
                target_id,
                target_start: 0,
                target_end: 0,
                alignments: Vec::new(),
            });
        }
        let query_id = self
            .query_name_map
            .insert(alignment_info.query_name.to_string());
        let substitution_matrix_id = self
            .substitution_matrices
            .key_by_name(alignment_info.matrix_name, alignment_info.matrix_creator)
            // If we have a fallback, use it if this matrix is missing...
            .or_else(|| self.fallback_matrix_id)
            .ok_or(anyhow::anyhow!(
                "Could not find substitution matrix with name '{}'.",
                alignment_info.matrix_name
            ))?;

        let lengths = alignment_info.cigar.get_lengths();

        if lengths.target_length < 1 {
            return Err(anyhow::anyhow!("Target alignment has length of 0!"));
        }
        if lengths.query_length < 1 {
            return Err(anyhow::anyhow!("Query alignment has length of 0!"));
        }

        if let QueryWrapMode::PastIndex(v) = alignment_info.query_wrap {
            if v < alignment_info.query_start {
                return Err(anyhow::anyhow!("Query wraparound value is invalid!"));
            }
        }

        let query_low = alignment_info.query_start;
        let query_high = alignment_info.query_start + lengths.query_length - 1;

        let (query_start, query_end) = match alignment_info.strand {
            Strand::Forward => (query_low, query_high),
            Strand::Reverse => (query_high, query_low),
        };

        self.target_groups[target_id].alignments.push(Alignment {
            sequence: AlignmentSequence {
                target_seq: Arc::default(),
                query_seq: Arc::default(),
                cigar: alignment_info.cigar,
            },
            target_start: alignment_info.target_start,
            target_end: alignment_info.target_start + lengths.target_length - 1,
            query_start,
            query_end,
            strand: alignment_info.strand,
            id: 0,
            query_id,
            substitution_matrix_id,
            wrap_query_past: None,
            wrap_initialization: alignment_info.query_wrap,
        });

        Ok(())
    }
}

impl TryFrom<AlignmentDataBuilder> for AlignmentData {
    type Error = anyhow::Error;

    fn try_from(value: AlignmentDataBuilder) -> Result<Self, Self::Error> {
        let mut next_id = 1;

        let mut target_groups = value.target_groups;
        let target_sequence_index = value.target_sequences.into_index();
        let query_seqeunce_index = value.query_sequences.into_index();
        let target_name_map = value.target_name_map;
        let query_name_map = value.query_name_map;

        for group in target_groups.iter_mut() {
            group
                .alignments
                .sort_by(|a, b| a.target_start.cmp(&b.target_start));

            for al in group.alignments.iter_mut() {
                al.id = next_id;

                al.sequence.target_seq = target_sequence_index
                    .find(group.target_id, al.target_start, al.target_end)
                    .ok_or_else(|| {
                        anyhow::anyhow!(
                            "Target sequence data covering {} from {}-{} not found",
                            target_name_map.get(group.target_id),
                            al.target_start,
                            al.target_end,
                        )
                    })?;

                al.wrap_query_past = match al.wrap_initialization {
                    QueryWrapMode::Disabled => None,
                    QueryWrapMode::PastIndex(val) => Some(val),
                    QueryWrapMode::End => {
                        let query_end = value
                            .query_length_hints
                            .get(&al.query_id)
                            .copied()
                            .ok_or_else(|| {
                                anyhow::anyhow!(
                                    "No length information provided for query {}, which is required for the provided circular alignment.",
                                    query_name_map.get(al.query_id)
                                )
                            })?;
                        Some(query_end)
                    }
                };

                let (q_start, q_end) = al.ordered_query_range();
                let (request_q_start, request_q_end) = if let Some(q_past) = al.wrap_query_past {
                    (1, q_past)
                } else {
                    (q_start, q_end)
                };

                // Equal is valid as range here is inclusive (includes end index)...
                if request_q_start > request_q_end {
                    return Err(anyhow::anyhow!(
                        "Invalid query request range, query start for annotation is past the end of the consensus. Query: {}, start: {}, end: {}.",
                        query_name_map.get(al.query_id),
                        request_q_start,
                        request_q_end
                    ));
                }

                al.sequence.query_seq = query_seqeunce_index
                    .find(al.query_id, request_q_start, request_q_end)
                    .ok_or_else(|| {
                        anyhow::anyhow!(
                            "Query sequence data covering {} from {}-{} not found",
                            query_name_map.get(al.query_id),
                            request_q_start,
                            request_q_end,
                        )
                    })?;

                next_id += 1;
            }

            group.target_start = group
                .alignments
                .iter()
                .map(|v| v.target_start)
                .min()
                .expect("Empty target group!");

            group.target_end = group
                .alignments
                .iter()
                .map(|v| v.target_end)
                .max()
                .expect("Empty target group!")
        }

        Ok(AlignmentData {
            target_groups,
            target_name_map,
            query_name_map,
            substitution_matrices: value.substitution_matrices,
            target_sequences: target_sequence_index,
            query_sequences: query_seqeunce_index,
        })
    }
}

impl AlignmentData {
    #[allow(dead_code)]
    pub fn allocation_size(&self) -> usize {
        self.target_groups
            .iter()
            .flat_map(|g| &g.alignments)
            .map(|a| a.sequence.cigar.capacity() + std::mem::size_of::<Alignment>())
            .sum::<usize>()
            + self.substitution_matrices.capacity() * std::mem::size_of::<SubstitutionMatrix>()
            + self.query_name_map.capacity() * std::mem::size_of::<String>()
            + self
                .query_name_map
                .values()
                .map(|s| s.capacity())
                .sum::<usize>()
            + self.target_name_map.capacity() * std::mem::size_of::<String>()
            + self
                .target_name_map
                .values()
                .map(|s| s.capacity())
                .sum::<usize>()
            + self.target_sequences.allocation_size()
            + self.query_sequences.allocation_size()
    }
}
