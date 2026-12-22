use std::collections::{BTreeMap, HashMap};
use std::sync::Arc;

use thiserror::Error;

pub struct SequenceStore {
    sequences: HashMap<usize, BTreeMap<usize, Vec<u8>>>,
}

pub struct SequenceIndex {
    sequences: HashMap<usize, Vec<Arc<(usize, Vec<u8>)>>>,
}

fn check_sequence_segments_match(
    s1: &[u8],
    s1_start: usize,
    s1_end: usize,
    s2: &[u8],
    s2_start: usize,
    s2_end: usize,
) -> bool {
    let s_high = s1_start.max(s2_start);
    let e_low = s1_end.min(s2_end);

    if e_low <= s_high {
        return true;
    }

    s1[s_high - s1_start..=e_low - s1_start] == s2[s_high - s2_start..=e_low - s2_start]
}

#[derive(Debug, Error)]
#[error("Sequence chunk {sequence_id} starting at {start} did not match overlapping chunks.")]
pub struct SequenceMismatchError {
    pub sequence_id: usize,
    pub start: usize,
}

impl SequenceStore {
    pub fn new() -> Self {
        Self {
            sequences: HashMap::new(),
        }
    }

    pub fn add_sequence(
        &mut self,
        sequence_id: usize,
        start: usize,
        sequence: &[u8],
    ) -> Result<(), SequenceMismatchError> {
        if sequence.len() == 0 {
            return Ok(());
        }
        let end = start + sequence.len() - 1;
        let entry = self
            .sequences
            .entry(sequence_id)
            .or_insert_with(|| BTreeMap::new());

        let mut overlaps: Vec<(usize, usize)> = entry
            .range(..=start)
            .next_back()
            .map(|v| (*v.0, v.0 + v.1.len() - 1))
            .filter(|v| v.1 >= start)
            .iter()
            .copied()
            .collect();

        overlaps.extend(
            entry
                .range((start + 1)..=end)
                .map(|v| (*v.0, v.0 + v.1.len() - 1)),
        );

        let new_start = overlaps.first().map(|v| v.0).unwrap_or(start).min(start);
        let new_end = overlaps.last().map(|v| v.1).unwrap_or(end).max(end);

        let mut new_seq = vec![0_u8; new_end - new_start + 1];

        new_seq[start - new_start..=end - new_start].copy_from_slice(sequence);

        // Before removing entries and copying them, check all overlapping parts match...
        for (other_start, other_end) in overlaps.iter() {
            if let Some(seq) = entry.get(other_start) {
                if !check_sequence_segments_match(
                    sequence,
                    start,
                    end,
                    &seq,
                    *other_start,
                    *other_end,
                ) {
                    return Err(SequenceMismatchError { sequence_id, start });
                }
            }
        }

        for (other_start, other_end) in overlaps.iter() {
            if let Some(seq) = entry.remove(other_start) {
                new_seq[other_start - new_start..=other_end - new_start].copy_from_slice(&seq);
            }
        }

        entry.insert(new_start, new_seq);

        Ok(())
    }

    #[allow(unused)]
    pub fn sequence_count(&self) -> usize {
        self.sequences.len()
    }

    pub fn into_index(self) -> SequenceIndex {
        SequenceIndex {
            sequences: self
                .sequences
                .into_iter()
                .map(|(id, tree)| (id, tree.into_iter().map(|v| Arc::new(v)).collect()))
                .collect(),
        }
    }
}

impl SequenceIndex {
    pub fn find(
        &self,
        sequence_id: usize,
        start: usize,
        end: usize,
    ) -> Option<Arc<(usize, Vec<u8>)>> {
        assert!(start <= end, "Invalid inclusive range!");

        if let Some(sorted_seq_list) = self.sequences.get(&sequence_id) {
            if let Some(selected_seq) = sorted_seq_list
                [..sorted_seq_list.partition_point(|v| v.0 <= start)]
                .iter()
                .next_back()
            {
                let ent_start = selected_seq.0;
                let seq = &selected_seq.1;
                if end <= (ent_start + seq.len() - 1) {
                    return Some(selected_seq.clone());
                }
            }
        }

        None
    }

    pub fn allocation_size(&self) -> usize {
        self.sequences.iter().map(|v| 16 + v.1.capacity()).sum()
    }
}
