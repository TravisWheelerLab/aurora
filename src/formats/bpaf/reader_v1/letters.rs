//! Decoding of stored sequence letters (§7).

use super::bytes::{read_uleb, read_uleb_usize};
use super::data::{Alphabet, SequenceTableEntry};
use crate::formats::bpaf::data::BPAFError;
use crate::formats::bpaf::sequence_extension::decode_sequence;
use crate::formats::bpaf::utils::read_le_from_array;
use crate::formats::SeekableReader;
use crate::sequence_store::{SequenceMismatchError, SequenceStore};
use std::io::SeekFrom;

/// A stretch of stored letters. `start` is the 1-based coordinate of its first letter, matching
/// the coordinates [`SequenceStore`] is filled with elsewhere in aurora.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SequenceStretch {
    pub start: usize,
    pub sequence: Vec<u8>,
}

/// The stored letters of one sequence table entry: a single stretch starting at 1 for a whole
/// sequence, or every stretch of a partial entry (§7.3).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StoredSequence {
    /// Index of the sequence in its table.
    pub name: String,
    pub alphabet: Alphabet,
    pub sequence_id: usize,
    pub circular: bool,
    pub sequence_length: Option<u64>,
    pub stretches: Vec<SequenceStretch>,
}

impl FromIterator<StoredSequence> for Result<SequenceStore, SequenceMismatchError> {
    fn from_iter<T: IntoIterator<Item = StoredSequence>>(iter: T) -> Self {
        let mut store = SequenceStore::new();
        for entry in iter {
            for stretch in entry.stretches {
                store.add_sequence(entry.sequence_id, stretch.start, &stretch.sequence)?;
            }
        }
        Ok(store)
    }
}

/// Check that a nucleotide entry (§7.1.1) is well formed and exactly `data.len()` bytes long, so
/// it can be handed to the shared version 0 decoder, which assumes valid input.
fn validate_nucleotide_entry(data: &[u8]) -> Result<(), String> {
    // Same layout and reading style as the version 0 sequence decoder.
    let mut data_offset = 0;
    let mut read_u32s = |what: &str| -> Result<Vec<u32>, String> {
        let count = read_le_from_array!(data, &mut data_offset, u32)
            .map_err(|_| format!("truncated {what} count"))? as usize;
        if count.saturating_mul(8) > data.len() - data_offset {
            return Err(format!("{what} count {count} exceeds the entry length"));
        }
        (0..count * 2)
            .map(|_| read_le_from_array!(data, &mut data_offset, u32))
            .collect::<Result<Vec<u32>, _>>()
            .map_err(|e| e.to_string())
    };

    let runs = read_u32s("run")?;
    let (run_ends, run_data_ends) = runs.split_at(runs.len() / 2);
    let masks = read_u32s("mask")?;
    let (mask_starts, mask_sizes) = masks.split_at(masks.len() / 2);

    let mut prev_end = 0u32;
    let mut stream_totals = [0u32; 2];
    for (i, (&end, &data_end)) in run_ends.iter().zip(run_data_ends).enumerate() {
        if end < prev_end {
            return Err("runEnds must be non-decreasing".to_string());
        }
        let run_len = end - prev_end;
        let data_start = stream_totals[i % 2];
        if data_end < data_start {
            return Err("runDataEnds must be non-decreasing per stream".to_string());
        }
        let data_len = data_end - data_start;
        if (run_len == 0) != (data_len == 0) || data_len > run_len {
            return Err(format!(
                "run {i} has length {run_len} but stores {data_len} letters"
            ));
        }
        stream_totals[i % 2] = data_end;
        prev_end = end;
    }
    let seq_len = prev_end as u64;

    let mut prev_mask_end = 0u64;
    for (&start, &size) in mask_starts.iter().zip(mask_sizes) {
        let (start, size) = (start as u64, size as u64);
        if size == 0 {
            return Err("mask interval of size 0".to_string());
        }
        if start < prev_mask_end {
            return Err("mask intervals must be ascending and non-overlapping".to_string());
        }
        if start + size > seq_len {
            return Err("mask interval runs past the end of the sequence".to_string());
        }
        prev_mask_end = start + size;
    }

    let two_bit_bytes = (stream_totals[0] as usize).div_ceil(4);
    let four_bit_bytes = (stream_totals[1] as usize).div_ceil(2);
    let stream_bytes = data.len() - data_offset;
    if stream_bytes != two_bit_bytes + four_bit_bytes {
        return Err(format!(
            "letter streams take {} bytes, expected {}",
            stream_bytes,
            two_bit_bytes + four_bit_bytes
        ));
    }
    Ok(())
}

fn decode_protein(data: &[u8]) -> Result<Vec<u8>, String> {
    if let Some(bad) = data
        .iter()
        .find(|&&b| !(b.is_ascii_alphabetic() || b == b'*'))
    {
        return Err(format!("invalid protein letter {bad:#04x}"));
    }
    Ok(data.to_vec())
}

fn decode_whole(alphabet: Alphabet, data: &[u8]) -> Result<Vec<u8>, String> {
    match alphabet {
        Alphabet::Protein => decode_protein(data),
        // The letters of a sequence of unknown alphabet use the nucleotide encoding, as it is
        // treated as nucleotide elsewhere (§5.5).
        Alphabet::Nucleotide | Alphabet::Unknown => {
            validate_nucleotide_entry(data)?;
            // An entry with no runs is the empty sequence (the shared decoder expects >= 1 run).
            if data[..4] == [0, 0, 0, 0] {
                return Ok(Vec::new());
            }
            decode_sequence(data).map_err(|e| e.to_string())
        }
    }
}

/// Decode the letters entry of a table entry into its stretches.
pub(super) fn decode_entry(
    entry: &SequenceTableEntry,
    partial: bool,
    data: &[u8],
) -> Result<Vec<SequenceStretch>, String> {
    if !partial {
        let sequence = decode_whole(entry.alphabet, data)?;
        if let Some(length) = entry.length {
            if sequence.len() as u64 != length {
                return Err(format!(
                    "stores {} letters but the table gives length {length}",
                    sequence.len()
                ));
            }
        }
        return Ok(vec![SequenceStretch { start: 1, sequence }]);
    }

    // §7.3: uleb(n), (uleb(gap), uleb(len)){n}, whole
    let mut byte_offset = 0;
    let n = read_uleb_usize(data, &mut byte_offset).map_err(|e| e.to_string())?;
    if n.saturating_mul(2) > data.len() - byte_offset {
        return Err(format!("stretch count {n} exceeds the entry length"));
    }
    let mut spans = Vec::with_capacity(n);
    let mut next_start: u64 = 1;
    for _ in 0..n {
        let gap = read_uleb(data, &mut byte_offset).map_err(|e| e.to_string())?;
        let len = read_uleb(data, &mut byte_offset).map_err(|e| e.to_string())?;
        if len == 0 {
            return Err("stretch of length 0".to_string());
        }
        let start = next_start
            .checked_add(gap)
            .ok_or("stretch position overflows")?;
        let end = start
            .checked_add(len - 1)
            .ok_or("stretch position overflows")?;
        if let Some(length) = entry.length {
            if end > length {
                return Err(format!(
                    "stretch ending at {end} runs past the length {length}"
                ));
            }
        }
        spans.push((start, len));
        next_start = end + 1;
    }

    let letters = decode_whole(entry.alphabet, &data[byte_offset..])?;
    let total: u64 = spans.iter().map(|s| s.1).sum();
    if letters.len() as u64 != total {
        return Err(format!(
            "stretches total {total} letters but {} are stored",
            letters.len()
        ));
    }

    let mut offset = 0usize;
    spans
        .into_iter()
        .map(|(start, len)| {
            let len = len as usize;
            let sequence = letters[offset..offset + len].to_vec();
            offset += len;
            Ok(SequenceStretch {
                start: usize::try_from(start).map_err(|e| e.to_string())?,
                sequence,
            })
        })
        .collect()
}

/// Streams the stored letters of one sequence table, one sequence at a time. Entries without
/// letters are skipped. After an error the iterator ends.
pub struct StoredFullEntryIterator<'a, R: SeekableReader> {
    reader: &'a mut R,
    entries: &'a [SequenceTableEntry],
    file_offset: u64,
    next: usize,
    done: bool,
}

impl<'a, R: SeekableReader> StoredFullEntryIterator<'a, R> {
    pub(super) fn new(
        reader: &'a mut R,
        entries: &'a [SequenceTableEntry],
        file_offset: u64,
    ) -> Self {
        Self {
            reader,
            entries,
            file_offset,
            next: 0,
            done: false,
        }
    }

    fn read_entry(&mut self, idx: usize) -> Result<StoredSequence, BPAFError> {
        let entry = &self.entries[idx];
        let stretches = if let Some(loc) = entry.letters.as_ref() {
            self.reader
                .seek(SeekFrom::Start(self.file_offset + loc.offset))?;
            let mut data = vec![0u8; usize::try_from(loc.byte_len)?];
            self.reader.read_exact(&mut data)?;
            decode_entry(entry, loc.partial, &data)
                .map_err(|e| BPAFError::InvalidLetters(entry.name.clone(), e))?
        } else {
            Vec::new()
        };
        // Bounds were checked against the letters area when the reader was opened.

        Ok(StoredSequence {
            name: entry.name.clone(),
            alphabet: entry.alphabet,
            circular: entry.circular,
            sequence_id: idx,
            sequence_length: entry.length,
            stretches,
        })
    }
}

impl<R: SeekableReader> Iterator for StoredFullEntryIterator<'_, R> {
    type Item = Result<StoredSequence, BPAFError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        if self.next < self.entries.len() {
            let idx = self.next;
            self.next += 1;
            let res = self.read_entry(idx);
            self.done = res.is_err();
            return Some(res);
        }
        self.done = true;
        None
    }
}
