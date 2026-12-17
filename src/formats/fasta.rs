use std::io::{self, BufRead};
use std::str::pattern::Pattern;
use std::{collections::HashMap, io::Read};

use itertools::Itertools;

use crate::{
    alignment::AlignmentDataBuilder, alphabet::UTF8_TO_DIGITAL_NUCLEOTIDE,
    sequence_store::SequenceStore, util::VecMap,
};

use super::{AlignmentFormat, FormatCheck, SeekableReader};

pub struct FastaFormat {}

impl AlignmentFormat for FastaFormat {
    fn format_check<T: SeekableReader>(reader: &mut T) -> anyhow::Result<FormatCheck> {
        let mut start = String::new();
        match reader.take(1000).read_to_string(&mut start) {
            Ok(_) => {
                if start
                    .split("\n")
                    .map(|v| v.trim())
                    .any(|v| v.starts_with(">"))
                {
                    Ok(FormatCheck::Valid)
                } else {
                    Ok(FormatCheck::Invalid(
                        "Unable to find fasta line start: '>'".to_string(),
                    ))
                }
            }
            Err(err) => match err.kind() {
                io::ErrorKind::InvalidData => Ok(FormatCheck::Invalid(err.to_string())),
                _ => Err(err.into()),
            },
        }
    }

    fn read<T: SeekableReader>(
        reader: T,
        alignment_builder: &mut AlignmentDataBuilder,
    ) -> anyhow::Result<()> {
        for entry in FastaParser::new(reader) {
            let (name, seq) = entry?;

            // TODO: Add alignment builder option that adds sequence to target or query if it already exists there...
            // This will require a priority system...
        }
    }

    fn name() -> &'static str {
        "FASTA"
    }
}

pub struct FastaParser<R: BufRead> {
    reader: R,
    current_sequence_name: Option<String>,
    current_sequence: Vec<u8>,
}

impl<R: BufRead> FastaParser<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            current_sequence_name: None,
            current_sequence: Vec::new(),
        }
    }
}

fn next_fasta_item(
    reader: impl BufRead,
    current_sequence_name: &mut Option<String>,
    current_sequence: &mut Vec<u8>,
) -> anyhow::Result<Option<(String, Vec<u8>)>> {
    let result = None;

    while reader.read_until(b'>', current_sequence)? != 0 {
        let idx = if current_sequence_name.is_none() {
            0
        } else {
            if current_sequence.last() == Some(&b'>') {
                current_sequence
                    .iter()
                    .rposition(|&v| v == b'\n')
                    .unwrap_or(0)
            } else {
                current_sequence.len()
            }
        };
        let line_start = String::from_utf8(current_sequence.split_off(idx))?;
        let bracket_no_ws = line_start.trim_start();

        let next_name = match bracket_no_ws {
            ">" => {
                let mut next_line = String::new();
                if reader.read_line(&mut next_line)? == 0 {
                    return Err(anyhow::anyhow!(
                        "No name after '>' in FASTA at end of file."
                    ));
                }

                let nxt_name = next_line.split_whitespace().next().unwrap();

                if nxt_name.len() == 0 {
                    return Err(anyhow::anyhow!(
                        "No name after '>' in FASTA at end of file."
                    ));
                }

                Some(nxt_name.to_string())
            }
            "" => None,
            _ => {
                return Err(anyhow::anyhow!("Invalid characters before '>' in FASTA!"));
            }
        };

        let seq = current_sequence
            .drain(..)
            .filter(|&v| v != b'-' && v != b'+')
            .filter_map(|v| UTF8_TO_DIGITAL_NUCLEOTIDE.get(&v))
            .copied()
            .collect_vec();

        if let Some(prior_name) = current_sequence_name.clone() {
            *current_sequence_name = next_name;
            result = Some((prior_name, seq));
            break;
        } else {
            *current_sequence_name = next_name;
        }
    }

    Ok(result)
}

impl<R: BufRead> Iterator for FastaParser<R> {
    type Item = anyhow::Result<(String, Vec<u8>)>;

    fn next(&mut self) -> Option<Self::Item> {
        next_fasta_item(
            self.reader,
            &mut self.current_sequence_name,
            &mut self.current_sequence,
        )
        .transpose()
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use crate::alphabet::NucleotideByteUtils;
    use crate::sequence_store::SequenceStore;
    use crate::util::VecMap;
    use std::io::Cursor;

    #[test]
    fn can_parse_basic_fasta() -> anyhow::Result<()> {
        let fasta_strings = [
            b">seq\nATGCNATG-?+AT".to_vec(),
            b"\n\n   >seq\nATGCNATG-?+AT\n\n".to_vec(),
            b"\n\n   >  seq\n\n\nATG\nCN\nATG-?+AT\n\n".to_vec(),
        ];

        for fasta_str in fasta_strings {
            let mut file = Cursor::new(fasta_str);
            let targets: VecMap<String> = VecMap::new();
            let queries: VecMap<String> = ["seq"].iter().map(|v| v.to_string()).collect();
            let mut t_seqs = SequenceStore::new();
            let mut q_seqs = SequenceStore::new();
            let mut q_lengths = HashMap::new();

            parse_fasta_file(
                &mut file,
                &targets,
                &queries,
                &mut t_seqs,
                &mut q_seqs,
                Some(&mut q_lengths),
            )?;

            assert_eq!(q_seqs.sequence_count(), 1);
            assert_eq!(t_seqs.sequence_count(), 0);
            assert_eq!(q_lengths.get(&0), Some(&10));
            assert_eq!(
                q_seqs
                    .into_index()
                    .find(0, 1, 10)
                    .unwrap()
                    .1
                    .to_debug_utf8_string(),
                "ATGCNATGAT"
            );
        }

        Ok(())
    }
}
