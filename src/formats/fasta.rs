use std::io::Read;
use std::io::{self, BufRead};

use itertools::Itertools;

use crate::formats::FormatReader;
use crate::{alignment::AlignmentDataBuilder, alphabet::UTF8_TO_DIGITAL_NUCLEOTIDE};

use super::{AlignmentFormat, FormatCheck, SeekableReader};

pub struct FastaFormat {}

impl AlignmentFormat for FastaFormat {
    fn format_check<T: SeekableReader + 'static>(reader: &mut T) -> anyhow::Result<FormatCheck<T>> {
        let mut start = String::new();
        match reader.take(1000).read_to_string(&mut start) {
            Ok(_) => {
                if start
                    .split("\n")
                    .map(|v| v.trim())
                    .any(|v| v.starts_with(">"))
                {
                    Ok(FormatCheck::Valid(FormatReader {
                        priority: 10,
                        read: Box::new(read_fasta_file),
                    }))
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

    fn name() -> &'static str {
        "FASTA"
    }
}

fn read_fasta_file<T: SeekableReader>(
    reader: T,
    alignment_builder: &mut AlignmentDataBuilder,
) -> anyhow::Result<()> {
    for entry in FastaParser::new(reader) {
        let (name, sequence) = entry?;
        alignment_builder.add_sequence_if_exists(&name, 1, &sequence, true)?;
    }

    Ok(())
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
    reader: &mut impl BufRead,
    current_sequence_name: &mut Option<String>,
    current_sequence: &mut Vec<u8>,
) -> anyhow::Result<Option<(String, Vec<u8>)>> {
    let mut result = None;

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
            &mut self.reader,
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
    use std::io::Cursor;

    #[test]
    fn can_parse_basic_fasta() -> anyhow::Result<()> {
        let fasta_strings = [
            b">seq\nATGCNATG-?+AT".to_vec(),
            b"\n\n   >seq\nATGCNATG-?+AT\n\n".to_vec(),
            b"\n\n   >  seq\n\n\nATG\nCN\nATG-?+AT\n\n".to_vec(),
        ];

        for fasta_str in fasta_strings {
            let file = Cursor::new(fasta_str);
            let mut parser = FastaParser::new(file);
            let (name, seq) = parser.next().expect("No sequence found!")?;

            assert_eq!(name, "seq");
            assert_eq!(seq.to_debug_utf8_string(), "ATGCNATGAT");
        }

        Ok(())
    }
}
