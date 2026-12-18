mod blastxml;
mod bpaf;
mod caf;
mod fasta;
mod ultra;

use crate::alignment::AlignmentDataBuilder;
use crate::{alignment::AlignmentData, substitution_matrix::SubstitutionMatrix};
use anyhow::{self, Context};
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::Path;

pub trait SeekableReader: BufRead + Read + Seek {}
impl<T: BufRead + Seek + Read> SeekableReader for T {}

pub struct FormatReader<T: SeekableReader> {
    pub priority: i32,
    pub read: Box<dyn Fn(T, &mut AlignmentDataBuilder) -> anyhow::Result<()>>,
}

pub enum FormatCheck<T: SeekableReader> {
    // The priority...
    Valid(FormatReader<T>),
    Invalid(String),
}

pub trait AlignmentFormat {
    fn format_check<T: SeekableReader + 'static>(reader: &mut T) -> anyhow::Result<FormatCheck<T>>;
    fn name() -> &'static str;
}

macro_rules! _try_formats_helper {
    ($vec:ident, $reader:ident, [$format:ty, $($formats:ty),+]) => {
        _try_formats_helper!($vec, $reader, [$format]);
        _try_formats_helper!($vec, $reader, [$($formats),+]);
    };
    ($vec:ident, $reader:ident, [$format:ty]) => {
        let format_indicator = <$format>::format_check($reader)?;

        $reader.seek(SeekFrom::Start(0))?;

        match format_indicator {
            FormatCheck::Valid(format_reader) => {
                return Ok(format_reader);
            },
            FormatCheck::Invalid(err_msg) => {
                $vec.push(format!("{} not recognized due to: '{}'", <$format>::name(), err_msg));
            }
        }
    };
}

macro_rules! try_formats {
    ($reader:ident, [$($formats:ty),+]) => {{
        fn _perform_read<T: SeekableReader + 'static>(reader: &mut T) -> anyhow::Result<FormatReader<T>> {
            let mut error_vec = Vec::new();

            _try_formats_helper!(error_vec, reader, [$($formats),+]);

            Err(anyhow::anyhow!(format!("Unrecognized format. Details:\n{}", error_vec.join("\n"))))
        }
        _perform_read(&mut $reader)
    }};
}

fn validate_alignment_data(alignment_data: &AlignmentData) -> bool {
    for t_grp in alignment_data.target_groups.iter() {
        if !t_grp
            .alignments
            .is_sorted_by(|a, b| a.target_start <= b.target_start)
        {
            eprintln!("Alignments are not sorted!");
            return false;
        }

        for ali in t_grp.alignments.iter() {
            if ali.target_start < t_grp.target_start || ali.target_end > t_grp.target_end {
                eprintln!(
                    "Alignment not within target group bounds! Alignment: {}, Target Range: ({}, {})",
                    ali, t_grp.target_start, t_grp.target_end
                );
                return false;
            }
        }
    }

    true
}

pub fn load_alignments(
    inputs: &[impl AsRef<Path>],
    matrices: &impl AsRef<Path>,
) -> anyhow::Result<AlignmentData> {
    let readers = inputs
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let file = File::open(p.as_ref()).context(format!(
                "failed to open alignments file at position {}: '{}'",
                i + 1,
                p.as_ref().to_str().unwrap_or("?")
            ))?;
            Ok(BufReader::new(file))
        })
        .collect::<anyhow::Result<Vec<BufReader<File>>>>()?;

    let mut alignment_builder = AlignmentDataBuilder::new();

    for matrix in SubstitutionMatrix::parse(File::open(matrices.as_ref()).context(format!(
        "failed to load substitution matricies file: '{}'",
        matrices.as_ref().to_str().unwrap_or("?")
    ))?)? {
        alignment_builder.add_substitution_matrix(matrix);
    }

    type FormatReturn = anyhow::Result<Vec<(BufReader<File>, FormatReader<BufReader<File>>)>>;

    let mut format_readers = FormatReturn::from_iter(readers.into_iter().map(|mut r| {
        try_formats!(
            r,
            [
                bpaf::BPAFFormat,
                caf::CAFFormat,
                blastxml::BlastXMLFormat,
                fasta::FastaFormat
            ]
        )
        .map(|v| (r, v))
    }))?;

    format_readers.sort_by_key(|v| v.1.priority);

    for (reader, format_reader) in format_readers.into_iter() {
        format_reader.read.as_ref()(reader, &mut alignment_builder)?;
    }

    let alignment_data: AlignmentData = alignment_builder.try_into()?;
    debug_assert!(validate_alignment_data(&alignment_data));
    // Check for valid skip state...
    assert_eq!(alignment_data.query_name_map.get(0), "skip");

    Ok(alignment_data)
}
