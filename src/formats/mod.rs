mod blastxml;
mod bpaf;
mod caf;
mod fasta;

use crate::alignment::AlignmentDataBuilder;
use crate::substitution_matrix::SubstitutionMatrixCreator;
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

const DEFAULT_FALLBACK_MATRIX: &'static [u8] = include_bytes!("../../fixtures/data/fallback.mat");

fn parse_single_matrix(
    data: impl Read,
    creator: SubstitutionMatrixCreator,
) -> anyhow::Result<SubstitutionMatrix> {
    let mut mats = SubstitutionMatrix::parse(data, creator)?;

    if mats.len() != 1 {
        return Err(anyhow::anyhow!(
            "Substitution matrix file can only contain 1 matrix, provided file has {} matricies.",
            mats.len()
        ));
    }

    Ok(mats.swap_remove(0))
}

#[allow(unused)]
pub fn get_default_fallback_matrix(
    rename_to: &str,
    creator: SubstitutionMatrixCreator,
) -> SubstitutionMatrix {
    let mut mat = parse_single_matrix(DEFAULT_FALLBACK_MATRIX, creator)
        .expect("Failed to parse default internal substitution matrix!");
    mat.name = rename_to.to_string();
    return mat;
}

pub fn load_alignments(
    inputs: &[impl AsRef<Path>],
    matrices: &impl AsRef<Path>,
    fallback_matrix: &Option<impl AsRef<Path>>,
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

    let fallback_matrix_parsed = fallback_matrix
        .as_ref()
        .map(|fallback_arg| {
            let fallback_path = fallback_arg.as_ref();

            if fallback_path.is_empty() {
                parse_single_matrix(DEFAULT_FALLBACK_MATRIX, SubstitutionMatrixCreator::Internal)
            } else {
                // Although user provided, we mark it as internal...
                parse_single_matrix(
                    File::open(fallback_path)
                        .context("failed to open fallback substitution matrix file.")?,
                    SubstitutionMatrixCreator::Internal,
                )
                .context("failed to parse fallback substitution matrix file.")
            }
        })
        .transpose()?;

    let mut alignment_builder = AlignmentDataBuilder::new(fallback_matrix_parsed);

    for matrix in SubstitutionMatrix::parse(
        File::open(matrices.as_ref()).context(format!(
            "failed to load substitution matricies file: '{}'",
            matrices.as_ref().to_str().unwrap_or("?")
        ))?,
        SubstitutionMatrixCreator::User,
    )? {
        alignment_builder.add_substitution_matrix(matrix)?;
    }

    type FormatReturn = anyhow::Result<Vec<(BufReader<File>, FormatReader<BufReader<File>>)>>;

    let mut format_readers = FormatReturn::from_iter(readers.into_iter().map(|mut r| {
        try_formats!(
            r,
            [
                bpaf::BPAFV1Format,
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
