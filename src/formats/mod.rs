mod blastxml;
mod bpaf;
mod caf;
mod fasta;
mod ultra;

use crate::alignment::AlignmentDataBuilder;
use crate::{alignment::AlignmentData, substitution_matrix::SubstitutionMatrix, util::VecMap};
use anyhow::{self, Context};
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::Path;

pub enum FormatCheck {
    // The priority...
    Valid,
    Invalid(String),
}

pub trait SeekableReader: BufRead + Read + Seek {}
impl<T: BufRead + Seek + Read> SeekableReader for T {}

pub trait AlignmentFormat {
    fn format_check<T: SeekableReader>(reader: &mut T) -> anyhow::Result<FormatCheck>;

    fn read<T: SeekableReader>(
        reader: T,
        alignment_builder: &mut AlignmentDataBuilder,
    ) -> anyhow::Result<()>;

    fn name() -> &'static str;
}

macro_rules! _try_formats_helper {
    ($vec:ident, $reader:ident, $alignment_builder:ident, [$format:ty, $($formats:ty),+]) => {
        _try_formats_helper!($vec, $reader, $alignment_builder, [$format]);
        _try_formats_helper!($vec, $reader, $alignment_builder, [$($formats),+]);
    };
    ($vec:ident, $reader:ident, $alignment_builder:ident, [$format:ty]) => {
        let format_indicator = <$format>::format_check(&mut $reader)?;

        $reader.seek(SeekFrom::Start(0))?;

        match format_indicator {
            FormatCheck::Valid => {
                return <$format>::read($reader, &mut $alignment_builder);
            },
            FormatCheck::Invalid(err_msg) => {
                $vec.push(format!("{} not recognized due to: '{}'", <$format>::name(), err_msg));
            }
        }
    };
}

macro_rules! try_formats {
    ($reader:ident, $alignment_builder:ident, [$($formats:ty),+]) => {
    || -> anyhow::Result<()> {
        let mut error_vec = Vec::new();

        _try_formats_helper!(error_vec, $reader, $alignment_builder, [$($formats),+]);

        Err(anyhow::anyhow!(format!("Unrecognized format. Details:\n{}", error_vec.join("\n"))))
    }()
    };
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

        if !t_grp
            .tandem_repeats
            .is_sorted_by(|a, b| a.target_start <= b.target_start)
        {
            eprintln!("Tandem repeats are not sorted!");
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

        for repeat in t_grp.tandem_repeats.iter() {
            if repeat.target_start < t_grp.target_start || repeat.target_end > t_grp.target_end {
                eprintln!(
                    "Repeat not within target group bounds! Repeat: {:?}, Target Range: ({}, {})",
                    repeat, t_grp.target_start, t_grp.target_end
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
    let mut readers = inputs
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

    let substitution_matrices: VecMap<SubstitutionMatrix> =
        SubstitutionMatrix::parse(File::open(matrices.as_ref()).context(format!(
            "failed to load substitution matricies file: '{}'",
            matrices.as_ref().to_str().unwrap_or("?")
        ))?)?
        .into_iter()
        .collect();

    let mut alignment_builder = AlignmentDataBuilder::new();

    for reader in readers.into_iter() {
        try_formats!(
            reader,
            alignment_builder,
            [bpaf::BPAFFormat, caf::CAFFormat, blastxml::BlastXMLFormat]
        )?;
    }

    let alignment_data: AlignmentData = alignment_builder.try_into()?;
    debug_assert!(validate_alignment_data(&alignment_data));
    // Check for valid skip state...
    assert_eq!(alignment_data.query_name_map.get(0), "skip");

    Ok(alignment_data)
}
