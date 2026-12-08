mod blastxml;
mod bpaf;
mod caf;
mod fasta;
mod ultra;

use crate::{alignment::AlignmentData, substitution_matrix::SubstitutionMatrix, util::VecMap};
use anyhow::{self, Context};
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::Path;

pub enum FormatCheck {
    Valid,
    Invalid(String),
}

pub trait SeekableReader: BufRead + Read + Seek {}
impl<T: BufRead + Seek + Read> SeekableReader for T {}

pub trait AlignmentFormat {
    fn format_check<T: SeekableReader>(readers: &mut [T]) -> anyhow::Result<FormatCheck>;

    fn read<T: SeekableReader>(
        readers: Vec<T>,
        substitution_matrices: VecMap<SubstitutionMatrix>,
    ) -> anyhow::Result<AlignmentData>;

    fn name() -> &'static str;
}

pub trait SimpleRepeatFormat {
    fn format_check<T: SeekableReader>(readers: &mut [T]) -> anyhow::Result<FormatCheck>;

    fn read<T: SeekableReader>(
        alignment_data: &mut AlignmentData,
        readers: Vec<T>,
    ) -> anyhow::Result<()>;

    fn name() -> &'static str;
}

fn normalize_alignment_data(alignment_data: &mut AlignmentData) {
    // Sort all entries...
    let mut next_id = 1;

    alignment_data.target_groups.iter_mut().for_each(|g| {
        g.alignments
            .sort_by(|a, b| a.target_start.cmp(&b.target_start));

        g.alignments.iter_mut().for_each(|v| {
            v.id = next_id;
            next_id += 1;
        });

        g.tandem_repeats
            .sort_by(|a, b| a.target_start.cmp(&b.target_start));

        g.tandem_repeats.iter_mut().for_each(|v| {
            v.id = next_id;
            next_id += 1;
        });

        g.target_start = g
            .alignments
            .iter()
            .map(|v| v.target_start)
            .chain(g.tandem_repeats.iter().map(|v| v.target_start))
            .min()
            .expect("Empty target group!");

        g.target_end = g
            .alignments
            .iter()
            .map(|v| v.target_end)
            .chain(g.tandem_repeats.iter().map(|v| v.target_end))
            .max()
            .expect("Empty target group!")
    });
}

macro_rules! _try_formats_helper {
    ($vec:ident, $readers:ident, $sub_matrix:ident, [$format:ty, $($formats:ty),+]) => {
        _try_formats_helper!($vec, $readers, $sub_matrix, [$format]);
        _try_formats_helper!($vec, $readers, $sub_matrix, [$($formats),+]);
    };
    ($vec:ident, $readers:ident, $sub_matrix:ident, [$format:ty]) => {
        let format_indicator = <$format>::format_check(&mut $readers)?;

        for v in $readers.iter_mut() {
            v.seek(SeekFrom::Start(0))?;
        }

        match format_indicator {
            FormatCheck::Valid => {
                return <$format>::read($readers, $sub_matrix);
            },
            FormatCheck::Invalid(err_msg) => {
                $vec.push(format!("{} not recognized due to: '{}'", <$format>::name(), err_msg));
            }
        }
    };
    ($vec:ident, $readers:ident, [$format:ty, $($formats:ty),+], $alignment_data:ident) => {
        _try_formats_helper!($vec, $readers, $sub_matrix, [$format], $alignment_data);
        _try_formats_helper!($vec, $readers, $sub_matrix, [$($formats),+], $alignment_data);
    };
    ($vec:ident, $readers:ident, [$format:ty], $alignment_data:ident) => {
        let format_indicator = <$format>::format_check(&mut $readers)?;

        for v in $readers.iter_mut() {
            v.seek(SeekFrom::Start(0))?;
        }

        match format_indicator {
            FormatCheck::Valid => {
                return <$format>::read(&mut $alignment_data, $readers);
            },
            FormatCheck::Invalid(err_msg) => {
                $vec.push(format!("{} not recognized due to: '{}'", <$format>::name(), err_msg));
            }
        }
    };
}

macro_rules! try_formats {
    ($readers:ident, $sub_matrix:ident, [$($formats:ty),+]) => {
    || -> anyhow::Result<AlignmentData> {
        let mut error_vec = Vec::new();

        _try_formats_helper!(error_vec, $readers, $sub_matrix, [$($formats),+]);

        Err(anyhow::anyhow!(format!("Unrecognized format. Details:\n{}", error_vec.join("\n"))))
    }()
    };
    ($readers:ident, [$($formats:ty),+], $alignment_data:ident) => {
    || -> anyhow::Result<()> {
        let mut error_vec = Vec::new();

        _try_formats_helper!(error_vec, $readers, [$($formats),+], $alignment_data);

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
    annotations: &[impl AsRef<Path>],
    simple_repeats: &[impl AsRef<Path>],
    matrices: &impl AsRef<Path>,
) -> anyhow::Result<AlignmentData> {
    let mut readers = annotations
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

    let mut alignment_data = try_formats!(
        readers,
        substitution_matrices,
        [bpaf::BPAFFormat, caf::CAFFormat, blastxml::BlastXMLFormat]
    )?;

    if simple_repeats.len() > 0 {
        let mut sr_readers = simple_repeats
            .iter()
            .enumerate()
            .map(|(i, p)| {
                let file = File::open(p.as_ref()).context(format!(
                    "failed to open simple repeats file at position {}: '{}'",
                    i + 1,
                    p.as_ref().to_str().unwrap_or("?")
                ))?;
                Ok(BufReader::new(file))
            })
            .collect::<anyhow::Result<Vec<BufReader<File>>>>()?;

        try_formats!(sr_readers, [ultra::ULTRAFormat], alignment_data)?;
    }
    normalize_alignment_data(&mut alignment_data);

    debug_assert!(validate_alignment_data(&alignment_data));
    // Check for valid skip state...
    assert_eq!(alignment_data.query_name_map.get(0), "skip");

    Ok(alignment_data)
}
