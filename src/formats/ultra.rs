use crate::{
    alignment::{AlignmentData, AlignmentDataBuilder},
    formats::{AlignmentFormat, FormatCheck, FormatReader, SeekableReader},
};
use anyhow::{Context, Ok, Result};
use serde::Deserialize;
use std::io::{BufReader, Read};

#[derive(Deserialize)]
#[serde(rename_all = "PascalCase")]
struct UltraJson {
    pub repeats: Vec<UltraRecord>,
}

#[derive(Deserialize)]
#[serde(rename_all = "PascalCase")]
struct UltraRecord {
    pub sequence_name: String,
    pub start: usize,
    pub length: usize,
    pub consensus: String,
    pub period: usize,
    pub sequence: String,
    pub traceback: String,
}

pub struct ULTRAFormat {}

impl AlignmentFormat for ULTRAFormat {
    fn format_check<T: super::SeekableReader + 'static>(
        reader: &mut T,
    ) -> anyhow::Result<FormatCheck<T>> {
        #[derive(Deserialize)]
        struct EmptyStruct {}

        #[derive(Deserialize)]
        struct DummyUltraJson {
            repeats: Vec<EmptyStruct>,
        }

        match serde_json::from_reader(reader) {
            Result::Ok(DummyUltraJson { repeats }) => {
                if repeats.len() > 0 {
                    Ok(FormatCheck::Valid(FormatReader { priority: 0 }))
                } else {
                    Ok(FormatCheck::Invalid("File contains 0 entries!".to_string()))
                }
            }
            Err(val) => Ok(FormatCheck::Invalid(val.to_string())),
        }
    }

    fn name() -> &'static str {
        "ULTRA"
    }
}

pub fn load_ultra_file<T: SeekableReader>(
    ultra_file: T,
    alignment_builder: &mut AlignmentDataBuilder,
) -> Result<()> {
    let buf_reader = BufReader::new(ultra_file);
    let ultra_json: UltraJson =
        serde_json::from_reader(buf_reader).context("Failed to load provided ultra file.")?;

    ultra_json.repeats.into_iter().for_each(|r| {
        if let Some(target_id) = alignment_data.target_name_map.key(&r.sequence_name) {
            if let Some(group) = alignment_data.target_groups.get_mut(target_id) {
                group.tandem_repeats.push(TandemRepeat {
                    // Ultra uses 0-based indexing for tandem repeats...
                    id: 0, // The id is set durring normalization...
                    target_start: r.start + 1,
                    // Odd formula is because aurora expects this to be inclusive...
                    target_end: r.start + r.length,
                    consensus_pattern: r.consensus,
                    period: r.period,
                    scores: r.position_score_deltas,
                });

                group.target_start = group.target_start.min(r.start);
                group.target_end = group.target_end.max(r.start + r.length - 1);
            }
        }
    });

    Ok(())
}

/*
pub struct ULTRAFormat {}

impl SimpleRepeatFormat for ULTRAFormat {
    fn format_check<T: super::SeekableReader>(
        readers: &mut [T],
    ) -> anyhow::Result<super::FormatCheck> {
        if readers.len() != 1 {
            return Ok(FormatCheck::Invalid(
                "Expected only 1 file for the ultra format!".to_string(),
            ));
        }

        #[derive(Deserialize)]
        struct EmptyStruct {}

        #[derive(Deserialize)]
        struct DummyUltraJson {
            repeats: Vec<EmptyStruct>,
        }

        match serde_json::from_reader(&mut readers[0]) {
            Result::Ok(DummyUltraJson { repeats }) => {
                if repeats.len() > 0 {
                    Ok(FormatCheck::Valid)
                } else {
                    Ok(FormatCheck::Invalid("File contains 0 entries!".to_string()))
                }
            }
            Err(val) => Ok(FormatCheck::Invalid(val.to_string())),
        }
    }

    fn read<T: super::SeekableReader>(
        alignment_data: &mut AlignmentData,
        readers: Vec<T>,
    ) -> anyhow::Result<()> {
        let ultra_file = readers
            .into_iter()
            .next()
            .ok_or(anyhow::anyhow!("Unable to read next entry!"))?;

        load_ultra_file(alignment_data, ultra_file)
    }

    fn name() -> &'static str {
        "ULTRA"
    }
}


*/
