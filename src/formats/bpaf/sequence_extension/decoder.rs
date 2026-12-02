use super::format_alphabet::NUCLEOTIDE_ALPHABET_UTF8;
use crate::formats::bpaf::data::BPAFError;
use crate::formats::bpaf::utils::read_le_from_array;

pub fn decode_sequence(data: &[u8]) -> Result<Vec<u8>, BPAFError> {
    let mut data_offset = 0;

    let run_count = read_le_from_array!(data, &mut data_offset, u32)?;
    let dna_ends = (0..run_count as usize)
        .map(|_v| read_le_from_array!(data, &mut data_offset, u32))
        .collect::<Result<Vec<u32>, BPAFError>>()?;
    let data_ends = (0..run_count as usize)
        .map(|_v| read_le_from_array!(data, &mut data_offset, u32))
        .collect::<Result<Vec<u32>, BPAFError>>()?;

    // Load masks
    let mask_run_count = read_le_from_array!(data, &mut data_offset, u32)?;
    let mask_starts = (0..mask_run_count as usize)
        .map(|_v| read_le_from_array!(data, &mut data_offset, u32))
        .collect::<Result<Vec<u32>, BPAFError>>()?;
    let mask_sizes = (0..mask_run_count as usize)
        .map(|_v| read_le_from_array!(data, &mut data_offset, u32))
        .collect::<Result<Vec<u32>, BPAFError>>()?;
    //data_offset += mask_run_count as usize * 2 * size_of::<u32>();

    let two_bit_length = data_ends
        .get((data_ends.len() - 1) & (!0b1))
        .copied()
        .unwrap_or(0) as usize;
    let dna_length = dna_ends.last().copied().unwrap_or(0);

    let two_bit_byte_length = two_bit_length / 4 + (two_bit_length % 4 > 0) as usize;
    let two_bit_seq = &data[data_offset..data_offset + two_bit_byte_length];
    let four_bit_seq = &data[data_offset + two_bit_byte_length..];

    let mut run_offset = 0;
    let mut data_offset_2 = 0;
    let mut data_offset_4 = 0;
    let mut sequence = vec![0u8; dna_length as usize];

    for (i, (&run_end, &run_data_end)) in dna_ends.iter().zip(data_ends.iter()).enumerate() {
        if i % 2 == 0 {
            let data_run_length = run_data_end - data_offset_2;

            for offset in run_offset..run_end {
                let idx = data_offset_2 + (offset - run_offset) % data_run_length;
                let bit = (two_bit_seq[(idx / 4) as usize] >> (6 - ((idx % 4) * 2))) & 0b11;
                sequence[offset as usize] = NUCLEOTIDE_ALPHABET_UTF8[bit as usize];
            }
            run_offset = run_end;
            data_offset_2 = run_data_end;
        } else {
            let data_run_length = run_data_end - data_offset_4;

            for offset in run_offset..run_end {
                let idx = data_offset_4 + (offset - run_offset) % data_run_length;
                let bit = (four_bit_seq[(idx / 2) as usize] >> (4 - ((idx % 2) * 4))) & 0b1111;
                sequence[offset as usize] = NUCLEOTIDE_ALPHABET_UTF8[bit as usize];
            }
            run_offset = run_end;
            data_offset_4 = run_data_end;
        }
    }

    for (ms32, ml32) in mask_starts.iter().zip(mask_sizes.iter()) {
        let mask_start = *ms32 as usize;
        let mask_length = *ml32 as usize;
        sequence[mask_start..mask_start + mask_length]
            .iter_mut()
            .for_each(|v| *v = v.to_ascii_lowercase());
    }

    Ok(sequence)
}
