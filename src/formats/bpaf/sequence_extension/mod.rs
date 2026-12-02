mod decoder;

// Currently the encoder is only used for testing...
#[cfg(test)]
mod encoder;

mod format_alphabet;

pub use decoder::decode_sequence;

#[cfg(test)]
mod tests {
    use super::super::data::BPAFError;
    use encoder::encode_sequence;
    use format_alphabet::NUCLEOTIDE_ALPHABET_UTF8;
    use rand::rngs::Xoshiro256PlusPlus;
    use rand::{RngExt, SeedableRng};

    use super::*;

    #[test]
    fn test_random_sequences() -> Result<(), BPAFError> {
        let mut rng = Xoshiro256PlusPlus::seed_from_u64(12345654321);

        let seq_length = 10000;
        let seq_count = 100;

        for _ in 0..seq_count {
            let seq: Vec<u8> = (0..seq_length)
                .map(|_| {
                    let c = NUCLEOTIDE_ALPHABET_UTF8
                        [rng.random_range(0..NUCLEOTIDE_ALPHABET_UTF8.len())];
                    if rng.random_bool(0.01) {
                        c.to_ascii_lowercase()
                    } else {
                        c
                    }
                })
                .collect();

            let mut fake_file: Vec<u8> = Vec::new();
            encode_sequence(seq.iter().copied(), &mut fake_file)?;
            let res_seq = decode_sequence(&fake_file)?;

            assert_eq!(seq, res_seq);
        }

        Ok(())
    }

    const HG38_CHR_1: &'static str = include_str!("../../../../fixtures/test/hg38_chr1_head.fna");

    #[test]
    fn test_curated_sequences() -> Result<(), BPAFError> {
        let hg38_clean: String = HG38_CHR_1.chars().filter(|c| !c.is_whitespace()).collect();
        let mut encoded_sequence = Vec::new();

        encode_sequence(hg38_clean.bytes(), &mut encoded_sequence)?;

        println!(
            "Size reduction: {} to {}",
            hg38_clean.len(),
            encoded_sequence.len()
        );
        assert!(decode_sequence(&encoded_sequence)?
            .iter()
            .copied()
            .eq(hg38_clean.bytes()));

        Ok(())
    }
}
