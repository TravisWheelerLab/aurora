use super::letters::decode_entry;
use super::test_writer::*;
use super::*;
use crate::sequence_store::SequenceStore;
use crate::uleb::CigarSegment;
use crate::{alignment::Strand, sequence_store::SequenceMismatchError};
use rand::{rngs::Xoshiro256PlusPlus, RngExt, SeedableRng};
use std::io::{Cursor, Seek, SeekFrom};

type Reader = BPAFReaderV1<Cursor<Vec<u8>>>;

fn open(bytes: Vec<u8>) -> Result<Reader, BPAFError> {
    BPAFReaderV1::new(Cursor::new(bytes))
}

fn all_records(r: &mut Reader) -> Result<Vec<BPAFRecordV1>, BPAFError> {
    r.read_records().collect()
}

fn segments(r: &BPAFRecordV1) -> Vec<CigarSegment> {
    r.record.cigar.iter().collect()
}

/// §15.1: an empty file.
#[rustfmt::skip]
const SPEC_EMPTY: [u8; 36] = [
    0x42, 0x50, 0x41, 0x46, 0x01, 0x01, 0x00,
    0x00, 0x09, 0x09,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x20, 0xd3, 0x8d, 0xfc,
    0x07, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x42, 0x50, 0x41, 0x46, 0x01,
];

/// §15.2: one record.
#[rustfmt::skip]
const SPEC_ONE_RECORD: [u8; 100] = [
    0x42, 0x50, 0x41, 0x46, 0x01, 0x01, 0x00,
    // block
    0x00, 0x00, 0x01, 0x0e, 0x0e,
    0x0d,
    0x00, 0x65, 0x00, 0x01, 0x0c, 0x0a, 0x00, 0x22, 0x54, 0x01, 0x05, 0x03, 0x05,
    0xa7, 0xcc, 0xa5, 0x6d,
    // tail
    0x00, 0x32, 0x32,
    0x01, 0x02, 0x6d, 0x31,
    0x01, 0x04, 0x63, 0x68, 0x72, 0x31, 0x89, 0x01, 0xe8, 0x07,
    0x01, 0x04, 0x41, 0x6c, 0x75, 0x59, 0x19, 0x0a,
    0x5e, 0xdd, 0x9b, 0x82, 0xe3, 0xa3, 0x82, 0x01, 0x4f, 0x5b, 0x88, 0x7e, 0x50, 0xd5, 0xa6, 0x10,
    0x01, 0x01, 0x07, 0x01, 0x00, 0x65, 0x00, 0x70,
    0x00, 0x00, 0x00, 0x00,
    0x7a, 0xa5, 0xbd, 0xfa,
    // footer
    0x1e, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x42, 0x50, 0x41, 0x46, 0x01,
];

const ALUY_MD5: [u8; 16] = [
    0x5e, 0xdd, 0x9b, 0x82, 0xe3, 0xa3, 0x82, 0x01, 0x4f, 0x5b, 0x88, 0x7e, 0x50, 0xd5, 0xa6, 0x10,
];

/// §7.1.5: `ACGTNNNNNNNNRYacgt`.
#[rustfmt::skip]
const SPEC_NUC_ENTRY: [u8; 60] = [
    0x05, 0x00, 0x00, 0x00,
    0x04, 0x00, 0x00, 0x00, 0x0c, 0x00, 0x00, 0x00, 0x0c, 0x00, 0x00, 0x00, 0x0e, 0x00, 0x00, 0x00,
    0x12, 0x00, 0x00, 0x00,
    0x04, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x00, 0x04, 0x00, 0x00, 0x00, 0x03, 0x00, 0x00, 0x00,
    0x08, 0x00, 0x00, 0x00,
    0x01, 0x00, 0x00, 0x00,
    0x0e, 0x00, 0x00, 0x00,
    0x04, 0x00, 0x00, 0x00,
    0x1b, 0x1b,
    0x9a, 0xf0,
];

/// Appendix A.5: the 17 stored bytes of the unit `ACG`.
#[rustfmt::skip]
const SPEC_ACG_ENTRY: [u8; 17] = [
    0x01, 0x00, 0x00, 0x00,
    0x03, 0x00, 0x00, 0x00,
    0x03, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00,
    0x18,
];

fn spec_one_record_file() -> TFile {
    TFile {
        names: vec!["m1".into()],
        queries: vec![TSeq {
            length: 1000,
            ..TSeq::new("chr1", kind::NUC | kind::HAS_LENGTH | kind::LENGTH_STATED)
        }],
        targets: vec![TSeq {
            md5: ALUY_MD5,
            ..TSeq::new("AluY", kind::NUC | kind::HAS_MD5).length(10)
        }],
        sort: 1,
        blocks: vec![TBlock::plain(vec![TRecord {
            q_start: 101,
            t_start: 1,
            score: Some(TScore::Int(42)),
            match0: 5,
            pairs: vec![(-2, 5)],
            ..Default::default()
        }])],
        ..Default::default()
    }
}

/// A small valid file used as the base of the error tests: two nucleotide queries, a
/// nucleotide target with a length, a circular target and a protein target.
fn base_file() -> TFile {
    TFile {
        names: vec!["m1".into(), "m2".into()],
        queries: vec![
            TSeq::new("chr1", kind::NUC).length(10_000),
            TSeq::new("chr2", kind::NUC),
            TSeq::new("prot1", kind::PROT),
            TSeq::new("unk1", 0),
        ],
        targets: vec![
            TSeq::new("AluY", kind::NUC).length(300),
            TSeq::new("(ACG)n", kind::NUC | kind::CIRCULAR).length(3),
            TSeq::new("protT", kind::PROT).length(100),
        ],
        tags: vec![
            ("call".into(), 0),
            ("weight".into(), 1),
            ("unit_source".into(), 2),
        ],
        blocks: vec![TBlock::plain(vec![simple_record()])],
        ..Default::default()
    }
}

fn simple_record() -> TRecord {
    TRecord {
        q_start: 10,
        t_start: 5,
        match0: 20,
        ..Default::default()
    }
}

fn file_with_record(record: TRecord) -> TFile {
    TFile {
        blocks: vec![TBlock::plain(vec![record])],
        ..base_file()
    }
}

fn record_error(record: TRecord) -> BPAFError {
    let mut r = open(file_with_record(record).build()).expect("tail should be valid");
    all_records(&mut r).expect_err("record should be rejected")
}

fn open_error(file: TFile) -> BPAFError {
    match open(file.build()) {
        Ok(_) => panic!("file should be rejected"),
        Err(e) => e,
    }
}

#[test]
fn spec_empty_file() -> anyhow::Result<()> {
    assert_eq!(TFile::default().build(), SPEC_EMPTY);

    let mut r = open(SPEC_EMPTY.to_vec())?;
    assert_eq!(r.header().version, 1);
    assert!(r.matrix_names().is_empty());
    assert!(r.target_entries().is_empty());
    assert!(r.query_entries().is_empty());
    assert!(r.block_index().is_empty());
    assert!(r.tag_dictionary().is_empty());
    assert!(r.metadata().is_empty());
    assert!(r.sections().is_empty());
    assert_eq!(r.origin(), &Origin::default());
    assert_eq!(r.sort_order(), SortOrder::Unsorted);
    assert_eq!(r.record_count(), 0);
    assert_eq!(all_records(&mut r)?.len(), 0);
    assert_eq!(r.read_full_target_entries().count(), 0);
    assert_eq!(r.read_full_query_entries().count(), 0);
    Ok(())
}

#[test]
fn spec_one_record() -> anyhow::Result<()> {
    // The test writer reproduces the specification's bytes, which validates it for later tests.
    assert_eq!(spec_one_record_file().build(), SPEC_ONE_RECORD);

    let mut r = open(SPEC_ONE_RECORD.to_vec())?;
    assert_eq!(r.matrix_names(), ["m1"]);
    assert_eq!(r.target_names().collect::<Vec<_>>(), ["chr1"]);
    assert_eq!(r.query_names().collect::<Vec<_>>(), ["AluY"]);

    let chr1 = &r.target_entries()[0];
    assert_eq!(chr1.alphabet, Alphabet::Nucleotide);
    assert_eq!(chr1.length, Some(1000));
    assert!(chr1.length_stated);
    assert!(!chr1.circular);
    assert_eq!(chr1.md5, None);
    assert_eq!(chr1.letters, None);

    let aluy = &r.query_entries()[0];
    assert_eq!(aluy.length, Some(10));
    assert!(!aluy.length_stated);
    assert_eq!(aluy.md5, Some(ALUY_MD5));

    assert_eq!(r.sort_order(), SortOrder::ByTarget);
    assert_eq!(
        r.block_index(),
        [BlockIndexEntry {
            offset: 7,
            n_records: 1,
            sort_info: Some(BlockSortInfo {
                first_idx: 0,
                first_start: 101,
                last_idx: 0,
                reach: 112
            })
        }]
    );

    let records = all_records(&mut r)?;
    assert_eq!(records.len(), 1);
    let rec = &records[0];
    // Aurora naming: BPAF query chr1 is the aurora target.
    assert_eq!(rec.record.target_id, 0);
    assert_eq!(rec.record.target_start, 101);
    assert_eq!(rec.record.target_length, 12);
    assert_eq!(rec.record.query_id, 0);
    assert_eq!(rec.record.query_start, 1);
    assert_eq!(rec.record.query_length, 10);
    assert_eq!(rec.record.matrix_id, 0);
    assert_eq!(rec.record.strand, Strand::Forward);
    assert_eq!(rec.record.score, Some(42.0));
    assert_eq!(rec.record.e_value, None);
    assert_eq!(rec.record.divergence, None);
    assert_eq!(rec.record.bit_score, None);
    assert!(!rec.record.query_wraparound);
    assert_eq!(rec.alphabets, AlignmentAlphabets::Nucleotide);
    assert!(rec.tags.is_empty());
    // Two chr1 bases have no AluY partner: a gap in the aurora query.
    assert_eq!(
        segments(rec),
        [
            CigarSegment::Aligned(5),
            CigarSegment::QueryGap(2),
            CigarSegment::Aligned(5)
        ]
    );
    // Same string form as the version 0 reader.
    assert_eq!(rec.record.to_string(), "0,0,1,10,101,12,0,+,42,,,");
    Ok(())
}

#[test]
fn spec_nucleotide_entry() {
    let entry = TSeq::new("x", kind::NUC);
    let stretches = decode_entry(
        &SequenceTableEntry {
            name: entry.name,
            alphabet: Alphabet::Nucleotide,
            circular: false,
            length: Some(18),
            length_stated: false,
            md5: None,
            letters: None,
        },
        false,
        &SPEC_NUC_ENTRY,
    )
    .unwrap();
    assert_eq!(
        stretches,
        [SequenceStretch {
            start: 1,
            sequence: b"ACGTNNNNNNNNRYacgt".to_vec()
        }]
    );
}

#[test]
fn spec_tandem_repeat() -> anyhow::Result<()> {
    let file = TFile {
        names: vec!["unknown.scoring_system".into()],
        queries: vec![TSeq::new("chr1", kind::NUC)],
        targets: vec![TSeq::new("(ACG)n", kind::NUC | kind::CIRCULAR)
            .length(3)
            .letters(SPEC_ACG_ENTRY.to_vec())],
        sort: 1,
        blocks: vec![TBlock::plain(vec![TRecord {
            q_start: 101,
            t_start: 2,
            match0: 5,
            pairs: vec![(-1, 2), (1, 2)],
            ..Default::default()
        }])],
        ..Default::default()
    };
    let bytes = file.build();

    // Record bytes and table entry as given in Appendix A.5.
    let record: &[u8] = &[
        0x0e, 0x00, 0x65, 0x00, 0x02, 0x0a, 0x0a, 0x00, 0x00, 0x02, 0x05, 0x01, 0x02, 0x02, 0x02,
    ];
    assert_eq!(&bytes[12..27], record);
    assert_eq!(&bytes[31..48], SPEC_ACG_ENTRY);
    let entry: &[u8] = &[
        0x06, 0x28, 0x41, 0x43, 0x47, 0x29, 0x6e, 0x2d, 0x03, 0x1f, 0x11,
    ];
    assert!(bytes.windows(entry.len()).any(|w| w == entry));

    let mut r = open(bytes)?;
    let unit = &r.query_entries()[0];
    assert!(unit.circular);
    assert_eq!(
        unit.letters,
        Some(LettersLocation {
            offset: 31,
            byte_len: 17,
            partial: false
        })
    );

    let records = all_records(&mut r)?;
    let rec = &records[0];
    assert!(rec.record.query_wraparound);
    assert_eq!(rec.record.query_start, 2);
    assert_eq!(rec.record.query_length, 10);
    assert_eq!(rec.record.target_start, 101);
    assert_eq!(rec.record.target_length, 10);
    assert_eq!(
        segments(rec),
        [
            CigarSegment::Aligned(5),
            CigarSegment::QueryGap(1),
            CigarSegment::Aligned(2),
            CigarSegment::TargetGap(1),
            CigarSegment::Aligned(2),
        ]
    );

    let seqs: Vec<StoredSequence> = r.read_full_query_entries().collect::<Result<_, _>>()?;
    assert_eq!(
        seqs,
        [StoredSequence {
            name: "(ACG)n".to_string(),
            alphabet: Alphabet::Nucleotide,
            circular: true,
            sequence_length: Some(3),
            sequence_id: 0,
            stretches: vec![SequenceStretch {
                start: 1,
                sequence: b"ACG".to_vec()
            }]
        }]
    );
    assert_eq!(r.read_full_target_entries().count(), 1);
    Ok(())
}

fn random_record(rng: &mut Xoshiro256PlusPlus, file: &TFile) -> TRecord {
    let qidx = rng.random_range(0..2u64);
    let tidx = rng.random_range(0..2u64);
    let match0 = rng.random_range(0..50u64);
    let pairs: Vec<(i64, u64)> = (0..rng.random_range(0..6))
        .map(|_| {
            let mut indel = rng.random_range(-10..10i64);
            if indel == 0 {
                indel = 1;
            }
            (indel, rng.random_range(0..40u64))
        })
        .collect();
    let mut record = TRecord {
        qidx,
        tidx,
        midx: rng.random_range(0..2u64),
        orient_c: rng.random_bool(0.5),
        match0,
        pairs,
        ..Default::default()
    };
    if record.spans().0 == 0 || record.spans().1 == 0 {
        record.match0 += 1;
    }
    let (q_len, t_len) = record.spans();
    record.q_start = rng.random_range(1..=10_000 - q_len);
    let target = &file.targets[tidx as usize];
    record.t_start = if target.kind & kind::CIRCULAR != 0 {
        rng.random_range(1..=target.length)
    } else {
        rng.random_range(1..=target.length - t_len + 1)
    };
    if rng.random_bool(0.5) {
        record.score = Some(if rng.random_bool(0.5) {
            TScore::Int(rng.random_range(-1000..100_000))
        } else {
            TScore::Float(rng.random_range(-10.0..1000.0f32))
        });
    }
    if rng.random_bool(0.5) {
        record.evalue = Some(rng.random_range(0.0..1.0f64));
    }
    if rng.random_bool(0.5) {
        record.divergence = Some(rng.random_range(0..u16::MAX));
    }
    if rng.random_bool(0.5) {
        record.bit_score = Some(rng.random_range(0.0..500.0f32));
    }
    for _ in 0..rng.random_range(0..3) {
        let n = rng.random_range(0..3u64);
        let value = match n {
            0 => TTag::Int(rng.random_range(i64::MIN..i64::MAX)),
            1 => TTag::Float(rng.random_range(-1.0..1.0f32)),
            _ => TTag::Text(format!("t{}", rng.random_range(0..1000))),
        };
        record.tags.push((n, value));
    }
    record
}

fn check_record(expected: &TRecord, actual: &BPAFRecordV1, file: &TFile) {
    let r = &actual.record;
    assert_eq!(r.target_id, expected.qidx);
    assert_eq!(r.target_start, expected.q_start);
    assert_eq!(r.target_length, expected.q_len());
    assert_eq!(r.query_id, expected.tidx);
    assert_eq!(r.query_start, expected.t_start);
    assert_eq!(r.query_length, expected.t_len());
    assert_eq!(r.matrix_id, expected.midx);
    assert_eq!(
        r.strand,
        if expected.orient_c {
            Strand::Reverse
        } else {
            Strand::Forward
        }
    );
    assert_eq!(
        r.score,
        expected.score.as_ref().map(|s| match s {
            TScore::Int(i) => *i as f32,
            TScore::Float(f) => *f,
        })
    );
    assert_eq!(r.e_value, expected.evalue);
    assert_eq!(r.divergence, expected.divergence);
    assert_eq!(r.bit_score, expected.bit_score);
    assert_eq!(
        r.query_wraparound,
        file.targets[expected.tidx as usize].kind & kind::CIRCULAR != 0
    );

    let mut cigar = vec![CigarSegment::Aligned(expected.match0)];
    for &(indel, m) in &expected.pairs {
        cigar.push(if indel > 0 {
            CigarSegment::TargetGap(indel as u64)
        } else {
            CigarSegment::QueryGap(indel.unsigned_abs())
        });
        cigar.push(CigarSegment::Aligned(m));
    }
    assert_eq!(segments(actual), cigar);

    let tags: Vec<RecordTag> = expected
        .tags
        .iter()
        .map(|(n, v)| RecordTag {
            tag_id: *n as usize,
            value: match v {
                TTag::Int(i) => TagValue::Integer(*i),
                TTag::Float(f) => TagValue::Float(*f),
                TTag::Text(s) => TagValue::Text(s.clone()),
            },
        })
        .collect();
    assert_eq!(actual.tags, tags);
}

#[test]
fn random_round_trip_all_codecs_and_deltas() -> anyhow::Result<()> {
    let mut rng = Xoshiro256PlusPlus::seed_from_u64(0xB9AF_0001);

    for sorted in [false, true] {
        let mut file = TFile {
            queries: vec![
                TSeq::new("chr1", kind::NUC).length(10_000),
                TSeq::new("chr2", kind::NUC),
            ],
            targets: vec![
                TSeq::new("AluY", kind::NUC).length(1000),
                TSeq::new("(ACGTT)n", kind::NUC | kind::CIRCULAR).length(5),
            ],
            ..base_file()
        };
        let mut records: Vec<TRecord> = (0..3000).map(|_| random_record(&mut rng, &file)).collect();
        if sorted {
            records.sort_by_key(|r| (r.qidx, r.q_start));
            file.sort = 1;
        }

        // Every combination of the delta bits, alternating codecs, varying block sizes.
        let mut remaining = &records[..];
        let mut i = 0u8;
        while !remaining.is_empty() {
            let n = rng.random_range(1..400).min(remaining.len());
            file.blocks.push(TBlock {
                codec: i % 2,
                delta: i % 16,
                records: remaining[..n].to_vec(),
            });
            remaining = &remaining[n..];
            i += 1;
        }
        file.blocks.remove(0); // Drop the base file's block.
        file.tail_codec = sorted as u8;

        let mut r = open(file.build())?;
        assert_eq!(r.record_count(), 3000);
        assert_eq!(
            r.sort_order(),
            if sorted {
                SortOrder::ByTarget
            } else {
                SortOrder::Unsorted
            }
        );
        let decoded = all_records(&mut r)?;
        assert_eq!(decoded.len(), records.len());
        for (e, a) in records.iter().zip(&decoded) {
            check_record(e, a, &file);
        }

        // Reading a range of blocks starts at the right record.
        let skip: u64 = r.block_index()[..2].iter().map(|b| b.n_records).sum();
        let block2: Vec<_> = r.read_block_records(2..3)?.collect::<Result<_, _>>()?;
        assert_eq!(block2.len() as u64, r.block_index()[2].n_records);
        check_record(&records[skip as usize], &block2[0], &file);
        assert!(r.read_block_records(0..1000).is_err());
    }
    Ok(())
}

#[test]
fn delta_wraps_modulo_2_64() -> anyhow::Result<()> {
    // A decreasing qidx and start within one delta block need negative differences.
    let records = vec![
        TRecord {
            qidx: 1,
            q_start: 500,
            t_start: 1,
            match0: 3,
            ..Default::default()
        },
        TRecord {
            qidx: 0,
            q_start: 9000,
            t_start: 200,
            match0: 3,
            ..Default::default()
        },
        TRecord {
            qidx: 0,
            q_start: 20,
            t_start: 1,
            match0: 3,
            ..Default::default()
        },
    ];
    let file = TFile {
        blocks: vec![TBlock {
            codec: 0,
            delta: 0x0F,
            records: records.clone(),
        }],
        ..base_file()
    };
    let mut r = open(file.build())?;
    let decoded = all_records(&mut r)?;
    for (e, a) in records.iter().zip(&decoded) {
        check_record(e, a, &file);
    }
    Ok(())
}

#[test]
fn stored_letters() -> anyhow::Result<()> {
    let chr1 = b"ACGTTGCAnnnnNNNNRYKMacgtacgtACGTACGTACGTWWWWacgtNA".to_vec();
    let file = TFile {
        queries: vec![
            TSeq::new("chr1", kind::NUC)
                .length(chr1.len() as u64)
                .letters(encode_nucleotides(&chr1)),
            TSeq::new("chr2", kind::NUC),
            // Stretches at 3..=6 and 11..=12 of a sequence of length 20.
            {
                let mut s = TSeq::new("chr3", kind::NUC | kind::PARTIAL)
                    .length(20)
                    .letters(encode_partial(
                        &[(2, 4), (4, 2)],
                        encode_nucleotides(b"ACgtNA"),
                    ));
                s.kind |= kind::LENGTH_STATED;
                s
            },
            TSeq::new("empty", kind::NUC)
                .length(0)
                .letters(encode_nucleotides(b"")),
        ],
        targets: vec![
            TSeq::new("protT", kind::PROT).letters(b"MKV*lw".to_vec()),
            TSeq::new("protP", kind::PROT | kind::PARTIAL)
                .letters(encode_partial(&[(0, 2), (10, 3)], b"MKLWV".to_vec())),
        ],
        ..Default::default()
    };
    let mut r = open(file.build())?;

    let targets: Vec<StoredSequence> = r.read_full_target_entries().collect::<Result<_, _>>()?;
    assert_eq!(targets.len(), 4);
    assert_eq!(targets[0].sequence_id, 0);
    assert_eq!(
        targets[0].stretches,
        [SequenceStretch {
            start: 1,
            sequence: chr1.clone()
        }]
    );
    assert_eq!(targets[2].sequence_id, 2);
    assert_eq!(
        targets[2].stretches,
        [
            SequenceStretch {
                start: 3,
                sequence: b"ACgt".to_vec()
            },
            SequenceStretch {
                start: 11,
                sequence: b"NA".to_vec()
            }
        ]
    );
    assert_eq!(targets[3].sequence_id, 3);
    assert_eq!(
        targets[3].stretches,
        [SequenceStretch {
            start: 1,
            sequence: vec![]
        }]
    );

    let queries: Vec<StoredSequence> = r.read_full_query_entries().collect::<Result<_, _>>()?;
    assert_eq!(queries[0].stretches[0].sequence, b"MKV*lw");
    assert_eq!(
        queries[1].stretches,
        [
            SequenceStretch {
                start: 1,
                sequence: b"MK".to_vec()
            },
            SequenceStretch {
                start: 13,
                sequence: b"LWV".to_vec()
            }
        ]
    );

    // Stretches land at the right coordinates in a sequence store.
    let index = Result::<SequenceStore, SequenceMismatchError>::from_iter(targets)
        .unwrap()
        .into_index();
    let found = index.find(2, 11, 12).unwrap();
    assert_eq!(found.0, 11);
    assert_eq!(found.1, b"NA");
    assert_eq!(index.find(0, 1, chr1.len()).unwrap().1, chr1);
    assert!(index.find(2, 6, 11).is_none());
    Ok(())
}

#[test]
fn random_nucleotide_letters() -> anyhow::Result<()> {
    let mut rng = Xoshiro256PlusPlus::seed_from_u64(77);
    let alphabet = b"ACGTACGTACGTACGTBDHKMNRSVWXYacgtn";
    let seqs: Vec<Vec<u8>> = (0..20)
        .map(|_| {
            let len = rng.random_range(0..2000);
            (0..len)
                .map(|_| alphabet[rng.random_range(0..alphabet.len())])
                .collect()
        })
        .collect();
    let file = TFile {
        queries: seqs
            .iter()
            .enumerate()
            .map(|(i, s)| {
                TSeq::new(&format!("s{i}"), kind::NUC)
                    .length(s.len() as u64)
                    .letters(encode_nucleotides(s))
            })
            .collect(),
        ..Default::default()
    };
    let mut r = open(file.build())?;
    let decoded: Vec<StoredSequence> = r.read_full_target_entries().collect::<Result<_, _>>()?;
    for (s, d) in seqs.iter().zip(&decoded) {
        assert_eq!(&d.stretches[0].sequence, s);
    }
    Ok(())
}

#[test]
fn nucleotide_protein_records() -> anyhow::Result<()> {
    // Nucleotide query (aurora target) against protein target: 3 residues = 9 nucleotides.
    let nuc_prot = TRecord {
        qidx: 0,
        tidx: 2,
        q_start: 1,
        t_start: 1,
        q_len: Some(9),
        t_len: Some(3),
        match0: 9,
        orient_c: true,
        ..Default::default()
    };
    let prot_nuc = TRecord {
        qidx: 2,
        tidx: 0,
        q_start: 1,
        t_start: 1,
        q_len: Some(2),
        t_len: Some(6),
        match0: 6,
        ..Default::default()
    };
    let prot_prot = TRecord {
        qidx: 2,
        tidx: 2,
        q_start: 1,
        t_start: 1,
        match0: 4,
        ..Default::default()
    };
    let file = TFile {
        blocks: vec![TBlock::plain(vec![
            nuc_prot.clone(),
            prot_nuc.clone(),
            prot_prot.clone(),
        ])],
        ..base_file()
    };
    let mut r = open(file.build())?;
    let recs = all_records(&mut r)?;
    assert_eq!(
        recs[0].alphabets,
        AlignmentAlphabets::NucleotideTargetProteinQuery
    );
    assert_eq!(recs[0].record.strand, Strand::Reverse);
    assert_eq!(recs[0].record.query_length, 3);
    assert_eq!(
        recs[1].alphabets,
        AlignmentAlphabets::ProteinTargetNucleotideQuery
    );
    assert_eq!(recs[2].alphabets, AlignmentAlphabets::Protein);

    // Lengths not scaled by 3 are rejected.
    assert!(matches!(
        record_error(TRecord {
            t_len: Some(9),
            ..nuc_prot
        }),
        BPAFError::InvalidRecord(0, _)
    ));
    // Protein/protein with ORIENT_C is rejected.
    assert!(matches!(
        record_error(TRecord {
            orient_c: true,
            ..prot_prot.clone()
        }),
        BPAFError::InvalidRecord(0, _)
    ));
    // Protein paired with an unknown alphabet is rejected.
    assert!(matches!(
        record_error(TRecord {
            qidx: 3,
            ..prot_prot
        }),
        BPAFError::InvalidRecord(0, _)
    ));
    Ok(())
}

#[test]
fn metadata_origin_sections_and_offset_start() -> anyhow::Result<()> {
    let mut origin = vec![0x07];
    string(&mut origin, "genome.fa");
    string(&mut origin, "dfam.embl");
    for v in [10, 2, 1, 0] {
        uleb(&mut origin, v);
    }
    let file = TFile {
        origin,
        meta: vec![
            ("program".into(), "test 1.0".into()),
            ("divergence".into(), "kimura".into()),
        ],
        sections: vec![(99, vec![1, 2, 3])],
        tail_codec: 1,
        ..base_file()
    };

    // The BPAF file starts part way into the stream: offsets are relative to its start.
    let mut bytes = b"some leading junk".to_vec();
    let start = bytes.len() as u64;
    bytes.extend(file.build());
    let mut cursor = Cursor::new(bytes);
    cursor.seek(SeekFrom::Start(start))?;
    let mut r = BPAFReaderV1::new(cursor)?;

    assert_eq!(
        r.origin(),
        &Origin {
            target_file: Some("genome.fa".into()),
            query_file: Some("dfam.embl".into()),
            row_check: Some(RowCheck {
                matched: 10,
                masked: 2,
                differed: 1,
                no_sequence: 0
            })
        }
    );
    assert_eq!(r.metadata()[1], ("divergence".into(), "kimura".into()));
    assert_eq!(
        r.sections(),
        [Section {
            id: 99,
            data: vec![1, 2, 3]
        }]
    );
    assert_eq!(r.tag_dictionary()[2].tag_type, TagType::Text);
    assert_eq!(r.read_records().count(), 1);
    Ok(())
}

#[test]
fn header_and_footer_errors() {
    let mut v0 = SPEC_EMPTY.to_vec();
    v0[5] = 0;
    assert!(matches!(
        open(v0).err().unwrap(),
        BPAFError::UnsupportedHeader(_)
    ));

    let mut magic = SPEC_EMPTY.to_vec();
    magic[0] = b'X';
    assert!(matches!(
        open(magic).err().unwrap(),
        BPAFError::InvalidHeader(_)
    ));

    let mut reserved = SPEC_EMPTY.to_vec();
    reserved[6] = 1;
    assert!(matches!(
        open(reserved).err().unwrap(),
        BPAFError::InvalidHeader(_)
    ));

    let truncated = SPEC_EMPTY[..SPEC_EMPTY.len() - 1].to_vec();
    assert!(matches!(
        open(truncated).err().unwrap(),
        BPAFError::InvalidFooter(_)
    ));

    assert!(open(SPEC_EMPTY[..10].to_vec()).is_err());

    let mut bad_tail_start = SPEC_EMPTY.to_vec();
    bad_tail_start[23] = 200;
    assert!(matches!(
        open(bad_tail_start).err().unwrap(),
        BPAFError::Malformed(_)
    ));
}

#[test]
fn checksum_errors() {
    // Corrupt the record body: the block CRC catches it.
    let mut block = SPEC_ONE_RECORD.to_vec();
    block[14] ^= 0x01;
    let mut r = open(block).unwrap();
    assert!(matches!(
        all_records(&mut r).unwrap_err(),
        BPAFError::ChecksumMismatch("block", _, _)
    ));

    // Corrupt a tail name.
    let mut tail = SPEC_ONE_RECORD.to_vec();
    tail[36] ^= 0x01;
    assert!(matches!(
        open(tail).err().unwrap(),
        BPAFError::ChecksumMismatch("tail", _, _)
    ));
}

#[test]
fn block_errors() {
    let with_block = |codec: u8, delta: u8| {
        let file = TFile {
            blocks: vec![TBlock {
                codec,
                delta,
                records: vec![simple_record()],
            }],
            ..base_file()
        };
        let mut r = open(file.build()).unwrap();
        all_records(&mut r)
    };
    assert!(matches!(
        with_block(2, 0).unwrap_err(),
        BPAFError::UnknownCodec("block", 2)
    ));
    assert!(matches!(
        with_block(0, 0x10).unwrap_err(),
        BPAFError::InvalidDelta(0, 0x10)
    ));
    assert!(with_block(1, 0x0F).is_ok());
}

#[test]
fn record_errors() {
    let rec = simple_record;

    assert!(matches!(
        record_error(TRecord {
            extra_flags: 0x80,
            ..rec()
        }),
        BPAFError::InvalidRecordFlags(0, 0x80)
    ));
    // SCORE_INT without HAS_SCORE (the writer adds no score bytes for extra flags).
    assert!(matches!(
        record_error(TRecord {
            extra_flags: 0x20,
            ..rec()
        }),
        BPAFError::InvalidRecord(0, _)
    ));
    // Gap list does not match the lengths.
    assert!(matches!(
        record_error(TRecord {
            q_len: Some(21),
            ..rec()
        }),
        BPAFError::InvalidRecord(0, _)
    ));
    // An indel of 0.
    assert!(matches!(
        record_error(TRecord {
            pairs: vec![(0, 3)],
            ..rec()
        }),
        BPAFError::InvalidRecord(0, _)
    ));
    // Index out of bounds.
    for r in [
        TRecord { qidx: 4, ..rec() },
        TRecord { tidx: 3, ..rec() },
        TRecord { midx: 2, ..rec() },
    ] {
        assert!(matches!(record_error(r), BPAFError::InvalidRecord(0, _)));
    }
    // Zero start.
    assert!(matches!(
        record_error(TRecord {
            t_start: 0,
            ..rec()
        }),
        BPAFError::InvalidRecord(0, _)
    ));
    // A non-circular target overrun (AluY has length 300).
    assert!(matches!(
        record_error(TRecord {
            t_start: 290,
            ..rec()
        }),
        BPAFError::InvalidRecord(0, _)
    ));
    // A circular target may be passed many times, but must start within its length.
    let mut r = open(
        file_with_record(TRecord {
            tidx: 1,
            t_start: 3,
            match0: 100,
            ..rec()
        })
        .build(),
    )
    .unwrap();
    assert!(all_records(&mut r).is_ok());
    assert!(matches!(
        record_error(TRecord {
            tidx: 1,
            t_start: 4,
            ..rec()
        }),
        BPAFError::InvalidRecord(0, _)
    ));
    // Tag number not in the dictionary.
    assert!(matches!(
        record_error(TRecord {
            tags: vec![(3, TTag::Int(1))],
            ..rec()
        }),
        BPAFError::InvalidRecord(0, _)
    ));
}

#[test]
fn iteration_stops_after_an_error() -> anyhow::Result<()> {
    let bad = TRecord {
        q_len: Some(1),
        ..simple_record()
    };
    let file = TFile {
        blocks: vec![
            TBlock::plain(vec![simple_record()]),
            TBlock::plain(vec![simple_record(), bad, simple_record()]),
            TBlock::plain(vec![simple_record()]),
        ],
        ..base_file()
    };
    let mut r = open(file.build())?;
    let mut iter = r.read_records();
    assert!(iter.next().unwrap().is_ok());
    assert!(iter.next().unwrap().is_ok());
    assert!(matches!(
        iter.next().unwrap(),
        Err(BPAFError::InvalidRecord(2, _))
    ));
    assert!(iter.next().is_none());
    Ok(())
}

#[test]
fn sequence_table_errors() {
    let with_query = |seq: TSeq| TFile {
        queries: vec![seq],
        blocks: vec![],
        ..base_file()
    };
    let with_target = |seq: TSeq| TFile {
        targets: vec![seq],
        blocks: vec![],
        ..base_file()
    };
    let cases = [
        with_query(TSeq::new("a", kind::NUC | kind::CIRCULAR).length(3)),
        with_query(TSeq::new("a", kind::NUC | kind::LENGTH_STATED)),
        with_query(TSeq::new("a", kind::NUC | kind::PARTIAL)),
        with_query(TSeq::new("a", 0x03)),
        with_query(TSeq::new("a", kind::NUC | 0x100)),
        with_target(TSeq::new("a", kind::NUC | kind::CIRCULAR)),
        TFile {
            queries: vec![TSeq::new("a", kind::NUC), TSeq::new("a", kind::NUC)],
            blocks: vec![],
            ..base_file()
        },
    ];
    for file in cases {
        assert!(matches!(
            open_error(file),
            BPAFError::InvalidSequenceEntry(..)
        ));
    }

    // The same name may be used in both tables.
    let shared = TFile {
        queries: vec![TSeq::new("a", kind::NUC)],
        targets: vec![TSeq::new("a", kind::NUC)],
        blocks: vec![],
        ..base_file()
    };
    assert!(open(shared.build()).is_ok());

    // Letters pointing into the block area or past the tail.
    for loc in [(7, 4), (20, 1_000_000)] {
        let mut seq = TSeq::new("a", kind::NUC).letters(vec![]);
        seq.letters_location = Some(loc);
        // Keep base_file's block so offset 7 lies inside it.
        let file = TFile {
            queries: vec![seq],
            ..base_file()
        };
        assert!(matches!(
            open_error(file),
            BPAFError::InvalidSequenceEntry("query", 0, _)
        ));
    }
}

#[test]
fn invalid_letters() -> anyhow::Result<()> {
    let read = |seq: TSeq| -> Result<Vec<StoredSequence>, BPAFError> {
        let file = TFile {
            queries: vec![seq],
            ..Default::default()
        };
        let mut r = open(file.build())?;
        r.read_full_target_entries().collect()
    };
    let nuc = |entry: Vec<u8>| TSeq::new("s", kind::NUC).letters(entry);

    assert!(read(nuc(SPEC_NUC_ENTRY.to_vec())).is_ok());
    // Length differs from the table.
    assert!(matches!(
        read(nuc(SPEC_NUC_ENTRY.to_vec()).length(17)),
        Err(BPAFError::InvalidLetters(..))
    ));
    // Truncated and padded entries.
    let mut bad: Vec<Vec<u8>> = vec![
        SPEC_NUC_ENTRY[..59].to_vec(),
        [&SPEC_NUC_ENTRY[..], &[0]].concat(),
        SPEC_NUC_ENTRY[..3].to_vec(),
    ];
    // A run storing more letters than its length (run 1: data end 1 -> 9).
    let mut too_many = SPEC_NUC_ENTRY.to_vec();
    too_many[28] = 9;
    bad.push(too_many);
    // A mask past the sequence end (start 14 -> 15).
    let mut mask = SPEC_NUC_ENTRY.to_vec();
    mask[48] = 15;
    bad.push(mask);
    // A run count far larger than the entry.
    let mut count = SPEC_NUC_ENTRY.to_vec();
    count[3] = 0x7F;
    bad.push(count);
    for entry in bad {
        assert!(matches!(
            read(nuc(entry)),
            Err(BPAFError::InvalidLetters(..))
        ));
    }

    // Protein letters must be letters or '*'.
    assert!(matches!(
        read(TSeq::new("p", kind::PROT).letters(b"MK-V".to_vec())),
        Err(BPAFError::InvalidLetters(..))
    ));
    // Stretch total differs from the stored letters, and a stretch past the length.
    assert!(matches!(
        read(
            TSeq::new("p", kind::PROT | kind::PARTIAL)
                .letters(encode_partial(&[(0, 2)], b"MKV".to_vec()))
        ),
        Err(BPAFError::InvalidLetters(..))
    ));
    assert!(matches!(
        read(
            TSeq::new("p", kind::PROT | kind::PARTIAL)
                .length(5)
                .letters(encode_partial(&[(4, 2)], b"MK".to_vec()))
        ),
        Err(BPAFError::InvalidLetters(..))
    ));
    Ok(())
}

#[test]
fn tail_errors() {
    let malformed = |file: TFile| matches!(open_error(file), BPAFError::Malformed(_));

    assert!(malformed(TFile {
        sort: 3,
        ..base_file()
    }));
    assert!(malformed(TFile {
        tags: vec![("x".into(), 3)],
        ..base_file()
    }));
    assert!(malformed(TFile {
        tags: vec![("x".into(), 0), ("x".into(), 1)],
        ..base_file()
    }));
    assert!(malformed(TFile {
        origin: vec![0x08],
        ..base_file()
    }));
    assert!(malformed(TFile {
        meta: vec![("k".into(), "1".into()), ("k".into(), "2".into())],
        ..base_file()
    }));
    assert!(malformed(TFile {
        sections: vec![(5, vec![]), (5, vec![])],
        ..base_file()
    }));
    assert!(malformed(TFile {
        tail_extra: vec![0],
        ..base_file()
    }));
    assert!(matches!(
        open_error(TFile {
            tail_codec: 7,
            ..base_file()
        }),
        BPAFError::UnknownCodec("tail", 7)
    ));
}
