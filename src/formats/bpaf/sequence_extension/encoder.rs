use core::num::TryFromIntError;
use std::{fmt::Debug, io::Write};

use super::format_alphabet::encoding::UTF8_TO_DIGITAL_NUCLEOTIDE;
use crate::formats::bpaf::data::BPAFError;

#[derive(Debug)]
struct RingQueue<T: Default + Copy> {
    data: Vec<T>,
    end: usize,
    length: usize,
}

#[derive(Debug)]
struct RingIter<'a, T: Default + Copy> {
    inner_queue: &'a RingQueue<T>,
    start: usize,
    end: usize,
}

impl<T: Default + Copy> RingQueue<T> {
    pub fn new(max_size: usize) -> Self {
        Self {
            data: vec![T::default(); max_size],
            end: 0,
            length: 0,
        }
    }

    pub fn len(&self) -> usize {
        self.length
    }

    fn start(&self) -> usize {
        (self.end + (self.data.len() - self.length)) % self.data.len()
    }

    fn index_of(&self, i: usize) -> usize {
        return (self.start() + i) % self.data.len();
    }

    pub fn get(&self, i: usize) -> Option<T> {
        if i < self.len() {
            Some(self.data[self.index_of(i)])
        } else {
            None
        }
    }

    pub fn push(&mut self, item: T) -> Option<T> {
        let popped_val = if self.length == self.data.len() {
            Some(self.data[self.start()])
        } else {
            None
        };
        self.data[self.end] = item;
        self.end = (self.end + 1) % self.data.len();
        self.length = (self.length + 1).min(self.data.len());
        popped_val
    }

    #[allow(dead_code)]
    pub fn max_len(&self) -> usize {
        self.data.len()
    }

    pub fn pop(&mut self) -> Option<T> {
        if self.length == 0 {
            return None;
        }

        let start = self.start();
        let val = self.data[start];
        self.length -= 1;
        Some(val)
    }

    #[allow(dead_code)]
    pub fn peek(&self) -> Option<T> {
        if self.length == 0 {
            None
        } else {
            Some(self.data[self.start()])
        }
    }

    #[allow(dead_code)]
    pub fn iter(&self) -> RingIter<'_, T> {
        RingIter {
            inner_queue: &self,
            start: 0,
            end: self.len(),
        }
    }

    pub fn iter_consume(&mut self) -> impl Iterator<Item = T> + '_ {
        (0..self.len()).map(|_| self.pop().unwrap())
    }
}

impl<T: Default + Copy> Iterator for RingIter<'_, T> {
    type Item = T;

    fn next(&mut self) -> Option<Self::Item> {
        let q = self.inner_queue;
        if self.start < self.end {
            let value = q.data[q.index_of(self.start)];
            self.start += 1;
            Some(value)
        } else {
            None
        }
    }
}

impl<T: Default + Copy> DoubleEndedIterator for RingIter<'_, T> {
    fn next_back(&mut self) -> Option<T> {
        let q = self.inner_queue;
        if self.end > self.start {
            let value = q.data[q.index_of(self.end - 1)];
            self.end -= 1;
            Some(value)
        } else {
            None
        }
    }
}

struct RepeatIter<
    T: Iterator<Item = Result<V, E>>,
    V: Eq + Copy + Default,
    E,
    F: Fn(usize) -> usize,
> {
    minimum_length: F,
    repeat_lengths: Vec<usize>,
    queue: RingQueue<V>,
    inner_iter: T,
    prior_repeat: Option<(Vec<V>, usize)>,
}

impl<T: Iterator<Item = Result<V, E>>, V: Eq + Copy + Default, E, F: Fn(usize) -> usize>
    RepeatIter<T, V, E, F>
{
    pub fn new(iterator: T, max_repeat_size: usize, min_repeat_length: F) -> Self {
        Self {
            minimum_length: min_repeat_length,
            repeat_lengths: vec![0; max_repeat_size],
            queue: RingQueue::new(max_repeat_size),
            inner_iter: iterator,
            prior_repeat: None,
        }
    }
}

fn find_next_repeat<V: Default + Copy + Eq, E>(
    iter: &mut impl Iterator<Item = Result<V, E>>,
    ring_buf: &mut RingQueue<V>,
    repeat_lengths: &mut Vec<usize>,
    min_repeat_size: &impl Fn(usize) -> usize,
) -> Result<(Vec<V>, Vec<V>, usize), E> {
    let mut max_repeat_length = 0;
    let mut max_repeat_period = 0;
    let mut prior_chars = Vec::new();
    repeat_lengths.fill(0);

    loop {
        match iter.next() {
            Some(Ok(char)) => {
                for i in (0..ring_buf.max_len()).rev() {
                    let c = ring_buf
                        .len()
                        .checked_sub(i + 1)
                        .map(|idx| ring_buf.get(idx))
                        .flatten();
                    if Some(char) != c {
                        repeat_lengths[i] = (i + 1).min(ring_buf.len() + 1);
                    } else {
                        repeat_lengths[i] += 1;
                    }
                }

                let mut iter_max_val = 0;

                for (pos, rep_length) in repeat_lengths.iter().copied().enumerate() {
                    if rep_length > iter_max_val {
                        iter_max_val = rep_length;
                    }

                    if rep_length > min_repeat_size(pos + 1)
                        && (rep_length > max_repeat_length
                            || (rep_length == min_repeat_size(pos + 1) && pos < max_repeat_period))
                    {
                        max_repeat_length = rep_length;
                        max_repeat_period = pos;
                    }
                }

                if max_repeat_length > min_repeat_size(max_repeat_period + 1)
                    && max_repeat_length > iter_max_val
                {
                    // Reached end of long enough repeat, flush buffer except for last char and break...
                    prior_chars.extend(ring_buf.iter_consume());
                    ring_buf.push(char);
                    break;
                }

                prior_chars.extend(ring_buf.push(char));
            }
            None => {
                // Reached end of iterator, consume the rest of buffer, and break...
                prior_chars.extend(ring_buf.iter_consume());
                break;
            }
            Some(Err(err)) => return Err(err),
        }
    }

    // At end of iterator and repeat is too short, set to 0...
    if max_repeat_length < min_repeat_size(max_repeat_period + 1) {
        max_repeat_length = 0;
        max_repeat_period = 0;
    }

    let split_point = prior_chars.len() - max_repeat_length;
    let mut repeat_chars = prior_chars.split_off(split_point);
    repeat_chars.truncate(max_repeat_period + 1);

    Ok((prior_chars, repeat_chars, max_repeat_length))
}

impl<
        T: Iterator<Item = Result<V, E>>,
        V: Eq + Copy + Default + Debug,
        E,
        F: Fn(usize) -> usize,
    > Iterator for RepeatIter<T, V, E, F>
{
    type Item = Result<(Vec<V>, usize), E>;

    fn next(&mut self) -> Option<Self::Item> {
        if let Some(prior_rep) = self.prior_repeat.take() {
            if prior_rep.0.len() > 0 {
                return Some(Ok(prior_rep));
            }
        }

        match find_next_repeat(
            &mut self.inner_iter,
            &mut self.queue,
            &mut self.repeat_lengths,
            &self.minimum_length,
        ) {
            Ok((prior_chars, next_repeat, next_repeat_length)) => {
                if prior_chars.len() > 0 {
                    self.prior_repeat = Some((next_repeat, next_repeat_length));
                    let p_len = prior_chars.len();
                    Some(Ok((prior_chars, p_len)))
                } else {
                    if next_repeat.len() > 0 {
                        Some(Ok((next_repeat, next_repeat_length)))
                    } else {
                        None
                    }
                }
            }
            Err(val) => Some(Err(val)),
        }
    }
}

fn write_32bit_array<T: Copy + TryInto<u32, Error = TryFromIntError>>(
    arr: &[T],
    dest: &mut impl Write,
) -> Result<(), BPAFError> {
    let mut converted: Vec<u8> = Vec::with_capacity(arr.len() * 4);

    for &elem in arr.iter() {
        converted.extend(elem.try_into()?.to_le_bytes());
    }

    dest.write_all(&converted)?;

    Ok(())
}

pub fn encode_sequence(
    data: impl Iterator<Item = u8>,
    mut dest: &mut impl Write,
) -> Result<(), BPAFError> {
    let mut masked_starts = Vec::new();
    let mut masked_lengths = Vec::new();

    let iter = RepeatIter::new(
        data.enumerate().map(|(i, b)| {
            if masked_starts.len() == masked_lengths.len() && b.is_ascii_lowercase() {
                masked_starts.push(i);
            } else if masked_starts.len() > masked_lengths.len() && b.is_ascii_uppercase() {
                masked_lengths.push(i - masked_starts.last().copied().unwrap_or(0));
            }
            UTF8_TO_DIGITAL_NUCLEOTIDE
                .get(&b)
                .copied()
                .ok_or(BPAFError::InvalidNucleotideCode(b as char))
        }),
        16,
        |p| 2 * p + 32,
    );

    let mut dna_runs = Vec::new();
    let mut data_runs = Vec::new();
    let mut two_bit_data: Vec<u8> = Vec::new();
    let mut four_bit_data: Vec<u8> = Vec::new();

    let mut write_run = |seg_rep: &[u8], seg_length: usize, is_four_bit: bool| {
        if dna_runs.len() % 2 == 0 {
            if is_four_bit {
                // Append 0-length run
                dna_runs.push(dna_runs.last().copied().unwrap_or(0));
                data_runs.push(two_bit_data.len());
                // Append 4-bit entry...
                dna_runs.push(dna_runs.last().copied().unwrap_or(0) + seg_length);
                data_runs.push(four_bit_data.len() + seg_rep.len());
                four_bit_data.extend(seg_rep);
            } else {
                // Append 2-bit entry...
                dna_runs.push(dna_runs.last().copied().unwrap_or(0) + seg_length);
                data_runs.push(two_bit_data.len() + seg_rep.len());
                two_bit_data.extend(seg_rep);
            }
        } else {
            // Special case... If 2-bit and over 16 characters, do not encode 4-bit as that wastes 2x the space...
            if !is_four_bit && seg_rep.len() > 16 {
                // Append 0-length run
                dna_runs.push(dna_runs.last().copied().unwrap_or(0));
                data_runs.push(four_bit_data.len());
                // Append 2-bit entry...
                dna_runs.push(dna_runs.last().copied().unwrap_or(0) + seg_length);
                data_runs.push(two_bit_data.len() + seg_rep.len());
                two_bit_data.extend(seg_rep);
            } else {
                // Append 4-bit sequence...
                dna_runs.push(dna_runs.last().copied().unwrap_or(0) + seg_length);
                data_runs.push(four_bit_data.len() + seg_rep.len());
                four_bit_data.extend(seg_rep);
            }
        }
    };

    for rep in iter {
        let (repeat_seq, length) = rep?;

        // Non-repeat...
        if repeat_seq.len() == length {
            let char_switch_limit = 64;
            let mut four_bit_runs: Vec<(usize, usize)> = Vec::new();

            for i in 0..repeat_seq.len() {
                let is_four_bit = repeat_seq[i] > 0b11;
                if is_four_bit {
                    let (last_start, last_end) = four_bit_runs.last().copied().unwrap_or((0, 1));

                    if i - (last_end - 1) < char_switch_limit {
                        four_bit_runs.pop();
                        four_bit_runs.push((last_start, i + 1));
                    } else {
                        four_bit_runs.push((i, i + 1));
                    }
                }
            }

            if let Some(run) = four_bit_runs.last_mut() {
                if repeat_seq.len() - run.1 < char_switch_limit {
                    run.1 = repeat_seq.len();
                }
            }

            let mut prior_end = 0;

            for (start, end) in four_bit_runs.iter().copied() {
                if prior_end < start {
                    write_run(&repeat_seq[prior_end..start], start - prior_end, false);
                }
                write_run(&repeat_seq[start..end], end - start, true);
                prior_end = end;
            }

            if prior_end < repeat_seq.len() {
                write_run(
                    &repeat_seq[prior_end..repeat_seq.len()],
                    repeat_seq.len() - prior_end,
                    false,
                );
            }
        } else {
            let has_4bit = repeat_seq.iter().any(|&b| b > 0b11);
            write_run(&repeat_seq, length, has_4bit);
        };
    }

    if masked_starts.len() > masked_lengths.len() {
        masked_lengths.push(
            dna_runs.last().copied().unwrap_or(0) - masked_starts.last().copied().unwrap_or(0),
        );
    }

    dest.write_all(&u32::try_from(dna_runs.len())?.to_le_bytes())?;
    write_32bit_array(&dna_runs, &mut dest)?;
    write_32bit_array(&data_runs, &mut dest)?;

    dest.write_all(&u32::try_from(masked_starts.len())?.to_le_bytes())?;
    write_32bit_array(&masked_starts, &mut dest)?;
    write_32bit_array(&masked_lengths, &mut dest)?;

    dest.write_all(
        &two_bit_data
            .chunks(4)
            .map(|c| {
                let mut bit = 0;

                for (i, &v) in c.iter().enumerate() {
                    bit |= (v & 0b11) << (6 - i * 2)
                }

                bit
            })
            .collect::<Vec<u8>>(),
    )?;

    dest.write_all(
        &four_bit_data
            .chunks(2)
            .map(|c| {
                let mut bit = 0;

                for (i, &v) in c.iter().enumerate() {
                    bit |= (v & 0b1111) << (4 - i * 4)
                }

                bit
            })
            .collect::<Vec<u8>>(),
    )?;

    Ok(())
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn ring_buffer_test() {
        let vec: Vec<usize> = (0..30).collect();
        let mut buf: RingQueue<usize> = RingQueue::new(20);

        for &item in vec.iter().take(5) {
            buf.push(item);
        }

        assert_eq!(buf.peek(), Some(0));
        assert_eq!(buf.len(), 5);
        assert!(buf.iter().eq(0..5));
        assert_eq!(buf.get(0), Some(0));
        assert_eq!(buf.get(4), Some(4));
        assert_eq!(buf.get(20), None);
        assert!(buf.iter().rev().eq((0..5).rev()));
        assert_eq!(buf.push(5), None);

        assert_eq!(buf.pop(), Some(0));
        assert!(buf.len() == 5);
        assert!(buf.iter().eq(1..6));
        assert!(buf.iter().rev().eq((1..6).rev()));
        assert!(buf.iter_consume().eq(1..6));
        assert_eq!(buf.iter().count(), 0);
        assert!(buf.len() == 0);

        for &item in vec.iter() {
            buf.push(item);
        }

        assert!(buf.len() == 20);
        assert!(buf.iter().eq(10..30));
        assert_eq!(buf.push(30), Some(10));
        assert!(buf.iter().eq(11..31));
    }

    #[test]
    fn test_repeat_iterator() -> Result<(), ()> {
        let strings = [
            "AAAAAAAAAAABABABABABABCABCABCABCLGFDSAT",
            "GLDBDLSAAAAAAAAAAABABABABABABCABCABCABCLGFDSAT",
            "AAAAAAAAAAABABABABABABCABCABCABC",
        ];

        let expected_results = [
            vec![
                (vec!['A'], 11),
                (vec!['B', 'A'], 11),
                (vec!['C', 'A', 'B'], 10),
                ("LGFDSAT".chars().collect(), 7),
            ],
            vec![
                ("GLDBDLS".chars().collect(), 7),
                (vec!['A'], 11),
                (vec!['B', 'A'], 11),
                (vec!['C', 'A', 'B'], 10),
                ("LGFDSAT".chars().collect(), 7),
            ],
            vec![
                (vec!['A'], 11),
                (vec!['B', 'A'], 11),
                (vec!['C', 'A', 'B'], 10),
            ],
        ];

        for (string, expected_result) in strings.iter().zip(expected_results.iter()) {
            for (rep, expected) in
                RepeatIter::new(string.chars().map(|v| Ok::<char, ()>(v)), 5, |_| 6)
                    .zip(expected_result.iter())
            {
                let (pattern, length) = rep?;
                assert_eq!(pattern, expected.0);
                assert_eq!(length, expected.1);
            }
        }

        Ok(())
    }

    #[test]
    fn basic_encoder_test() -> Result<(), BPAFError> {
        let seq = "NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNATCGatcgNNNNNNNNNNN";
        let expected_result = [
            4, 0, 0, 0, 0, 0, 0, 0, 76, 0, 0, 0, 76, 0, 0, 0, 95, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0,
            0, 0, 0, 0, 20, 0, 0, 0, 1, 0, 0, 0, 80, 0, 0, 0, 4, 0, 0, 0, 144, 49, 32, 49, 41, 153,
            153, 153, 153, 153,
        ];
        let mut fake_file = Vec::new();

        encode_sequence(seq.bytes(), &mut fake_file)?;
        assert_eq!(fake_file, expected_result);
        eprintln!("{:#?}", fake_file);

        Ok(())
    }
}
