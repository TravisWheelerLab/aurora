use itertools::Itertools;

use crate::{
    alignment::Alignment,
    alphabet::{GAP_EXTEND_DIGITAL, GAP_OPEN_DIGITAL},
    matrix::Matrix,
    segments::unique_merging_iterator,
};

fn iterate_match_lengths<'a>(
    rows_by_col: &'a [Vec<usize>],
    alignments: &'a [Alignment],
    retain_for: usize,
) -> impl Iterator<Item = (Vec<usize>, Vec<usize>)> + 'a {
    let mut alignment_iterators = alignments
        .iter()
        .map(|v| {
            let mut prior_tgt_gap = 0;

            v.query_aligned_sequence()
                .zip(v.target_aligned_sequence())
                .filter_map(move |(q, t)| {
                    if matches!(t, GAP_EXTEND_DIGITAL | GAP_OPEN_DIGITAL) {
                        prior_tgt_gap += 1;
                        None
                    } else {
                        let val = (prior_tgt_gap, q);
                        prior_tgt_gap = 0;
                        Some(val)
                    }
                })
        })
        .collect_vec();

    let mut prior_suffix_lengths = vec![0; alignments.len()];
    let mut valid_rows = Vec::new();

    let mut prior_row_sorted_index = vec![None; alignments.len()];
    let mut prior_row_last_seen = vec![0; alignments.len()];

    let mut next_char = vec![None; alignments.len()];

    (0..rows_by_col.len()).map(move |col_idx| {
        let mut next_valid_rows = unique_merging_iterator(
            valid_rows
                .iter()
                .copied()
                .filter(|&r| prior_row_last_seen[r] + retain_for >= col_idx),
            rows_by_col[col_idx]
                .iter()
                .skip(1)
                .map(|&v| v - 1)
                .filter(|&v| v < alignments.len()),
        )
        .collect_vec();

        valid_rows.clear();
        valid_rows.extend(next_valid_rows.iter().copied());

        let mut next_id = valid_rows.len();

        for &ali_idx in next_valid_rows.iter() {
            next_char[ali_idx] = alignment_iterators[ali_idx].next();
        }

        for &row_idx in rows_by_col[col_idx].iter().skip(1) {
            let ali_idx = row_idx - 1;
            if ali_idx > alignments.len() {
                continue;
            }
            prior_row_last_seen[ali_idx] = col_idx;
            if prior_row_sorted_index[ali_idx].is_none() {
                prior_row_sorted_index[ali_idx] = Some(next_id);
                next_id += 1;
            }
        }

        next_valid_rows.sort_by_key(|&row| (next_char[row], prior_row_sorted_index[row]));

        let prior_row_count = valid_rows.len();

        let new_suffix_lengths = next_valid_rows
            .iter()
            .zip(next_valid_rows.iter().skip(1))
            .map(
                |(&r1, &r2)| match (prior_row_sorted_index[r1], prior_row_sorted_index[r2]) {
                    (Some(sort_idx1), Some(sort_idx2)) => {
                        if sort_idx1 >= prior_row_count || sort_idx2 >= prior_row_count || r1 >= r2
                        {
                            (next_char[r1] == next_char[r2]) as usize
                        } else {
                            if next_char[r1] == next_char[r2] {
                                prior_suffix_lengths[sort_idx1..sort_idx2]
                                    .iter()
                                    .copied()
                                    .min()
                                    .unwrap_or(0)
                                    + 1
                            } else {
                                0
                            }
                        }
                    }
                    _ => (next_char[r1] == next_char[r2]) as usize,
                },
            )
            .collect_vec();

        prior_suffix_lengths[0..new_suffix_lengths.len()].copy_from_slice(&new_suffix_lengths);
        for (i, &row) in next_valid_rows.iter().enumerate() {
            prior_row_sorted_index[row] = Some(i);
        }

        println!("{:?}->{:?}", next_valid_rows, new_suffix_lengths);
        (next_valid_rows, new_suffix_lengths)
    })
}

fn windowed_weights<'a>(
    rows_by_col: &'a [Vec<usize>],
    alignments: &'a [Alignment],
    window_size: usize,
) -> impl Iterator<Item = Vec<usize>> + 'a {
    let half_window = (window_size - 1) / 2;

    let mut iter = iterate_match_lengths(rows_by_col, alignments, half_window);
    let mut prior_value = None;
    let mut prior_end = 0;

    let mut row_ids = vec![0; alignments.len()];

    (0..rows_by_col.len()).map(move |i| {
        let window_start = i.saturating_sub(half_window);
        let window_end = i.saturating_add(half_window).min(rows_by_col.len());
        let window_length = window_end - window_start;

        let skip_count = window_end - prior_end;
        for _ in 0..skip_count {
            prior_value = iter.next()
        }
        prior_end = window_end;

        for &row_idx in rows_by_col[i].iter().skip(1) {
            let ali_idx = row_idx - 1;
            if ali_idx < row_ids.len() {
                row_ids[ali_idx] = 0;
            }
        }

        if let Some((ordered_rows, suffix_lengths)) = prior_value.as_ref() {
            let mut counts = vec![1];

            if let Some(&row) = ordered_rows.first() {
                row_ids[row] = counts.len();
                counts.push(1);
            }

            for (&r2, &suffix_len) in ordered_rows.iter().skip(1).zip(suffix_lengths.iter()) {
                if suffix_len >= window_length {
                    row_ids[r2] = counts.len() - 1;
                } else {
                    row_ids[r2] = counts.len();
                    counts.push(1);
                }
            }

            let final_counts = rows_by_col[i]
                .iter()
                .map(|&row_idx| {
                    if row_idx == 0 {
                        return counts[0];
                    } else if row_idx <= row_ids.len() {
                        let ali_idx = row_idx - 1;
                        if row_ids[ali_idx] == 0 {
                            panic!("Should never happen!");
                        }
                        if counts[row_ids[ali_idx]] > 0 {
                            counts[row_ids[ali_idx]] -= 1;
                            1
                        } else {
                            0
                        }
                    } else {
                        1
                    }
                })
                .collect_vec();

            println!("{:?}", final_counts);

            final_counts
        } else {
            vec![1]
        }
    })
}

/// Convert a matrix of alignment scores to a matrix of confidences by normalizing each row's scores to add to 1.
pub fn confidence(matrix: &mut Matrix<f64>, alignments: &[Alignment], window_size: usize) {
    /*for (col_idx, row_counts) in
        windowed_weights(&matrix.def.active_rows_by_col, alignments, window_size).enumerate()
    {
        let mut col_total = 0.0;

        for (score, weight) in matrix.col_slice_mut(col_idx).iter_mut().zip(row_counts) {
            *score = (weight.max(1) as f64) * (*score).exp2();
            col_total += (weight as f64) * *score;
        }

        for score in matrix.col_slice_mut(col_idx).iter_mut() {
            *score /= col_total;
            debug_assert!(!score.is_nan());
        }
    }*/
    for col_idx in 0..matrix.num_cols() {
        let mut col_total = 0.0;

        for score in matrix.col_slice_mut(col_idx).iter_mut() {
            *score = (*score).exp2();
            col_total = f64::max(col_total, *score);
        }

        for score in matrix.col_slice_mut(col_idx).iter_mut() {
            *score /= col_total;
            debug_assert!(!score.is_nan());
        }
    }
}
