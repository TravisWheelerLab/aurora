use itertools::Itertools;

use crate::{
    alignment::Alignment,
    alphabet::{GAP_EXTEND_DIGITAL, GAP_OPEN_DIGITAL},
    matrix::Matrix,
};

fn iterate_match_lengths<'a>(
    rows_by_col: &'a [Vec<usize>],
    alignments: &'a [Alignment],
) -> impl Iterator<Item = Vec<usize>> + 'a {
    let mut alignment_iterators = alignments
        .iter()
        .map(|v| {
            v.query_aligned_sequence()
                .zip(v.target_aligned_sequence())
                .filter_map(|(q, t)| {
                    if matches!(t, GAP_EXTEND_DIGITAL | GAP_OPEN_DIGITAL) {
                        None
                    } else {
                        Some(q)
                    }
                })
        })
        .collect_vec();

    let mut prior_suffix_lengths = vec![0; alignments.len()];
    let mut prior_sorted_indexes = vec![None; alignments.len()];
    let mut prior_row_count = 0;
    let mut next_char = vec![None; alignments.len()];

    (0..rows_by_col.len()).map(move |col_idx| {
        let mut next_id = prior_row_count;

        for &row_idx in rows_by_col[col_idx].iter().skip(1) {
            let ali_idx = row_idx - 1;
            next_char[ali_idx] = alignment_iterators[ali_idx].next();
            if prior_sorted_indexes[ali_idx].is_none() {
                prior_sorted_indexes[ali_idx] = Some(next_id);
                next_id += 1;
            }
        }

        let rows_sorted = rows_by_col[col_idx]
            .iter()
            .skip(1)
            .map(|v| v - 1)
            .sorted_by_key(|&row| (next_char[row], prior_sorted_indexes[row]))
            .collect_vec();

        let new_suffix_lengths = rows_sorted
            .iter()
            .zip(rows_sorted.iter().skip(1))
            .map(
                |(&r1, &r2)| match (prior_sorted_indexes[r1], prior_sorted_indexes[r2]) {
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
        for (i, &row) in rows_sorted.iter().enumerate() {
            prior_sorted_indexes[row] = Some(i);
        }
        prior_row_count = rows_by_col[col_idx].len();

        rows_sorted
    })
}

fn windowed_weights<'a>(
    rows_by_col: &'a [Vec<usize>],
    alignments: &'a [Alignment],
    window_size: usize,
) -> impl Iterator<Item = Vec<usize>> + 'a {
    let half_window = (window_size - 1) / 2;
    let skip_to = window_size.min(rows_by_col.len().saturating_sub(1));

    
    iterate_match_lengths(rows_by_col, alignments).sk
}

/// Convert a matrix of alignment scores to a matrix of confidences by normalizing each row's scores to add to 1.
pub fn confidence(matrix: &mut Matrix<f64>, alignments: &[Alignment], window_size: usize) {
    for col_idx in 0..matrix.num_cols() {
        let mut col_total = 0.0;

        for score in matrix.col_slice_mut(col_idx).iter_mut() {
            *score = (*score).exp2();
            col_total += *score;
        }

        for score in matrix.col_slice_mut(col_idx).iter_mut() {
            *score /= col_total;
            debug_assert!(!score.is_nan());
        }
    }
}
