mod alignment;
mod alphabet;
mod annotation;
mod assembly;
mod balanced_tree;
mod chunks;
mod confidence;
mod history_tracing;
mod join_estimation;
mod matrix;
mod uleb;

// Keeping around for enhanced parameter estimation work...
#[allow(dead_code)]
mod p2estimator;

mod pipeline;
mod score_params;
mod segment_groups;
mod segments;
mod sequence_store;
mod statistics;
mod substitution_matrix;
mod support;

// Note: This will be used for components/archetectures additions soon...
#[allow(dead_code)]
mod union_find;

mod formats;
mod trace_statistics;
mod util;
mod viterbi;
mod viz;
mod windowed_scores;

use core::ops::RangeBounds;
use std::{
    fmt::Debug,
    fs::File,
    io::{BufWriter, Write},
    ops::Bound,
    path::PathBuf,
};

use chunks::ProximityGroup;

use anyhow::{Context, Ok, Result};
use clap::{ArgAction, Args, Parser};
use itertools::Itertools;
use rayon::prelude::*;
use std::str::FromStr;
use thiserror::Error;
use viz::VizConstraint;

use crate::{
    annotation::AmbiguousAnnotation,
    chunks::validate_groups,
    formats::load_alignments,
    join_estimation::{BayesianJoinEstimator, BayesianJoinStatistics},
    pipeline::{run_history_trace, run_naive_trace, NaiveTraceResults},
    trace_statistics::{trace_statistics, OccuranceCountingMode, TraceStatistics},
    viz::SodaVizWriter,
};

#[cfg(not(target_env = "msvc"))]
use tikv_jemallocator::Jemalloc;

#[cfg(not(target_env = "msvc"))]
#[global_allocator]
static GLOBAL: Jemalloc = Jemalloc;

#[derive(Debug, Parser, Clone)]
#[command(name = "aurora", version, disable_version_flag = true)]
#[command(about = "Aurora is a tool that performs biological sequence annotation adjudication.")]
pub struct AuroraArgs {
    /// The path to formatted alignments, and also an optional library file for sequences.
    #[arg(required=true, short='a', long, num_args = 1..=2, value_name = "path")]
    alignments: Vec<String>,

    /// The path to substitution matrices
    #[arg(short = 'm', long, value_name = "path")]
    matrices: String,

    /// Display currently installed version of aurora.
    #[arg(long, action = ArgAction::Version)]
    pub version: (),

    #[command(flatten)]
    #[clap(next_help_heading = "Annotation options")]
    pub annotation_args: AnnotationArgs,

    #[command(flatten)]
    #[clap(next_help_heading = "Performance options")]
    pub performance_args: PerformanceArgs,

    #[command(flatten)]
    #[clap(next_help_heading = "File I/O options")]
    pub io_args: IoArgs,

    #[command(flatten)]
    #[clap(next_help_heading = "Simple repeat options")]
    pub simple_repeat_args: SimpleRepeatArgs,

    #[command(flatten)]
    #[clap(next_help_heading = "Visualization options")]
    pub visualization_args: VisualizationArgs,
}

#[derive(Args, Debug, Clone, Default)]
pub struct PerformanceArgs {
    /// Number of threads to use durring processing.
    #[arg(
        short = 't',
        long = "threads",
        default_value_t = 1usize,
        value_name = "n"
    )]
    pub num_threads: usize,
}

#[derive(Error, Debug)]
enum ParseRangedError<T: Debug, E> {
    #[error(transparent)]
    ParseError(#[from] E),
    #[error("float value {0:?} is not between {1:?} and {2:?}")]
    RangeError(T, Bound<T>, Bound<T>),
}

const fn ranged<F: PartialOrd + Debug + FromStr + Send + Sync + Clone + Copy + 'static>(
    range: impl RangeBounds<F> + Send + Sync + Clone + 'static,
) -> impl Fn(&str) -> Result<F, ParseRangedError<F, F::Err>> + Clone + Send + Sync + 'static {
    move |v: &str| {
        let f = F::from_str(v)?;
        if range.contains(&f) {
            Result::Ok(f)
        } else {
            Result::Err(ParseRangedError::RangeError(
                f,
                range.start_bound().map(|v| *v),
                range.end_bound().map(|v| *v),
            ))
        }
    }
}

#[derive(Args, Debug, Clone, Default)]
pub struct AnnotationArgs {
    /// The penalty of jumping between query models
    #[arg(
        short = 'J',
        long = "query-jump",
        default_value = "-127.0",
        value_name = "f",
        value_parser = ranged::<f64>(..-1.0),
        allow_negative_numbers = true
    )]
    pub query_jump_penalty: f64,

    /// The cost of jumping to the skip state measured in query jump penalties.
    #[arg(
        short = 'M',
        long = "skip-jump-multiplier",
        default_value = "0.55",
        value_name = "f",
        value_parser = ranged::<f64>(0.0..)
    )]
    pub skip_jump_multiplier: f64,

    /// The max distance across positions
    /// in the target (genome) at which a join is
    /// considered between compatible alignments
    #[arg(
        short = 'T',
        long = "target-join-distance",
        default_value = "10000",
        value_name = "n"
    )]
    pub target_join_distance: usize,

    /// Removes joins that fall below this threshold of occuring.
    /// Value can be set between 0 and 1.
    #[arg(
        long = "join-likelihood-threshold",
        default_value = "0.25",
        value_name = "f",
        value_parser = ranged::<f64>(0.0..1.0)
    )]
    pub join_likelihood_threshold: f64,

    /// The maximum allowed overlap in the consensus at which
    /// a join is considered between compatible alignments.
    #[arg(
        short = 'O',
        long = "consensus-join-overlap",
        default_value = "200",
        value_name = "n",
        value_parser = ranged::<isize>(0..)
    )]
    pub consensus_join_overlap: isize,

    /// The maximum consensus seperation distance at which
    /// a join is considered between compatible alignments.
    #[arg(
        short = 'C',
        long = "consensus-join-distance",
        default_value = "2500",
        value_name = "n",
        value_parser = ranged::<isize>(0..)
    )]
    pub consensus_join_distance: isize,

    /// The maximum seperation or overlap in nucleotides on both target and consensus
    /// for a join to be allowed between inverted alignments.
    #[arg(
        short = 'I',
        long = "inversion-distance",
        default_value = "200",
        value_name = "n",
        value_parser = ranged::<isize>(0..)
    )]
    pub inversion_distance: isize,

    /// The size of the window looked at to determine a single alignment score in nucleotides.
    #[arg(
        short = 'W',
        long = "window-size",
        default_value = "31",
        value_name = "n",
        value_parser = ranged::<usize>(1..)
    )]
    pub score_window_size: usize,

    /// The size of the window looked at to determine alignment score of the background refrence score in nucleotides.
    #[arg(
        short = 'B',
        long = "background-window-size",
        default_value = "61",
        value_name = "n",
        value_parser = ranged::<usize>(1..)
    )]
    pub background_window_size: usize,

    /// Apply an additional penalty globally to the skip state score.
    #[arg(
        short = 'S',
        long = "skip-state-shift",
        default_value = "0.0",
        value_name = "f",
        allow_negative_numbers = true
    )]
    pub skip_state_score_shift: f64,

    /// The percent identity of sequence the skip state should model.
    #[arg(
        short = 'P',
        long = "skip-state-percent-id",
        default_value = "0.4",
        value_name = "f",
        value_parser = ranged::<f64>(0.0..1.0)
    )]
    pub skip_state_percent_identity: f64,

    /// The minimum cost for keeping an alignment in a segment for history tracing.
    #[arg(
        long = "min-segment-confidence",
        default_value = "0.1",
        value_name = "f",
        value_parser = ranged::<f64>(0.0..1.0)
    )]
    pub min_block_confidence: f64,

    /// The max depth of the histories used for identifying joins.
    #[arg(long = "max-history-depth", default_value = "64", value_name = "n")]
    pub max_history_depth: usize,

    /// The total number of histories allowed in a single segment.
    /// Additional histories are removed, lowest scoring first.
    /// Set to 0 to disable.
    #[arg(long = "max-histories", default_value = "10000", value_name = "n")]
    pub max_histories_per_segment: usize,

    /// The lowest score a history can have before being pruned.
    /// This is relative to the best scoring history for a segment.
    /// Set to 0 or greater to disable.
    #[arg(
        long = "min-history-score",
        default_value = "-500.0",
        value_name = "f",
        allow_negative_numbers = true
    )]
    pub min_relative_history_score: f64,
}

#[derive(Args, Debug, Clone, Default)]
pub struct IoArgs {
    /// Specify path to save aurora annotations to.
    /// Defaults to sending results to standard output.
    #[arg(short = 'o', long = "output", value_name = "path")]
    pub output_path: Option<PathBuf>,
    /// Specify path to dump verbose annotations (with all ambiguous annotation options) to.
    /// Defaults to not saving verbose annotations.
    #[arg(short = 'f', long = "ambiguity-file", value_name = "path")]
    pub ambiguity_path: Option<PathBuf>,
    /// Produce a file that describes the regions
    #[arg(long = "regions", value_name = "path")]
    pub regions_path: Option<PathBuf>,
}

#[derive(Args, Debug, Clone)]
pub struct SimpleRepeatArgs {
    /// The path to simple repeat annotations. May also include a path to a sequence library if format provided doesn't include sequences.
    #[arg(short = 's', long, value_name = "path", num_args = 0..=2)]
    pub simple_repeats: Vec<PathBuf>,

    /// Don't adjudicate regions that are only made up of simple or tandem repeats
    #[arg(short = 'X', long = "exclude-isolated-sr")]
    pub exclude_isolated_simple_repeats: bool,
}

#[derive(Args, Debug, Clone, Default)]
pub struct VisualizationArgs {
    /// Produce visualization output for annotations
    #[arg(short = 'V', long = "viz")]
    pub viz: bool,

    /// The path to the directory to which
    /// visualization output will be written
    #[arg(long = "viz-out", default_value = "./viz", value_name = "path")]
    pub viz_output_path: PathBuf,

    /// A list of target names, starts, and ends
    /// that will constrain the visualization output
    #[arg(
        long = "viz-constraint",
        value_name = "\"target_name:start:end, ...\"",
        value_delimiter = ','
    )]
    pub viz_constraints: Vec<VizConstraint>,

    /// Enable output of per position scores to the visual.
    #[arg(long = "viz-enable-scores")]
    pub viz_enable_scores: bool,

    /// The path to the BED file that contains
    /// reference annotations for visualization
    #[arg(short = 'R', long = "viz-ref-bed", value_name = "path")]
    pub viz_reference_bed_path: Option<PathBuf>,

    /// Dump additional debug files to the visualization.
    #[arg(long = "debug")]
    pub debug: bool,

    /// Exclude regions with no competing annotations from the visualization output.
    /// These regions will still show up in aurora's output.
    #[arg(long = "viz-hide-simple-regions")]
    pub viz_hide_simple_regions: bool,
}

fn main() -> Result<()> {
    let mut args = AuroraArgs::parse();
    let viz_args = &mut args.visualization_args;

    let alignment_data = load_alignments(
        &args.alignments,
        &args.simple_repeat_args.simple_repeats,
        &args.matrices,
    )?;

    let proximity_groups = ProximityGroup::from_alignment_data(
        &alignment_data,
        args.annotation_args.target_join_distance,
    )
    .into_iter()
    .filter(|g| {
        if args.simple_repeat_args.exclude_isolated_simple_repeats {
            !g.alignments.is_empty()
        } else {
            true
        }
    })
    .collect_vec();

    if let Some(path) = &args.io_args.regions_path {
        let regions_file = File::create(path).unwrap();
        let mut regions_writer = BufWriter::new(regions_file);
        proximity_groups
            .iter()
            .enumerate()
            .try_for_each(|(idx, g)| {
                writeln!(
                    &mut regions_writer,
                    "{},{},{}:{},{}:{}",
                    idx,
                    alignment_data.target_name_map.get(g.target_id),
                    g.target_start,
                    g.target_end,
                    g.line_start,
                    g.line_end,
                )
                .context("failed to write to regions file")
            })?;
    }

    let soda_viz = if viz_args.viz {
        Some(SodaVizWriter::new(
            &proximity_groups,
            &alignment_data.target_name_map,
            &viz_args.viz_output_path,
            viz_args.viz_reference_bed_path.as_ref(),
            &viz_args.viz_constraints,
            viz_args.viz_hide_simple_regions,
        )?)
    } else {
        None
    };

    debug_assert!(validate_groups(
        &proximity_groups,
        args.annotation_args.target_join_distance
    ));

    let mut output_file = if let Some(path) = &args.io_args.output_path {
        Some(File::create(path)?)
    } else {
        None
    };

    let mut ambiguity_file = if let Some(path) = &args.io_args.ambiguity_path {
        Some(File::create(path)?)
    } else {
        None
    };

    rayon::ThreadPoolBuilder::new()
        .num_threads(args.performance_args.num_threads)
        .build_global()
        .unwrap();

    let mut naive_results = proximity_groups
        .par_iter()
        .panic_fuse()
        .enumerate()
        .map(|(region_idx, group)| {
            let viz = soda_viz
                .as_ref()
                .map(|v| v.new_region(group, &alignment_data, region_idx))
                .flatten();
            run_naive_trace(group, &alignment_data, region_idx, viz, &args)
        })
        .collect::<Vec<NaiveTraceResults<BayesianJoinStatistics>>>();
    naive_results.sort_by_key(|v| v.region_index);

    let trace_stats: TraceStatistics<BayesianJoinEstimator> = trace_statistics(
        &naive_results,
        &alignment_data,
        OccuranceCountingMode::Segments,
    );

    let mut results: Vec<(usize, Vec<AmbiguousAnnotation>)> = proximity_groups
        .par_iter()
        .zip(naive_results)
        .map(|(group, mut naive_trace)| {
            (
                naive_trace.region_index,
                run_history_trace(
                    group,
                    &alignment_data,
                    &trace_stats,
                    &mut naive_trace,
                    &args,
                ),
            )
        })
        .collect();
    results.sort_by_key(|v| v.0);

    for (_region, annots) in results.iter() {
        if let Some(file_out) = output_file.as_mut() {
            AmbiguousAnnotation::write(annots, file_out, true)?;
        } else {
            AmbiguousAnnotation::write(annots, &mut std::io::stdout(), true)?;
        }

        if let Some(amb_file_out) = ambiguity_file.as_mut() {
            AmbiguousAnnotation::write(annots, amb_file_out, false)?;
        }
    }

    soda_viz
        .map(|v| {
            v.finalize(
                &proximity_groups,
                &results,
                &alignment_data.target_name_map,
                &alignment_data.query_lengths,
            )
        })
        .transpose()
        .context("Failed to finalize visual!")?;

    Ok(())
}
