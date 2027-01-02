#![deny(unsafe_code)]

//! Integration tests for fgumi library.
//!
//! These tests validate end-to-end workflows that span multiple modules,
//! ensuring that module interactions work correctly.

mod helpers;
mod test_align_in_flight_gate;
mod test_async_reader;
mod test_bgzf_eof;
mod test_chain_bam_with_index;
mod test_clip_command;
mod test_clip_cutover_parity;
#[cfg(feature = "consensus")]
mod test_codec_command;
#[cfg(feature = "consensus")]
mod test_codec_pipeline;
#[cfg(feature = "compare")]
mod test_compare_bams;
#[cfg(feature = "compare")]
mod test_compare_metrics_command;
#[cfg(feature = "compare")]
mod test_compare_mutation;
#[cfg(feature = "consensus")]
mod test_consensus_cutover_parity;
mod test_consensus_downsampling;
#[cfg(feature = "consensus")]
mod test_consensus_metrics_chain_shape;
#[cfg(feature = "consensus")]
mod test_consensus_metrics_cutover_parity;
#[cfg(feature = "consensus")]
mod test_consensus_metrics_parity;
mod test_copy_umi_command;
mod test_copy_umi_cutover_parity;
mod test_correct_command;
mod test_correct_cutover_parity;
mod test_cram;
mod test_dedup_command;
mod test_dedup_cutover_parity;
mod test_dedup_half_mapped;
mod test_downsample_command;
#[cfg(feature = "consensus")]
mod test_duplex_command;
#[cfg(feature = "consensus")]
mod test_duplex_metrics_command;
#[cfg(all(feature = "compare", feature = "simulate"))]
mod test_e2e_regression;
mod test_error_paths;
mod test_extract_command;
mod test_extract_cutover_parity;
mod test_fastq_command;
mod test_filter_command;
mod test_filter_cutover_parity;
mod test_group_command;
mod test_group_cutover_parity;
mod test_group_determinism;
mod test_group_half_mapped;
#[cfg(feature = "consensus")]
mod test_group_metrics_fused_parity;
#[cfg(feature = "consensus")]
mod test_half_mapped_consensus;
mod test_half_mapped_keying;
mod test_half_mapped_paths;
mod test_half_mapped_record_order;
mod test_input_source_matrix;
mod test_merge_command;
mod test_merge_ported;
mod test_metric_contract;
mod test_missing_eof_marker;
mod test_molecular_coordinates;
mod test_realign_command;
mod test_retag_command;
mod test_retag_cutover_parity;
mod test_review_command;
mod test_runall_chain_transitions;
mod test_runall_command;
mod test_runall_consensus_output;
mod test_runall_explain;
mod test_runall_group_output;
mod test_runall_group_output_order;
mod test_runall_star_preset;
mod test_sam_input;
mod test_signal_termination;
#[cfg(feature = "consensus")]
mod test_simplex_command;
#[cfg(feature = "consensus")]
mod test_simplex_metrics_command;
#[cfg(feature = "consensus")]
mod test_simplex_pipeline;
mod test_simulate_aligner;
mod test_simulate_sort;
mod test_sort_bam_api;
mod test_sort_consolidation_wake;
mod test_sort_correctness;
mod test_sort_cutover_parity;
mod test_sort_half_mapped_far_ends;
mod test_sort_max_temp_files;
mod test_sort_multiple_inputs;
mod test_sort_native_reads;
mod test_sort_phase_caps;
mod test_sort_pipeline_trace;
mod test_sort_range_merge;
mod test_sort_read_buffer;
mod test_sort_stats_diagnostics;
mod test_sort_stream_aliases;
mod test_sort_template_many_refs;
mod test_sort_thread_logging;
mod test_sort_wake_liveness;
mod test_sort_wiring_parity;
mod test_sort_write_index;
mod test_streaming_input;
mod test_streaming_output;
mod test_tc_tag_pipeline;
mod test_zipper_command;
