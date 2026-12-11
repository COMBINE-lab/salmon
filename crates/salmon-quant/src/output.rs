//! The mapping pass's own output set: what a reads run that stops after
//! mapping (`--skipQuant`) leaves in its output directory.
//!
//! A run that goes on to quantify writes nothing here — the quantification
//! pass reports the whole run, once, at the end (see
//! [`salmon_align::output`]). Only when the mapping pass is the run's last
//! pass does its [`MapResult`] become the run's metadata, and then it goes
//! through the same writer and the same `meta_info.json` / `cmd_info.json`
//! schemas as every other run: this module only says what a pass that
//! estimated nothing has to report.

use anyhow::Result;

use salmon_align::output::{
    eq_class_properties, percent_mapped, write_output_set, CmdInfo, LogKind, LogSummary, MetaInfo,
    OutputSet, SALMON_VERSION,
};
use salmon_align::RunInput;

use crate::{InferenceOptions, MapOptions, MapResult};

/// Write the mapping-only output set into `opts.output_dir`: `cmd_info.json`,
/// `lib_format_counts.json`, `aux_info/meta_info.json` and the fragment-length
/// and (empty) bias dumps, with no `quant.sf` — like salmon's `--skipQuant`.
///
/// For a run whose last pass is [`map_to_rad`](crate::map_to_rad). A run that
/// quantifies the RAD must not call this: `salmon_align::quantify_rad` writes
/// the output set of the whole run.
pub fn write_mapping_outputs(
    opts: &MapOptions,
    inf: &InferenceOptions,
    res: &MapResult,
) -> Result<()> {
    let input = RunInput::Reads(opts.invocation());
    let rows: Vec<usize> =
        salmon_core::quant_row_indices(res.names.len(), res.first_decoy_index, res.num_decoys)
            .collect();

    // `lib_format_counts.json`: how the mapped fragments' observed library
    // formats relate to the declared (or detected) library type — the first
    // thing to check when a mapping rate looks wrong.
    let read_files = match &input {
        RunInput::Reads(inv) => inv.read_files(),
        _ => Vec::new(),
    };
    let lib_counts = salmon_core::LibFormatCountsFile::new(
        read_files,
        res.library_type.clone(),
        res.num_mapped,
        res.num_compatible_fragments,
        res.num_incompatible_fragments,
        &res.lib_format_counts,
    );
    lib_counts.log_warnings();

    // Mapping the reads answers nearly everything directly; what it cannot
    // answer comes from the index, which may predate recording it. Each gap is
    // listed with the upstream responsible, so it is actionable.
    let mut missing_meta_info_fields = Vec::new();
    if res.keep_duplicates.is_none() {
        missing_meta_info_fields.push(crate::MissingMetaField::index(
            "keep_duplicates",
            "this index predates recording how it was built; rebuild the index \
             to record it",
        ));
    }
    let meta = MetaInfo {
        salmon_version: SALMON_VERSION.to_string(),
        // The mapping pass draws no posterior samples.
        samp_type: "none".to_string(),
        opt_type: if inf.em.use_vbem { "vb" } else { "em" }.to_string(),
        num_libraries: 1,
        library_types: vec![res.library_type.clone()],
        frag_dist_length: res.frag_len_dist.len(),
        frag_length_mean: res.frag_len_mean,
        frag_length_sd: res.frag_len_sd,
        frag_length_source: res.frag_len_source.as_str(),
        seq_bias_correct: inf.seq_bias,
        // No bias model was built: bias correction happens when the RAD is
        // quantified.
        gc_bias_correct: false,
        pos_bias_correct: inf.pos_bias,
        mapping_type: if opts.sketch { "pseudo" } else { "mapping" }.to_string(),
        keep_duplicates: res.keep_duplicates,
        index_seq_hash: res.index_seq_hash.clone(),
        index_name_hash: res.index_name_hash.clone(),
        index_seq_hash512: res.index_seq_hash512.clone(),
        index_name_hash512: res.index_name_hash512.clone(),
        index_decoy_seq_hash: res.index_decoy_seq_hash.clone(),
        index_decoy_name_hash: res.index_decoy_name_hash.clone(),
        // Valid targets = all non-decoy references (transcripts, including the
        // sub-k shorts we report with 0 counts); decoys are the explicit block.
        // Legacy indices (decoys present, `num_decoys` unrecorded) fall back to
        // the old suffix interpretation.
        num_valid_targets: if res.num_decoys > 0 {
            res.names.len().saturating_sub(res.num_decoys)
        } else {
            res.first_decoy_index.unwrap_or(res.names.len())
        },
        num_decoy_targets: if res.num_decoys > 0 {
            res.num_decoys
        } else {
            res.first_decoy_index
                .map_or(0, |fdi| res.names.len().saturating_sub(fdi))
        },
        // The classes are built (and dumped) by the quantification pass.
        num_eq_classes: 0,
        serialized_eq_classes: false,
        eq_class_properties: eq_class_properties(inf.range_factorization_bins),
        length_classes: res.length_classes.clone(),
        num_processed: res.num_processed,
        num_mapped: res.num_mapped,
        num_dovetail_fragments: res.num_dovetail_fragments,
        num_fragments_filtered_vm: res.num_fragments_filtered_vm,
        num_alignments_below_threshold_for_mapped_fragments_vm: res
            .num_alignments_below_threshold_for_mapped_fragments_vm,
        percent_mapped: percent_mapped(res.num_processed, res.num_mapped),
        num_decoy_fragments: res.num_decoy_fragments,
        num_orphan: Some(res.num_orphan),
        meta_info_complete: missing_meta_info_fields.is_empty(),
        incomplete_meta_info_fields: missing_meta_info_fields,
        range_factorization_bins_mapping_only: Some(inf.range_factorization_bins),
        // The rough bias-seed EM, when it ran: the only iterations this pass
        // performs.
        num_em_iterations: res.em_iters,
        em_converged: res.em_converged,
        em_components: res.em_components.as_ref().map(|c| c.to_meta()),
        detected_library_type: res.detected_library_type.clone(),
        // Nothing was inferred. Quantified runs report `deterministic`;
        // pre-2.12 one-pass runs wrote `online` (#1140).
        inference_path: "none",
        total_time_seconds: res.total_seconds,
        peak_rss_kb: res.peak_rss_kb,
        // The library-format warnings are structured diagnostics too: recorded
        // alongside the run's own, so a pipeline that only keeps the output
        // directory sees them (#1140).
        diagnostics: {
            let mut d = res.diagnostics.clone();
            d.extend(lib_counts.diagnostics());
            d
        },
        call: "quant".to_string(),
        start_time: res.start_time.clone(),
        end_time: crate::asctime_now(),
        // Everything else describes inference, bias models or alignment
        // provenance, of which a mapping-only run has none.
        ..MetaInfo::default()
    };

    write_output_set(&OutputSet {
        dir: &opts.output_dir,
        names: &res.names,
        lengths: &res.lengths,
        rows: &rows,
        quant: None,
        cmd_info: &CmdInfo::new(&input, &inf.lib_type, &opts.output_dir),
        lib_format_counts: &lib_counts,
        meta: &meta,
        bootstraps: &[],
        frag_len_dist: &res.frag_len_dist,
        bias_dump: &salmon_model::dumps::BiasDump::default(),
        dump_bias_models: false,
        ambig: None,
        log: LogSummary {
            kind: LogKind::MappingOnly,
            start_time: &res.start_time,
            library_type: &res.library_type,
            sketch: opts.sketch,
            num_processed: res.num_processed,
            num_mapped: res.num_mapped,
            num_eq_classes: 0,
            frag_len_mean: res.frag_len_mean,
            frag_len_sd: res.frag_len_sd,
        },
    })
}

#[cfg(test)]
mod tests {
    /// Collect the emitted row indices for a given reference layout.
    fn rows(total: usize, fdi: Option<usize>, nd: usize) -> Vec<usize> {
        salmon_core::quant_row_indices(total, fdi, nd).collect()
    }

    /// The ordinary case: no decoys, so every reference is reported.
    #[test]
    fn no_decoys_emits_all() {
        assert_eq!(rows(5, None, 0), vec![0, 1, 2, 3, 4]);
    }

    /// The case that motivates the whole function: the trailing short
    /// transcripts sit *after* the decoy block, so a naive "drop everything from
    /// the first decoy" rule would silently lose real transcripts.
    #[test]
    fn decoys_then_shorts_skips_decoys_keeps_shorts() {
        // [0,3) transcripts, [3,5) decoys, [5,7) short transcripts.
        assert_eq!(rows(7, Some(3), 2), vec![0, 1, 2, 5, 6]);
    }

    /// With no short transcripts the decoy block really is the suffix, and both
    /// interpretations agree.
    #[test]
    fn decoys_as_clean_suffix_no_shorts() {
        assert_eq!(rows(5, Some(3), 2), vec![0, 1, 2]);
    }

    /// An index built before `num_decoys` was recorded must keep its original
    /// interpretation rather than being reinterpreted and emitting decoy rows.
    #[test]
    fn legacy_index_without_num_decoys_drops_suffix() {
        // num_decoys unrecorded (0) but decoys present -> old behavior: drop
        // everything from first_decoy_index on (no spurious decoy/short rows).
        assert_eq!(rows(7, Some(3), 0), vec![0, 1, 2]);
    }

    /// A corrupt or inconsistent header must not panic or invent rows.
    #[test]
    fn clamps_out_of_range_decoy_block() {
        // num_decoys overshooting total must not panic or emit phantom rows.
        assert_eq!(rows(5, Some(3), 99), vec![0, 1, 2]);
    }
}
