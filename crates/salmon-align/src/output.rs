//! The output writer: every file of a salmon output directory, written once,
//! at the end of the run, by one function.
//!
//! # What a salmon output directory contains
//!
//! * `quant.sf` — the result: one row per transcript with its length, effective
//!   length, TPM and estimated fragment count. This is what downstream analysis
//!   reads. Absent when nothing was quantified (`--skipQuant`).
//! * `cmd_info.json` — how the run was invoked, so a result can be reproduced.
//! * `lib_format_counts.json` — how the mapped fragments' observed library
//!   formats relate to the declared (or detected) library type.
//! * `aux_info/meta_info.json` — how the run went: mapping rate, fragment-length
//!   statistics, index hashes, timing, diagnostics. Tools like tximport and
//!   MultiQC key off this.
//! * `aux_info/ambig_info.tsv`, `aux_info/fld.gz`, the binary bias dumps,
//!   `libParams/flenDist.txt`, `logs/salmon_quant.log` — diagnostics.
//! * `aux_info/bootstrap/` — posterior samples, when requested.
//!
//! The exact filenames, column order and JSON field names are part of salmon's
//! contract with a large ecosystem of downstream tools, so they are matched
//! deliberately rather than chosen.
//!
//! # One writer, two producers
//!
//! [`write_output_set`] is the only code that puts these files on disk, and
//! [`MetaInfo`] / [`CmdInfo`] are the only definitions of the two JSON
//! schemas. What a run reports is assembled by whichever pass has it:
//!
//! * the quantification pass ([`quantify_rad`](crate::quantify_rad)), for
//!   every run that estimates abundances, and for `--skipQuant` on alignment
//!   or RAD input — see `write_quant_outputs`;
//! * the reads-mode mapping pass (`salmon-quant`'s `write_mapping_outputs`),
//!   only when it is the last thing the run does (`--skipQuant` on reads), so
//!   that the metadata it writes is the run's final metadata and never a
//!   placeholder a later pass overwrites.
//!
//! Nothing is written before the run's last pass has its results, so an
//! output directory holds metadata only for a pass that completed.

use std::io::Write;
use std::path::Path;

use anyhow::{Context, Result};
use rayon::prelude::*;
use serde::Serialize;

use salmon_core::LibraryFormat;

use crate::{AlignQuantResult, InferenceOptions, QuantRun, RunInput, SourceProgram};

/// This build's version, read from Cargo.toml at compile time and recorded in
/// every output file for provenance.
pub const SALMON_VERSION: &str = env!("CARGO_PKG_VERSION");

/// Shape of the positional-bias model: one model per transcript length class,
/// each binned over the transcript's relative position. Reported as both
/// numbers because either alone is ambiguous.
#[derive(Debug, Clone, Default, Serialize)]
pub struct PosBiasShape {
    pub length_classes: usize,
    pub bins_per_class: usize,
}

/// `meta_info.json`'s record of the posterior-sampling engine.
#[derive(Debug, Clone, Serialize)]
pub struct PosteriorSamplerMeta {
    /// `gibbs` or `nuts`
    pub engine: &'static str,
    /// lengths of the contiguous chains, in the row order of the sample matrix
    pub chain_lengths: Vec<u32>,
    /// `transcript` or `nucleotide`: what the resolved base prior applies to
    pub prior_unit: &'static str,
    pub num_samples: u32,
    /// Gibbs rounds or NUTS sweeps between recorded samples
    pub thinning_factor: u32,
    /// the smallest per-transcript prior of the configuration
    pub min_transcript_prior: f64,
    /// equivalence classes left out of the samples because no transcript of
    /// theirs had usable weight; written only when there are any
    #[serde(skip_serializing_if = "is_zero")]
    pub dropped_classes: u64,
    /// the fragments in those classes; written only when there are any
    #[serde(skip_serializing_if = "is_zero")]
    pub dropped_fragments: u64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub nuts: Option<NutsMeta>,
}

fn is_zero(n: &u64) -> bool {
    *n == 0
}

/// NUTS diagnostics (sampling sweeps; adaptation sweeps not counted).
#[derive(Debug, Clone, Serialize)]
pub struct NutsMeta {
    pub warmup_sweeps: usize,
    pub max_tree_depth: usize,
    pub components: u64,
    pub direct_components: u64,
    pub dirichlet_components: u64,
    pub exact_pair_components: u64,
    pub collapsed_columns: u64,
    pub blocks: u64,
    pub nuts_blocks: u64,
    pub diag_metric_blocks: u64,
    pub gibbs_blocks: u64,
    pub compressed_blocks: u64,
    pub tangent_blocks: u64,
    pub exact_scalar_blocks: u64,
    pub repeated_blocks: u64,
    pub extra_transitions: u64,
    pub pair_proposals: u64,
    pub pair_acceptances: u64,
    pub triplet_proposals: u64,
    pub quartet_proposals: u64,
    pub exchange_proposals: u64,
    pub exchange_acceptances: u64,
    pub global_da_sweeps: u64,

    pub transitions: u64,
    pub divergences: u64,
    pub max_block_divergences: u64,
    pub max_block_depth_hits: u64,
    pub max_tree_depth_hits: u64,
    pub mean_tree_depth: f64,
    pub leapfrog_steps: u64,
}

impl From<&salmon_infer::SamplerReport> for PosteriorSamplerMeta {
    fn from(r: &salmon_infer::SamplerReport) -> Self {
        Self {
            engine: r.sampler.as_str(),
            chain_lengths: r.sampler.chain_lengths(r.num_samples),
            prior_unit: if r.per_transcript_prior {
                "transcript"
            } else {
                "nucleotide"
            },
            num_samples: r.num_samples,
            thinning_factor: r.thinning,
            min_transcript_prior: r.min_transcript_prior,
            dropped_classes: r.dropped_classes,
            dropped_fragments: r.dropped_fragments,
            nuts: r.nuts.as_ref().map(|n| NutsMeta {
                warmup_sweeps: n.warmup,
                max_tree_depth: salmon_infer::NutsStats::max_tree_depth(),
                components: n.components,
                direct_components: n.direct_components,
                dirichlet_components: n.dirichlet_components,
                exact_pair_components: n.exact_pair_components,
                collapsed_columns: n.collapsed_columns,
                blocks: n.blocks,
                nuts_blocks: n.nuts_blocks,
                diag_metric_blocks: n.diag_metric_blocks,
                gibbs_blocks: n.gibbs_blocks,
                compressed_blocks: n.compressed_blocks,
                tangent_blocks: n.tangent_blocks,
                exact_scalar_blocks: n.exact_scalar_blocks,
                repeated_blocks: n.repeated_blocks,
                extra_transitions: n.extra_transitions,
                pair_proposals: n.pair_proposals,
                pair_acceptances: n.pair_acceptances,
                triplet_proposals: n.triplet_proposals,
                quartet_proposals: n.quartet_proposals,
                exchange_proposals: n.exchange_proposals,
                exchange_acceptances: n.exchange_acceptances,
                global_da_sweeps: n.global_da_sweeps,

                transitions: n.transitions,
                divergences: n.divergences,
                max_block_divergences: n.max_block_divergences,
                max_block_depth_hits: n.max_block_depth_hits,
                max_tree_depth_hits: n.max_depth_hits,
                mean_tree_depth: n.mean_tree_depth(),
                leapfrog_steps: n.leapfrog_steps,
            }),
        }
    }
}

/// `aux_info/meta_info.json`: everything a downstream tool or a human needs to
/// judge the run — provenance, settings, counters, timing and diagnostics.
///
/// `#[derive(Serialize)]` generates the JSON encoding from the struct, so the
/// field names below *are* the JSON keys and their order here is the key order
/// in the file.
///
/// `Default` gives the value every field has when it has nothing to report
/// (zero, empty, absent), so a producer states only what its pass knows.
#[derive(Debug, Clone, Default, Serialize)]
pub struct MetaInfo {
    pub salmon_version: String,
    pub samp_type: String,
    pub opt_type: String,
    pub quant_errors: Vec<String>,
    pub num_libraries: usize,
    pub library_types: Vec<String>,
    pub frag_dist_length: usize,
    pub frag_length_mean: f64,
    pub frag_length_sd: f64,
    /// provenance of the two fields above: whether they came from observed
    /// data or from the `--fldMean`/`--fldSD` prior (see `FragLengthSource`)
    pub frag_length_source: &'static str,
    pub seq_bias_correct: bool,
    pub gc_bias_correct: bool,
    pub pos_bias_correct: bool,
    /// Always 0. Not the seq/GC/pos bin count, despite the name: C++ salmon
    /// writes `bcounts.size()` here (`GZipWriter.cpp:532`), where `bcounts`
    /// is the *legacy* k-mer read-bias histogram `ReadKmerDist<6>` — a
    /// compile-time 4^6, identical on every run, describing the length of
    /// `observed_bias.gz` and nothing else. This port dropped that model in
    /// favour of SBModel/GC/positional and emits `observed_bias.gz` only as a
    /// neutral one-element stub (`salmon_model::dumps::write_aux_bias_dumps`),
    /// so the quantity the field names has no value here to report. A
    /// seq/GC/positional count would hand a C++-schema reader a number in the
    /// wrong unit, so this stays 0 (the value C++ itself writes in its
    /// empty-meta path) and the real shapes are reported in the three fields
    /// below. Deliberately not surfaced via `MissingMetaField`, which reports
    /// what an *input* could not supply, not a field whose C++ meaning no
    /// longer applies.
    pub num_bias_bins: usize,
    // salmon-rs extensions: the shapes of the bias models that actually
    // ran, measured from the models and not from the requested options.
    // `None` when that correction did not run, which is how a consumer tells
    // "off" from "on with N bins" (#1140 follow-up).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub seq_bias_context_length: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gc_bias_bins: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pos_bias_bins: Option<PosBiasShape>,
    pub mapping_type: String,
    /// how the index was built; omitted (rather than reported as a `false`
    /// the run cannot vouch for) when the index predates recording it, when
    /// the RAD does not carry it, and for a BAM input
    #[serde(skip_serializing_if = "Option::is_none")]
    pub keep_duplicates: Option<bool>,
    // empty in alignment mode (no salmon index); from the index when the run
    // mapped reads, and from the RAD's provenance when quantifying one salmon
    // wrote
    pub index_seq_hash: String,
    pub index_name_hash: String,
    pub index_seq_hash512: String,
    pub index_name_hash512: String,
    pub index_decoy_seq_hash: String,
    pub index_decoy_name_hash: String,
    pub num_valid_targets: usize,
    pub num_decoy_targets: usize,
    pub num_eq_classes: usize,
    pub serialized_eq_classes: bool,
    pub eq_class_properties: Vec<String>,
    pub length_classes: Vec<u32>,
    pub num_processed: u64,
    pub num_mapped: u64,
    pub num_dovetail_fragments: u64,
    pub num_fragments_filtered_vm: u64,
    pub num_alignments_below_threshold_for_mapped_fragments_vm: u64,
    pub percent_mapped: f64,
    pub num_decoy_fragments: u64,
    /// fragment mass dropped in the final min-alpha redistribution (every
    /// member of an equivalence class truncated); normally 0.
    pub inference_truncated_mass: f64,
    pub num_bootstraps: u32,
    /// the requested `--seed` (0 = salmon's fixed seeds) of the bootstrap or
    /// posterior replicates; omitted when the run wrote none
    #[serde(skip_serializing_if = "Option::is_none")]
    pub replicate_seed: Option<u64>,
    /// which engine drew the Gibbs samples, with its settings and (for NUTS)
    /// diagnostics; omitted when no Gibbs samples were drawn (a bootstrap run,
    /// a run without replicates, a mapping-only run). `samp_type` stays
    /// `"gibbs"` for either engine: the samples are posterior draws of the
    /// same model, which is what tximport and fishpond key off.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub posterior_sampler: Option<PosteriorSamplerMeta>,
    /// mapped fragments placed as orphans (only one mate mapped); omitted
    /// when the producer could not tally them
    #[serde(skip_serializing_if = "Option::is_none")]
    pub num_orphan: Option<u64>,
    /// range-factorization bins used for equivalence classes (0 = disabled).
    pub range_factorization_bins: u32,
    /// whether every field here is a true observation of the run.
    ///
    /// `false` means an input did not record something: a RAD that does not
    /// carry what its mapping pass observed, an index built before it
    /// recorded how, a BAM without `@PG` records. The fields named in
    /// `incomplete_meta_info_fields` are then placeholders — most visibly
    /// `percent_mapped`, which reads 100% for a RAD without mapping counters,
    /// because a RAD holds only the fragments that mapped. Each gap is listed
    /// with the upstream responsible, so it is actionable.
    pub meta_info_complete: bool,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub incomplete_meta_info_fields: Vec<salmon_core::MissingMetaField>,
    /// what the source BAM's `@PG` chain said about how it was produced;
    /// omitted when the fragments did not come from an alignment file
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub alignment_provenance: Vec<SourceProgram>,
    /// EM/VBEM convergence. For a mapping-only run these describe the rough
    /// bias-seed EM (0 iterations when it did not run), the only one there is.
    pub num_em_iterations: u32,
    pub em_converged: bool,
    /// per-component convergence of the EM/VBEM (absent off the component engine)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub em_components: Option<salmon_core::EmComponentsMeta>,
    /// library format observed for the fragments (null if not observed)
    pub detected_library_type: Option<String>,
    /// which inference path produced these results: `deterministic` for
    /// every quantification since 2.12.0, `none` for a run that stopped
    /// after mapping. Pre-2.12 one-pass runs wrote `online`, so the field
    /// keeps old outputs distinguishable (#1140).
    pub inference_path: &'static str,
    /// total wall-clock seconds and peak resident set size (KiB, Linux)
    pub total_time_seconds: f64,
    pub peak_rss_kb: u64,
    /// machine-readable run diagnostics / bad-input warnings
    pub diagnostics: Vec<salmon_core::Diagnostic>,
    pub call: String,
    pub start_time: String,
    pub end_time: String,
}

/// `cmd_info.json`: the run's inputs and key settings, in the shape that fits
/// what the run was given. Serialized as the variant's fields alone.
///
/// Several fields carry an explicit `rename` to match salmon's camelCase
/// spelling.
#[derive(Debug, Clone, Serialize)]
#[serde(untagged)]
pub enum CmdInfo {
    /// a run that mapped reads against an index
    Reads {
        salmon_version: String,
        index: String,
        #[serde(rename = "libType")]
        lib_type: String,
        output: String,
        mates1: Vec<String>,
        mates2: Vec<String>,
        #[serde(rename = "unmatedReads")]
        unmated_reads: Vec<String>,
        threads: usize,
        sketch: bool,
    },
    /// a run given alignments or a RAD
    Alignments {
        salmon_version: String,
        alignments: String,
        targets: String,
        #[serde(rename = "libType")]
        lib_type: String,
        output: String,
        #[serde(rename = "auxDir")]
        aux_dir: String,
    },
}

/// Render paths for the JSON outputs (they are recorded as text, not as
/// platform-specific path objects).
fn paths_to_strings(paths: &[std::path::PathBuf]) -> Vec<String> {
    paths.iter().map(|p| p.display().to_string()).collect()
}

impl CmdInfo {
    /// The invocation record for a run over `input`, with library type string
    /// `lib_type` as the user gave it, writing to `output_dir`.
    pub fn new(input: &RunInput, lib_type: &str, output_dir: &Path) -> Self {
        let salmon_version = SALMON_VERSION.to_string();
        let lib_type = lib_type.to_string();
        let output = output_dir.display().to_string();
        match input {
            // The real invocation — index, read files, threads — and not a
            // RAD-centric view of the intermediate (#1140).
            RunInput::Reads(inv) => CmdInfo::Reads {
                salmon_version,
                index: inv.index.display().to_string(),
                lib_type,
                output,
                mates1: paths_to_strings(&inv.mates1),
                mates2: paths_to_strings(&inv.mates2),
                unmated_reads: paths_to_strings(&inv.unmated),
                threads: inv.threads,
                sketch: inv.sketch,
            },
            RunInput::Alignments { alignments, .. }
            | RunInput::Rad {
                rad: alignments, ..
            } => CmdInfo::Alignments {
                salmon_version,
                alignments: alignments.display().to_string(),
                targets: input
                    .targets()
                    .map(|p| p.display().to_string())
                    .unwrap_or_default(),
                lib_type,
                output,
                aux_dir: "aux_info".to_string(),
            },
        }
    }
}

/// Which run `logs/salmon_quant.log` describes; decides its wording.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LogKind {
    /// a reads run that stopped after mapping (`--skipQuant`)
    MappingOnly,
    /// a quantified reads run
    Reads,
    /// a run over alignments or a RAD
    Alignments,
}

/// `logs/salmon_quant.log`: a concise run summary. salmon's log is more
/// verbose, but downstream tools key off the JSON; this records the salient
/// counters.
#[derive(Debug, Clone)]
pub struct LogSummary<'a> {
    pub kind: LogKind,
    pub start_time: &'a str,
    /// the library type as this log has always shown it: resolved for
    /// [`LogKind::MappingOnly`], as requested otherwise
    pub library_type: &'a str,
    /// whether a mapping-only run pseudoaligned (`--sketch`); the other kinds
    /// do not consult it
    pub sketch: bool,
    pub num_processed: u64,
    pub num_mapped: u64,
    pub num_eq_classes: usize,
    pub frag_len_mean: f64,
    pub frag_len_sd: f64,
}

impl LogSummary<'_> {
    fn render(&self) -> String {
        let pct = percent_mapped(self.num_processed, self.num_mapped);
        // In alignment mode `num_processed` is every fragment in the input,
        // aligned or not, and `num_mapped` is those with a strand-compatible
        // placement that were quantified; label them accordingly.
        // This writer serves every driver, so the log must describe the run
        // the *user* asked for. It used to hard-code "alignment mode" and
        // alignment wording, so a default reads run was labelled as something
        // it was not, and its unmapped fragments were reported as
        // "strand-incompatible" even with num_incompatible_fragments = 0. The
        // machine-readable meta_info.json was always right; only this
        // human-facing summary lied (#1140 readiness sweep).
        //
        // In reads mode a fragment that did not map simply did not map; only
        // alignment input can distinguish "aligned but strand-incompatible".
        let (header, mapping_type, mapped_label, rate_label) = match self.kind {
            LogKind::MappingOnly => (
                "salmon (rust port)",
                if self.sketch { "pseudo" } else { "mapping" },
                "mapped fragments:  ",
                "mapping rate",
            ),
            LogKind::Reads => (
                "salmon (rust port, reads mode)",
                if self.sketch { "pseudo" } else { "mapping" },
                "mapped fragments:",
                "mapping rate",
            ),
            LogKind::Alignments => (
                "salmon (rust port, alignment mode)",
                "alignment",
                "aligned and strand-compatible (quantified):",
                "compatible rate",
            ),
        };
        format!(
            "{header} v{SALMON_VERSION}\nstart: {}\nend:   {}\n\
             library type: {}\nmapping type: {mapping_type}\nobserved fragments: {}\n\
             {mapped_label} {}\n{rate_label}: {pct:.4}%\n\
             number of equivalence classes: {}\nfragment length mean (sd): {:.2} ({:.2})\n",
            self.start_time,
            crate::asctime_now(),
            self.library_type,
            self.num_processed,
            self.num_mapped,
            self.num_eq_classes,
            self.frag_len_mean,
            self.frag_len_sd,
        )
    }
}

/// `100 * mapped / processed`, and 0 for an empty input.
pub fn percent_mapped(num_processed: u64, num_mapped: u64) -> f64 {
    if num_processed > 0 {
        100.0 * num_mapped as f64 / num_processed as f64
    } else {
        0.0
    }
}

/// `eq_class_properties` in `meta_info.json`: matches salmon's default
/// in-memory representation.
pub fn eq_class_properties(range_factorization_bins: u32) -> Vec<String> {
    if range_factorization_bins > 0 {
        vec!["range_factorized".to_string(), "gzipped".to_string()]
    } else {
        vec!["gzipped".to_string()]
    }
}

/// The abundance table behind `quant.sf`. Per-reference vectors, indexed by
/// reference id.
#[derive(Debug, Clone, Copy)]
pub struct QuantTable<'a> {
    pub eff_lengths: &'a [f64],
    pub tpm: &'a [f64],
    pub counts: &'a [f64],
    /// decimals for the EffectiveLength and NumReads columns (`--sigDigits`)
    pub sig_digits: u32,
}

/// Everything [`write_output_set`] writes, already decided: the writer only
/// formats and stores.
pub struct OutputSet<'a> {
    /// the output directory
    pub dir: &'a Path,
    /// every reference, by id
    pub names: &'a [String],
    pub lengths: &'a [u32],
    /// the reference ids that get an output row (everything but decoys), in
    /// order; `quant.sf`, `ambig_info.tsv` and the bootstrap matrix all use
    /// exactly these rows so they stay aligned
    pub rows: &'a [usize],
    /// the abundances, or `None` when the run estimated none (no `quant.sf`)
    pub quant: Option<QuantTable<'a>>,
    pub cmd_info: &'a CmdInfo,
    pub lib_format_counts: &'a salmon_core::LibFormatCountsFile,
    pub meta: &'a MetaInfo,
    /// posterior samples, one abundance vector per reference each; empty when
    /// none were drawn (no `aux_info/bootstrap/`)
    pub bootstraps: &'a [Vec<f64>],
    /// normalized fragment-length PMF over lengths `0..=max`
    pub frag_len_dist: &'a [f64],
    pub bias_dump: &'a salmon_model::dumps::BiasDump,
    /// `--dumpBiasModels`: also write `bias_models.txt`
    pub dump_bias_models: bool,
    /// per-reference (unique, ambiguous) fragment counts, or `None` when no
    /// equivalence classes were built (every row is then `0 0`)
    pub ambig: Option<(&'a [u64], &'a [u64])>,
    pub log: LogSummary<'a>,
}

/// Write any serializable value as pretty-printed JSON. Pretty rather than
/// compact because these files are read by people as often as by tools.
fn write_json<T: Serialize>(path: &Path, value: &T) -> Result<()> {
    let json = serde_json::to_string_pretty(value)?;
    salmon_core::write_via_rename(path, |w| w.write_all(json.as_bytes()))
        .with_context(|| format!("writing {}", path.display()))?;
    Ok(())
}

/// Write the salmon output set into `set.dir`.
pub fn write_output_set(set: &OutputSet) -> Result<()> {
    let dir = set.dir;
    let rows = set.rows;
    std::fs::create_dir_all(dir.join("aux_info")).context("creating output dirs")?;

    // Fail before publishing tables if the invocation cannot be recorded.
    write_json(&dir.join("cmd_info.json"), set.cmd_info)?;

    // quant.sf (EffectiveLength + NumReads at --sigDigits decimals; TPM at 6).
    if let Some(q) = &set.quant {
        let sd = q.sig_digits as usize;
        salmon_core::write_via_rename(&dir.join("quant.sf"), |w| {
            writeln!(w, "Name\tLength\tEffectiveLength\tTPM\tNumReads")?;
            // formatted in parallel chunks, written in row order
            let parts = rows
                .par_chunks(8192)
                .map(|c| {
                    let mut b = Vec::new();
                    for &i in c {
                        writeln!(
                            b,
                            "{}\t{}\t{:.*}\t{:.6}\t{:.*}",
                            set.names[i],
                            set.lengths[i],
                            sd,
                            q.eff_lengths[i],
                            q.tpm[i],
                            sd,
                            q.counts[i]
                        )?;
                    }
                    Ok(b)
                })
                .collect::<std::io::Result<Vec<_>>>()?;
            for p in parts {
                w.write_all(&p)?;
            }
            Ok(())
        })
        .context("writing quant.sf")?;
    }

    // lib_format_counts.json. The struct and its C++-matching field semantics
    // live in `salmon_core::LibFormatCountsFile`.
    write_json(&dir.join("lib_format_counts.json"), set.lib_format_counts)?;

    // aux_info/bootstrap/{names.tsv.gz, bootstraps.gz}: posterior samples
    // (gzipped tab-separated names; gzipped raw little-endian f64, each
    // sample's values contiguously).
    if !set.bootstraps.is_empty() {
        use flate2::write::GzEncoder;
        use flate2::Compression;
        let bdir = dir.join("aux_info").join("bootstrap");
        std::fs::create_dir_all(&bdir).context("creating bootstrap dir")?;

        salmon_core::write_via_rename(&bdir.join("names.tsv.gz"), |f| {
            let mut enc = GzEncoder::new(f, Compression::new(6));
            for (j, &i) in rows.iter().enumerate() {
                if j > 0 {
                    enc.write_all(b"\t")?;
                }
                enc.write_all(set.names[i].as_bytes())?;
            }
            enc.write_all(b"\n")?;
            enc.finish()?;
            Ok(())
        })
        .context("writing names.tsv.gz")?;

        // Restricted to the same rows as quant.sf so the two stay aligned
        // positionally, which is what tximport assumes.
        salmon_model::dumps::write_gz_segments(
            &bdir.join("bootstraps.gz"),
            set.bootstraps.len(),
            |s, buf| {
                buf.reserve(rows.len() * 8);
                for &i in rows {
                    buf.extend_from_slice(&set.bootstraps[s][i].to_le_bytes());
                }
            },
        )?;
    }

    // libParams/flenDist.txt and the aux dumps.
    std::fs::create_dir_all(dir.join("libParams")).context("creating libParams")?;
    salmon_model::dumps::write_flen_dist(
        &dir.join("libParams").join("flenDist.txt"),
        set.frag_len_dist,
    )
    .context("writing flenDist.txt")?;
    salmon_model::dumps::write_fld_dump(&dir.join("aux_info").join("fld.gz"), set.frag_len_dist)
        .context("writing fld.gz")?;
    salmon_model::dumps::write_aux_bias_dumps(&dir.join("aux_info"), set.bias_dump)
        .context("writing aux bias dumps")?;
    // `--dumpBiasModels`: the observed+expected bias models, from the pass's
    // own models; written here so it works for every driver.
    if set.dump_bias_models {
        salmon_model::dumps::dump_bias_models_to_file(&dir.join("bias_models.txt"), set.bias_dump)
            .context("writing bias_models.txt")?;
    }

    std::fs::create_dir_all(dir.join("logs")).context("creating logs")?;
    salmon_core::write_via_rename(&dir.join("logs").join("salmon_quant.log"), |w| {
        w.write_all(set.log.render().as_bytes())
    })
    .context("writing salmon_quant.log")?;

    // aux_info/ambig_info.tsv: `UniqueCount\tAmbigCount` per `quant.sf` row
    // (decoys excluded), so the two stay row-aligned as the format spec
    // promises. A cheap confidence indicator: a transcript whose evidence is
    // mostly unique is well determined, one whose evidence is mostly shared is
    // not.
    salmon_core::write_via_rename(&dir.join("aux_info").join("ambig_info.tsv"), |w| {
        writeln!(w, "UniqueCount\tAmbigCount")?;
        match set.ambig {
            Some((uniq, ambig)) => {
                for &i in rows {
                    writeln!(w, "{}\t{}", uniq[i], ambig[i])?;
                }
            }
            None => {
                for _ in rows {
                    writeln!(w, "0\t0")?;
                }
            }
        }
        Ok(())
    })
    .context("writing ambig_info.tsv")?;

    // Last within this writer. The CLI can still fail during gene aggregation.
    write_json(&dir.join("aux_info").join("meta_info.json"), set.meta)
}

/// Guard the assumption that the references we omit from `quant.sf` hold no
/// abundance.
///
/// Every reference excluded here is a decoy, and decoys are supposed to be
/// unreachable by the estimator: reads mode drops decoy placements before the
/// RAD is written, and piscem never indexes decoys as references at all (its
/// `--decoy-paths` build a poison-k-mer table used to reject reads, so no RAD
/// record can point at a decoy). Both are *upstream* invariants, enforced by
/// code this function cannot see.
///
/// If either is ever violated, the failure is silent and nasty: TPM is
/// normalized over every reference and the rows are filtered afterward, so mass
/// landing on an excluded reference simply disappears — `quant.sf`'s TPM stops
/// summing to 1e6 and its NumReads stops summing to the mapped count, with
/// nothing in the output saying why. This exists so that shows up as a loud
/// warning naming the references, instead of as a quiet discrepancy someone
/// has to reverse-engineer months later (#1140 follow-up; the reasoning is in
/// `rad.rs`'s `num_targets`).
fn warn_mass_on_unreported_refs(res: &AlignQuantResult, rows: &[usize]) {
    if rows.len() == res.names.len() {
        return; // nothing excluded
    }
    let reported: std::collections::HashSet<usize> = rows.iter().copied().collect();
    let mut held = 0.0f64;
    let mut worst: Vec<(String, f64)> = Vec::new();
    for (i, &c) in res.counts.iter().enumerate() {
        if reported.contains(&i) || c <= 0.0 {
            continue;
        }
        held += c;
        if worst.len() < 5 {
            worst.push((res.names[i].clone(), c));
        }
    }
    // A hair of mass can land on a decoy through floating-point redistribution
    // without meaning the invariant broke; a whole fragment cannot.
    if held < 1.0 {
        return;
    }
    let shown = worst
        .iter()
        .map(|(n, c)| format!("{n} ({c:.2})"))
        .collect::<Vec<_>>()
        .join(", ");
    tracing::warn!(
        "{held:.2} fragments of abundance landed on {} reference(s) that are excluded from \
         quant.sf (decoys), so the reported NumReads and TPM columns do not account for them \
         (e.g. {shown}). This should be impossible — decoy placements are dropped before the \
         RAD is written, and piscem does not index decoys as references — so it means an \
         upstream invariant changed. Please report this, with the command line, at \
         https://github.com/COMBINE-lab/salmon/issues",
        res.names.len() - rows.len()
    );
}

/// Write the output set of a quantification pass: what
/// [`quantify_rad`](crate::quantify_rad) reports about the run `run` describes.
pub(crate) fn write_quant_outputs(
    opts: &InferenceOptions,
    run: &QuantRun,
    res: &AlignQuantResult,
) -> Result<()> {
    // Which references get output rows: everything except the RAD-recorded
    // decoy block. A reads-mode RAD's header must carry every reference —
    // records index into it — so the writer, not the header, is where decoys
    // are excluded (#1140). A RAD without the recorded boundary (piscem,
    // BAM-derived, or written before the boundary tags existed) has no decoys
    // to exclude and emits every row.
    let rows = res.quant_rows();
    warn_mass_on_unreported_refs(res, &rows);

    let pct = percent_mapped(res.num_processed, res.num_mapped);
    let eq_class_properties = eq_class_properties(opts.range_factorization_bins);
    // A salmon-written RAD records what its mapping pass saw; anything else
    // leaves these unknown, which the reader has already warned about and which
    // `meta_info_complete` records for whoever reads the results later.
    let counters = res.provenance.counters;
    let index_prov = res.provenance.index.clone().unwrap_or_default();
    // Only a RAD requant can be short of the mapping pass's own record of itself.
    // Alignment mode never had index hashes — that is by design, not a gap — and
    // it counts its own fragments, so nothing there is missing for want of an
    // upstream.
    let mut incomplete_meta_info_fields = res.provenance.missing_meta_info_fields();
    // What the aligner recorded about itself, carried through a BAM-derived RAD.
    // A BAM with no `@PG` chain is itself worth recording: the gap is upstream,
    // and saying so is more useful than an empty field the reader must interpret.
    let alignment_provenance = crate::parse_source_programs(&res.source_programs);
    let from_alignments = res.provenance.mapping_type == Some(salmon_rad::MappingType::Alignment);
    if from_alignments {
        // `@PG` is optional in SAM and plenty of tools omit it, so its absence is
        // an ordinary outcome — but it is still the record of how the alignments
        // came about, and a reader deserves to be told it was unavailable rather
        // than left to wonder whether salmon simply did not look.
        if alignment_provenance.is_empty() {
            incomplete_meta_info_fields.push(salmon_core::MissingMetaField::bam(
                "alignment_provenance",
                "the source BAM's header carries no @PG records, so how its \
                 alignments were produced is not recorded anywhere in the file",
            ));
        } else if alignment_provenance
            .iter()
            .all(|p| p.command_line.is_none())
        {
            // The chain identifies the programs but not how they were invoked,
            // which is the part that actually reproduces the alignments.
            incomplete_meta_info_fields.push(salmon_core::MissingMetaField::bam(
                "alignment_provenance[].command_line",
                "the source BAM's @PG records name the programs but none carries \
                 a CL field, so the commands that produced the alignments are not \
                 recorded in the file",
            ));
        }
    }
    // lib_format_counts.json — reads mode writes one, so alignment mode and a
    // RAD requant should too, or a pipeline that reads it breaks on the requant
    // of its own output. The struct and its C++-matching field semantics live
    // in `salmon_core::LibFormatCountsFile`, shared with reads mode; the
    // lib_format_counts.json — reads mode writes one, so alignment mode and a
    // RAD requant do too, or a pipeline that reads it breaks on the requant
    // of its own output. The per-format histogram and the judged
    // compat/incompat tallies are measured by the pass itself, so these fields
    // are real, not placeholders.
    //
    // The format the strand filter actually applied: the detected type only
    // under `-l A` — detection also runs under an explicit `-l` (it powers the
    // `library_type_mismatch` diagnostic), and reporting that instead would
    // mislabel the file. `meta_info.json`'s `library_types` uses the same
    // value, for the same reason: taking the detected type unconditionally
    // made `-l ISR` on ISF data report ISF there while `cmd_info.json`,
    // `lib_format_counts.json`, and the (zero) `num_mapped` all said ISR.
    // Metadata reports *both* formats deliberately — the applied one here, the
    // inferred one in `detected_library_type` — and neither is redundant.
    let applied_library_type = if LibraryFormat::is_auto(&opts.lib_type) {
        res.detected_library_type
            .clone()
            .unwrap_or_else(|| opts.lib_type.clone())
    } else {
        LibraryFormat::parse(&opts.lib_type)
            .map(|f| f.canonical().to_string())
            .unwrap_or_else(|_| opts.lib_type.clone())
    };
    let lib_counts = salmon_core::LibFormatCountsFile::new(
        // The reads behind the RAD when the run mapped them itself; alignment
        // or RAD input has none to name.
        match &run.input {
            RunInput::Reads(inv) => inv.read_files(),
            _ => Vec::new(),
        },
        applied_library_type.clone(),
        res.num_mapped,
        res.num_compatible_fragments,
        res.num_incompatible_fragments,
        &res.lib_format_counts,
    );
    lib_counts.log_warnings();
    // The library-format warnings are structured diagnostics too: recorded in
    // `meta_info.json`'s `diagnostics` alongside the run's own, so a pipeline
    // that only keeps the output directory sees them (#1140).
    let lib_diags = lib_counts.diagnostics();

    // Warn wherever the mass was actually dropped, instead of only recording
    // it silently in meta_info.json (#1140).
    if res.inference_truncated_mass > 0.0 {
        tracing::warn!(
            "{:.3} fragments of equivalence-class mass could not be assigned (every member \
             transcript was truncated below the min-alpha threshold); reported as \
             inference_truncated_mass in meta_info.json",
            res.inference_truncated_mass
        );
    }
    let meta = MetaInfo {
        salmon_version: SALMON_VERSION.to_string(),
        // What kind of posterior samples were actually produced, so tximport
        // (which keys off this together with num_bootstraps) loads them
        // (#1140; previously hardcoded "none").
        samp_type: if res.bootstraps.is_empty() {
            "none"
        } else if opts.num_bootstraps > 0 {
            "bootstrap"
        } else {
            "gibbs"
        }
        .to_string(),
        opt_type: if opts.em.use_vbem { "vb" } else { "em" }.to_string(),
        quant_errors: vec![],
        num_libraries: 1,
        library_types: vec![applied_library_type],
        frag_dist_length: res.frag_len_dist.len(),
        frag_length_mean: res.frag_len_mean,
        frag_length_sd: res.frag_len_sd,
        // In the integrated two-phase flows provenance describes the user's
        // run, not the internal RAD handoff: phase 1 of this same run observed
        // the FLD (paired) or defaulted it (single-end, no lengths to observe);
        // the intermediate RAD merely carried it, and the user never asked for
        // that RAD. Which input phase 1 read decides the spelling —
        // `RunInput::Reads` is the reads driver, `RunInput::Alignments` the
        // `-a`/genome-projection drivers. The rad_baked* spellings stay for
        // standalone `--rad`, where the RAD really is the source (#1140).
        frag_length_source: match (
            run.input.is_reads(),
            run.input.is_alignments(),
            res.frag_len_source,
        ) {
            (true, _, salmon_model::FragLengthSource::RadBaked) => {
                salmon_model::FragLengthSource::Reads
            }
            (_, true, salmon_model::FragLengthSource::RadBaked) => {
                salmon_model::FragLengthSource::Alignments
            }
            // Single-end either way: no fragment lengths existed to observe, so
            // what the RAD carries is this run's own `--fldMean`/`--fldSD`.
            (true, _, salmon_model::FragLengthSource::RadBakedPrior)
            | (_, true, salmon_model::FragLengthSource::RadBakedPrior) => {
                salmon_model::FragLengthSource::Prior
            }
            (_, _, s) => s,
        }
        .as_str(),
        seq_bias_correct: opts.seq_bias,
        gc_bias_correct: opts.gc_bias && !res.bias_dump.obs_gc.is_empty(),
        pos_bias_correct: opts.pos_bias,
        // Not the running bias models' bin counts: C++ writes
        // `readBias(FORWARD).counts.size()` (GZipWriter.cpp), the legacy fixed
        // 4096-bin k-mer counter behind `observed_bias.gz`, which this port
        // replaced with SBModel/GC/pos models and stubs out in the aux dumps.
        // There is no such bin count to report here, and the models that did
        // run publish their own sizes in their dumps, so 0 stands (matching the
        // reads writer) rather than a number of a different model's bins.
        num_bias_bins: 0,
        // Measured from the models this run produced, not from the requested
        // options: a model's own array length is the truth, where a
        // configured-but-unbuilt model would otherwise be described as though
        // it had run.
        seq_bias_context_length: (!res.bias_dump.obs5_seq.is_empty())
            .then_some(salmon_model::seqbias::CONTEXT_LENGTH),
        gc_bias_bins: (!res.bias_dump.obs_gc.is_empty()).then_some(res.bias_dump.obs_gc.len()),
        pos_bias_bins: res.bias_dump.obs5_pos.first().map(|first| PosBiasShape {
            length_classes: res.bias_dump.obs5_pos.len(),
            bins_per_class: first.len(),
        }),
        // What the RAD says its producer was; a BAM input has no RAD to ask, and
        // an older or foreign RAD does not record it, so both fall back to the
        // value this path has always reported.
        mapping_type: res
            .provenance
            .mapping_type
            .map_or("alignment", |m| m.as_str())
            .to_string(),
        keep_duplicates: res
            .provenance
            .index
            .as_ref()
            .and_then(|p| p.keep_duplicates),
        index_seq_hash: index_prov.seq_hash,
        index_name_hash: index_prov.name_hash,
        index_seq_hash512: index_prov.seq_hash512,
        index_name_hash512: index_prov.name_hash512,
        index_decoy_seq_hash: index_prov.decoy_seq_hash,
        index_decoy_name_hash: index_prov.decoy_name_hash,
        num_valid_targets: rows.len(),
        // The decoy block this writer actually held back, derived from the same
        // `rows` split so the two counts always partition the references
        // instead of contradicting each other (previously hardcoded 0 even for
        // a decoy-aware index, while `num_decoy_fragments` reported the real
        // tally). A RAD without the recorded boundary (BAM input, piscem, or
        // written before the tags existed) excludes nothing, so 0 there is this
        // output's true decoy count, not a placeholder — any decoys it does
        // carry are indistinguishable and are counted in `num_valid_targets`,
        // exactly as they appear in `quant.sf`.
        num_decoy_targets: res.names.len() - rows.len(),
        num_eq_classes: res.num_eq_classes,
        serialized_eq_classes: opts.dump_eq || opts.dump_eq_weights,
        eq_class_properties,
        length_classes: res.length_classes.clone(),
        num_processed: res.num_processed,
        num_mapped: res.num_mapped,
        num_dovetail_fragments: counters.map_or(0, |c| c.num_dovetail),
        num_fragments_filtered_vm: counters.map_or(0, |c| c.num_filtered_vm),
        num_alignments_below_threshold_for_mapped_fragments_vm: counters
            .map_or(0, |c| c.num_below_threshold_vm),
        percent_mapped: pct,
        // From the RAD-baked mapping counters, like its three siblings above;
        // 0 when the producing pass predates the counter (#1140; previously
        // hardcoded 0 while the loaded value sat unused).
        num_decoy_fragments: res.provenance.counters.map_or(0, |c| c.num_decoy_fragments),
        inference_truncated_mass: res.inference_truncated_mass,
        num_bootstraps: res.bootstraps.len() as u32,
        replicate_seed: (!res.bootstraps.is_empty()).then_some(opts.seed),
        posterior_sampler: res.posterior_report.as_ref().map(Into::into),
        num_orphan: res.num_orphan,
        meta_info_complete: incomplete_meta_info_fields.is_empty(),
        incomplete_meta_info_fields,
        alignment_provenance,
        range_factorization_bins: opts.range_factorization_bins,
        num_em_iterations: res.em_iters,
        em_converged: res.em_converged,
        em_components: res.em_components.as_ref().map(|c| c.to_meta()),
        detected_library_type: res.detected_library_type.clone(),
        inference_path: "deterministic",
        total_time_seconds: res.total_seconds,
        peak_rss_kb: res.peak_rss_kb,
        // The run's own diagnostics, the library-format warnings, and any
        // driver-supplied diagnostics (`extra_diagnostics`, e.g. phase 1's
        // AS-tag warning), so `meta_info.json` carries every machine-readable
        // concern (#1140). Appended here, in the shared writer, so the field's
        // promise holds on every driver.
        diagnostics: {
            let mut d = res.diagnostics.clone();
            d.extend(lib_diags.iter().cloned());
            d.extend(run.extra_diagnostics.iter().cloned());
            d
        },
        call: "quant".to_string(),
        start_time: res.start_time.clone(),
        end_time: crate::asctime_now(),
    };

    write_output_set(&OutputSet {
        dir: &run.output_dir,
        names: &res.names,
        lengths: &res.lengths,
        rows: &rows,
        // Skipped under --skipQuant (no abundances), like salmon.
        quant: (!opts.skip_quant).then_some(QuantTable {
            eff_lengths: &res.eff_lengths,
            tpm: &res.tpm,
            counts: &res.counts,
            sig_digits: opts.sig_digits,
        }),
        cmd_info: &CmdInfo::new(&run.input, &opts.lib_type, &run.output_dir),
        lib_format_counts: &lib_counts,
        meta: &meta,
        bootstraps: &res.bootstraps,
        frag_len_dist: &res.frag_len_dist,
        bias_dump: &res.bias_dump,
        dump_bias_models: opts.dump_bias_models,
        ambig: Some((&res.ambig.0, &res.ambig.1)),
        log: LogSummary {
            // `RunInput::Reads` marks the integrated reads flow, the same
            // signal the invocation record and the fragment-length provenance
            // use.
            kind: if run.input.is_reads() {
                LogKind::Reads
            } else {
                LogKind::Alignments
            },
            start_time: &res.start_time,
            library_type: &opts.lib_type,
            sketch: matches!(&run.input, RunInput::Reads(inv) if inv.sketch),
            num_processed: res.num_processed,
            num_mapped: res.num_mapped,
            num_eq_classes: res.num_eq_classes,
            frag_len_mean: res.frag_len_mean,
            frag_len_sd: res.frag_len_sd,
        },
    })
}

#[cfg(test)]
mod posterior_meta_tests {
    use super::*;

    /// The discard counts appear in `meta_info.json` only when something was
    /// left out, so ordinary runs keep the same keys.
    #[test]
    fn discard_counts_are_written_only_when_nonzero() {
        let mut m = PosteriorSamplerMeta {
            engine: "gibbs",
            chain_lengths: vec![2],
            prior_unit: "transcript",
            num_samples: 2,
            thinning_factor: 16,
            min_transcript_prior: 1.0,
            dropped_classes: 0,
            dropped_fragments: 0,
            nuts: None,
        };
        let v = serde_json::to_value(&m).unwrap();
        assert!(v.get("dropped_classes").is_none() && v.get("dropped_fragments").is_none());
        (m.dropped_classes, m.dropped_fragments) = (1, 40);
        let v = serde_json::to_value(&m).unwrap();
        assert_eq!(
            (
                v["dropped_classes"].as_u64(),
                v["dropped_fragments"].as_u64()
            ),
            (Some(1), Some(40))
        );
    }
}
