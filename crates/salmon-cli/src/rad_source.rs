//! The one driver behind every `salmon quant` input mode.
//!
//! Whatever the input, a run is the same two steps: get a RAD of fragment
//! placements, then quantify it ([`quantify_rad`]). The input modes differ
//! only in the first step — [`RadSource`] says where the RAD comes from — and
//! everything around the two steps is shared and written once, in
//! [`run`]: where an intermediate RAD lives, what is cleared from the output
//! directory before the run, what is cleaned up when a step fails, and what
//! is kept when the run succeeds.

use std::path::{Path, PathBuf};

use anyhow::{Context, Result};

use salmon_align::{
    project_genome_bam_to_rad, quantify_rad, write_alignment_rad, BamInput, GenomeProjectOptions,
    InferenceOptions, QuantRun, RunInput,
};
use salmon_quant::{map_to_rad, ChunkCodec, MapOptions};

use crate::{write_gene_level, GeneMapOpts, ProgressGuard};

// This module is the body of `salmon quant`, so its messages keep the binary's
// own log target (`salmon:`), as they had when they lived in `main.rs`.
macro_rules! info {
    ($($arg:tt)*) => { tracing::info!(target: "salmon", $($arg)*) };
}
macro_rules! warn {
    ($($arg:tt)*) => { tracing::warn!(target: "salmon", $($arg)*) };
}

/// Where a run's RAD comes from.
pub(crate) enum RadSource {
    /// Reads (`-1/-2`, `-r`): salmon maps them against an index.
    Reads {
        map: Box<MapOptions>,
        /// The live mapping spinner, owned here so it can be stopped the
        /// moment mapping finishes (its counters do not advance afterwards).
        spinner: Option<ProgressGuard>,
    },
    /// A transcriptome BAM (`-a`): its placements are written out as they
    /// are, scored by the `AS` tag or by the alignment error model.
    TranscriptomeBam { input: BamInput, codec: ChunkCodec },
    /// A genome BAM plus an annotation (`-a --annotation`): its spliced
    /// alignments are projected into transcript coordinates.
    GenomeBam {
        project: GenomeProjectOptions,
        /// `-t`, recorded in `cmd_info.json` (projection reconstructs the
        /// transcript sequences itself and does not read it)
        targets: Option<PathBuf>,
    },
    /// A RAD the user supplied (`--rad`): there is nothing to produce.
    ExistingRad {
        rad: PathBuf,
        targets: Option<PathBuf>,
    },
}

/// The `--writeRad` / `--radScratchDir` / `--keepRad` request: where a RAD this
/// run produces should live and whether it outlives the run.
#[derive(Debug, Clone, Default)]
pub(crate) struct RadPlacement {
    /// `--writeRad PATH`: honoured, and always kept — it was a requested output
    pub(crate) write_rad: Option<PathBuf>,
    /// `--radScratchDir DIR`: where an intermediate goes instead of the output
    /// directory
    pub(crate) scratch_dir: Option<PathBuf>,
    /// `--keepRad`: do not remove the intermediate on success
    pub(crate) keep_rad: bool,
}

/// What producing the RAD left for the quantification pass.
struct Produced {
    /// when the producing pass started (asctime), reported as the run's start
    start_time: String,
    /// reference sequences the pass has in hand for bias correction
    ref_seqs: Option<salmon_core::RefSeqs>,
    /// diagnostics born in the producing pass, for `meta_info.json`
    extra_diagnostics: Vec<salmon_core::Diagnostic>,
}

impl RadSource {
    /// What the run was given, for the metadata.
    fn run_input(&self) -> RunInput {
        match self {
            RadSource::Reads { map, .. } => RunInput::Reads(map.invocation()),
            RadSource::TranscriptomeBam { input, .. } => RunInput::Alignments {
                alignments: input.bam.clone(),
                targets: input.transcripts.clone(),
            },
            RadSource::GenomeBam { project, targets } => RunInput::Alignments {
                alignments: project.bam.clone(),
                targets: targets.clone(),
            },
            RadSource::ExistingRad { rad, targets } => RunInput::Rad {
                rad: rad.clone(),
                targets: targets.clone(),
            },
        }
    }

    /// File stem of the intermediate RAD this source writes; `None` for a
    /// supplied RAD.
    fn intermediate_stem(&self) -> Option<&'static str> {
        match self {
            RadSource::Reads { .. } => Some("intermediate_mappings"),
            RadSource::TranscriptomeBam { .. } => Some("intermediate_alignments"),
            RadSource::GenomeBam { .. } => Some("genome_projected"),
            RadSource::ExistingRad { .. } => None,
        }
    }

    /// How the log names the RAD being quantified.
    fn rad_label(&self) -> &'static str {
        match self {
            RadSource::Reads { .. } | RadSource::TranscriptomeBam { .. } => "intermediate RAD",
            RadSource::GenomeBam { .. } => "projected RAD",
            RadSource::ExistingRad { .. } => "RAD",
        }
    }

    /// Error context when producing the RAD fails.
    fn produce_failed(&self) -> &'static str {
        match self {
            RadSource::Reads { .. } => "deterministic mapping pass failed",
            RadSource::TranscriptomeBam { .. } => "deterministic alignment RAD-write pass failed",
            RadSource::GenomeBam { .. } => "genome projection pass failed",
            RadSource::ExistingRad { .. } => "reading the RAD failed",
        }
    }

    /// Error context when quantifying the RAD fails.
    fn quantify_failed(&self) -> &'static str {
        match self {
            RadSource::Reads { .. } | RadSource::TranscriptomeBam { .. } => {
                "deterministic requant pass failed"
            }
            RadSource::GenomeBam { .. } => "genome-projected quantification failed",
            RadSource::ExistingRad { .. } => "RAD-input quantification failed",
        }
    }

    /// Total size of the input files, for the intermediate-RAD space
    /// preflight.
    fn input_bytes(&self) -> u64 {
        match self {
            RadSource::Reads { map, .. } => total_file_bytes(
                map.mates1
                    .iter()
                    .chain(map.mates2.iter())
                    .chain(map.unmated.iter()),
            ),
            RadSource::TranscriptomeBam { input, .. } => {
                total_file_bytes(std::iter::once(&input.bam))
            }
            RadSource::GenomeBam { project, .. } => total_file_bytes(std::iter::once(&project.bam)),
            RadSource::ExistingRad { .. } => 0,
        }
    }

    /// Phase 1: write this source's fragments to a RAD at `rad_path`, baking
    /// the order-independent fragment-length distribution and library format
    /// (and rough seed abundances when bias correction is requested) into its
    /// header, so that quantifying it is a single pass whose result does not
    /// depend on the thread count.
    ///
    /// A reads run that stops here (`--skipQuant`) also writes its
    /// mapping-only metadata: the mapping pass is then the run's last pass.
    fn produce(&mut self, inf: &InferenceOptions, rad_path: &Path) -> Result<Produced> {
        match self {
            RadSource::Reads { map, spinner } => {
                // The mapping pass returns its counters and writes no
                // metadata: a run that goes on to quantify reports everything
                // once, at the end. Only when mapping is the whole run is
                // this pass's own account the run's output.
                let res = map_to_rad(map, inf, rad_path)?;
                if inf.skip_quant {
                    info!("writing results to {}", map.output_dir.display());
                    salmon_quant::write_mapping_outputs(map, inf, &res)?;
                }
                drop(spinner.take()); // stop + clear the mapping spinner before phase-2 logging
                info!(
                    "deterministic: mapped {} / {} fragments ({:.2}%); quantifying from intermediate RAD",
                    res.num_mapped,
                    res.num_processed,
                    percent(res.num_mapped, res.num_processed)
                );
                Ok(Produced {
                    start_time: res.start_time,
                    ref_seqs: None,
                    extra_diagnostics: Vec::new(),
                })
            }
            RadSource::TranscriptomeBam { input, codec } => {
                let start_time = salmon_align::asctime_now();
                let summary = write_alignment_rad(input, inf, rad_path, *codec)?;
                info!(
                    "deterministic: wrote {} / {} fragments ({:.2}%) to the intermediate RAD; quantifying",
                    summary.num_mapped,
                    summary.num_processed,
                    percent(summary.num_mapped, summary.num_processed)
                );
                // The unusable-`AS` verdict is born here, but `meta_info.json`
                // is written by the quantification pass — hand it across so
                // pipelines that only keep the output directory see it in
                // `diagnostics`, not just the log (#1140).
                let extra_diagnostics = summary
                    .score_tag_warning
                    .iter()
                    .map(|w| {
                        salmon_core::Diagnostic::new(
                            "bam_score_tags_unusable",
                            "warning",
                            w.clone(),
                        )
                    })
                    .collect();
                Ok(Produced {
                    start_time,
                    ref_seqs: None,
                    extra_diagnostics,
                })
            }
            RadSource::GenomeBam { project, .. } => {
                let start_time = salmon_align::asctime_now();
                let art = project_genome_bam_to_rad(project, inf, rad_path)?;
                info!(
                    "projected {} / {} read groups ({:.2}%) onto {} annotated transcripts; quantifying",
                    art.num_mapped,
                    art.num_processed,
                    percent(art.num_mapped, art.num_processed),
                    art.names.len()
                );
                Ok(Produced {
                    start_time,
                    // The reconstructed transcript sequences, for bias
                    // correction (no `-t` needed).
                    ref_seqs: art.ref_seqs,
                    extra_diagnostics: Vec::new(),
                })
            }
            RadSource::ExistingRad { .. } => {
                unreachable!("a supplied RAD has no producing pass")
            }
        }
    }

    /// Reference sequences this source can hand to bias correction beyond
    /// what [`Self::produce`] returned: a reads run reads them from its index
    /// (which carries them by construction — the reads were just mapped
    /// against it), so `--seqBias`/`--gcBias` need no separate `-t`. Only
    /// seq/GC bias read the reference bases; positional bias needs just the
    /// transcript lengths, which the RAD header carries.
    fn index_ref_seqs(&self, inf: &InferenceOptions) -> Result<Option<salmon_core::RefSeqs>> {
        match self {
            RadSource::Reads { map, .. } if inf.seq_bias || inf.gc_bias => Ok(Some(
                salmon_index::load_ref_seqs(&map.index_dir)
                    .context("loading reference sequences from the index for deterministic bias")?,
            )),
            _ => Ok(None),
        }
    }
}

/// `100 * part / whole`, and 0 for an empty whole.
fn percent(part: u64, whole: u64) -> f64 {
    if whole > 0 {
        100.0 * part as f64 / whole as f64
    } else {
        0.0
    }
}

/// The RAD a run quantifies, and what may be done with the file.
struct RadFile {
    path: PathBuf,
    /// this run writes it (`false` for a RAD the user supplied)
    produced_here: bool,
    /// the user named the path (`--rad`, `--writeRad`): it is theirs, and is
    /// never removed — not even after a failed pass, when it is evidence
    user_named: bool,
    /// it outlives a successful run. When `false` it is an intermediate, and a
    /// failed run removes it too: the failure that fills a disk is precisely
    /// the one where the user needs the space back (#1140).
    keep: bool,
}

impl RadFile {
    /// Decide where `source`'s RAD lives and make sure the run can write
    /// there: a supplied RAD stays where it is; a produced one goes to
    /// `--writeRad`, else `--radScratchDir`, else the output directory.
    fn locate(
        source: &RadSource,
        inf: &InferenceOptions,
        out_dir: &Path,
        placement: &RadPlacement,
    ) -> Result<Self> {
        match source {
            RadSource::ExistingRad { rad, .. } => {
                // Fail on an unwritable output directory *before* reading the RAD
                // and running the EM, as the producing drivers do by creating it
                // for their intermediate. Without this the run did the whole job
                // and then discarded it (#1162). `aux_info` rather than the
                // output directory alone, because that is the one the write
                // actually failed on: creating only the parent would still
                // succeed for an existing-but-read-only `-o`.
                std::fs::create_dir_all(out_dir.join("aux_info")).with_context(|| {
                    format!(
                        "creating output directory {} (needed before quantification; \
                         check that it is writable)",
                        out_dir.display()
                    )
                })?;
                Ok(RadFile {
                    path: rad.clone(),
                    produced_here: false,
                    user_named: true,
                    keep: true,
                })
            }
            _ => {
                let explicit = placement.write_rad.is_some();
                if explicit && placement.scratch_dir.is_some() {
                    warn!("--radScratchDir is ignored when --writeRad names an explicit path");
                }
                // Scratch placement is for intermediates. Under `--skipQuant` no
                // abundances are estimated and the RAD is the run's output, so it
                // belongs in the output directory under its stable name rather
                // than pid-suffixed on a scratch volume nothing was meant to be
                // kept in. An explicit `--writeRad` still wins over both.
                let deliverable = inf.skip_quant;
                if deliverable && !explicit && placement.scratch_dir.is_some() {
                    info!(
                        "--skipQuant makes the RAD this run's output, so it is written to the output \
                         directory rather than to --radScratchDir"
                    );
                }
                let rad_path = match &placement.write_rad {
                    Some(p) => p.clone(),
                    None => intermediate_rad_path(
                        out_dir,
                        if deliverable {
                            None
                        } else {
                            placement.scratch_dir.as_deref()
                        },
                        source
                            .intermediate_stem()
                            .expect("a producing source names its intermediate"),
                    )?,
                };
                // The RAD writer opens its file before the producing pass, so the
                // output directory (where the default intermediate lives) must
                // exist first.
                std::fs::create_dir_all(out_dir)
                    .with_context(|| format!("creating output directory {}", out_dir.display()))?;
                preflight_rad_space(&rad_path, source.input_bytes());
                Ok(RadFile {
                    path: rad_path,
                    produced_here: true,
                    user_named: explicit,
                    keep: explicit || placement.keep_rad || deliverable,
                })
            }
        }
    }
}

/// Run `salmon quant` from `source`: produce the RAD (unless one was
/// supplied), quantify it, aggregate to gene level when asked, and leave the
/// output directory and any intermediate in the state the outcome calls for.
///
/// Because the fragment-length distribution is fixed before
/// equivalence-class assembly, the result is byte-identical across runs and
/// thread counts for every source.
pub(crate) fn run(
    mut source: RadSource,
    inf: &InferenceOptions,
    out_dir: &Path,
    placement: &RadPlacement,
    gene_map: Option<&GeneMapOpts>,
) -> Result<()> {
    // Wall-clock accounting spans both phases: the quantification pass writes
    // the run's `meta_info.json`, and its `total_time_seconds` must cover the
    // whole run, not just the requant (#1140: a 10M-pair run otherwise
    // reports ~0.4s against minutes of wall).
    let run_start = std::time::Instant::now();
    let label = source.rad_label();
    let mut run = QuantRun::new(source.run_input(), out_dir.to_path_buf());

    let rad = RadFile::locate(&source, inf, out_dir, placement)?;
    let rad_path = rad.path.as_path();
    remove_previous_quant_files(out_dir)?;

    // ---- phase 1: produce the RAD ------------------------------------------
    if rad.produced_here {
        let produced = match source.produce(inf, rad_path) {
            Ok(p) => p,
            Err(e) => {
                if !rad.user_named {
                    cleanup_intermediate_rad(rad_path);
                }
                return Err(e).context(source.produce_failed());
            }
        };
        // A reads run under `--skipQuant` ends here: its mapping pass has
        // written the run's metadata, and the RAD is the deliverable rather
        // than an intermediate. (For alignment input the same flag goes
        // through the quantification pass below, which then skips the
        // estimation: those drivers have always reported that way.)
        if inf.skip_quant && matches!(source, RadSource::Reads { .. }) {
            // The classes are built by the quantification pass, which is
            // exactly the pass `--skipQuant` asks not to run, so there is
            // nothing to dump. Saying so beats writing no file and no
            // explanation.
            if inf.dump_eq || inf.dump_eq_weights {
                warn!(
                    "--dumpEq/--dumpEqWeights has nothing to write under --skipQuant --deterministic: \
                     equivalence classes are built by the quantification pass, which --skipQuant \
                     skips. Quantify the RAD that was kept with `--rad {} --dumpEq` to produce them.",
                    rad_path.display()
                );
            }
            // Same notice as the other sources give, so -g is not dropped
            // silently (#1314).
            if gene_map.is_some() {
                info!(
                    "--skipQuant: gene-level aggregation (-g) skipped — no abundances were estimated"
                );
            }
            info!(
                "--skipQuant: mapping only; the RAD at {} is the output",
                rad_path.display()
            );
            return Ok(());
        }
        run.ref_seqs = produced.ref_seqs;
        run.extra_diagnostics = produced.extra_diagnostics;
        run.external_start_time = Some(produced.start_time);
    }

    // ---- phase 2: quantify the RAD -----------------------------------------
    // (fixed baked FLD + library format ⇒ order-independent eq-classes + EM)
    let quantified = (|| {
        if let Some(seqs) = source.index_ref_seqs(inf)? {
            run.ref_seqs = Some(seqs);
        }
        if rad.produced_here {
            run.prior_seconds = run_start.elapsed().as_secs_f64();
        }
        quantify_rad(inf, &run, rad_path).context(source.quantify_failed())
    })();
    let res = match quantified {
        Ok(r) => r,
        Err(e) => {
            if !rad.keep {
                cleanup_intermediate_rad(rad_path);
            }
            return Err(e);
        }
    };
    info!(
        "{} fragments from {label}, {} quantified ({:.2}%); {} equivalence classes",
        res.num_processed,
        res.num_mapped,
        percent(res.num_mapped, res.num_processed),
        res.num_eq_classes
    );
    // `--skipQuant` estimates no abundances; aggregating the zero rows to gene
    // level would announce success over an empty result (#1140).
    let gene_result = if inf.skip_quant && gene_map.is_some() {
        info!("--skipQuant: gene-level aggregation (-g) skipped — no abundances were estimated");
        Ok(())
    } else if let Some(gm) = gene_map {
        write_gene_level(
            out_dir,
            gm,
            &res.quant_rows(),
            &res.names,
            &res.lengths,
            &res.eff_lengths,
            &res.tpm,
            &res.counts,
        )
    } else {
        Ok(())
    };
    // Remove the intermediate unless kept (an explicit --writeRad path, or the
    // deliverable of a --skipQuant run, always is).
    if rad.produced_here {
        if rad.keep {
            info!("kept {label} at {}", rad_path.display());
        } else if let Err(e) = std::fs::remove_file(rad_path) {
            warn!("could not remove {label} {}: {e}", rad_path.display());
        }
    }
    gene_result
}

/// Where a two-phase run's salmon-owned intermediate RAD lives: in
/// `--radScratchDir` when given (created if needed; suffixed with the pid and the
/// start time so concurrent runs sharing one scratch volume cannot collide — a pid
/// alone repeats across containers and nodes), else under the output directory as
/// before.
fn intermediate_rad_path(
    out_dir: &Path,
    scratch_dir: Option<&Path>,
    stem: &str,
) -> Result<PathBuf> {
    match scratch_dir {
        Some(d) => {
            std::fs::create_dir_all(d)
                .with_context(|| format!("creating --radScratchDir {}", d.display()))?;
            let nanos = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map_or(0, |t| t.as_nanos());
            Ok(d.join(format!("{stem}-{}-{nanos:x}.rad", std::process::id())))
        }
        None => Ok(out_dir.join(format!("{stem}.rad"))),
    }
}

/// Best-effort removal of a salmon-owned intermediate RAD after a failed phase:
/// the finalized file if it exists, and any `.partial-*` sibling a failed
/// mapping pass left behind. The failure that fills a disk is precisely the one
/// where the user needs the space back (#1140); an explicit `--writeRad` path
/// is user-owned evidence and is never cleaned here.
fn cleanup_intermediate_rad(path: &Path) {
    let _ = std::fs::remove_file(path);
    if let (Some(dir), Some(name)) = (path.parent(), path.file_name().and_then(|n| n.to_str())) {
        let prefix = format!("{name}.partial-");
        if let Ok(rd) = std::fs::read_dir(dir) {
            for e in rd.flatten() {
                if e.file_name()
                    .to_str()
                    .is_some_and(|n| n.starts_with(&prefix))
                {
                    let _ = std::fs::remove_file(e.path());
                }
            }
        }
    }
}

/// Total size of the given input files, for the intermediate-RAD space
/// preflight; unreadable paths contribute 0 (the mapping pass will report them
/// properly).
fn total_file_bytes<'a>(paths: impl IntoIterator<Item = &'a PathBuf>) -> u64 {
    paths
        .into_iter()
        .filter_map(|p| std::fs::metadata(p).ok())
        .map(|m| m.len())
        .sum()
}

/// Warn up front when the volume that will hold the intermediate RAD has less
/// free space than the total compressed input. The lz4 intermediate is
/// typically of the same order as the compressed input (and grows with the
/// multimapping rate, so no fixed per-fragment constant is safe — #1140); this
/// is a warning rather than an error because the estimate is a proxy, and the
/// RAD writer's periodic low-space check turns a genuinely filling disk into a
/// prompt, actionable failure.
fn preflight_rad_space(rad_path: &Path, input_bytes: u64) {
    let dir = rad_path.parent().unwrap_or(Path::new("."));
    if let Some(free) = salmon_core::free_disk_bytes(dir) {
        if free < input_bytes {
            let gib = |b: u64| b as f64 / (1024.0 * 1024.0 * 1024.0);
            warn!(
                "{} has {:.1} GiB free, less than the {:.1} GiB of input; the \
                 deterministic intermediate RAD is typically of the same order as \
                 the compressed input and may not fit. Consider --radScratchDir \
                 <dir> (e.g. /dev/shm or node-local scratch) or --radCompress zstd.",
                dir.display(),
                gib(free),
                gib(input_bytes)
            );
        }
    }
}

/// Remove the previous run's abundance tables before this one starts. Results
/// are written as the run goes, so one killed partway would otherwise leave them
/// beside new metadata, where a later step reads the two as one result.
fn remove_previous_quant_files(out_dir: &Path) -> Result<()> {
    for name in ["quant.sf", "quant.genes.sf"] {
        let path = out_dir.join(name);
        match std::fs::remove_file(&path) {
            Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
                return Err(e).with_context(|| format!("removing old {}", path.display()));
            }
            _ => {}
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The salmon-owned intermediate goes to the scratch dir (pid-suffixed so
    /// concurrent runs sharing one scratch volume cannot collide) when given,
    /// else under the output directory with the historical fixed name.
    #[test]
    fn intermediate_rad_path_placement() {
        let tmp = tempfile::tempdir().unwrap();
        let out = tmp.path().join("out");
        let scratch = tmp.path().join("scratch");

        let p = intermediate_rad_path(&out, None, "intermediate_mappings").unwrap();
        assert_eq!(p, out.join("intermediate_mappings.rad"));

        let p = intermediate_rad_path(&out, Some(&scratch), "intermediate_mappings").unwrap();
        assert!(scratch.is_dir(), "scratch dir must be created");
        assert_eq!(p.parent().unwrap(), scratch);
        let name = p.file_name().unwrap().to_str().unwrap();
        assert!(
            name.starts_with("intermediate_mappings-") && name.ends_with(".rad"),
            "pid-suffixed name, got {name}"
        );
        // The pid alone repeats across containers and nodes; the start time
        // after it keeps two such runs apart.
        let pid = format!("intermediate_mappings-{}-", std::process::id());
        assert!(
            name.strip_prefix(&pid)
                .and_then(|r| r.strip_suffix(".rad"))
                .is_some_and(|t| !t.is_empty() && t.bytes().all(|b| b.is_ascii_hexdigit())),
            "pid and start time in the name, got {name}"
        );
    }

    /// After a failed pass, cleanup removes the finalized intermediate and any
    /// `.partial-*` sibling, and touches nothing else in the directory.
    #[test]
    fn cleanup_intermediate_rad_removes_file_and_partials() {
        let tmp = tempfile::tempdir().unwrap();
        let rad = tmp.path().join("intermediate_mappings.rad");
        let partial = tmp.path().join("intermediate_mappings.rad.partial-12345");
        let bystander = tmp.path().join("quant.sf");
        std::fs::write(&rad, b"x").unwrap();
        std::fs::write(&partial, b"x").unwrap();
        std::fs::write(&bystander, b"x").unwrap();

        cleanup_intermediate_rad(&rad);
        assert!(!rad.exists());
        assert!(!partial.exists());
        assert!(bystander.exists());

        // Idempotent on an already-clean directory.
        cleanup_intermediate_rad(&rad);
    }
}
