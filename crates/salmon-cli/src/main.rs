//! `salmon` command-line interface (Rust port).
//!
//! # What this layer does
//!
//! Almost nothing, deliberately. Its job is to turn a command line into one of
//! the option structs the library crates take (`IndexBuildOptions`,
//! `InferenceOptions` plus one small per-input struct, …), call the
//! corresponding entry point, and report the result. All the science lives in those crates, which is why
//! they can be used as libraries and tested without a command line.
//!
//! What does live here is everything that only matters to a person at a
//! terminal: argument validation and conflict detection, the progress bar,
//! logging setup, and choosing which mode a given combination of flags means.
//!
//! **A note on doc comments below.** The `///` comments on the argument structs
//! are not just documentation — `clap` turns them verbatim into the `--help`
//! text a user sees. So they are written for users, and anything addressed to a
//! reader of the source is a plain `//` comment instead.
//!
//! Provides the two most-used subcommands so far: `index` (build a salmon
//! index over a transcriptome) and `quant` (quantify from FASTQ reads, via
//! selective alignment or the pseudoalignment-only `--sketch` path). Flag
//! names mirror C++ salmon where they overlap. Alignment-based `quant -a`
//! (deterministic, including genome-BAM projection via
//! `--annotation`) and `quantmerge` are fully implemented; `alevin` is a
//! permanent redirect to the alevin-fry ecosystem.

use std::path::PathBuf;

use anyhow::{Context, Result};
use clap::{Args, Parser, Subcommand};

// The global allocator (mimalloc by default). See the module for why the quant
// hot path is sensitive to this and how the diagnostic features select it.
mod global_alloc;
mod rad_source;

use salmon_align::{BamInput, ExplicitFldArgs, FldPolicy, GenomeProjectOptions, InferenceOptions};
use salmon_index::{build as build_index, IndexBuildOptions};
use salmon_quant::{
    ChunkCodec, EmAccel, EmStop, MapOptions, PosteriorSampler, ProgressCounters,
    POSTERIOR_PRIOR_LIMIT,
};

use rad_source::{RadPlacement, RadSource};

use std::io::IsTerminal;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};

// ---------------------------------------------------------------------------
// Progress display
//
// A long run needs to show that it is making progress, but log lines and a live
// spinner both write to the terminal and will garble each other. The two types
// below solve that by routing every log write through the progress bar, which
// knows how to clear and redraw itself around foreign output.
// ---------------------------------------------------------------------------

/// The active mapping progress bar, if one is being shown. Tracing log writes
/// route through its `suspend` so status lines print cleanly above the live
/// spinner instead of garbling it.
static ACTIVE_PROGRESS: Mutex<Option<indicatif::ProgressBar>> = Mutex::new(None);

/// `tracing` writer that prints through the active progress bar (if any), so
/// log output and the spinner coexist; otherwise writes straight to stderr.
/// Keeps all status/progress on the same handle (stderr), matching C++ salmon.
#[derive(Clone, Copy)]
struct ProgressAwareWriter;
impl std::io::Write for ProgressAwareWriter {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match ACTIVE_PROGRESS.lock().unwrap().as_ref() {
            Some(pb) => pb.suspend(|| std::io::stderr().write_all(buf))?,
            None => std::io::stderr().write_all(buf)?,
        }
        Ok(buf.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        std::io::stderr().flush()
    }
}
impl tracing_subscriber::fmt::MakeWriter<'_> for ProgressAwareWriter {
    type Writer = ProgressAwareWriter;
    fn make_writer(&self) -> Self::Writer {
        *self
    }
}

/// RAII handle for the live mapping spinner: spawns a thread that polls the
/// shared [`ProgressCounters`] and updates the spinner; on drop it stops the
/// thread, clears the bar, and unregisters it.
struct ProgressGuard {
    bar: indicatif::ProgressBar,
    stop: Arc<AtomicBool>,
    handle: Option<std::thread::JoinHandle<()>>,
}

impl ProgressGuard {
    /// Start a mapping spinner driven by `counters`.
    fn start(counters: Arc<ProgressCounters>) -> Self {
        let bar = indicatif::ProgressBar::new_spinner();
        // A swimming-salmon spinner, a dimmed elapsed clock, and humanized live
        // counts: "<fish>  [elapsed]  N fragments · R/s · M mapped (P%)".
        bar.set_style(
            indicatif::ProgressStyle::with_template(
                "{spinner:.green.bold} {elapsed_precise:.dim}  {msg}",
            )
            .unwrap_or_else(|_| indicatif::ProgressStyle::default_spinner())
            .tick_strings(&[
                "><(((°>      ",
                " ><(((°>     ",
                "  ><(((°>    ",
                "   ><(((°>   ",
                "    ><(((°>  ",
                "     ><(((°> ",
                "      ><(((°>",
            ]),
        );
        // ~4 Hz repaint — lively but light over SSH/tmux.
        bar.enable_steady_tick(std::time::Duration::from_millis(250));
        *ACTIVE_PROGRESS.lock().unwrap() = Some(bar.clone());
        let stop = Arc::new(AtomicBool::new(false));
        let (bc, sc) = (bar.clone(), stop.clone());
        let handle = std::thread::spawn(move || {
            let start = std::time::Instant::now();
            while !sc.load(Ordering::Relaxed) {
                let p = counters.processed.load(Ordering::Relaxed);
                let m = counters.mapped.load(Ordering::Relaxed);
                let secs = start.elapsed().as_secs_f64().max(1e-3);
                let rate = (p as f64 / secs) as u64;
                let pct = if p > 0 {
                    100.0 * m as f64 / p as f64
                } else {
                    0.0
                };
                bc.set_message(format!(
                    "{} fragments · {}/s · {} mapped ({pct:.1}%)",
                    indicatif::HumanCount(p),
                    indicatif::HumanCount(rate),
                    indicatif::HumanCount(m),
                ));
                std::thread::sleep(std::time::Duration::from_millis(500));
            }
        });
        ProgressGuard {
            bar,
            stop,
            handle: Some(handle),
        }
    }
}

impl Drop for ProgressGuard {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
        if let Some(h) = self.handle.take() {
            let _ = h.join();
        }
        self.bar.finish_and_clear();
        *ACTIVE_PROGRESS.lock().unwrap() = None;
    }
}

#[derive(Parser)]
#[command(name = "salmon", version, about = "RNA-seq transcript quantification")]
struct Cli {
    #[command(subcommand)]
    command: Command,
    /// Reduce logging to warnings and errors only.
    #[arg(short = 'q', long = "quiet", global = true)]
    quiet: bool,
    /// Accepted for compatibility with C++ salmon. salmon 2.0 never contacts the
    /// network to check for a newer release, so this flag (and the
    /// `SALMON_NO_VERSION_CHECK` environment variable) is a no-op.
    #[arg(long = "no-version-check", global = true)]
    no_version_check: bool,
}

/// CLI surface for [`EmAccel`]: the EM/VBEM convergence acceleration scheme.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, clap::ValueEnum)]
enum EmAccelArg {
    /// Plain fixed-point iteration; output unchanged from historical salmon.
    #[default]
    None,
    /// SQUAREM acceleration (same fixpoint, far fewer M-steps; not byte-identical).
    Squarem,
    /// DAAREM: damped Anderson acceleration over a window of past iterates. The
    /// fastest option with plain EM (`--useEM`); not supported with VBEM, the
    /// default optimizer. Not byte-identical.
    Daarem,
}

impl From<EmAccelArg> for EmAccel {
    fn from(a: EmAccelArg) -> Self {
        match a {
            EmAccelArg::None => EmAccel::None,
            EmAccelArg::Squarem => EmAccel::Squarem,
            EmAccelArg::Daarem => EmAccel::Daarem,
        }
    }
}

/// CLI surface for [`PosteriorSampler`]: the engine that draws the
/// `--numGibbsSamples` posterior samples.
#[derive(Copy, Clone, Debug, PartialEq, Eq, clap::ValueEnum)]
enum PosteriorSamplerArg {
    /// salmon's data-augmentation Gibbs sampler (the default).
    Gibbs,
    /// The blocked No-U-Turn sampler targets the same posterior and can
    /// mix faster than Gibbs on highly expressed, near-identical isoforms.
    /// A flat prior must be at least 0.05 per transcript. Length scaling
    /// requires --vbPrior of at least 0.5. --gibbsPrior sets a flat prior.
    Nuts,
}

impl From<PosteriorSamplerArg> for PosteriorSampler {
    fn from(a: PosteriorSamplerArg) -> Self {
        match a {
            PosteriorSamplerArg::Gibbs => PosteriorSampler::Gibbs,
            PosteriorSamplerArg::Nuts => PosteriorSampler::Nuts,
        }
    }
}

/// CLI surface for [`EmStop`]: when an unaccelerated EM/VBEM run stops.
#[derive(Copy, Clone, Debug, PartialEq, Eq, clap::ValueEnum)]
enum EmStopArg {
    /// Stop all transcripts together at the first iteration where the
    /// relative-change criterion holds over all of them (salmon 1.x and ≤ 2.8).
    Global,
    /// Stop each connected component on its own, once the criterion holds over
    /// it and its projected remaining movement is small.
    Projected,
}

impl From<EmStopArg> for EmStop {
    fn from(a: EmStopArg) -> Self {
        match a {
            EmStopArg::Global => EmStop::Global,
            EmStopArg::Projected => EmStop::Projected,
        }
    }
}

/// Apply `--stopRule` to whichever optimizer will run; without it each keeps
/// its default. Call after `em.accel` is set: the accelerators have their own
/// stopping test, so the rule is a no-op there, and that is worth a warning.
fn apply_stop_rule(em: &mut salmon_quant::EmOptions, rule: Option<EmStopArg>) {
    if let Some(r) = rule {
        if em.accel != EmAccel::None {
            tracing::warn!(
                "--stopRule has no effect with --emAccel: the accelerators use their own stopping test"
            );
        }
        em.vb_stop = r.into();
        em.em_stop = r.into();
    }
    // The global rule's minimum is salmon 1.x's (`CollapsedEMOptimizer::optimize`
    // sets `minIter = 100`), so `--stopRule global` reproduces 1.x. On a small run
    // the relative-change test can pass at its first check, so the minimum alone
    // decides where such a run stops. Bootstrap replicates keep their own minimum
    // of 50, as in 1.x; the projected rule and the accelerators keep theirs.
    let stop = if em.use_vbem { em.vb_stop } else { em.em_stop };
    if em.accel == EmAccel::None && stop == EmStop::Global {
        em.min_iter = em.min_iter.max(GLOBAL_RULE_MIN_ITER);
    }
}

/// VBEM prior per transcript when `--vbPrior` is not given.
const DEFAULT_VB_PRIOR: f64 = 0.01;

/// VBEM prior per nucleotide when `--perNucleotidePrior` is given without
/// `--vbPrior` (salmon 1.x's value). A 2 kb transcript gets about 0.02.
///
/// Reusing the per-transcript default here, as salmon ≤ 2.12 did, gave that
/// transcript about 20 pseudo-reads: on a 10M-pair simulation every
/// transcript came out nonzero, Spearman against the truth fell from 0.93 to
/// 0.37, and 13% of TPM went to absent transcripts.
const DEFAULT_PER_NUCLEOTIDE_PRIOR: f64 = 1e-5;

/// The VBEM prior in effect: the user's `--vbPrior`, else the default for the
/// prior's unit.
fn resolve_vb_prior(given: Option<f64>, per_nucleotide: bool) -> f64 {
    given.unwrap_or(if per_nucleotide {
        DEFAULT_PER_NUCLEOTIDE_PRIOR
    } else {
        DEFAULT_VB_PRIOR
    })
}

/// Refuse a posterior-sampling engine that cannot sample the prior this run
/// would give it, with the explanation to show the user. The configuration is
/// the one the quantifier itself samples with
/// ([`InferenceOptions::gibbs_options`]), so the check reads the *resolved*
/// prior (whatever produced it), not the raw flags. Nothing to check when no
/// Gibbs samples will be drawn.
fn check_posterior_sampler(inf: &InferenceOptions) -> Result<()> {
    if inf.num_gibbs_samples == 0 || inf.skip_quant {
        return Ok(());
    }
    inf.gibbs_options()
        .check_sampler_prior()
        .map_err(|e| anyhow::anyhow!("{e}"))
}

/// Minimum EM/VBEM iterations under the global stopping rule (salmon 1.x's).
const GLOBAL_RULE_MIN_ITER: u32 = 100;

/// How bootstrap replicates are optimized: `--legacyBootstraps` keeps salmon
/// ≤ 2.12's replicates (the main optimizer from a uniform start).
fn bootstrap_mode(legacy: bool) -> salmon_quant::BootstrapMode {
    if legacy {
        salmon_quant::BootstrapMode::Legacy
    } else {
        salmon_quant::BootstrapMode::RandomStartEm
    }
}

/// Range-factorization bins in effect: an explicit `--rangeFactorizationBins`
/// always wins; otherwise 4, or 0 under the `--meta` preset.
fn resolve_range_factorization_bins(meta: bool, explicit: Option<u32>) -> u32 {
    explicit.unwrap_or(if meta {
        0
    } else {
        DEFAULT_RANGE_FACTORIZATION_BINS
    })
}

/// Default range-factorization bins (salmon 1.x's).
const DEFAULT_RANGE_FACTORIZATION_BINS: u32 = 4;

/// Defaults for the fragment-length prior flags. Held here (rather than in
/// `default_value_t`) so the flags can stay `Option` and salmon can distinguish
/// a supplied value from an inherited one — the distinction issue #1062 needs in
/// order to warn only when a value the user actually chose is being ignored.
const DEFAULT_FLD_MEAN: f64 = 250.0;
const DEFAULT_FLD_SD: f64 = 25.0;
const DEFAULT_FLD_MAX: usize = 1000;

/// CLI surface for [`FldPolicy`]: where a RAD requant's fragment-length
/// distribution comes from.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, clap::ValueEnum)]
enum FldPolicyArg {
    /// Prefer the distribution baked into the RAD header (exact parity with the
    /// run that wrote it); otherwise derive it, or fall back to the prior.
    #[default]
    Baked,
    /// Ignore any baked distribution; re-derive it from this RAD's own proper
    /// pairs.
    Derive,
    /// Ignore both the baked distribution and the RAD's fragment lengths; use
    /// `--fldMean`/`--fldSD` alone.
    Prior,
}

impl From<FldPolicyArg> for FldPolicy {
    fn from(p: FldPolicyArg) -> Self {
        match p {
            FldPolicyArg::Baked => FldPolicy::Baked,
            FldPolicyArg::Derive => FldPolicy::Derive,
            FldPolicyArg::Prior => FldPolicy::Prior,
        }
    }
}

// clap subcommand args structs differ in size (IndexArgs vs the larger QuantArgs);
// this enum is constructed exactly once at startup, so the size delta is irrelevant.
#[allow(clippy::large_enum_variant)]
#[derive(Subcommand)]
enum Command {
    /// Build a salmon index from a transcriptome FASTA.
    Index(IndexArgs),
    /// Quantify transcript abundances from FASTQ reads.
    Quant(QuantArgs),
    /// Merge a column across multiple samples' quant files into a matrix.
    Quantmerge(QuantMergeArgs),
    /// Diagnostic: per-read best-mapping detail (placement, seed coverage, score).
    DebugMap(DebugMapArgs),
    /// Single-cell quantification: removed; use the alevin-fry ecosystem.
    /// Hidden from help; retained only to redirect legacy `salmon alevin` calls.
    #[command(hide = true, disable_help_flag = true)]
    Alevin(AlevinArgs),
    /// Perform super-secret operation.
    #[command(hide = true)]
    Swim,
}

/// `salmon alevin` is not part of the Rust release — single-cell quantification
/// lives in the alevin-fry ecosystem. We accept the subcommand (and swallow any
/// arguments) only so that legacy `salmon alevin ...` invocations get a clear,
/// actionable redirect instead of a clap "invalid subcommand" error.
#[derive(Args)]
struct AlevinArgs {
    #[arg(trailing_var_arg = true, allow_hyphen_values = true, num_args = 0.., hide = true)]
    _ignored: Vec<String>,
}

#[derive(Args)]
struct QuantMergeArgs {
    /// Quantification directories (one per sample).
    #[arg(long = "quants", num_args = 1.., required = true)]
    quants: Vec<PathBuf>,
    /// Optional sample names (default: the directory basenames).
    #[arg(long = "names", num_args = 1..)]
    names: Vec<String>,
    /// Column to merge: {len, elen, tpm, numreads}.
    #[arg(short = 'c', long = "column", default_value = "TPM")]
    column: String,
    /// Merge gene-level quant.genes.sf instead of transcript-level quant.sf.
    #[arg(long = "genes")]
    genes: bool,
    /// Value written for targets missing from a sample.
    #[arg(long = "missing", default_value = "NA")]
    missing: String,
    /// Output matrix file.
    #[arg(short = 'o', long = "output", required = true)]
    output: PathBuf,
}

#[derive(Args)]
struct DebugMapArgs {
    #[arg(short = 'i', long = "index", required = true)]
    index: PathBuf,
    /// Single-end FASTQ (plain text).
    #[arg(short = 'r', long = "reads", required = true)]
    reads: PathBuf,
    /// Seed with sparse fixed-k k-mer anchors instead of the default
    /// unitig-constrained uni-MEMs.
    #[arg(long = "sparseSeeds", conflicts_with_all = ["unimems", "refmems"])]
    sparse_seeds: bool,
    /// Seed with reference-extended MEMs (cross unitig boundaries).
    #[arg(long = "refMEMs", conflicts_with = "unimems")]
    refmems: bool,
    /// Seed with true unitig-constrained uni-MEMs (pufferfish-style; default).
    #[arg(long = "uniMEMs", conflicts_with = "refmems")]
    unimems: bool,
}

#[derive(Args)]
struct IndexArgs {
    /// Transcript FASTA file(s).
    #[arg(short = 't', long = "transcripts", num_args = 1.., required = true)]
    transcripts: Vec<PathBuf>,
    /// Output index directory.
    #[arg(short = 'i', long = "index", required = true)]
    index: PathBuf,
    /// K-mer length (odd, at most 31).
    #[arg(short = 'k', long = "kmerLen", default_value_t = 31)]
    kmer_len: usize,
    /// Minimizer length (0 = auto; 19 for the default k=31).
    #[arg(short = 'm', long = "minimizerLen", default_value_t = 0)]
    minimizer_len: usize,
    /// Worker threads (0 = all cores).
    #[arg(short = 'p', long = "threads", default_value_t = 0)]
    threads: usize,
    /// Keep the intermediate compacted-dBG files.
    #[arg(long = "keepIntermediate")]
    keep_intermediate: bool,
    /// Keep the post-cleaning ("fixed") reference FASTA (non-ACGT bases replaced)
    /// instead of deleting it after the index is built.
    #[arg(long = "keepFixedFasta")]
    keep_fixed_fasta: bool,
    /// [accepted for salmon compatibility; no effect] TwoPaCo bloom-filter size —
    /// the Rust index builder (cf1-rs) does not expose this knob.
    #[arg(long = "filterSize")]
    filter_size: Option<usize>,
    /// Directory for build intermediates (cleaned FASTA + cDBG files); the final
    /// index still lands in --index. Defaults to the index dir. (salmon's --tmpdir)
    #[arg(long = "tmpdir")]
    tmpdir: Option<PathBuf>,
    /// Directory for sshash's external minimizer-sort scratch. Defaults to a
    /// `sshash_tmp` subdirectory of --tmpdir (or the index dir when --tmpdir is
    /// unset). Override to place the sort scratch on a separate/fast disk; the
    /// directory is created before the build and removed afterwards unless
    /// --keepIntermediate is set.
    #[arg(long = "sshashTmpDir")]
    sshash_tmp_dir: Option<PathBuf>,
    /// RAM ceiling, in GiB, for sshash's external minimizer sort (the main
    /// build-time memory/disk trade-off). Default is 8; a smaller value uses
    /// less RAM but spills to disk sooner.
    #[arg(long = "ramLimit")]
    ram_limit_gib: Option<usize>,
    /// Retain exact-duplicate transcript sequences instead of collapsing them
    /// (salmon collapses duplicates by default).
    #[arg(long = "keepDuplicates")]
    keep_duplicates: bool,
    /// GENCODE-format references: truncate each transcript name at the first `|`
    /// (e.g. `ENST...|ENSG...|...` -> `ENST...`).
    #[arg(long = "gencode")]
    gencode: bool,
    /// File of decoy sequence names (one per line). The named records (which must
    /// appear last in the FASTA) are indexed but flagged as decoys.
    #[arg(short = 'd', long = "decoys")]
    decoys: Option<PathBuf>,
    /// Don't clip poly-A tails from the ends of target sequences. By default
    /// (matching salmon/pufferfish `FixFasta`), a reference ending in a run of
    /// at least 10 `A`s has its trailing `A`s trimmed before indexing (an
    /// all-`A` reference is dropped).
    #[arg(short = 'n', long = "no-clip")]
    no_clip: bool,
}

#[derive(Args)]
struct QuantArgs {
    /// Salmon index directory (reads mode).
    #[arg(
        short = 'i',
        long = "index",
        required_unless_present_any = ["alignments", "rad"]
    )]
    index: Option<PathBuf>,
    /// Alignment-based mode: a BAM of reads aligned to the transcriptome.
    /// Mutually exclusive with the read inputs (-1/-2/-r): quantifying a BAM
    /// while silently dropping supplied FASTQs was the "wrong mode chosen
    /// silently" failure the mode dispatch exists to prevent (#1140).
    #[arg(
        short = 'a',
        long = "alignments",
        conflicts_with_all = ["mates1", "mates2", "unmated"]
    )]
    alignments: Option<PathBuf>,
    /// RAD-input mode: a RAD file of mappings (from `salmon quant --writeRad` or
    /// `piscem map-bulk`) to quantify directly, in parallel.
    #[arg(long = "rad", conflicts_with_all = ["alignments", "mates1", "mates2", "unmated"])]
    rad: Option<PathBuf>,
    /// Transcriptome FASTA for alignment mode (`-a`) and RAD-input mode
    /// (`--rad`): supplies the reference sequences that seq/GC bias correction
    /// needs, and that the alignment error model (`--errorModel`) trains
    /// against. Ignored in reads mode, where the index already carries the
    /// sequences.
    #[arg(short = 't', long = "targets")]
    targets: Option<PathBuf>,
    /// Disable the alignment error model (alignment mode).
    /// Direct opposite of `--errorModel`; passing both was resolved by silent
    /// precedence (`--noErrorModel` won) and salmon then advised passing
    /// `--errorModel`, which was already on the command line (#1140).
    #[arg(long = "noErrorModel", conflicts_with = "error_model")]
    no_error_model: bool,
    /// Opt in to the order-independent alignment error model in deterministic
    /// mode (`-a --deterministic`, requires `-t`). Off by default: deterministic
    /// mode scores by the BAM `AS` tag, which benchmarks at least as accurately
    /// against ground truth and needs only a single BAM pass; `--errorModel` adds
    /// a second pass to train the model. Use it for parity with salmon's classic
    /// error-modeled quant, or when the aligner's `AS` is absent/unreliable.
    #[arg(long = "errorModel")]
    error_model: bool,
    /// Genome-alignment mode: a GTF/GFF annotation. Given with `-a <genome.bam>`,
    /// salmon projects the spliced genome alignments into transcriptome
    /// coordinates (via bramble) and quantifies the projected placements. The
    /// transcript set is taken from the annotation.
    /// Genome projection is reachable only through `-a <genome.bam>`, so
    /// without it the whole request — annotation, genome and junction discount
    /// — was dropped without a word, and the paths were never even checked for
    /// existence. `--genome`/`--juncMissDiscount` already required this flag;
    /// this closes the chain (#1140).
    ///
    /// The `requires` below is necessary but not sufficient: clap skips a
    /// `requires` when the required argument conflicts with one already
    /// present, and `-1/-2`, `-r` and `--rad` all conflict with `-a` — which is
    /// precisely how a user gets here. `run_quant` therefore checks it
    /// explicitly as well.
    #[arg(long = "annotation", value_name = "GTF|GFF", requires = "alignments")]
    annotation: Option<PathBuf>,
    // `--genome` / `--juncMissDiscount` are read only by the genome-projection
    // branch, which `--annotation` selects; without it they were silently
    // accepted and dead (#1140), so clap now enforces the dependency.
    /// Genome FASTA (genome-alignment mode) — needed only for `--seqBias` and
    /// `--gcBias`, to reconstruct transcript sequences from the annotation's exons.
    #[arg(long = "genome", value_name = "FASTA", requires = "annotation")]
    genome: Option<PathBuf>,
    /// Genome-alignment projection: penalty multiplier per junction mismatch
    /// (bramble `junc_miss_discount`; default 1.0 = no penalty).
    #[arg(long = "juncMissDiscount", value_name = "F", requires = "annotation", value_parser = parse_non_negative_f64)]
    junc_miss_discount: Option<f64>,
    /// Library type (e.g. IU, ISR, A for auto).
    #[arg(short = 'l', long = "libType", default_value = "A")]
    lib_type: String,
    /// Mate-1 FASTQ file(s) for paired-end reads.
    #[arg(short = '1', long = "mates1", num_args = 1..)]
    mates1: Vec<PathBuf>,
    /// Mate-2 FASTQ file(s) for paired-end reads.
    #[arg(short = '2', long = "mates2", num_args = 1..)]
    mates2: Vec<PathBuf>,
    /// Single-end FASTQ file(s). Mutually exclusive with the paired inputs:
    /// supplying both silently quantified only the pairs while `cmd_info.json`
    /// still recorded the single-end files, which is the same "wrong mode
    /// chosen silently" failure `-a`'s conflict exists to prevent (#1140).
    #[arg(short = 'r', long = "unmatedReads", num_args = 1.., conflicts_with_all = ["mates1", "mates2"])]
    unmated: Vec<PathBuf>,
    /// Output directory.
    #[arg(short = 'o', long = "output", required = true)]
    output: PathBuf,
    /// Transcript-to-gene map (GTF/GFF, or a 2-column TSV), optionally
    /// compressed (gzip, BGZF, bzip2, xz, zstd); also writes gene-level
    /// estimates to `quant.genes.sf`.
    #[arg(short = 'g', long = "geneMap", value_name = "FILE")]
    gene_map: Option<PathBuf>,
    /// Ignore trailing transcript-version suffixes when joining `--geneMap`
    /// entries to quantified transcripts, so `ENST00000456328.2` matches
    /// `ENST00000456328`. Matches tximport's option of the same name. Needed
    /// when the index was built from an Ensembl cDNA FASTA, which carries the
    /// version in the identifier, and the annotation is an Ensembl GTF, which
    /// puts it in a separate `transcript_version` attribute.
    #[arg(long = "ignoreTxVersion")]
    ignore_tx_version: bool,
    /// Worker threads (0 = all cores). salmon also runs one auxiliary thread for
    /// FASTQ parsing/decompression, so total CPU use can slightly exceed this
    /// value; on schedulers that enforce the limit, request one extra core.
    #[arg(short = 'p', long = "threads", default_value_t = 0)]
    threads: usize,
    /// Which gzip decoder to use: `auto` (default), `serial`, `parallel`, or
    /// `parallel=N` to pin N slots per decodable input.
    ///
    /// `-p` is one budget shared between inflating the input and mapping it, so
    /// engaging the parallel decoder costs mapping threads. `auto` engages it
    /// only when the budget is large enough for it to add decode concurrency
    /// rather than merely move threads around -- a threshold that is higher in
    /// selective-alignment mode than in sketch, because more work per fragment
    /// means a smaller share of the budget should be decoding.
    #[arg(long = "decoder", value_parser = parse_decoder)]
    decoder: Option<String>,
    /// JSON file overriding thread and decoder policy.
    ///
    /// Every field is optional and an unknown field is an error rather than a
    /// silent no-op, so a typo refuses to load instead of leaving the run
    /// looking configured while behaving as if it were not. Example:
    /// `{"parallel_decode": {"min_threads_per_stream": 16}}`.
    #[arg(long = "threadPolicy", value_name = "FILE")]
    thread_policy: Option<std::path::PathBuf>,
    /// Use the alignment-free pseudoalignment path.
    #[arg(long = "sketch")]
    sketch: bool,
    /// Sketch mode: only emit an orphan when the mate had no matching k-mers at
    /// all (strict). Default orphans whenever the mate has no consistent target,
    /// which tracks selective alignment more closely.
    #[arg(long = "sketchStrictOrphans")]
    sketch_strict_orphans: bool,
    /// Use the standard EM optimizer instead of VBEM.
    #[arg(long = "useEM")]
    use_em: bool,
    /// Disable the live mapping progress spinner (it is shown only on an
    /// interactive terminal and never when `--quiet`).
    #[arg(long = "no-progress")]
    no_progress: bool,
    /// Metagenomic preset: use plain EM (not VBEM) from a uniform start, and
    /// equivalence classes without range factorization (`--rangeFactorizationBins 0`)
    /// unless `--rangeFactorizationBins` is given, in which case that value is
    /// used. Overrides `--useEM`. Without range factorization, absent
    /// near-relatives in a database pick up fewer reads; with it
    /// (`--rangeFactorizationBins 4`), present strains are split more accurately.
    #[arg(long = "meta")]
    meta: bool,
    /// Range-factorization bins for equivalence classes (0 disables). Default 4,
    /// or 0 under `--meta`.
    #[arg(long = "rangeFactorizationBins")]
    range_factorization_bins: Option<u32>,
    /// Prior weight for strand-incompatible mappings (0 drops them).
    #[arg(long = "incompatPrior", default_value_t = 0.0, value_parser = parse_unit_f64)]
    incompat_prior: f64,
    /// Dump equivalence classes to aux_info/eq_classes.txt.gz (salmon format).
    #[arg(long = "dumpEq")]
    dump_eq: bool,
    /// Like --dumpEq, but also write per-transcript weights in each class.
    #[arg(long = "dumpEqWeights")]
    dump_eq_weights: bool,
    /// Write the names of unmapped fragments to aux_info/unmapped_names.txt,
    /// each with a status: u (unmapped), d (decoy-dominated), m1/m2/m12
    /// (paired-end orphans: mate 1, mate 2, or both placed but never as a pair).
    #[arg(long = "writeUnmappedNames")]
    write_unmapped_names: bool,
    /// Write per-mapping SAM records to this file (spoofed CIGAR, like salmon's
    /// standard `--writeMappings`). `--writeSam` is an accepted alias, naming
    /// the format explicitly to pair with `--writeBam`.
    #[arg(
        short = 'z',
        long = "writeMappings",
        visible_alias = "writeSam",
        conflicts_with = "write_bam"
    )]
    write_mappings: Option<PathBuf>,
    /// Write per-mapping BAM records to this file. Mutually exclusive with
    /// --writeMappings/--writeSam.
    #[arg(long = "writeBam", conflicts_with = "write_mappings")]
    write_bam: Option<PathBuf>,
    /// BGZF compression workers for --writeBam [default: about one per 3
    /// mapping threads, at most 8].
    ///
    /// These threads run alongside the -p mapping threads and do nothing but
    /// compress BGZF blocks. The default balances the two stages from measured
    /// throughput: one worker compresses ~165 MiB/s of BAM records, while one
    /// mapping thread produces at most ~52 MiB/s of them, so roughly one worker
    /// per 3 mapping threads keeps compression from becoming the bottleneck.
    /// The result is capped at 8, which is already about 3x the fastest record
    /// production measured at any thread count.
    ///
    /// The cost is very lopsided, so the default errs upward: one worker too
    /// few can halve throughput, whereas surplus workers just block on an empty
    /// queue and cost nothing measurable. It stops at the balance point rather
    /// than going higher, because past that these cores do more good mapping
    /// reads. Raise it if you are writing BAM to unusually fast storage and can
    /// spare the cores; there is no reason to lower it.
    // `requires` alone would let `--writeSam out.sam --bamCompressThreads 8`
    // through and then quietly ignore it, since SAM has no compression stage.
    #[arg(
        long = "bamCompressThreads",
        requires = "write_bam",
        conflicts_with = "write_mappings"
    )]
    bam_compress_threads: Option<std::num::NonZeroUsize>,
    /// Write per-fragment mappings to a RAD file at this path. Sketch or
    /// selective-alignment profile is chosen automatically from the mapping
    /// mode. Quantification still runs; add --skipQuant to map only. The file is
    /// piscem map-bulk compatible and can be re-quantified with `--rad`.
    #[arg(long = "writeRad")]
    write_rad: Option<PathBuf>,
    /// Deterministic quantification: map once to an intermediate RAD, then
    /// quantify from it with a fixed fragment-length distribution, so the
    /// result is byte-identical across runs and thread counts. **The default
    /// since 2.6.0, and the only path since 2.12.0** — the flag is accepted as
    /// a no-op. The intermediate RAD is written under
    /// the output directory and deleted on success unless --keepRad (or use
    /// --writeRad PATH to choose its location and keep it). With --skipQuant the
    /// run stops after mapping and the RAD is kept as its output, in the output
    /// directory even when --radScratchDir is given.
    #[arg(long = "deterministic")]
    deterministic: bool,
    /// Removed in 2.12.0 (deprecated since 2.6.0): selected the one-pass online
    /// path. Accepted only to fail with a pointer to the default.
    #[arg(long = "online", hide = true)]
    online: bool,
    /// Keep the intermediate RAD produced by --deterministic (by default it is
    /// deleted once quantification finishes). Ignored without --deterministic.
    #[arg(long = "keepRad")]
    keep_rad: bool,
    /// Directory for the intermediate RAD written by --deterministic (default:
    /// the output directory). Point this at node-local or memory-backed
    /// storage (e.g. /dev/shm) when the output volume is slow, networked, or
    /// space-constrained. Ignored when --writeRad names an explicit path.
    #[arg(long = "radScratchDir")]
    rad_scratch_dir: Option<PathBuf>,
    /// Enable sequence-specific bias correction.
    #[arg(long = "seqBias")]
    seq_bias: bool,
    /// Enable fragment-GC bias correction.
    #[arg(long = "gcBias")]
    gc_bias: bool,
    /// Enable positional bias correction.
    #[arg(long = "posBias")]
    pos_bias: bool,
    /// EM iterations for the preliminary abundance estimate that weights bias
    /// model collection (expert; rough on purpose to avoid overfitting).
    #[arg(long = "biasSeedEMIters", default_value_t = 11, hide = true)]
    bias_seed_em_iters: u32,
    /// Dump observed+expected seq/GC/positional bias models to
    /// `bias_models.txt` (debugging / parity).
    #[arg(long = "dumpBiasModels", hide = true)]
    dump_bias_models: bool,
    /// Compression codec for RAD output (`--writeRad` and the `--deterministic`
    /// intermediate): `lz4` (default), `zstd` (better ratio), or `none`.
    /// Option-typed (default applied at use: `lz4`) so passing it on a path
    /// that writes no RAD can warn instead of being silently inert (#1140).
    #[arg(long = "radCompress", value_parser = ["lz4", "zstd", "none"])]
    rad_compress: Option<String>,
    /// Write uncompressed RAD chunks (overrides --radCompress).
    #[arg(long = "noCompressRad")]
    no_compress_rad: bool,
    /// Number of bootstrap replicates for posterior uncertainty.
    ///
    /// Each replicate resamples the equivalence-class counts and runs plain EM
    /// from a random start, whichever optimizer produced the point estimate, so
    /// transcripts the data cannot tell apart show that in their spread.
    #[arg(long = "numBootstraps", default_value_t = 0)]
    num_bootstraps: u32,
    /// Bootstrap replicates as salmon ≤ 2.12 ran them: the point estimate's own
    /// optimizer (VBEM by default) from a uniform start. Kept to reproduce
    /// earlier results; those replicates call isoforms VBEM zeroes certainly
    /// absent even where the data cannot tell, which inflates false discoveries
    /// downstream.
    #[arg(long = "legacyBootstraps", hide = true)]
    legacy_bootstraps: bool,
    /// Number of Gibbs posterior samples (mutually exclusive with bootstraps).
    ///
    /// `conflicts_with` makes that exclusivity real. It was previously only
    /// stated in this doc comment and resolved silently by dispatch order, so
    /// passing both ran the bootstrap and ignored the Gibbs request without
    /// saying so.
    #[arg(
        long = "numGibbsSamples",
        default_value_t = 0,
        conflicts_with = "num_bootstraps"
    )]
    num_gibbs_samples: u32,
    /// Gibbs thinning factor: rounds (gibbs) or sweeps (nuts) between recorded
    /// samples [default: 16 for --posteriorSampler gibbs, 1 for nuts].
    // Option-typed (default resolved at use) so passing it without Gibbs sampling
    // can be reported rather than silently doing nothing — the sibling
    // `--bamCompressThreads` without `--writeBam` already hard-errors.
    #[arg(long = "thinningFactor", value_parser = clap::value_parser!(u32).range(1..))]
    thinning_factor: Option<u32>,
    /// Select the engine for --numGibbsSamples. The default is `gibbs`.
    /// The blocked No-U-Turn sampler (`nuts`) can improve mixing for
    /// highly expressed families of near-identical isoforms. It requires
    /// a flat prior of at least 0.05 per transcript or a length-scaled
    /// prior with --vbPrior of at least 0.5. An explicit --gibbsPrior
    /// makes the sampling prior flat even with --perNucleotidePrior.
    /// Default --thinningFactor is 16 for gibbs and 1 for nuts.
    // Option-typed so passing it without --numGibbsSamples can be reported.
    #[arg(long = "posteriorSampler", value_enum)]
    posterior_sampler: Option<PosteriorSamplerArg>,
    /// Prior for the --numGibbsSamples posterior samples, in pseudo-fragments
    /// per transcript (with either --posteriorSampler) [default: max(1,
    /// --vbPrior) per transcript with VBEM, --vbPrior per nucleotide with
    /// --perNucleotidePrior, 0.001 per transcript with --useEM/--meta]. Changes
    /// only the samples, not the point estimate in quant.sf. Larger values
    /// spread more of each ambiguous fragment's mass onto transcripts with
    /// little unique evidence. With very small values, a transcript can
    /// stay near zero for many draws. nuts accepts 0.05 and above.
    #[arg(long = "gibbsPrior", value_name = "F", value_parser = parse_positive_f64)]
    gibbs_prior: Option<f64>,
    /// Seed for the inference replicates (--numBootstraps, --numGibbsSamples).
    /// The replicates are reproducible for a given seed at any thread count;
    /// a different seed gives an independent set. [default: 0, salmon's fixed
    /// seeds]
    // Option-typed so passing it without replicates can be reported.
    #[arg(long = "seed", value_name = "N")]
    seed: Option<u64>,
    /// (Long reads) Oxford Nanopore model — not supported; use oarfish instead.
    #[arg(long = "ont")]
    ont: bool,
    /// Disable length correction entirely: every transcript gets the same
    /// constant effective length (100, as in salmon 1.x). For protocols where a
    /// transcript's read count does not depend on its length, such as 3'
    /// tagged-end (QuantSeq) libraries.
    #[arg(long = "noLengthCorrection")]
    no_length_correction: bool,
    /// Divide by each transcript's raw length instead of its effective length
    /// (length minus the expected fragment length), as C++ salmon's flag of the
    /// same name does. This was what --noLengthCorrection did in salmon
    /// 2.0–2.8. --noLengthCorrection takes precedence if both are given.
    #[arg(long = "noEffectiveLengthCorrection")]
    no_effective_length_correction: bool,
    /// Minimum alignment score as a fraction of the perfect score (default 0.65).
    /// Option-typed so passing it under `--sketch` — which computes no alignment
    /// scores — can warn instead of being silently inert (#1140).
    #[arg(long = "minScoreFraction", value_parser = parse_unit_f32)]
    min_score_fraction: Option<f32>,
    /// Orphan chain sub-optimality threshold (salmon's `orphanChainSubThresh`).
    /// `0.0` (default) aligns every orphan candidate (more sensitive than salmon's
    /// 0.95, which prunes low-chain-coverage orphans before alignment).
    #[arg(long = "orphanChainSubThresh", value_parser = parse_unit_f32)]
    orphan_chain_sub_thresh: Option<f32>,
    /// Score the full read with one DP instead of PuffAligner-style inter-MEM-gap scoring.
    #[arg(long = "fullLengthAlignment")]
    full_length_alignment: bool,
    /// Seed with sparse fixed-k k-mer anchors instead of the default
    /// unitig-constrained uni-MEMs.
    #[arg(long = "sparseSeeds", conflicts_with_all = ["unimems", "refmems"])]
    sparse_seeds: bool,
    /// Seed with reference-extended MEMs (cross unitig boundaries).
    #[arg(long = "refMEMs", conflicts_with = "unimems")]
    refmems: bool,
    /// Seed with true unitig-constrained uni-MEMs (pufferfish-style). This is the
    /// default; the flag is accepted for explicitness/back-compat.
    #[arg(long = "uniMEMs", conflicts_with = "refmems")]
    unimems: bool,
    /// Match score for selective alignment (reads mode; default 2).
    #[arg(long = "ma", value_parser = clap::value_parser!(i32).range(1..=127))]
    ma: Option<i32>,
    /// Mismatch penalty for selective alignment (reads mode; default 4). The
    /// magnitude is used, so salmon's negative convention (`--mp -4`) is also
    /// accepted.
    #[arg(
        long = "mp",
        allow_negative_numbers = true,
        value_parser = clap::value_parser!(i32).range(-127..=127)
    )]
    mp: Option<i32>,
    /// Gap-open penalty for selective alignment (reads mode; default 6).
    #[arg(long = "go", value_parser = clap::value_parser!(i32).range(0..=127))]
    go: Option<i32>,
    /// Gap-extend penalty for selective alignment (reads mode; default 2).
    #[arg(long = "ge", value_parser = clap::value_parser!(i32).range(0..=127))]
    ge: Option<i32>,
    /// Consensus slack: a target is kept only if its best chain score is at least
    /// `(1 - slack)` of the max chain score for that mate (salmon default 0.35;
    /// `1.0` keeps every target).
    #[arg(long = "consensusSlack", value_parser = parse_unit_f32)]
    consensus_slack: Option<f32>,
    /// Skip k-mers whose unitig occurs in more than this many references
    /// (repetitive-hit guard; salmon's `maxOccsPerHit`).
    #[arg(long = "maxOccsPerHit")]
    max_occs_per_hit: Option<usize>,
    /// VBEM Dirichlet prior weight [default: 0.01 per transcript, or 1e-5 per
    /// nucleotide with --perNucleotidePrior].
    ///
    /// Smaller values make the estimate sparser: more transcripts with little
    /// unique evidence are set to zero.
    // `Option` so the default can depend on --perNucleotidePrior, as in salmon 1.x.
    #[arg(long = "vbPrior", value_parser = parse_positive_f64)]
    vb_prior: Option<f64>,
    /// EM/VBEM convergence acceleration. `squarem` needs fewer M-steps for a given
    /// accuracy (with VBEM it pays off at tighter tolerances); `daarem` requires
    /// `--useEM` and is the fastest option there. Neither is byte-identical to
    /// the default `none`.
    #[arg(long = "emAccel", value_enum, default_value_t = EmAccelArg::None)]
    em_accel: EmAccelArg,
    /// When EM/VBEM stops iterating [default: projected with VBEM, global with
    /// --useEM].
    ///
    /// `projected` stops each connected component (transcripts linked by
    /// shared fragments) once salmon's relative-change criterion holds over it
    /// and its projected remaining movement is below 0.1% of its fragments, so
    /// each component runs until it converges. `global` stops all transcripts
    /// together at the first iteration, after at least 100, where the
    /// criterion holds over all of them: salmon 1.x's rule, kept so 1.x's
    /// results can be reproduced. On a small run that test can pass at its
    /// first check while a family of near-identical isoforms is still
    /// drifting (salmon then warns), so one family's result depends on when
    /// the whole run stops, and so on what else is quantified with it. Has no
    /// effect with --emAccel.
    #[arg(long = "stopRule", value_enum)]
    stop_rule: Option<EmStopArg>,
    /// Mean of the fragment-length distribution prior [default: 250].
    ///
    /// A prior, not an override: wherever fragment lengths are observed, this
    /// seeds the distribution with weight 1 and the observations dominate. With
    /// `--rad` it is ignored entirely unless `--fldPolicy` says otherwise, since
    /// a salmon RAD carries a baked distribution.
    // `Option` rather than `default_value_t` so salmon can tell a supplied value
    // from an inherited one, and warn only when a supplied one is ignored.
    #[arg(long = "fldMean", value_parser = parse_positive_f64)]
    fld_mean: Option<f64>,
    /// Standard deviation of the fragment-length distribution prior [default: 25].
    ///
    /// Same prior semantics as `--fldMean`.
    #[arg(long = "fldSD", value_parser = parse_positive_f64)]
    fld_sd: Option<f64>,
    /// Maximum fragment length tracked by the fragment-length distribution
    /// [default: 1000].
    #[arg(long = "fldMax", value_parser = clap::builder::RangedU64ValueParser::<usize>::new().range(1..))]
    fld_max: Option<usize>,
    /// Where the fragment-length distribution comes from when quantifying a RAD
    /// (`--rad` only) [default: baked].
    ///
    /// salmon's RAD writer always bakes its fragment-length distribution into
    /// the header, so by default a requant reproduces the writing run exactly
    /// and `--fldMean`/`--fldSD` have no effect. Use `derive` to re-derive the
    /// distribution from the RAD's own fragment lengths, or `prior` to use
    /// `--fldMean`/`--fldSD` alone — `prior` is the setting that makes a
    /// fragment-length sensitivity analysis actually vary anything.
    #[arg(long = "fldPolicy", value_enum, default_value_t = FldPolicyArg::Baked)]
    fld_policy: FldPolicyArg,
    /// Removed online-path knob (2.12.0): accepted and ignored with a warning.
    #[arg(short = 'f', long = "forgettingFactor", value_parser = parse_forgetting_factor, hide = true)]
    forgetting_factor: Option<f64>,
    /// Initialize the optimizer uniformly. Accepted for salmon compatibility:
    /// every quantification path already starts the optimizer uniformly.
    #[arg(long = "initUniform")]
    init_uniform: bool,
    /// Interpret --vbPrior as a per-transcript prior (salmon's default).
    #[arg(long = "perTranscriptPrior")]
    per_transcript_prior: bool,
    /// Interpret --vbPrior as a per-nucleotide prior (scaled by effective
    /// length). Without --vbPrior the prior is then 1e-5 per nucleotide.
    #[arg(long = "perNucleotidePrior", conflicts_with = "per_transcript_prior")]
    per_nucleotide_prior: bool,
    /// Significant digits for the EffectiveLength and NumReads columns of quant.sf.
    #[arg(long = "sigDigits", default_value_t = 3)]
    sig_digits: u32,
    /// Discard a read/fragment that maps to more than this many places — counting
    /// the total set of distinct mappings (concordant + orphan union) (reads mode).
    #[arg(short = 'w', long = "maxReadOcc")]
    max_read_occ: Option<usize>,
    /// Only emit a single-mate (orphan) mapping when the read's mate is entirely
    /// unmapped. By default, when a pair has no concordant mapping, orphans are
    /// reported for both mates (their union); with this flag a read that maps only
    /// because its mate also mapped (to a disjoint set) is not reported as an orphan.
    #[arg(long = "orphansRequireUnmappedMate")]
    orphans_require_unmapped_mate: bool,
    /// Allow dovetailed mappings (mates extending past each other) as concordant.
    #[arg(long = "allowDovetail")]
    allow_dovetail: bool,
    /// Largest overhang, in bases, at which inward mates that extend past each
    /// other's 5' end (a short insert read through into adapter) still pair
    /// without --allowDovetail (expert; default 32, 0 rejects every dovetail).
    #[arg(long = "dovetailTolerance", hide = true)]
    dovetail_tolerance: Option<u32>,
    /// ksw2 DP bandwidth for selective alignment (reads mode).
    #[arg(long = "bandwidth")]
    bandwidth: Option<i32>,
    /// Attempt to recover the mate of an orphaned read near its mapped partner
    /// (selective-alignment mode). Off by default.
    #[arg(long = "recoverOrphans")]
    recover_orphans: bool,
    /// Discard orphan mappings in selective-alignment (reads) mode: only
    /// concordantly-paired fragments are kept.
    #[arg(long = "discardOrphansQuasi")]
    discard_orphans_quasi: bool,
    /// An alignment to an annotated transcript is invalid if its score is
    /// `< decoyThreshold * bestDecoyScore` (selective-alignment mode).
    #[arg(long = "decoyThreshold", value_parser = parse_non_negative_f64)]
    decoy_threshold: Option<f64>,
    /// Drop any mapping whose alignment probability
    /// `exp(-scoreExp * (best - score))` is below this (selective-alignment mode).
    #[arg(long = "minAlnProb", value_parser = parse_unit_f64)]
    min_aln_prob: Option<f64>,
    /// Soft-weight decay: a mapping's probability is proportional to
    /// `exp(-scoreExp * (bestScore - score))`. Larger downweights sub-optimal
    /// mappings more steeply. (salmon's --scoreExp; default 1.0)
    #[arg(long = "scoreExp", value_parser = parse_non_negative_f64)]
    score_exp: Option<f64>,
    /// Instead of soft-weighting multimapping locations by alignment score, keep
    /// only the best-scoring mapping(s), each with equal weight.
    #[arg(long = "hardFilter")]
    hard_filter: bool,
    /// When a fragment's best transcript alignment is outscored by a decoy
    /// (genome) alignment, keep the transcript placement instead of discarding the
    /// fragment. Off by default (decoy-dominated fragments are dropped, matching
    /// salmon). Increases the reported mapping rate on decoy-aware indices at the
    /// cost of retaining transcript mappings for fragments better explained by the
    /// genome; only affects fragments that retain a transcript candidate.
    #[arg(long = "allowDecoyOrphans")]
    allow_decoy_orphans: bool,
    /// Allow soft-clipping of read ends during selective alignment: a read end
    /// that aligns poorly is clipped for `--softclipPenalty` instead of scored
    /// in full. Implies --softclipOverhangs. (salmon's --softclip)
    #[arg(long = "softclip")]
    softclip: bool,
    /// Allow soft-clipping only of read bases that overhang a transcript end
    /// (a restricted form of --softclip). (salmon's --softclipOverhangs)
    #[arg(long = "softclipOverhangs")]
    softclip_overhangs: bool,
    /// Score charged for each read end --softclip clips where the transcript
    /// continues [default: 10]. Bases past a transcript end are clipped free.
    /// `0` clips for free, as salmon 2.13.0 and earlier did.
    #[arg(long = "softclipPenalty", value_parser = clap::value_parser!(u16).range(0..=1000))]
    softclip_penalty: Option<u16>,
    /// Per-target pre-merge chain sub-optimality threshold: keep chains scoring
    /// `>= best_chain_score * thresh` (selective-alignment mode). Between 0 and 1.
    /// Rust default 0.8 (salmon's default is 0.75).
    #[arg(long = "preMergeChainSubThresh", value_parser = parse_unit_f32)]
    pre_merge_chain_sub_thresh: Option<f32>,
    /// Post-merge concordant chain-pair sub-optimality threshold: after pairing,
    /// keep pairs whose read-coverage is `>= best_pair_coverage * thresh`
    /// (paired-end, selective-alignment mode). Between 0 and 1. Default 0.0 (off);
    /// salmon's default is 0.9, thresholded on chain score rather than coverage.
    #[arg(long = "postMergeChainSubThresh", value_parser = parse_unit_f32)]
    post_merge_chain_sub_thresh: Option<f32>,
    /// Fragment-length sampling stride for the GC bias eff-length convolution.
    /// Larger = faster bias correction, coarser. (salmon's --biasSpeedSamp)
    #[arg(long = "biasSpeedSamp")]
    bias_speed_samp: Option<usize>,
    /// Removed online-path knob (2.12.0): accepted and ignored with a warning.
    #[arg(long = "numAuxModelSamples", hide = true)]
    num_aux_model_samples: Option<u64>,
    /// Disable the lower threshold on how short bias correction may make an
    /// effective length (increases precision, reduces robustness). Experimental.
    #[arg(long = "noBiasLengthThreshold")]
    no_bias_length_threshold: bool,
    /// Number of read-position bins in the alignment error model
    /// (alignment mode only). (salmon's --numErrorBins)
    #[arg(long = "numErrorBins")]
    num_error_bins: Option<usize>,
    /// Number of fragment-GC bins for the GC bias model. (salmon's --numGCBins)
    #[arg(long = "numGCBins", value_parser = clap::builder::RangedU64ValueParser::<usize>::new().range(1..=101))]
    num_gc_bins: Option<usize>,
    /// Number of conditioning (context) bins for the GC bias model.
    /// (salmon's --conditionalGCBins)
    #[arg(long = "conditionalGCBins", value_parser = clap::builder::RangedU64ValueParser::<usize>::new().range(1..=101))]
    conditional_gc_bins: Option<usize>,
    /// Discard orphan (single-mate) alignments in a paired library
    /// (alignment mode). Reads mode uses --discardOrphansQuasi.
    #[arg(long = "discardOrphans")]
    discard_orphans: bool,
    /// [accepted for salmon compatibility; no effect] alignment-mode mapping
    /// cache size — the Rust align path streams with bounded buffers.
    #[arg(long = "mappingCacheMemoryLimit")]
    mapping_cache_memory_limit: Option<usize>,
    /// [accepted for salmon compatibility; no effect] the Rust chainer uses a
    /// loss-less ref-distance early-break, not salmon's numRounds heuristic.
    #[arg(long = "disableChainingHeuristic")]
    disable_chaining_heuristic: bool,
    /// [accepted for salmon compatibility; no effect yet] bases to skip after a
    /// k-mer miss during seeding — lives in the piscem-rs seed-walk; not yet tunable.
    #[arg(long = "mismatchSeedSkip")]
    mismatch_seed_skip: Option<u32>,
    /// [accepted for salmon compatibility; now the default] the rank-bitvector
    /// GC representation it selects is used unconditionally — it is faster and
    /// ~2x leaner than the dense representation with identical results.
    #[arg(long = "reduceGCMemory")]
    reduce_gc_memory: bool,
    /// Skip transcript quantification (EM + Gibbs/bootstrap) and quant.sf: map
    /// (or read the alignments), detect the library type, and write metadata.
    /// The run's deliverable is the RAD of the mappings, kept in the output
    /// directory; requantify it later with `--rad <file>`. On the default reads
    /// path the run stops after mapping, so equivalence classes come from that
    /// requant (`--rad <file> --dumpEq`), not from this run. (salmon's --skipQuant)
    #[arg(long = "skipQuant")]
    skip_quant: bool,
    /// [not yet implemented] quantify from a previously-written equivalence-class
    /// file instead of mapping/alignments (an input mode, not the --dumpEq output).
    #[arg(long = "eqclasses")]
    eqclasses: Option<PathBuf>,
    /// Removed online-path knob (2.12.0): accepted and ignored with a warning.
    #[arg(long = "numPreAuxModelSamples", hide = true)]
    num_pre_aux_model_samples: Option<u64>,
    /// Disable fragment-length-distribution concordance in the per-fragment
    /// probability. Honoured on every quantification path.
    #[arg(long = "noFragLengthDist")]
    no_frag_length_dist: bool,
    /// Disable the single-end/orphan fragment-length probability estimate:
    /// orphans take a flat penalty instead of the bounded-CMF ambiguous weight,
    /// which can change which transcript wins a contested orphan. Honoured on
    /// every quantification path (reads, -a, --rad).
    #[arg(long = "noSingleFragProb")]
    no_single_frag_prob: bool,
    /// [accepted; not yet implemented] write a BAM of posterior-sampled
    /// alignments (alignment mode).
    #[arg(short = 's', long = "sampleOut")]
    sample_out: bool,
    /// [accepted; not yet implemented] also include unaligned reads in the
    /// sampled BAM (requires --sampleOut).
    #[arg(short = 'u', long = "sampleUnaligned")]
    sample_unaligned: bool,
    /// [accepted; not yet implemented] write qualities into the sampled BAM
    /// (only meaningful with --sampleOut / --writeMappings).
    #[arg(long = "writeQualities")]
    write_qualities: bool,
    /// [accepted; not yet implemented] hit-filtering policy (BEFORE/AFTER/BOTH/
    /// NONE) for selective alignment; the Rust port filters after chaining.
    #[arg(long = "hitFilterPolicy")]
    hit_filter_policy: Option<String>,
    /// [accepted; not yet implemented] cap on candidate mappings during orphan
    /// recovery (salmon's --maxRecoverReadOcc).
    #[arg(long = "maxRecoverReadOcc")]
    max_recover_read_occ: Option<u32>,
    /// [accepted; no effect] deprecated in salmon too — selective alignment is
    /// the default mapping mode (use --sketch for pseudoalignment).
    #[arg(long = "validateMappings")]
    validate_mappings: bool,
}

/// clap value parser for a finite, strictly positive `f64` (`--fldMean`, `--fldSD`).
/// Check `--decoder` with the parser that will read it, so the two cannot
/// disagree about which forms exist.
fn parse_decoder(s: &str) -> Result<String, String> {
    piscem_rs::io::calibrate::DecoderPreference::parse(s).map(|_| s.to_string())
}

fn parse_positive_f64(s: &str) -> Result<f64, String> {
    let v: f64 = s.parse().map_err(|e| format!("{e}"))?;
    if v.is_finite() && v > 0.0 {
        Ok(v)
    } else {
        Err(format!("must be a positive number (got {s})"))
    }
}

fn parse_non_negative_f64(s: &str) -> Result<f64, String> {
    let v: f64 = s.parse().map_err(|e| format!("{e}"))?;
    if v.is_finite() && v >= 0.0 {
        Ok(v)
    } else {
        Err(format!("must be a number of at least 0 (got {s})"))
    }
}

fn parse_unit_f64(s: &str) -> Result<f64, String> {
    let v: f64 = s.parse().map_err(|e| format!("{e}"))?;
    if (0.0..=1.0).contains(&v) {
        Ok(v)
    } else {
        Err(format!("must be between 0 and 1 (got {s})"))
    }
}

fn parse_unit_f32(s: &str) -> Result<f32, String> {
    parse_unit_f64(s).map(|v| v as f32)
}

fn parse_forgetting_factor(s: &str) -> Result<f64, String> {
    let v: f64 = s.parse().map_err(|e| format!("{e}"))?;
    if v > 0.5 && v <= 1.0 {
        Ok(v)
    } else {
        Err(format!("must be in (0.5, 1.0] (got {s})"))
    }
}

/// Resolve the `--sparseSeeds` / `--uniMEMs` / `--refMEMs` flags into a seeding
/// mode (clap enforces they are mutually exclusive). The default is uni-MEM
/// seeding (`--uniMEMs`): it is faster than sparse k-mer seeding and at least as
/// accurate, and faithfully reproduces pufferfish's seeding. `--sparseSeeds`
/// selects the older sparse fixed-k anchors.
// Resolve the three mutually-exclusive seeding flags into one mode. Kept as a
// function so the precedence between them is stated once rather than inline.
fn seed_mode(unimems: bool, refmems: bool, sparse_seeds: bool) -> salmon_map::SeedMode {
    if sparse_seeds {
        salmon_map::SeedMode::Sparse
    } else if refmems {
        salmon_map::SeedMode::RefMem
    } else {
        // default (and explicit `--uniMEMs`)
        let _ = unimems;
        salmon_map::SeedMode::UniMem
    }
}

// `salmon index`: translate the arguments into `IndexBuildOptions` and build.
fn run_index(args: IndexArgs) -> Result<()> {
    if args.filter_size.is_some() {
        tracing::warn!("--filterSize is accepted for salmon compatibility but has no effect: the Rust index builder (cf1-rs) does not expose the cDBG bloom-filter size.");
    }
    let mut opts = IndexBuildOptions::new(args.transcripts, args.index);
    opts.k = args.kmer_len;
    opts.m = args.minimizer_len;
    opts.threads = args.threads;
    opts.keep_intermediate = args.keep_intermediate;
    opts.keep_fixed_fasta = args.keep_fixed_fasta;
    opts.tmpdir = args.tmpdir;
    opts.sshash_tmp = args.sshash_tmp_dir;
    opts.ram_limit_gib = args.ram_limit_gib;
    opts.keep_duplicates = args.keep_duplicates;
    opts.decoys = args.decoys;
    opts.gencode = args.gencode;
    opts.clip_polya = !args.no_clip;
    let info = build_index(&opts).context("index build failed")?;
    println!(
        "indexed {} references (k={}, m={})",
        info.num_refs, info.k, info.m
    );
    Ok(())
}

/// Long-read (`--ont`) quantification is intentionally not supported: for long
/// reads, oarfish is the recommended tool. Print a pointer and exit rather than
/// silently producing estimates that are inappropriate for long reads.
// Long-read quantification is out of scope, as it is upstream. Rather than
// failing obscurely on data salmon cannot model, point the user at the right
// tool. `-> !` means this never returns: it exits the process.
fn long_read_redirect() -> ! {
    eprintln!(
        "salmon (Rust): long-read quantification (--ont) is not supported.\n\
         For long-read (Oxford Nanopore / PacBio) transcript quantification, please use oarfish,\n\
         our dedicated long-read quantification tool:\n\
         \n    https://github.com/COMBINE-lab/oarfish\n\n\
         oarfish models long-read alignments directly and is the recommended choice for this data."
    );
    std::process::exit(2);
}

/// Where the `--geneMap` annotation is and how to join it to quantified
/// transcripts. Carried together so the option travels with the path through
/// every quantification path.
#[derive(Clone, Debug)]
struct GeneMapOpts {
    path: PathBuf,
    /// `--ignoreTxVersion`
    ignore_tx_version: bool,
    /// The parsed transcript → gene map, read before quantification starts.
    ///
    /// Held rather than re-read at the end because gene-level aggregation is the
    /// last thing a run does: reading it there meant an unreadable annotation
    /// failed the run *after* mapping, inference and `quant.sf` had all completed
    /// (#1074). Loading it up front costs one parse of a file the run needs
    /// anyway, and turns minutes of wasted work into an immediate error.
    map: std::collections::HashMap<String, String>,
}

/// Read and validate `--geneMap` before any quantification work begins.
///
/// Returns `None` when the option was not given. Any failure — missing file,
/// unreadable, malformed — surfaces here rather than after the run (#1074).
fn load_gene_map(path: Option<PathBuf>, ignore_tx_version: bool) -> Result<Option<GeneMapOpts>> {
    let Some(path) = path else {
        return Ok(None);
    };
    tracing::warn!(
        "tximport (R) and pytximport (Python) are the preferred way to obtain \
         gene-level estimates from salmon output: they offer several ways to \
         aggregate transcript abundances to the gene level, including one that \
         computes an offset accounting for changes in average transcript length \
         between samples. --geneMap may be removed in a future release."
    );
    let map = salmon_core::genemap::read_transcript_gene_map(&path)
        .with_context(|| format!("reading gene map {}", path.display()))?;
    tracing::info!(
        "read {} transcript to gene mappings from {}",
        map.len(),
        path.display()
    );
    Ok(Some(GeneMapOpts {
        path,
        ignore_tx_version,
        map,
    }))
}

/// Name of the file under `aux_info/` listing transcripts the gene map did not
/// cover. It sits beside `unmapped_names.txt` — which is about *fragments* that
/// did not map — so the name says transcripts explicitly.
const UNMATCHED_TXP_FILE: &str = "genemap_unmatched_txps.json";

/// Aggregate transcript estimates to gene level and write `quant.genes.sf`.
fn write_gene_level(
    out_dir: &std::path::Path,
    gene_map: &GeneMapOpts,
    rows: &[usize],
    names: &[String],
    lengths: &[u32],
    eff_lengths: &[f64],
    tpm: &[f64],
    counts: &[f64],
) -> Result<()> {
    // The same rows as quant.sf: a decoy is neither a gene nor a transcript the
    // annotation failed to cover.
    fn pick<T: Clone>(rows: &[usize], v: &[T]) -> Vec<T> {
        rows.iter().map(|&i| v[i].clone()).collect()
    }
    let names = &pick(rows, names)[..];
    let lengths = &pick(rows, lengths)[..];
    let eff_lengths = &pick(rows, eff_lengths)[..];
    let tpm = &pick(rows, tpm)[..];
    let counts = &pick(rows, counts)[..];
    // Parsed up front by `load_gene_map`, so nothing here can fail on a bad path.
    let map = &gene_map.map;
    // Listed by name rather than only counted, so the failure survives a lost
    // terminal and can be fed straight back into whatever built the annotation.
    let unmatched_list = out_dir.join("aux_info").join(UNMATCHED_TXP_FILE);
    let summary = salmon_core::genemap::write_gene_quant(
        &out_dir.join("quant.genes.sf"),
        names,
        lengths,
        eff_lengths,
        tpm,
        counts,
        map,
        gene_map.ignore_tx_version,
        Some(&unmatched_list),
    )
    .context("writing quant.genes.sf")?;

    if summary.version_collisions > 0 {
        eprintln!(
            "warning: with --ignoreTxVersion, {} entries of the gene map {} name a different \
             gene from another version of the same transcript. A transcript with no exact \
             match joins to the lowest identifier's gene.",
            summary.version_collisions,
            gene_map.path.display(),
        );
    }
    if summary.unmatched > 0 {
        eprintln!(
            "warning: {} of {} transcript(s) had no entry in the gene map {}. Each was \
             written to quant.genes.sf as its own single-transcript gene, so those rows are \
             named by transcript, not by gene. Their names are listed in {}",
            summary.unmatched,
            summary.total(),
            gene_map.path.display(),
            unmatched_list.display()
        );
    }
    // A near-total mismatch means the identifiers do not line up, not that the
    // annotation is merely incomplete. With the fallback in place the file is
    // full-looking either way, so the row breakdown is the only thing that
    // distinguishes a real gene-level result from a transcript list wearing its
    // name — state it rather than leave it to be inferred.
    if summary.match_rate_is_low() {
        eprintln!(
            "warning: the gene map matched only {} of {} quantified transcripts ({:.1}%), so of \
             the {} rows in quant.genes.sf, {} are unmatched transcripts standing in as their \
             own gene. Treat this output as transcript-level until the join is fixed.",
            summary.matched,
            summary.total(),
            summary.match_rate() * 100.0,
            summary.genes_written,
            summary.unmatched
        );
        let would_match = salmon_core::genemap::matches_ignoring_tx_version(names, map);
        if !gene_map.ignore_tx_version && would_match > summary.matched {
            eprintln!(
                "warning: {would_match} would match with --ignoreTxVersion, which compares \
                 identifiers without their trailing version suffix (e.g. {} vs {}). The Ensembl \
                 cDNA FASTA carries transcript versions in the identifier while the GTF puts \
                 them in a separate transcript_version attribute, so an index built from the \
                 FASTA does not join to the GTF as-is.",
                names
                    .iter()
                    .find(|n| !map.contains_key(*n))
                    .map(String::as_str)
                    .unwrap_or("ENST00000456328.2"),
                map.keys()
                    .next()
                    .map(String::as_str)
                    .unwrap_or("ENST00000456328"),
            );
        }
    }
    // Count the rows written, not the genes in the gene map: the two differ
    // whenever the join is imperfect, and reporting the latter is what let a
    // header-only quant.genes.sf be announced as a success (#1075).
    //
    // With the fallback in place the same trap reappears one step along, since
    // a stand-in row is a transcript wearing a gene's place in the file. So the
    // count is only called "genes" when every row is one; otherwise the split is
    // spelled out, and the last line of the run agrees with the warnings above
    // it rather than contradicting them.
    if summary.unmatched == 0 {
        println!(
            "wrote gene-level estimates for {} genes to quant.genes.sf",
            summary.genes_written
        );
    } else {
        println!(
            "wrote {} rows to quant.genes.sf: {} gene(s), plus {} unmatched transcript(s) as \
             their own gene",
            summary.genes_written,
            // saturating: a stand-in row whose name collides with a real gene
            // merges into it, so the two counts can overlap by one per collision.
            summary.genes_written.saturating_sub(summary.unmatched),
            summary.unmatched
        );
    }
    Ok(())
}

/// The run's [`InferenceOptions`], from the command line: every flag that says
/// how fragments become abundances and output files, whatever the input mode.
///
/// This is the one place such a flag is forwarded. Every driver — reads, `-a`,
/// genome projection, `--rad` — borrows the struct this returns for both of its
/// phases, so a flag added here reaches all of them, and one that is not added
/// here reaches none (which a test of any single mode will notice). Before
/// this function existed the same forwarding was written out four times, and
/// the copies drifted: `--biasSpeedSamp` and `--noBiasLengthThreshold` were
/// accepted and ignored in reads mode, the GC shape flags under `--rad`
/// (#1140).
///
/// What a mode cannot act on is switched off in [`tailor_to_input`], where
/// each exception is listed with its reason, not by leaving it out here.
/// Flags that configure one input only (the read mapper, the alignment error
/// model, the projection) are not inference options and live in that input's
/// own struct.
fn inference_options(args: &QuantArgs) -> InferenceOptions {
    let mut inf = InferenceOptions::new(&args.lib_type);
    // `--meta` (metagenomic preset) forces plain EM (no VBEM) and, by default,
    // equivalence classes without range factorization. salmon 1.x's preset also
    // set initUniform, which the offline EM here always does, and
    // noRichEqClasses (every within-class weight set to 1). The port mapped the
    // latter to zero range-factorization bins, which still pools the weights
    // rather than dropping them. An explicit --rangeFactorizationBins is honoured.
    inf.em.use_vbem = !args.use_em && !args.meta;
    inf.em.vb_prior = resolve_vb_prior(args.vb_prior, args.per_nucleotide_prior);
    inf.em.per_nucleotide_prior = args.per_nucleotide_prior;
    inf.em.accel = args.em_accel.into();
    inf.em.bootstrap = bootstrap_mode(args.legacy_bootstraps);
    apply_stop_rule(&mut inf.em, args.stop_rule);
    inf.range_factorization_bins =
        resolve_range_factorization_bins(args.meta, args.range_factorization_bins);
    // --scoreExp scales the best-minus-score soft weight and --hardFilter
    // replaces it; the RAD quantifier applies both to AS-scored placements
    // exactly as it does to selective-alignment ones, and in reads mode the
    // mapper takes the same two values.
    inf.score_exp = args.score_exp.unwrap_or(1.0);
    inf.hard_filter = args.hard_filter;
    inf.incompat_prior = args.incompat_prior;
    // A RAD records orphan placements, so the flag that governs them means
    // something for `--rad` as well as `-a` (#1140).
    inf.discard_orphans = args.discard_orphans;
    inf.model_single_frag_prob = !args.no_single_frag_prob;
    inf.no_frag_length_dist = args.no_frag_length_dist;
    inf.no_length_correction = args.no_length_correction;
    inf.no_effective_length_correction = args.no_effective_length_correction;
    inf.seq_bias = args.seq_bias;
    inf.gc_bias = args.gc_bias;
    inf.pos_bias = args.pos_bias;
    inf.bias_seed_em_iters = args.bias_seed_em_iters;
    inf.bias_speed_samp = args.bias_speed_samp.unwrap_or(5);
    inf.no_bias_length_threshold = args.no_bias_length_threshold;
    inf.gc_bins = args.num_gc_bins.unwrap_or(25);
    inf.cond_gc_bins = args.conditional_gc_bins.unwrap_or(3);
    inf.dump_bias_models = args.dump_bias_models;
    inf.fld_mean = args.fld_mean.unwrap_or(DEFAULT_FLD_MEAN);
    inf.fld_sd = args.fld_sd.unwrap_or(DEFAULT_FLD_SD);
    inf.fld_max = args.fld_max.unwrap_or(DEFAULT_FLD_MAX);
    inf.fld_policy = args.fld_policy.into();
    // Only what the user actually typed (see `InferenceOptions::explicit_fld_args`).
    inf.explicit_fld_args = ExplicitFldArgs {
        mean: args.fld_mean.is_some(),
        sd: args.fld_sd.is_some(),
        max: args.fld_max.is_some(),
    };
    inf.num_bootstraps = args.num_bootstraps;
    inf.num_gibbs_samples = args.num_gibbs_samples;
    // The engine and an explicit thinning factor; the thinning default depends
    // on the engine and is resolved by `InferenceOptions::thinning`.
    inf.thinning_factor = args.thinning_factor;
    inf.posterior_sampler = args
        .posterior_sampler
        .map_or(PosteriorSampler::Gibbs, Into::into);
    inf.gibbs_prior = args.gibbs_prior;
    inf.seed = args.seed.unwrap_or(0);
    inf.dump_eq = args.dump_eq;
    inf.dump_eq_weights = args.dump_eq_weights;
    inf.sig_digits = args.sig_digits;
    inf.skip_quant = args.skip_quant;
    inf
}

/// The input modes `salmon quant` has, for [`tailor_to_input`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum InputMode {
    /// `-1/-2` or `-r`: salmon maps the reads itself
    Reads,
    /// `-a` (a transcriptome BAM, or a genome BAM with `--annotation`)
    Alignments,
    /// `--rad`
    Rad,
}

/// Switch off the inference options the selected input mode cannot act on.
/// Every such flag is also reported to the user by name where the mode is
/// dispatched (`warn_inert_in_mode`, `warn_unsupported_fld_policy`); this is
/// what makes the report true.
fn tailor_to_input(inf: &mut InferenceOptions, mode: InputMode) {
    match mode {
        InputMode::Reads => {
            // `--discardOrphans` configures how *existing* alignments are read;
            // reads mode governs orphans in the mapper (`--discardOrphansQuasi`).
            inf.discard_orphans = false;
            // `--fldPolicy` chooses among a supplied RAD's distributions. This
            // run bakes its own, from the reads.
            inf.fld_policy = FldPolicy::Baked;
        }
        InputMode::Alignments => {
            // As in reads mode: the distribution is the one this run observes.
            inf.fld_policy = FldPolicy::Baked;
        }
        InputMode::Rad => {}
    }
}

/// Resolve the RAD chunk-compression codec from the CLI flags.
fn rad_codec_from_args(no_compress_rad: bool, rad_compress: &str) -> Result<ChunkCodec> {
    if no_compress_rad {
        return Ok(ChunkCodec::None);
    }
    Ok(match rad_compress {
        "none" => ChunkCodec::None,
        "lz4" => ChunkCodec::Lz4,
        "zstd" => ChunkCodec::Zstd,
        other => anyhow::bail!("unknown --radCompress codec '{other}' (expected lz4|zstd|none)"),
    })
}

/// Warn, by name, about flags the selected mode cannot act on.
///
/// The rule this serves: a flag that does nothing must say so. Salmon already
/// applied it for sketch-vs-selective-alignment and for the (since removed)
/// online-only knobs;
/// the readiness sweep found it had never been written for reads-vs-`-a`/`--rad`,
/// where ~30 mapping flags were accepted in total silence (#1140).
///
/// `mode` names the selected mode as the user would recognise it, and the `why_*`
/// pair explains in one clause why the flags cannot apply — a warning that only
/// says "ignored" leaves the user unsure whether they typed the wrong flag or
/// chose the wrong mode.
///
/// Agreement is this function's job, not the callers'. It owns *both* halves:
/// the subject verb ("`--writeRad` has" / "`--x`, `--y` have") and the pronoun
/// and verb opening the reason ("it shapes" / "they shape"). Callers used to
/// pass the reason with a hard-coded "they …", so a lone flag read as
/// "`--decoyThreshold` has no effect …: they configure salmon's read mapper" —
/// the exact defect the doc above this function already claimed was handled,
/// because only the subject half had been (#1162).
///
/// `why_verb` is `Some((third-person singular, plural))` when the reason's
/// subject is the flags themselves, so its pronoun and verb have to agree with
/// how many were passed; the pair is given explicitly rather than by appending
/// an "s" to a stem, so an irregular verb cannot be silently mangled later.
/// It is `None` when the reason supplies its own subject — the mode ("it writes
/// no intermediate RAD") or a noun phrase ("posterior sampling happens …") — in
/// which case `why_rest` is used verbatim and no agreement applies.
fn warn_inert_in_mode(
    mode: &str,
    why_verb: Option<(&str, &str)>,
    why_rest: &str,
    flags: &[(&str, bool)],
) {
    if let Some(msg) = inert_in_mode_message(mode, why_verb, why_rest, flags) {
        tracing::warn!("{msg}");
    }
}

/// The message [`warn_inert_in_mode`] logs, split out so the agreement rules can
/// be asserted directly. Returns `None` when no listed flag was passed.
///
/// Kept separate because the defect this guards was invisible at the call sites:
/// the warning read correctly in every test that passed two flags and wrongly in
/// every case that passed one, and nothing asserted the singular form (#1162).
fn inert_in_mode_message(
    mode: &str,
    why_verb: Option<(&str, &str)>,
    why_rest: &str,
    flags: &[(&str, bool)],
) -> Option<String> {
    let named: Vec<&str> = flags
        .iter()
        .filter_map(|&(name, passed)| passed.then_some(name))
        .collect();
    if named.is_empty() {
        return None;
    }
    let single = named.len() == 1;
    let (subject, verb) = if single {
        (named[0].to_string(), "has")
    } else {
        (named.join(", "), "have")
    };
    let why = match why_verb {
        Some((singular_verb, plural_verb)) => {
            let (pronoun, agreed) = if single {
                ("it", singular_verb)
            } else {
                ("they", plural_verb)
            };
            format!("{pronoun} {agreed} {why_rest}")
        }
        None => why_rest.to_string(),
    };
    Some(format!(
        "{subject} {verb} no effect in {mode}: {why}. Ignored."
    ))
}

/// Why the soft-clip flags given would do nothing in selective alignment, if
/// they would: `--fullLengthAlignment` scores the whole read in one DP with no
/// flank to clip, and `--softclipPenalty` only prices `--softclip`'s clips.
fn softclip_inert_message(
    full_length: bool,
    softclip: bool,
    overhangs: bool,
    penalty: bool,
) -> Option<String> {
    let given: Vec<&str> = [
        ("--softclip", softclip),
        ("--softclipOverhangs", overhangs),
        ("--softclipPenalty", penalty),
    ]
    .iter()
    .filter_map(|&(name, passed)| passed.then_some(name))
    .collect();
    if full_length && !given.is_empty() {
        return Some(format!(
            "{} {} no effect with --fullLengthAlignment: it scores the whole read in \
             one alignment, with no read ends to clip. Ignored.",
            given.join(", "),
            if given.len() == 1 { "has" } else { "have" }
        ));
    }
    (penalty && !softclip).then(|| {
        "--softclipPenalty has no effect without --softclip: it prices only --softclip's \
         clips (--softclipOverhangs clips past a transcript end for free). Ignored."
            .to_string()
    })
}

/// The reads-mode mapping/scoring/seeding knobs, paired with whether the user
/// passed each. Every one of these configures salmon's own mapper, so none can
/// apply to input that arrives already aligned (`-a`) or already mapped
/// (`--rad`). Kept in one place so the `-a` and `--rad` branches cannot drift.
fn reads_only_mapping_flags(args: &QuantArgs) -> Vec<(&'static str, bool)> {
    vec![
        ("--sketch", args.sketch),
        ("--sketchStrictOrphans", args.sketch_strict_orphans),
        ("--ma", args.ma.is_some()),
        ("--mp", args.mp.is_some()),
        ("--go", args.go.is_some()),
        ("--ge", args.ge.is_some()),
        ("--minScoreFraction", args.min_score_fraction.is_some()),
        ("--fullLengthAlignment", args.full_length_alignment),
        ("--bandwidth", args.bandwidth.is_some()),
        ("--consensusSlack", args.consensus_slack.is_some()),
        ("--maxOccsPerHit", args.max_occs_per_hit.is_some()),
        ("--maxReadOcc", args.max_read_occ.is_some()),
        ("--minAlnProb", args.min_aln_prob.is_some()),
        ("--softclip", args.softclip),
        ("--softclipOverhangs", args.softclip_overhangs),
        ("--softclipPenalty", args.softclip_penalty.is_some()),
        ("--sparseSeeds", args.sparse_seeds),
        ("--refMEMs", args.refmems),
        ("--uniMEMs", args.unimems),
        ("--mismatchSeedSkip", args.mismatch_seed_skip.is_some()),
        ("--recoverOrphans", args.recover_orphans),
        ("--allowDovetail", args.allow_dovetail),
        ("--dovetailTolerance", args.dovetail_tolerance.is_some()),
        ("--discardOrphansQuasi", args.discard_orphans_quasi),
        (
            "--orphansRequireUnmappedMate",
            args.orphans_require_unmapped_mate,
        ),
        (
            "--preMergeChainSubThresh",
            args.pre_merge_chain_sub_thresh.is_some(),
        ),
        (
            "--postMergeChainSubThresh",
            args.post_merge_chain_sub_thresh.is_some(),
        ),
        (
            "--orphanChainSubThresh",
            args.orphan_chain_sub_thresh.is_some(),
        ),
        ("--decoyThreshold", args.decoy_threshold.is_some()),
        // NB --hardFilter and --discardOrphans are deliberately absent: both
        // are honoured on these paths (see the -a/--rad option blocks).
        ("--allowDecoyOrphans", args.allow_decoy_orphans),
        ("--decoder", args.decoder.is_some()),
        ("--threadPolicy", args.thread_policy.is_some()),
        ("--writeUnmappedNames", args.write_unmapped_names),
    ]
}

// `salmon quant`: the main entry point. It decides which input mode the flags
// describe (reads, transcriptome BAM, genome BAM, RAD), checks that the
// combination makes sense, and reports clearly when it does not — a wrong mode
// chosen silently would be far worse than an error. The run itself is the same
// for every mode: `rad_source::run`.
fn run_quant(args: QuantArgs, quiet: bool) -> Result<()> {
    if args.ont {
        long_read_redirect();
    }
    check_quant_args(&args)?;
    let nthreads = init_thread_pool(args.threads)?;
    // Every inference flag is forwarded here, once, for whichever input mode
    // the flags select.
    let mut inf = inference_options(&args);
    // Whether the posterior-sampling engine can sample the prior this run
    // would give it is settled here, before any mode dispatch, so every driver
    // shares the check and an unsupported pairing fails before any index is
    // loaded or read is mapped.
    check_posterior_sampler(&inf)?;
    let gene_map = load_gene_map(args.gene_map.clone(), args.ignore_tx_version)?;
    check_removed_online_flags(&args)?;
    warn_inert_sampler_flags(&args);

    if inf.em.use_vbem && args.em_accel == EmAccelArg::Daarem {
        anyhow::bail!(
            "--emAccel daarem requires plain EM (--useEM or --meta); with VBEM, the \
             default optimizer, use --emAccel none or squarem"
        );
    }
    if args.meta {
        tracing::info!(
            "--meta: metagenomic preset (plain EM, uniform init, {} range-factorization bins{})",
            inf.range_factorization_bins,
            if args.range_factorization_bins.is_some() {
                " as given"
            } else {
                ""
            }
        );
    }

    // Where the fragments come from. Each branch reports, by name, the flags
    // its mode cannot act on.
    let (mode, source) = if args.alignments.is_some() {
        (InputMode::Alignments, alignment_source(&args)?)
    } else if args.rad.is_some() {
        (InputMode::Rad, supplied_rad_source(&args))
    } else {
        (InputMode::Reads, reads_source(&args, nthreads, quiet)?)
    };
    check_table_paths(&args, &source)?;
    tailor_to_input(&mut inf, mode);
    let placement = RadPlacement {
        write_rad: args.write_rad.clone(), // honour an explicit --writeRad path
        scratch_dir: args.rad_scratch_dir.clone(),
        keep_rad: args.keep_rad,
    };
    rad_source::run(source, &inf, &args.output, &placement, gene_map.as_ref())
}

/// Name the replicate and posterior-sampler flags that have nothing to act on,
/// whatever the input mode.
fn warn_inert_sampler_flags(args: &QuantArgs) {
    if args.seed.is_some() && args.num_gibbs_samples == 0 && args.num_bootstraps == 0 {
        warn_inert_in_mode(
            "a run without inference replicates",
            Some(("seeds", "seed")),
            "the bootstrap or Gibbs replicates, which need --numBootstraps or --numGibbsSamples",
            &[("--seed", true)],
        );
    }
    if args.gibbs_prior.is_some() && args.num_gibbs_samples == 0 {
        warn_inert_in_mode(
            "a run without Gibbs sampling",
            Some(("sets", "set")),
            "the prior of the Gibbs samples, which needs --numGibbsSamples",
            &[("--gibbsPrior", true)],
        );
    }
    if args.posterior_sampler.is_some() && args.num_gibbs_samples == 0 {
        warn_inert_in_mode(
            "a run without Gibbs sampling",
            Some(("selects", "select")),
            "the engine that draws Gibbs samples, which needs --numGibbsSamples",
            &[("--posteriorSampler", true)],
        );
    }
}

/// Check stable, single-writer paths before any directory creation, table
/// removal, mapping, or quantification. Compare writing paths to each other
/// too. An earlier kept RAD is a valid input when this run leaves it alone.
///
/// This covers what the user names. The files salmon names itself need no
/// list here: every one is published by renaming a temporary over its
/// directory entry (`salmon_core::write_via_rename`), so a link left at such
/// a name is replaced and its target is never opened. What rename cannot
/// protect is an input that *is* such an entry, hence the owned
/// subdirectories below.
fn check_table_paths(args: &QuantArgs, source: &RadSource) -> Result<()> {
    fn entry(p: &std::path::Path) -> std::io::Result<PathBuf> {
        use std::path::Component;
        let absolute = std::path::absolute(p)?;
        let (Some(dir), Some(name)) = (absolute.parent(), absolute.file_name()) else {
            return Ok(absolute);
        };
        // create_dir_all can make a path such as out/new/../quant.sf
        // resolve after this check. Resolve the existing prefix first,
        // including symlinks, then account for the missing components.
        for prefix in dir.ancestors() {
            match prefix.canonicalize() {
                Ok(mut real) => {
                    for part in dir.strip_prefix(prefix).unwrap().components() {
                        match part {
                            Component::ParentDir => {
                                real.pop();
                            }
                            Component::Normal(c) => {
                                real.push(c);
                                // We can return to existing directories after "..".
                                match real.canonicalize() {
                                    Ok(path) => real = path,
                                    Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
                                    Err(e) => return Err(e),
                                }
                            }
                            _ => (),
                        }
                    }
                    return Ok(real.join(name));
                }
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => continue,
                Err(e) => return Err(e),
            }
        }
        Err(std::io::Error::other("no resolvable parent directory"))
    }
    // A file link can pass through an entry that the run will replace.
    // Checking just the first and last names would miss that dependency.
    // Keep unresolved streams (e.g. /dev/stdout to a pipe) as single names.
    fn file_names(path: &std::path::Path) -> std::io::Result<Vec<PathBuf>> {
        let mut current = entry(path)?;
        let Ok(target) = current.canonicalize() else {
            return Ok(vec![current]);
        };
        let mut names = Vec::new();
        while current != target && current.is_symlink() {
            let link = current.read_link()?;
            let next = entry(&current.with_file_name(link))?;
            names.push(current);
            if names.contains(&next) {
                return Err(std::io::Error::other("cycle in output or input links"));
            }
            current = next;
        }
        if current != target {
            names.push(current);
        }
        names.push(target);
        Ok(names)
    }

    let mut outputs = [
        "quant.sf",
        "quant.genes.sf",
        "cmd_info.json",
        "lib_format_counts.json",
        "aux_info/meta_info.json",
    ]
    .map(|name| args.output.join(name))
    .to_vec();
    if args.dump_bias_models {
        outputs.push(args.output.join("bias_models.txt"));
    }
    if args.write_rad.is_none()
        && (args.skip_quant || (args.keep_rad && args.rad_scratch_dir.is_none()))
    {
        if let Some(stem) = source.intermediate_stem() {
            outputs.push(args.output.join(format!("{stem}.rad")));
        }
    }
    let mut targets = Vec::new();
    for path in &outputs {
        targets.push((path, file_names(path)?));
    }
    // The index is a directory of inputs. Check those entries and their
    // targets before cleanup, including on --skipQuant. In other modes
    // -i is inert.
    let index_inputs = match source {
        RadSource::Reads { map, .. } => salmon_index::index_artifacts(&map.index_dir),
        _ => Vec::new(),
    };
    let inputs = args
        .mates1
        .iter()
        .chain(&args.mates2)
        .chain(&args.unmated)
        .chain(&args.alignments)
        .chain(&args.rad)
        .chain(&args.targets)
        .chain(&args.annotation)
        .chain(&args.genome)
        .chain(&args.gene_map)
        .chain(&args.thread_policy)
        .chain(&index_inputs);
    let reads = matches!(source, RadSource::Reads { .. });
    let replicates = !args.skip_quant && (args.num_bootstraps > 0 || args.num_gibbs_samples > 0);
    let mut owned_dirs = ["aux_info", "logs", "libParams"]
        .map(|d| args.output.join(d))
        .to_vec();
    if replicates {
        owned_dirs.push(args.output.join("aux_info/bootstrap"));
    }
    let owned: Vec<_> = owned_dirs
        .iter()
        .map(|dir| {
            let name = entry(dir)?;
            // A dangling directory link can start resolving when Salmon
            // creates another output directory. Reject it before cleanup.
            let resolved = match name.canonicalize() {
                Ok(path) => Some(path),
                Err(e) if e.kind() == std::io::ErrorKind::NotFound && !name.is_symlink() => None,
                Err(e) => {
                    return Err(std::io::Error::new(
                        e.kind(),
                        format!("cannot resolve output directory {}: {e}", name.display()),
                    ))
                }
            };
            Ok::<_, std::io::Error>((name, resolved))
        })
        .collect::<std::io::Result<_>>()?;
    // A SAM/BAM stream or symlink is opened directly. Keep working
    // links (including /dev/stdout) but reject a dangling target or a
    // multiply linked regular file that might also be an input.
    if reads {
        for path in args.write_mappings.iter().chain(&args.write_bam) {
            let name = entry(path)?;
            // SAM/BAM publishes before the RAD is closed. Its final rename
            // must never replace the RAD's still-open staging file.
            if let Some(rad) = &args.write_rad {
                let preferred = salmon_core::rad_partial_path(&entry(rad)?);
                if name.parent() == preferred.parent()
                    && name
                        .as_os_str()
                        .as_encoded_bytes()
                        .starts_with(preferred.as_os_str().as_encoded_bytes())
                {
                    anyhow::ensure!(
                        !salmon_core::staging_paths(&preferred).any(|p| p == name),
                        "{} conflicts with a RAD staging path for {}",
                        path.display(),
                        rad.display()
                    );
                }
                // The other direction works today only because the mapping
                // file is published first. Do not depend on that order.
                let mut partial = name.clone().into_os_string();
                partial.push(".partial");
                let rad_name = entry(rad)?;
                anyhow::ensure!(
                    !salmon_core::staging_paths(std::path::Path::new(&partial))
                        .any(|p| p == rad_name),
                    "{} conflicts with a mapping staging path for {}",
                    rad.display(),
                    path.display()
                );
            }
            if name.symlink_metadata().is_ok_and(|meta| meta.is_symlink()) {
                let target = name
                    .metadata()
                    .with_context(|| format!("resolving mapping output {}", path.display()))?;
                #[cfg(not(unix))]
                let _ = target;
                #[cfg(unix)]
                {
                    use std::os::unix::fs::MetadataExt;
                    anyhow::ensure!(
                        !target.is_file() || target.nlink() == 1,
                        "refusing to follow a mapping link to a hard-linked file at {}",
                        path.display()
                    );
                }
            }
        }
    }
    // Register active side outputs first so later names are checked against them.
    let side = args
        .write_rad
        .iter()
        .map(|p| (p, args.rad.is_none()))
        .chain(
            args.write_mappings
                .iter()
                .chain(&args.write_bam)
                .map(|p| (p, reads)),
        );
    for (path, writes) in side.chain(inputs.map(|p| (p, false))) {
        let names = file_names(path)?;
        for (table, other) in &targets {
            anyhow::ensure!(
                !names.iter().any(|name| other.contains(name)),
                "{} conflicts with the output {} {}. Choose a different path or output directory.",
                path.display(),
                if table.extension().is_some_and(|x| x == "sf") {
                    "table"
                } else {
                    "record"
                },
                table.display()
            );
        }
        for (dir, (other, resolved)) in owned_dirs.iter().zip(&owned) {
            let inside = |p: &PathBuf| {
                p.starts_with(other) || resolved.as_ref().is_some_and(|r| p.starts_with(r))
            };
            anyhow::ensure!(
                !names.iter().any(inside),
                "{} is inside {}, which salmon fills with its own output files. Choose a \
                 different path or output directory.",
                path.display(),
                dir.display()
            );
        }
        if writes {
            targets.push((path, names));
        }
    }
    Ok(())
}

/// Reject the flag combinations that are wrong whatever the input mode, and
/// say which accepted-for-compatibility flags do nothing. Runs before any
/// work, so every mode reports the same problem the same way.
fn check_quant_args(args: &QuantArgs) -> Result<()> {
    // Validate `-l` here, before any mode dispatch, so every path rejects a
    // bad library type identically. Reads mode parsed it with `?` deep inside
    // `quantify`, while every alignment/RAD call site discarded the error with
    // `.ok()` and quantified as though unstranded — so `-l XYZ` was a hard
    // error on one path and a silent wrong answer on the others (#1140
    // readiness sweep). One check up front is also the only way genome
    // projection gets the same treatment.
    if !salmon_core::LibraryFormat::is_auto(&args.lib_type)
        && salmon_core::LibraryFormat::parse(&args.lib_type).is_err()
    {
        anyhow::bail!(
            "invalid library type '{}'. Expected `A` (auto-detect) or a format string: \
             an optional relative orientation `I`/`O`/`M` (inward/outward/matching), then \
             strandedness `S`/`U` (stranded/unstranded), then for stranded libraries the \
             read-1 strand `F`/`R` (forward/reverse) — e.g. `IU`, `ISF`, `ISR`, `U`, `SF`, `SR`.",
            args.lib_type
        );
    }
    // Accepted-for-compatibility flags that have no effect in the Rust port.
    if args.mapping_cache_memory_limit.is_some() {
        tracing::warn!("--mappingCacheMemoryLimit is accepted for salmon compatibility but has no effect: the Rust alignment path streams with bounded buffers (no mass-banking cache).");
    }
    if args.disable_chaining_heuristic {
        tracing::warn!("--disableChainingHeuristic is accepted for salmon compatibility but has no effect: the Rust chainer uses a loss-less ref-distance early-break, not salmon's numRounds heuristic.");
    }
    if args.mismatch_seed_skip.is_some() {
        tracing::warn!("--mismatchSeedSkip is accepted for salmon compatibility but is not yet implemented: the post-miss seed skip lives in the piscem-rs k-mer seed walk, which does not yet expose it.");
    }
    if args.reduce_gc_memory {
        tracing::warn!("--reduceGCMemory is a no-op: the rank-bitvector GC representation it selects is now used by default (faster and ~2x leaner, identical results).");
    }
    if args.eqclasses.is_some() {
        tracing::warn!("--eqclasses (quantify from a precomputed equivalence-class file) is not yet implemented and is ignored; mapping/alignment input is used instead.");
    }
    if args.sample_out || args.sample_unaligned || args.write_qualities {
        tracing::warn!("--sampleOut/--sampleUnaligned/--writeQualities (posterior-sampled BAM output) are accepted but not yet implemented and have no effect.");
    }
    if args.hit_filter_policy.is_some() {
        tracing::warn!("--hitFilterPolicy is accepted but not yet implemented and has no effect: the Rust port filters hits after chaining (salmon's AFTER default).");
    }
    if args.max_recover_read_occ.is_some() {
        tracing::warn!(
            "--maxRecoverReadOcc is accepted but not yet implemented and has no effect."
        );
    }
    if args.validate_mappings {
        tracing::warn!("--validateMappings has no effect (deprecated in salmon too): selective alignment is the default mapping mode; pass --sketch for pseudoalignment.");
    }
    // Genome projection lives inside the `-a` branch, so `--annotation` without
    // it silently discards the entire request. clap's `requires` does not fire
    // for the cases that matter (see the flag's doc comment), so check here.
    if args.annotation.is_some() && args.alignments.is_none() {
        anyhow::bail!(
            "--annotation selects genome-projection mode, which reads a genome BAM: pass it \
             together with `-a <genome.bam>`. With FASTQ or --rad input there is nothing to \
             project, and the annotation would be ignored."
        );
    }

    // A prior this large cannot be sampled by either engine: one fragment no
    // longer changes a transcript's mass in double precision. The value is on
    // the command line, so refuse it here, before any input is opened. (The
    // sampler's own check stays: a per-nucleotide prior reaches the same limit
    // through the effective lengths, which are not known yet.)
    if let Some(p) = args.gibbs_prior {
        if !p.is_finite() || p >= POSTERIOR_PRIOR_LIMIT {
            anyhow::bail!(
                "--gibbsPrior {p:e} is too large: the prior of the posterior samples must be \
                 below 2^53 (about 9.007e15) pseudo-fragments per transcript. From there on, \
                 adding a fragment to a transcript's mass no longer changes it in double \
                 precision, so the samples could not reflect the data."
            );
        }
    }

    // `--noLengthCorrection` / `--noEffectiveLengthCorrection` and bias
    // correction cannot both apply: every driver computes `bias_on` only under
    // the default length correction, so the bias request was silently
    // discarded — and `meta_info.json` went on reporting `gc_bias_correct: true`
    // for a run that did no such thing. The conflict is fully known at
    // invocation, so say so instead (#1140).
    let length_flag = if args.no_length_correction {
        Some("--noLengthCorrection")
    } else if args.no_effective_length_correction {
        Some("--noEffectiveLengthCorrection")
    } else {
        None
    };
    if let (Some(length_flag), true) = (length_flag, args.seq_bias || args.gc_bias || args.pos_bias)
    {
        let asked: Vec<&str> = [
            ("--seqBias", args.seq_bias),
            ("--gcBias", args.gc_bias),
            ("--posBias", args.pos_bias),
        ]
        .iter()
        .filter_map(|&(n, on)| on.then_some(n))
        .collect();
        anyhow::bail!(
            "{length_flag} cannot be combined with {}: bias correction works by adjusting \
             effective lengths, which is exactly what {length_flag} turns off. Drop \
             whichever you did not mean.",
            asked.join(" / ")
        );
    }

    if args.alignments.is_some()
        && args.annotation.is_none()
        && args.error_model
        && args.targets.is_none()
    {
        anyhow::bail!(
            "--errorModel with transcriptome alignments requires -t/--targets <transcripts.fa>"
        );
    }

    // Bias correction reads the reference sequence at each alignment's position,
    // and a BAM carries only reference names and lengths — so alignment input
    // needs `-t`. The default (deterministic) `-a` path only discovered this
    // inside `quantify_rad`, i.e. after the whole BAM had been read and written
    // to an intermediate RAD (hours on real data), and raised `--rad`'s wording
    // for an invocation containing no `--rad`. The precondition is fully known
    // at invocation, so check it before any work (#1140).
    // Genome projection (`-a --annotation`) is exempt: it reconstructs the
    // transcript sequences from `--genome` plus the annotation and never reads `-t`.
    // `--posBias` alone is exempt too: it needs only the reference lengths,
    // which the BAM header carries.
    if args.alignments.is_some()
        && args.annotation.is_none()
        && args.targets.is_none()
        && (args.seq_bias || args.gc_bias)
    {
        let asked: Vec<&str> = [("--seqBias", args.seq_bias), ("--gcBias", args.gc_bias)]
            .iter()
            .filter_map(|&(n, on)| on.then_some(n))
            .collect();
        anyhow::bail!(
            "{} with alignment input (-a) requires -t/--targets: bias correction is computed \
             from the reference sequence at each alignment's position, and a BAM carries only \
             reference names and lengths. Pass the transcriptome FASTA the alignments were \
             produced against.",
            asked.join(" / ")
        );
    }
    Ok(())
}

/// Bound the global rayon pool (used by the EM and bias passes) to the
/// requested thread count, and return that count; otherwise the pool spans
/// every core regardless of `-p`. `0` asks for every core.
fn init_thread_pool(threads: usize) -> Result<usize> {
    let nthreads = if threads == 0 {
        std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1)
    } else {
        threads
    };
    // Clamp to what the machine can actually give. An unsatisfiable `-p` is an
    // ordinary user error — an unset `$SLURM_CPUS_PER_TASK`, a typo'd digit —
    // and rayon's failure for it is not a diagnosis: the thread pool aborts the
    // process with a raw panic (exit 134) whose message asserts the global pool
    // both was and was not initialized, and names neither `-p` nor the cause.
    // The threshold scales with the machine, so a small node trips far below a
    // big one. Say what happened and continue with a workable value.
    let available = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1);
    let nthreads = if nthreads > available {
        tracing::warn!(
            "-p {nthreads} exceeds the {available} hardware thread(s) this machine reports; \
             using {available}. (If this came from a scheduler variable, it was probably unset.)"
        );
        available
    } else {
        nthreads
    };
    // Propagate the failure rather than discarding it: a swallowed error here
    // resurfaces much later as SIGABRT from an unrelated-looking place.
    if let Err(e) = rayon::ThreadPoolBuilder::new()
        .num_threads(nthreads)
        .build_global()
    {
        anyhow::bail!("could not create a thread pool of {nthreads} thread(s): {e}");
    }
    Ok(nthreads)
}

/// `--online` and its knobs name the one-pass inference path, removed in
/// 2.12.0: refuse the path, and say that its knobs and `--deterministic` no
/// longer do anything.
fn check_removed_online_flags(args: &QuantArgs) -> Result<()> {
    // The one-pass online path was removed in 2.12.0 (deprecated since 2.6.0).
    // Refuse it rather than run a different algorithm than the one requested,
    // and name what replaces each thing it did.
    if args.online {
        anyhow::bail!(
            "--online was removed in salmon 2.12.0 (deprecated since 2.6.0): the \
             deterministic two-phase path (map to an intermediate RAD, then quantify it) is \
             the only quantification path, and its results are byte-identical at any -p. \
             Drop the flag. For alignment-error-model scoring in alignment mode (-a), add \
             `--errorModel -t <transcripts.fa>`; to place the intermediate RAD (e.g. on \
             /dev/shm or node-local scratch), use `--radScratchDir <dir>`."
        );
    }
    // `--deterministic` is the only quantification path since 2.12.0 (the
    // default since 2.6.0), so passing it is a no-op; say so at INFO, since the
    // flag lives in scripts and CI from the opt-in period.
    if args.deterministic {
        tracing::info!(
            "--deterministic is the default since 2.6.0 and no longer needs to be passed; \
             accepting it as a no-op."
        );
    }
    {
        let mut inert: Vec<&str> = Vec::new();
        if args.forgetting_factor.is_some() {
            inert.push("--forgettingFactor");
        }
        if args.num_aux_model_samples.is_some() {
            inert.push("--numAuxModelSamples");
        }
        if args.num_pre_aux_model_samples.is_some() {
            inert.push("--numPreAuxModelSamples");
        }
        if !inert.is_empty() {
            let (subject, verb) = if inert.len() == 1 {
                (inert[0].to_string(), "configures")
            } else {
                (inert.join(", "), "configure")
            };
            tracing::warn!(
                "{subject} {verb} the online inference path, which was removed in 2.12.0: \
                 ignored."
            );
        }
    }
    Ok(())
}

/// Alignment input (`-a`): a transcriptome BAM, written out to a RAD as it
/// is, or — with `--annotation` — a genome BAM whose spliced alignments are
/// projected into transcript coordinates (bramble). Either way the RAD bakes
/// an order-independent FLD and library format, so the result is
/// byte-identical across thread counts. A transcriptome BAM is scored by its
/// `AS` tag unless `--errorModel` opts into the order-independent error model.
fn alignment_source(args: &QuantArgs) -> Result<RadSource> {
    let bam = args.alignments.clone().expect("alignment mode has -a");
    warn_inert_in_mode(
        "alignment mode (-a)",
        Some(("configures", "configure")),
        "salmon's read mapper, and these alignments were produced by another aligner",
        &reads_only_mapping_flags(args),
    );
    if args.index.is_some() {
        // Accepted-but-inert flags must say so (#1140): the BAM is
        // quantified as given; no index is consulted in this mode.
        tracing::warn!(
            "-i/--index is ignored in alignment mode (-a): the input alignments are \
             quantified directly and the index is never consulted"
        );
    }
    if args.write_unmapped_names {
        // Only the reads-mode mapper tracks per-read mapping failures; an
        // alignment/RAD input carries only the records that aligned.
        tracing::warn!(
            "--writeUnmappedNames is ignored in alignment mode (-a): unmapped-read \
             tracking exists only in reads mode"
        );
    }
    warn_unsupported_mapping_output(
        &args.write_mappings,
        &args.write_bam,
        "alignment mode (-a)",
        "the input alignments already are the per-mapping records",
    );
    warn_unsupported_fld_policy(args.fld_policy, "alignment mode (-a)");
    let codec = rad_codec_from_args(
        args.no_compress_rad,
        args.rad_compress.as_deref().unwrap_or("lz4"),
    )?;
    if let Some(annotation) = args.annotation.clone() {
        // Genome projection has no error model (bramble exposes no projected
        // CIGAR), so flags that only matter for transcriptomic alignment are
        // accepted but no-ops here.
        if args.error_model {
            tracing::warn!(
                "--errorModel has no effect in genome-projection mode (--annotation): \
                 projection scores by bramble similarity, not an alignment error model"
            );
        }
        return Ok(RadSource::GenomeBam {
            project: GenomeProjectOptions {
                bam,
                annotation,
                genome_fasta: args.genome.clone(),
                junc_miss_discount: args.junc_miss_discount,
                rad_codec: codec,
            },
            targets: args.targets.clone(),
        });
    }
    let mut input = BamInput::new(bam);
    input.transcripts = args.targets.clone();
    input.no_error_model = args.no_error_model;
    input.deterministic_error_model = args.error_model;
    input.num_error_bins = args.num_error_bins.unwrap_or(4);
    Ok(RadSource::TranscriptomeBam { input, codec })
}

/// RAD input (`--rad`): quantify directly from a RAD file of mappings. Bias
/// correction from a RAD uses the reference at each fragment's recorded
/// position for seq/GC (the transcriptome `-t`); positional bias uses only
/// the RAD.
fn supplied_rad_source(args: &QuantArgs) -> RadSource {
    warn_inert_in_mode(
        "RAD-input mode (--rad)",
        Some(("configures", "configure")),
        "salmon's read mapper, and a RAD already holds the mappings",
        &reads_only_mapping_flags(args),
    );
    if args.index.is_some() {
        // Accepted-but-inert flags must say so (#1140), same as `-a` above.
        tracing::warn!(
            "-i/--index is ignored in RAD-input mode (--rad): the RAD's own reference \
             table is used and the index is never consulted"
        );
    }
    if args.write_unmapped_names {
        tracing::warn!(
            "--writeUnmappedNames is ignored in RAD-input mode (--rad): a RAD carries \
             only the fragments that mapped, and no read names"
        );
    }
    // The alignment error model scores CIGARs and base qualities, which a RAD
    // does not keep.
    warn_inert_in_mode(
        "RAD-input mode (--rad)",
        Some(("configures", "configure")),
        "the alignment error model, and a RAD holds no CIGARs or qualities",
        &[
            ("--errorModel", args.error_model),
            ("--noErrorModel", args.no_error_model),
            ("--numErrorBins", args.num_error_bins.is_some()),
        ],
    );
    // The input *is* the RAD; the flags that would place or shape a new
    // one have nothing to act on (#1140).
    warn_inert_in_mode(
        "RAD-input mode (--rad)",
        Some(("shapes", "shape")),
        "an intermediate RAD, and the --rad file is the input",
        &[
            ("--writeRad", args.write_rad.is_some()),
            ("--keepRad", args.keep_rad),
            ("--radScratchDir", args.rad_scratch_dir.is_some()),
            ("--radCompress", args.rad_compress.is_some()),
            ("--noCompressRad", args.no_compress_rad),
        ],
    );
    warn_unsupported_mapping_output(
        &args.write_mappings,
        &args.write_bam,
        "RAD-input mode (--rad)",
        "a RAD carries no read names or sequences, so SAM/BAM records cannot be reconstructed",
    );
    RadSource::ExistingRad {
        rad: args.rad.clone().expect("RAD-input mode has --rad"),
        targets: args.targets.clone(),
    }
}

/// Reads input (`-1/-2`, `-r`): salmon maps the reads itself, by selective
/// alignment or (`--sketch`) pseudoalignment, writing the placements to an
/// intermediate RAD.
fn reads_source(args: &QuantArgs, nthreads: usize, quiet: bool) -> Result<RadSource> {
    // Reads (selective-alignment / pseudoalignment) mode.
    // `-2` alone is reads input with a missing half, not "no reads": the generic
    // message below sent users hunting for an input they had already typed. The
    // count-mismatch check further down only fires once `-1` is present, so this
    // case had no message of its own.
    anyhow::ensure!(
        args.mates2.is_empty() || !args.mates1.is_empty(),
        "-2 given without -1: mates must be supplied as a pair (-1 <mates_1> -2 <mates_2>). \
         For single-end reads use -r."
    );
    anyhow::ensure!(
        !args.mates1.is_empty() || !args.unmated.is_empty(),
        "no reads provided: pass -1/-2 (paired), -r (single-end), -a (BAM), or --rad (RAD)"
    );
    warn_inert_in_reads_mode(args);
    anyhow::ensure!(
        args.mates1.len() == args.mates2.len(),
        "the number of -1 and -2 files must match"
    );
    let index = args
        .index
        .clone()
        .context("reads mode requires -i/--index")?;
    if args.targets.is_some() {
        // Accepted-but-inert flags must say so (#1140). Both reads paths ignore
        // `-t`: bias correction loads the reference sequences from the index
        // (which carries them by construction), and the alignment error model
        // it enables belongs to alignment input (`-a`).
        tracing::warn!(
            "-t/--targets is ignored in reads mode: bias correction uses the index's own \
             reference sequences, and the alignment error model applies only to -a input"
        );
    }
    let mut map = map_options(args, index, nthreads)?;
    warn_unsupported_fld_policy(args.fld_policy, "reads mode");

    // The mapping spinner: handed to the driver so it stops when mapping
    // does, rather than spinning frozen through quantification.
    let progress = Arc::new(ProgressCounters::default());
    let spinner = if !quiet && !args.no_progress && std::io::stderr().is_terminal() {
        map.progress = Some(progress.clone());
        Some(ProgressGuard::start(progress))
    } else {
        None
    };
    Ok(RadSource::Reads {
        map: Box::new(map),
        spinner,
    })
}

/// Name the flags reads mode cannot act on, each group with its reason.
fn warn_inert_in_reads_mode(args: &QuantArgs) {
    // Alignment-input knobs have nothing to act on when salmon does its own
    // mapping. Their help text says "alignment mode", but saying it only in the
    // help means a user who passes one here learns nothing.
    warn_inert_in_mode(
        "reads mode",
        Some(("configures", "configure")),
        "how salmon reads *existing* alignments, and reads mode produces its \
         own (reads mode uses --discardOrphansQuasi for the orphan policy)",
        &[
            ("--errorModel", args.error_model),
            ("--noErrorModel", args.no_error_model),
            ("--numErrorBins", args.num_error_bins.is_some()),
            ("--discardOrphans", args.discard_orphans),
        ],
    );
    // Orphans exist only relative to a mate, and dovetailing and post-merge
    // pairing describe two mates' geometry, so none of these mean anything for
    // single-end input.
    if !args.unmated.is_empty() {
        warn_inert_in_mode(
            "single-end mode (-r)",
            Some(("describes", "describe")),
            "how two mates relate, and single-end reads have no mate",
            &[
                ("--recoverOrphans", args.recover_orphans),
                ("--allowDovetail", args.allow_dovetail),
                ("--dovetailTolerance", args.dovetail_tolerance.is_some()),
                ("--discardOrphansQuasi", args.discard_orphans_quasi),
                (
                    "--orphansRequireUnmappedMate",
                    args.orphans_require_unmapped_mate,
                ),
                (
                    "--postMergeChainSubThresh",
                    args.post_merge_chain_sub_thresh.is_some(),
                ),
            ],
        );
    }
    // Sketch mode returns only equally-best mappings, so the decoy-domination
    // comparison never runs and --decoyThreshold is inert. This lives here, not
    // before mode dispatch: with `-a`/`--rad` input `--sketch` is itself inert
    // (both are reported by `reads_only_mapping_flags`), so warning up front
    // told a user that sketch was running on a run that never mapped anything.
    if args.sketch && args.decoy_threshold.unwrap_or(1.0) != 1.0 {
        tracing::warn!(
            "--decoyThreshold {} has no effect in --sketch mode: sketch (pseudoalignment) \
             returns only equally-best mappings, so the decoy-domination comparison \
             (bestTxpScore < decoyThreshold * bestDecoyScore) never triggers. A fragment is \
             treated as decoy-dominated only when it maps to decoys *and no transcript*; \
             otherwise decoy hits are dropped and transcript hits kept (use --allowDecoyOrphans \
             to keep transcript hits even when a decoy also matches).",
            args.decoy_threshold.unwrap_or(1.0)
        );
    }
    // Posterior sampling happens inside the quantification pass, so
    // `--skipQuant` and it cannot both be honoured. The sibling cases
    // (`--skipQuant --dumpEq`, `--skipQuant -g`) both explain themselves;
    // these two were discarded in silence (#1140).
    if args.skip_quant {
        warn_inert_in_mode(
            "a --skipQuant run",
            None,
            "posterior sampling happens inside the quantification pass that --skipQuant \
             skips (quantify the kept RAD with --rad to draw samples from it)",
            &[
                ("--numBootstraps", args.num_bootstraps > 0),
                ("--numGibbsSamples", args.num_gibbs_samples > 0),
            ],
        );
    }
    // `--thinningFactor` thins a Gibbs chain; with no chain there is nothing to
    // thin. The analogous `--bamCompressThreads` without `--writeBam` errors,
    // and this said nothing at all.
    if args.thinning_factor.is_some() && args.num_gibbs_samples == 0 {
        warn_inert_in_mode(
            "a run without Gibbs sampling",
            Some(("thins", "thin")),
            "a Gibbs chain, which needs --numGibbsSamples",
            &[("--thinningFactor", true)],
        );
    }
    // Bias sub-knobs tune a model that only exists when bias correction is on.
    if !(args.seq_bias || args.gc_bias || args.pos_bias) {
        warn_inert_in_mode(
            "a run without bias correction",
            Some(("tunes", "tune")),
            "the bias model, which needs --seqBias, --gcBias or --posBias",
            &[
                ("--numGCBins", args.num_gc_bins.is_some()),
                ("--conditionalGCBins", args.conditional_gc_bins.is_some()),
                ("--biasSpeedSamp", args.bias_speed_samp.is_some()),
                ("--noBiasLengthThreshold", args.no_bias_length_threshold),
            ],
        );
    }
}

/// The mapping pass's options, from the command line: the read files and
/// index, the mapper's configuration, and the mapping outputs. (Inference
/// flags are not here; see [`inference_options`].)
fn map_options(args: &QuantArgs, index: PathBuf, nthreads: usize) -> Result<MapOptions> {
    let mut opts = MapOptions::new(index, args.output.clone());
    opts.mates1 = args.mates1.clone();
    opts.mates2 = args.mates2.clone();
    opts.unmated = args.unmated.clone();
    // 0 means "all cores" further down, so it stays 0; anything else takes the cap.
    opts.num_threads = if args.threads == 0 { 0 } else { nthreads };
    opts.decoder = piscem_rs::io::calibrate::DecoderPreference::parse(
        args.decoder.as_deref().unwrap_or("auto"),
    )
    .map_err(|e| {
        anyhow::anyhow!(
            "--decoder {}: {e}",
            args.decoder.as_deref().unwrap_or("auto")
        )
    })?;
    opts.thread_policy = args.thread_policy.clone();
    opts.sketch = args.sketch;
    opts.sketch_strict_orphan = args.sketch_strict_orphans;
    opts.write_unmapped_names = args.write_unmapped_names;
    opts.write_mappings = args.write_mappings.clone();
    opts.write_bam = args.write_bam.clone();
    opts.bam_compress_threads = args.bam_compress_threads;
    // RAD chunk compression; --noCompressRad overrides --radCompress.
    opts.rad_codec = rad_codec_from_args(
        args.no_compress_rad,
        args.rad_compress.as_deref().unwrap_or("lz4"),
    )?;
    opts.map_config.align.min_score_fraction = args.min_score_fraction.unwrap_or(0.65);
    opts.map_config.pair.orphan_chain_sub_thresh = args.orphan_chain_sub_thresh.unwrap_or(0.0);
    opts.map_config.align.full_length_alignment = args.full_length_alignment;
    opts.map_config.align.bandwidth = args.bandwidth.unwrap_or(15);
    opts.map_config.pair.allow_dovetail = args.allow_dovetail;
    opts.map_config.pair.dovetail_tolerance = args
        .dovetail_tolerance
        .map_or(salmon_map::DEFAULT_DOVETAIL_TOLERANCE, |t| {
            t.min(i32::MAX as u32) as i32
        });
    opts.map_config.pair.orphans_require_unmapped_mate = args.orphans_require_unmapped_mate;
    opts.map_config.align.softclip = args.softclip;
    opts.map_config.align.softclip_overhangs = args.softclip_overhangs;
    opts.map_config.align.softclip_penalty = args
        .softclip_penalty
        .unwrap_or(salmon_map::DEFAULT_SOFTCLIP_PENALTY);
    // mapping policy (Tier 2): all default to the prior hardcoded behavior
    opts.map_config.recover_orphans = args.recover_orphans;
    if args.discard_orphans_quasi {
        opts.map_config.pair.allow_orphans = false;
    }
    opts.map_config.score.decoy_thresh = args.decoy_threshold.unwrap_or(1.0);
    opts.map_config.score.min_aln_prob = args.min_aln_prob.unwrap_or(1e-5);
    opts.map_config.score.allow_decoy_orphans = args.allow_decoy_orphans;
    // chaining sub-optimality thresholds (Tier 2)
    opts.map_config.collect.chain.chain_subopt_thresh =
        args.pre_merge_chain_sub_thresh.unwrap_or(0.8);
    opts.map_config.pair.post_merge_chain_sub_thresh =
        args.post_merge_chain_sub_thresh.unwrap_or(0.0);
    opts.map_config.seed_mode = seed_mode(args.unimems, args.refmems, args.sparse_seeds);
    // alignment scoring (selective alignment)
    opts.map_config.align.match_score = args.ma.unwrap_or(2) as i8;
    opts.map_config.align.mismatch_pen = args.mp.unwrap_or(4).unsigned_abs() as i8;
    opts.map_config.align.gap_open_pen = args.go.unwrap_or(6) as i8;
    opts.map_config.align.gap_extend_pen = args.ge.unwrap_or(2) as i8;
    warn_inert_under_sketch(args);
    // chaining consensus + repetitive-hit guard
    opts.map_config.collect.consensus_fraction = 1.0 - args.consensus_slack.unwrap_or(0.35);
    opts.map_config.collect.max_hit_occ = args.max_occs_per_hit.unwrap_or(1000);
    opts.max_read_occ = args.max_read_occ.unwrap_or(250);
    Ok(opts)
}

/// Name the mapper flags that the selected mapping algorithm ignores.
fn warn_inert_under_sketch(args: &QuantArgs) {
    // The sketch (pseudoalignment) path computes no alignment scores, uses its
    // own hardcoded seeding, and governs orphans solely through
    // `--sketchStrictOrphans` — so every selective-alignment knob below is
    // inert under `--sketch`. A flag that does nothing must say so (#1140);
    // this is the mode×flag applicability check for the sketch/SA split.
    if args.sketch {
        let inert: Vec<&str> = [
            ("--ma", args.ma.is_some()),
            ("--mp", args.mp.is_some()),
            ("--go", args.go.is_some()),
            ("--ge", args.ge.is_some()),
            ("--minScoreFraction", args.min_score_fraction.is_some()),
            ("--fullLengthAlignment", args.full_length_alignment),
            (
                "--orphanChainSubThresh",
                args.orphan_chain_sub_thresh.is_some(),
            ),
            ("--discardOrphansQuasi", args.discard_orphans_quasi),
            (
                "--orphansRequireUnmappedMate",
                args.orphans_require_unmapped_mate,
            ),
            ("--sparseSeeds", args.sparse_seeds),
            ("--refMEMs", args.refmems),
            ("--uniMEMs", args.unimems),
            // The ten below are equally inert under --sketch — the sketch entry
            // point takes only strict_orphan/allow_dovetail/strat — but were
            // missing from this list, so they were silently accepted while
            // their neighbours warned (#1140 readiness sweep).
            ("--recoverOrphans", args.recover_orphans),
            ("--softclip", args.softclip),
            ("--softclipOverhangs", args.softclip_overhangs),
            ("--softclipPenalty", args.softclip_penalty.is_some()),
            ("--hardFilter", args.hard_filter),
            ("--minAlnProb", args.min_aln_prob.is_some()),
            ("--scoreExp", args.score_exp.is_some()),
            ("--bandwidth", args.bandwidth.is_some()),
            ("--consensusSlack", args.consensus_slack.is_some()),
            (
                "--preMergeChainSubThresh",
                args.pre_merge_chain_sub_thresh.is_some(),
            ),
            (
                "--postMergeChainSubThresh",
                args.post_merge_chain_sub_thresh.is_some(),
            ),
        ]
        .iter()
        .filter_map(|&(name, passed)| passed.then_some(name))
        .collect();
        if !inert.is_empty() {
            tracing::warn!(
                "{} {} no effect under --sketch: pseudoalignment computes no alignment \
                 scores, seeds with its own fixed sketch parameters, and controls orphans \
                 only via --sketchStrictOrphans",
                inert.join(", "),
                if inert.len() == 1 { "has" } else { "have" }
            );
        }
    } else if args.sketch_strict_orphans {
        tracing::warn!(
            "--sketchStrictOrphans has no effect without --sketch: selective alignment \
             governs orphans via --discardOrphansQuasi / --orphansRequireUnmappedMate"
        );
    }
    if !args.sketch {
        if let Some(msg) = softclip_inert_message(
            args.full_length_alignment,
            args.softclip,
            args.softclip_overhangs,
            args.softclip_penalty.is_some(),
        ) {
            tracing::warn!("{msg}");
        }
    }
}

/// Shown when a legacy C++ invocation uses a removed/renamed option or
/// subcommand, so users get an actionable pointer instead of a bare clap error.
const MIGRATION_HINT: &str =
    "\nnote: salmon 2.0 is the Rust rewrite and changed or removed some command-line \
options.\n      See the migration guide (MIGRATION.md) for the C++ → 2.0 flag mapping, \
and note that\n      indices must be rebuilt for 2.0 (the index format changed).";

fn main() -> Result<()> {
    // Parse with a friendly hint: on an unrecognized flag/subcommand (the common
    // failure mode for an old C++ command line), append the migration pointer to
    // clap's error. Help/version/other errors keep clap's normal behavior.
    let cli = match Cli::try_parse() {
        Ok(cli) => cli,
        Err(e) => {
            use clap::error::ErrorKind;
            if matches!(
                e.kind(),
                ErrorKind::UnknownArgument | ErrorKind::InvalidSubcommand
            ) {
                eprint!("{e}");
                eprintln!("{MIGRATION_HINT}");
                std::process::exit(2);
            }
            e.exit();
        }
    };
    // Single-cell quant was removed; redirect to alevin-fry and exit.
    if let Command::Alevin(_) = cli.command {
        eprintln!(
            "salmon alevin is not available in salmon 2.0.\n\n\
             Single-cell quantification has moved to the alevin-fry ecosystem:\n  \
             - piscem / salmon (this tool) for mapping → RAD\n  \
             - alevin-fry for cell-barcode/UMI resolution and counting\n\n\
             See https://github.com/COMBINE-lab/alevin-fry and \
             https://alevin-fry.readthedocs.io"
        );
        std::process::exit(1);
    }
    // RUST_LOG (if set) wins; otherwise `info`, or `warn` under --quiet.
    let default_level = if cli.quiet { "warn" } else { "info" };
    tracing_subscriber::fmt()
        .with_env_filter(
            tracing_subscriber::EnvFilter::try_from_default_env()
                .unwrap_or_else(|_| tracing_subscriber::EnvFilter::new(default_level)),
        )
        .with_writer(ProgressAwareWriter)
        .init();

    // Which allocator this build selected. Only interesting when comparing
    // builds, so it sits at debug rather than in the normal run banner.
    tracing::debug!("global allocator: {}", global_alloc::NAME);

    if cli.no_version_check {
        tracing::debug!(
            "--no-version-check accepted; salmon 2.0 performs no startup version check."
        );
    }

    match cli.command {
        Command::Index(args) => run_index(args),
        Command::Quant(args) => {
            let out_dir = args.output.clone();
            run_quant(args, cli.quiet)?;
            fail_on_error_diagnostics(&out_dir)
        }
        Command::Quantmerge(args) => run_quantmerge(args),
        Command::DebugMap(args) => run_debug_map(args),
        Command::Alevin(_) => unreachable!("alevin handled before logging init"),
        Command::Swim => {
            run_swim();
            Ok(())
        }
    }
}

/// Fail the process when the run recorded an error-severity diagnostic (no input,
/// nothing mapped). The output files stay, for inspection, but exit 0 would let a
/// pipeline carry an all-zero `quant.sf` into its next step as if it were a result.
///
/// Reads `meta_info.json` back because that is the one place every input mode
/// merges its diagnostics into, and it is what the exit code should agree with.
fn fail_on_error_diagnostics(out_dir: &std::path::Path) -> Result<()> {
    let path = out_dir.join("aux_info").join("meta_info.json");
    let bytes = std::fs::read(&path)
        .with_context(|| format!("reading run diagnostics from {}", path.display()))?;
    let meta: serde_json::Value =
        serde_json::from_slice(&bytes).with_context(|| format!("reading {}", path.display()))?;
    let errors: Vec<&str> = meta["diagnostics"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|d| d["severity"] == "error")
        .filter_map(|d| d["message"].as_str())
        .collect();
    anyhow::ensure!(errors.is_empty(), "{}", errors.join("; "));
    Ok(())
}

/// `salmon swim` — the super-secret operation. (An easter egg carried over from
/// C++ salmon: it prints the ASCII banner and swims away.)
// An easter egg, and a deliberate one: salmon has always had it.
fn run_swim() {
    print!(
        r#"
    _____       __
   / ___/____ _/ /___ ___  ____  ____
   \__ \/ __ `/ / __ `__ \/ __ \/ __ \
  ___/ / /_/ / / / / / / / /_/ / / / /
 /____/\__,_/_/_/ /_/ /_/\____/_/ /_/

         ><(((°>   ><(((°>   ><(((°>

"#
    );
}

fn run_quantmerge(args: QuantMergeArgs) -> Result<()> {
    use salmon_core::quantmerge::{merge_quants, MergeColumn};
    let column = MergeColumn::parse(&args.column).with_context(|| {
        format!(
            "unrecognized --column '{}'; expected one of {{len, elen, tpm, numreads}}",
            args.column
        )
    })?;
    // sample names default to the directory basenames
    let names: Vec<String> = if args.names.is_empty() {
        args.quants
            .iter()
            .map(|d| {
                d.file_name()
                    .map(|s| s.to_string_lossy().into_owned())
                    .unwrap_or_default()
            })
            .collect()
    } else {
        anyhow::ensure!(
            args.names.len() == args.quants.len(),
            "--names ({}) must match the number of --quants ({})",
            args.names.len(),
            args.quants.len()
        );
        args.names.clone()
    };
    let quant_file = if args.genes {
        "quant.genes.sf"
    } else {
        "quant.sf"
    };
    let quant_paths: Vec<PathBuf> = args.quants.iter().map(|d| d.join(quant_file)).collect();
    for p in &quant_paths {
        anyhow::ensure!(p.is_file(), "sample quant file not found: {}", p.display());
    }
    let n_missing = merge_quants(&quant_paths, &names, column, &args.missing, &args.output)
        .context("merging quant files")?;
    if n_missing > 0 {
        eprintln!(
            "warning: {n_missing} missing entries written as \"{}\"",
            args.missing
        );
    }
    println!(
        "merged {} samples ({}) -> {}",
        quant_paths.len(),
        args.column,
        args.output.display()
    );
    Ok(())
}

fn run_debug_map(args: DebugMapArgs) -> Result<()> {
    use piscem_rs::mapping::hit_searcher::HitSearcher;
    use salmon_index::SalmonIndex;
    use salmon_map::{debug_best_mapping, MapConfig};
    use std::io::BufRead;

    let idx = SalmonIndex::load(&args.index).context("loading index")?;
    let mut hs = HitSearcher::new(idx.inner());
    let cfg = MapConfig {
        seed_mode: seed_mode(args.unimems, args.refmems, args.sparse_seeds),
        ..MapConfig::default()
    };

    let path = args.reads.display();
    let f = std::fs::File::open(&args.reads).with_context(|| format!("opening reads {path}"))?;
    let mut lines = std::io::BufReader::new(f).lines();
    println!("name\ttid\trefname\tref_pos\tis_fw\tchain_cov\tread_len\tcov_frac\tfull_score\tperfect\tscore_frac\tnum_mems");
    // Refuse a short or corrupt file rather than print a partial table and exit
    // 0, as `quant` does for the same input (#1314).
    while let Some(header) = lines.next() {
        let header = header.with_context(|| format!("reading {path}"))?;
        if header.is_empty() {
            continue; // a trailing blank line is not a partial record (quant agrees)
        }
        let mut field = || -> Result<String> {
            lines
                .next()
                .with_context(|| format!("{path}: record {header} is truncated"))?
                .with_context(|| format!("reading {path}"))
        };
        let (seq, plus, qual) = (field()?, field()?, field()?);
        if !header.starts_with('@') || !plus.starts_with('+') || qual.len() != seq.len() {
            anyhow::bail!("{path}: record {header} is not a well-formed FASTQ record");
        }
        let name = header
            .trim_start_matches('@')
            .split_whitespace()
            .next()
            .unwrap_or("");
        if let Some(d) = debug_best_mapping(idx.inner(), &mut hs, &idx, seq.as_bytes(), &cfg) {
            println!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t{:.3}\t{}",
                name,
                d.tid,
                idx.ref_name(d.tid as usize),
                d.ref_pos,
                d.is_fw,
                d.chain_cov,
                d.read_len,
                d.chain_cov as f64 / d.read_len as f64,
                d.full_score,
                d.perfect,
                d.full_score as f64 / d.perfect as f64,
                d.num_mems,
            );
        }
    }
    Ok(())
}

/// `--fldPolicy` selects between a RAD's baked fragment-length distribution and
/// recomputing one, so it means nothing where there is no RAD header to read.
/// Say so rather than accepting it silently.
// Warn rather than ignore. A flag that has no effect in the chosen mode is a
// misunderstanding on the user's part, and silently discarding it would leave
// them believing they had configured something they had not.
fn warn_unsupported_fld_policy(policy: FldPolicyArg, mode: &str) {
    if policy == FldPolicyArg::default() {
        return;
    }
    tracing::warn!(
        "--fldPolicy has no effect in {mode}: it chooses whether to use the \
         fragment-length distribution baked into a RAD header, which only \
         applies to --rad; ignoring it"
    );
}

/// `--writeMappings`/`--writeSam`/`--writeBam` only apply to the read-mapping
/// path. Rather than ignoring them silently in the alignment and RAD-input
/// modes, say so — the repo's accept-and-warn policy for flags that are no-ops
/// in the selected mode.
fn warn_unsupported_mapping_output(
    write_mappings: &Option<PathBuf>,
    write_bam: &Option<PathBuf>,
    mode: &str,
    why: &str,
) {
    let flag = match (write_mappings, write_bam) {
        (Some(_), _) => "--writeMappings/--writeSam",
        (_, Some(_)) => "--writeBam",
        _ => return,
    };
    tracing::warn!("{flag} has no effect in {mode}: {why}; ignoring it");
}

#[cfg(test)]
mod tests {
    use std::num::NonZeroUsize;

    use super::*;

    /// Parse a minimal `salmon quant` invocation plus `extra`, returning the
    /// mapping-output flags only (`QuantArgs` itself is not `Debug`).
    /// Parse a `quant` command line and return just the two mapping-output paths.
    fn write_flags(extra: &[&str]) -> Result<(Option<PathBuf>, Option<PathBuf>), clap::Error> {
        quant_args(extra).map(|args| (args.write_mappings, args.write_bam))
    }

    /// One inert flag must not be described in the plural.
    ///
    /// The warning read "`--decoyThreshold` has no effect in RAD-input mode
    /// (--rad): **they configure** salmon's read mapper" — the subject agreed
    /// while the reason did not. It survived because the helper's own doc
    /// comment claimed singular and plural were handled, and every test that
    /// exercised it happened to pass more than one flag (#1162).
    #[test]
    fn inert_flag_reason_agrees_with_how_many_were_passed() {
        let verb = Some(("configures", "configure"));
        let rest = "salmon's read mapper, and a RAD already holds the mappings";

        let one = inert_in_mode_message(
            "RAD-input mode (--rad)",
            verb,
            rest,
            &[("--decoyThreshold", true), ("--sketch", false)],
        )
        .expect("one flag was passed");
        assert!(
            one.starts_with("--decoyThreshold has no effect"),
            "subject should be singular: {one}"
        );
        assert!(
            one.contains("it configures salmon's read mapper"),
            "reason should be singular too: {one}"
        );
        assert!(!one.contains("they"), "no plural anywhere: {one}");

        let many = inert_in_mode_message(
            "RAD-input mode (--rad)",
            verb,
            rest,
            &[("--sketch", true), ("--decoyThreshold", true)],
        )
        .expect("two flags were passed");
        assert!(
            many.starts_with("--sketch, --decoyThreshold have no effect"),
            "subject should be plural: {many}"
        );
        assert!(
            many.contains("they configure salmon's read mapper"),
            "reason should be plural: {many}"
        );
    }

    /// A reason that supplies its own subject is used verbatim: forcing a
    /// pronoun onto it would produce "it it writes no intermediate RAD".
    #[test]
    fn inert_reason_with_its_own_subject_is_left_alone() {
        let msg = inert_in_mode_message(
            "a --skipQuant run",
            None,
            "it estimates no abundances",
            &[("--numBootstraps", true)],
        )
        .expect("one flag was passed");
        assert!(
            msg.ends_with("a --skipQuant run: it estimates no abundances. Ignored."),
            "reason should be verbatim: {msg}"
        );
    }

    /// Nothing passed, nothing said.
    #[test]
    fn inert_message_is_silent_when_no_flag_was_passed() {
        assert!(inert_in_mode_message(
            "RAD-input mode (--rad)",
            Some(("configures", "configure")),
            "salmon's read mapper",
            &[("--sketch", false)],
        )
        .is_none());
    }

    /// `-a` with read inputs must be a parse error, not a silent choice of the
    /// BAM: the pre-#1140 behavior quantified the alignments and dropped the
    /// FASTQs without a word.
    #[test]
    fn alignments_conflict_with_read_inputs() {
        for reads in [vec!["-1", "r1.fq", "-2", "r2.fq"], vec!["-r", "r.fq"]] {
            let mut argv = vec!["salmon", "quant", "-l", "A", "-o", "out", "-a", "aln.bam"];
            argv.extend(reads.iter());
            let err = match Cli::try_parse_from(&argv) {
                Err(e) => e,
                Ok(_) => panic!("-a plus reads must not parse: {argv:?}"),
            };
            assert_eq!(err.kind(), clap::error::ErrorKind::ArgumentConflict);
        }
        // ...and -a alone still parses.
        assert!(
            Cli::try_parse_from(["salmon", "quant", "-l", "A", "-o", "out", "-a", "aln.bam"])
                .is_ok()
        );
    }

    /// Parse a minimal `salmon quant` invocation plus `extra`.
    /// Parse a `quant` command line with the mandatory arguments filled in, so
    /// each test only states the flags it is actually about.
    fn quant_args(extra: &[&str]) -> Result<QuantArgs, clap::Error> {
        let mut argv = vec![
            "salmon", "quant", "-i", "idx", "-l", "A", "-r", "r.fq", "-o", "out",
        ];
        argv.extend_from_slice(extra);
        match Cli::try_parse_from(argv)?.command {
            Command::Quant(args) => Ok(args),
            _ => unreachable!("parsed a non-quant subcommand"),
        }
    }

    /// `--meta` defaults to no range factorization but no longer overrides an
    /// explicit `--rangeFactorizationBins`, which used to be ignored silently.
    #[test]
    fn meta_honours_an_explicit_range_factorization_bins() {
        let bins = |extra: &[&str]| {
            let a = quant_args(extra).unwrap();
            resolve_range_factorization_bins(a.meta, a.range_factorization_bins)
        };
        assert_eq!(bins(&[]), 4);
        assert_eq!(bins(&["--rangeFactorizationBins", "0"]), 0);
        assert_eq!(bins(&["--rangeFactorizationBins", "7"]), 7);
        assert_eq!(bins(&["--meta"]), 0);
        assert_eq!(bins(&["--meta", "--rangeFactorizationBins", "4"]), 4);
    }

    /// `--stopRule` is a supported option: without it each optimizer keeps its
    /// own default (VBEM projected, plain EM global), and with it both use the
    /// rule given.
    #[test]
    fn stop_rule_defaults_and_overrides() {
        let rule_of = |extra: &[&str]| {
            let mut em = salmon_quant::EmOptions::default();
            apply_stop_rule(&mut em, quant_args(extra).unwrap().stop_rule);
            (em.vb_stop, em.em_stop)
        };
        assert_eq!(rule_of(&[]), (EmStop::Projected, EmStop::Global));
        assert_eq!(
            rule_of(&["--stopRule", "global"]),
            (EmStop::Global, EmStop::Global)
        );
        assert_eq!(
            rule_of(&["--stopRule", "projected"]),
            (EmStop::Projected, EmStop::Projected)
        );
        assert!(quant_args(&["--stopRule", "componentwise"]).is_err());
    }

    /// The VB prior defaults to 0.01 per transcript, or 1e-5 per nucleotide under
    /// --perNucleotidePrior (not 0.01 per nucleotide, which gives a 2 kb
    /// transcript a prior of about 20 reads); a given value is used as is in
    /// either unit, and the library default matches the CLI's.
    #[test]
    fn softclip_flags_warn_where_they_do_nothing() {
        // Honoured: no message.
        assert_eq!(softclip_inert_message(false, true, false, true), None);
        assert_eq!(softclip_inert_message(false, false, true, false), None);
        assert_eq!(softclip_inert_message(true, false, false, false), None);
        // Full-length alignment ignores every clip flag, named in order.
        let m = softclip_inert_message(true, true, true, false).unwrap();
        assert!(
            m.starts_with(
                "--softclip, --softclipOverhangs have no effect with --fullLengthAlignment"
            ),
            "{m}"
        );
        let m = softclip_inert_message(true, false, false, true).unwrap();
        assert!(
            m.starts_with("--softclipPenalty has no effect with --fullLengthAlignment"),
            "{m}"
        );
        // The penalty prices only --softclip.
        let m = softclip_inert_message(false, false, true, true).unwrap();
        assert!(
            m.starts_with("--softclipPenalty has no effect without --softclip"),
            "{m}"
        );
    }

    #[test]
    fn vb_prior_default_depends_on_its_unit() {
        let prior = |extra: &[&str]| {
            let a = quant_args(extra).unwrap();
            resolve_vb_prior(a.vb_prior, a.per_nucleotide_prior)
        };
        assert_eq!(prior(&[]), 0.01);
        assert_eq!(prior(&["--perTranscriptPrior"]), 0.01);
        assert_eq!(prior(&["--perNucleotidePrior"]), 1e-5);
        assert_eq!(prior(&["--vbPrior", "0.1"]), 0.1);
        assert_eq!(
            prior(&["--perNucleotidePrior", "--vbPrior", "0.003"]),
            0.003
        );
        assert_eq!(salmon_quant::EmOptions::default().vb_prior, prior(&[]));
    }

    /// The global rule runs at least salmon 1.x's 100 iterations; everything
    /// else keeps the default minimum of 50.
    #[test]
    fn global_rule_uses_salmon_1x_minimum_iterations() {
        let min_iter = |use_vbem: bool, accel: EmAccel, extra: &[&str]| {
            let mut em = salmon_quant::EmOptions {
                use_vbem,
                accel,
                ..Default::default()
            };
            apply_stop_rule(&mut em, quant_args(extra).unwrap().stop_rule);
            em.min_iter
        };
        let none = EmAccel::None;
        assert_eq!(min_iter(true, none, &[]), 50, "VBEM default: projected");
        assert_eq!(min_iter(true, none, &["--stopRule", "global"]), 100);
        assert_eq!(min_iter(false, none, &[]), 100, "--useEM default: global");
        assert_eq!(min_iter(false, none, &["--stopRule", "projected"]), 50);
        assert_eq!(min_iter(false, EmAccel::Daarem, &[]), 50);
        assert_eq!(
            min_iter(false, EmAccel::Squarem, &["--stopRule", "global"]),
            50
        );
    }

    /// Bootstrap replicates default to random-start EM; `--legacyBootstraps`
    /// restores salmon ≤ 2.12's.
    #[test]
    fn legacy_bootstraps_flag_selects_the_old_replicates() {
        let mode = |extra: &[&str]| bootstrap_mode(quant_args(extra).unwrap().legacy_bootstraps);
        assert_eq!(mode(&[]), salmon_quant::BootstrapMode::RandomStartEm);
        assert_eq!(
            mode(&["--legacyBootstraps"]),
            salmon_quant::BootstrapMode::Legacy
        );
    }

    /// Every inference flag has to reach [`InferenceOptions`], and the only way
    /// to be sure is to check them one by one.
    ///
    /// A forgotten field is invisible at runtime: the run uses the default,
    /// succeeds, and the flag the user passed did nothing. `--biasSpeedSamp`
    /// and `--noBiasLengthThreshold` were dropped exactly that way when each
    /// input mode forwarded its own copy (COMBINE-lab/salmon#1140). There is one
    /// forwarding function now, so this one test covers every mode. Each value
    /// below is deliberately different from the `InferenceOptions` default, so
    /// a field that is not forwarded fails here rather than merely looking
    /// plausible.
    #[test]
    fn inference_options_forward_every_flag() {
        let args = quant_args(&[
            "--useEM",
            "--vbPrior",
            "0.017",
            "--perNucleotidePrior",
            "--emAccel",
            "squarem",
            "--legacyBootstraps",
            "--stopRule",
            "projected",
            "--rangeFactorizationBins",
            "7",
            "--scoreExp",
            "1.75",
            "--hardFilter",
            "--incompatPrior",
            "1e-7",
            "--discardOrphans",
            "--noSingleFragProb",
            "--noFragLengthDist",
            "--noLengthCorrection",
            "--noEffectiveLengthCorrection",
            "--seqBias",
            "--gcBias",
            "--posBias",
            "--biasSeedEMIters",
            "13",
            "--biasSpeedSamp",
            "25",
            "--noBiasLengthThreshold",
            "--numGCBins",
            "17",
            "--conditionalGCBins",
            "5",
            "--dumpBiasModels",
            "--fldMean",
            "271",
            "--fldSD",
            "33",
            "--fldMax",
            "777",
            "--fldPolicy",
            "derive",
            "--numBootstraps",
            "11",
            "--thinningFactor",
            "9",
            "--dumpEq",
            "--dumpEqWeights",
            "--sigDigits",
            "5",
            "--skipQuant",
        ])
        .unwrap();
        let q = inference_options(&args);
        let d = InferenceOptions::new("A");

        assert_eq!(q.lib_type, "A");
        assert!(!q.em.use_vbem);
        assert_eq!(q.em.vb_prior, 0.017);
        assert!(q.em.per_nucleotide_prior && !d.em.per_nucleotide_prior);
        assert_eq!(q.em.accel, EmAccel::Squarem);
        assert_ne!(d.em.accel, EmAccel::Squarem);
        assert_eq!(q.em.bootstrap, salmon_quant::BootstrapMode::Legacy);
        assert_ne!(d.em.bootstrap, salmon_quant::BootstrapMode::Legacy);
        // plain EM's own default is the global rule
        assert_eq!(q.em.em_stop, EmStop::Projected);
        assert_ne!(d.em.em_stop, EmStop::Projected);
        assert_eq!(q.range_factorization_bins, 7);
        assert_eq!(q.score_exp, 1.75);
        assert!(q.hard_filter);
        assert_eq!(q.incompat_prior, 1e-7);
        assert!(q.discard_orphans);
        assert!(!q.model_single_frag_prob);
        assert!(q.no_frag_length_dist);
        assert!(q.no_length_correction);
        assert!(q.no_effective_length_correction);
        assert!(q.seq_bias && q.gc_bias && q.pos_bias);
        assert_eq!(q.bias_seed_em_iters, 13);
        assert_eq!(q.bias_speed_samp, 25);
        assert!(q.no_bias_length_threshold);
        assert_eq!(q.gc_bins, 17);
        assert_eq!(q.cond_gc_bins, 5);
        assert!(q.dump_bias_models);
        assert_eq!(q.fld_mean, 271.0);
        assert_eq!(q.fld_sd, 33.0);
        assert_eq!(q.fld_max, 777);
        assert_eq!(q.fld_policy, FldPolicy::Derive);
        assert!(q.explicit_fld_args.mean && q.explicit_fld_args.sd && q.explicit_fld_args.max);
        assert_eq!(q.num_bootstraps, 11);
        assert_eq!(q.thinning_factor, Some(9));
        assert_eq!(q.thinning(), 9);
        assert!(q.dump_eq);
        assert!(q.dump_eq_weights);
        assert_eq!(q.sig_digits, 5);
        assert!(q.skip_quant);

        // The two posterior samplers are mutually exclusive on the command
        // line, so the Gibbs count and the library type get a parse of their own.
        let args = quant_args(&[
            "--numGibbsSamples",
            "23",
            "--meta",
            "--posteriorSampler",
            "nuts",
        ])
        .unwrap();
        let q = inference_options(&args);
        assert_eq!(q.num_gibbs_samples, 23);
        assert_eq!(q.posterior_sampler, PosteriorSampler::Nuts);
        // no explicit --thinningFactor: the engine's default, resolved in one place
        assert_eq!(q.thinning_factor, None);
        assert_eq!(q.thinning(), PosteriorSampler::Nuts.default_thinning());
        assert_eq!(q.gibbs_options().thinning, 1);
        assert_eq!(q.gibbs_options().sampler, PosteriorSampler::Nuts);
        assert_eq!(q.gibbs_prior, None);
        assert_eq!(q.seed, 0);
        assert!(!q.em.use_vbem);
        assert_eq!(q.range_factorization_bins, 0);
        let args = quant_args(&[
            "--numGibbsSamples",
            "23",
            "--gibbsPrior",
            "0.75",
            "--seed",
            "42",
        ])
        .unwrap();
        let q = inference_options(&args);
        assert_eq!(q.seed, 42);
        assert_eq!(q.gibbs_prior, Some(0.75));
        assert_eq!(q.gibbs_options().prior, 0.75);
        assert!(q.gibbs_options().per_transcript_prior);
        let mut argv = vec![
            "salmon", "quant", "-i", "idx", "-l", "ISR", "-r", "r.fq", "-o", "out",
        ];
        argv.extend_from_slice(&["--numGibbsSamples", "2"]);
        let Command::Quant(args) = Cli::try_parse_from(argv).unwrap().command else {
            unreachable!("parsed a non-quant subcommand")
        };
        assert_eq!(inference_options(&args).lib_type, "ISR");
    }

    /// With no inference flag given, the run must see the `InferenceOptions`
    /// defaults (and salmon's default VB prior), so the test above is
    /// measuring forwarding and not a coincidence.
    #[test]
    fn inference_options_leave_unset_flags_at_their_defaults() {
        let q = inference_options(&quant_args(&[]).unwrap());
        let d = InferenceOptions::new("A");
        // VBEM is the command line's default optimizer (the library's is EM).
        assert!(q.em.use_vbem);
        assert_eq!(q.em.vb_prior, DEFAULT_VB_PRIOR);
        assert_eq!(q.em.accel, d.em.accel);
        assert_eq!(q.em.bootstrap, d.em.bootstrap);
        assert_eq!(q.range_factorization_bins, d.range_factorization_bins);
        assert_eq!(q.score_exp, d.score_exp);
        assert_eq!(q.hard_filter, d.hard_filter);
        assert_eq!(q.incompat_prior, d.incompat_prior);
        assert_eq!(q.discard_orphans, d.discard_orphans);
        assert_eq!(q.model_single_frag_prob, d.model_single_frag_prob);
        assert_eq!(q.no_frag_length_dist, d.no_frag_length_dist);
        assert_eq!(q.no_length_correction, d.no_length_correction);
        assert_eq!(
            q.no_effective_length_correction,
            d.no_effective_length_correction
        );
        assert_eq!(
            (q.seq_bias, q.gc_bias, q.pos_bias),
            (d.seq_bias, d.gc_bias, d.pos_bias)
        );
        assert_eq!(q.bias_seed_em_iters, d.bias_seed_em_iters);
        assert_eq!(q.bias_speed_samp, d.bias_speed_samp);
        assert_eq!(q.no_bias_length_threshold, d.no_bias_length_threshold);
        assert_eq!((q.gc_bins, q.cond_gc_bins), (d.gc_bins, d.cond_gc_bins));
        assert_eq!(q.dump_bias_models, d.dump_bias_models);
        assert_eq!(
            (q.fld_mean, q.fld_sd, q.fld_max),
            (d.fld_mean, d.fld_sd, d.fld_max)
        );
        assert_eq!(q.fld_policy, d.fld_policy);
        assert_eq!(q.explicit_fld_args, d.explicit_fld_args);
        assert_eq!(q.num_bootstraps, d.num_bootstraps);
        assert_eq!(q.num_gibbs_samples, d.num_gibbs_samples);
        assert_eq!(q.thinning_factor, d.thinning_factor);
        assert_eq!(q.thinning(), 16);
        assert_eq!(q.posterior_sampler, d.posterior_sampler);
        assert_eq!(q.gibbs_prior, d.gibbs_prior);
        assert_eq!(q.seed, d.seed);
        assert_eq!(
            (q.dump_eq, q.dump_eq_weights),
            (d.dump_eq, d.dump_eq_weights)
        );
        assert_eq!(q.sig_digits, d.sig_digits);
        assert_eq!(q.skip_quant, d.skip_quant);
    }

    /// An engine that cannot sample the resolved prior is refused up front,
    /// with the explanation; nothing is checked when no samples are drawn.
    #[test]
    fn posterior_sampler_prior_is_checked_up_front() {
        let check = |extra: &[&str]| {
            check_posterior_sampler(&inference_options(&quant_args(extra).unwrap()))
        };
        const NUTS: [&str; 4] = ["--posteriorSampler", "nuts", "--numGibbsSamples", "10"];
        let nuts = |extra: &[&str]| check(&[&NUTS[..], extra].concat());
        // VBEM per transcript: max(1, vbPrior) is always supported
        assert!(nuts(&["--vbPrior", "0.01"]).is_ok());
        // plain EM (--useEM / --meta): 1e-3
        let e = nuts(&["--useEM"]).unwrap_err();
        assert!(e.to_string().contains("--useEM"), "{e}");
        assert!(nuts(&["--meta"]).is_err());
        // per nucleotide at the default 1e-5
        let e = nuts(&["--perNucleotidePrior"]).unwrap_err();
        assert!(e.to_string().contains("--perNucleotidePrior"), "{e}");
        assert!(nuts(&["--perNucleotidePrior", "--vbPrior", "0.5"]).is_ok());
        // nothing drawn, nothing to check
        assert!(check(&["--posteriorSampler", "nuts", "--useEM"]).is_ok());
        assert!(nuts(&["--useEM", "--skipQuant"]).is_ok());
        // Gibbs samples any prior
        assert!(check(&["--numGibbsSamples", "10", "--useEM"]).is_ok());
        assert!(check(&["--numGibbsSamples", "10", "--perNucleotidePrior"]).is_ok());
        // --gibbsPrior replaces the derived prior for the check too: it lets nuts
        // run under plain EM or a per-nucleotide prior, and is itself held to
        // the floor (Gibbs samples any positive prior).
        for a in ["0.05", "0.1", "0.15", "0.25", "0.4999"] {
            assert!(nuts(&["--gibbsPrior", a]).is_ok());
            assert!(nuts(&["--useEM", "--gibbsPrior", a]).is_ok());
            assert!(nuts(&["--perNucleotidePrior", "--vbPrior", a]).is_err());
        }
        assert!(nuts(&["--useEM", "--gibbsPrior", "0.5"]).is_ok());
        assert!(nuts(&["--perNucleotidePrior", "--gibbsPrior", "1.0"]).is_ok());
        let e = nuts(&["--gibbsPrior", "0.04"]).unwrap_err();
        assert!(e.to_string().contains("--gibbsPrior 0.04"), "{e}");
        assert!(check(&["--numGibbsSamples", "10", "--useEM", "--gibbsPrior", "0.01"]).is_ok());
    }

    /// An explicit `--gibbsPrior` no sampler can represent is an argument
    /// error, whatever else the run asks for; the largest value below the
    /// limit is not.
    #[test]
    fn gibbs_prior_at_or_above_the_f64_integer_limit_is_refused() {
        let check = |extra: &[&str]| check_quant_args(&quant_args(extra).unwrap());
        for p in ["1e308", "9007199254740992", "1e16"] {
            let e = check(&["--numGibbsSamples", "2", "--gibbsPrior", p]).unwrap_err();
            assert!(e.to_string().contains("--gibbsPrior"), "{e}");
            assert!(e.to_string().contains("2^53"), "{e}");
            assert!(e.to_string().len() < 400, "{e}");
            // refused on its face, with or without samples to draw
            assert!(check(&["--gibbsPrior", p]).is_err());
        }
        assert!(check(&["--gibbsPrior", "1e308"])
            .unwrap_err()
            .to_string()
            .contains("--gibbsPrior 1e308 "));
        assert!(check(&["--numGibbsSamples", "2", "--gibbsPrior", "9007199254740991"]).is_ok());
        assert!(check(&["--numGibbsSamples", "2", "--gibbsPrior", "0.5"]).is_ok());
        // non-finite values never get this far
        assert!(quant_args(&["--gibbsPrior", "inf"]).is_err());
        assert!(quant_args(&["--gibbsPrior", "NaN"]).is_err());
    }

    /// The per-mode exceptions are few and deliberate: each mode switches off
    /// exactly the flags it reports as inert, and nothing else.
    #[test]
    fn tailoring_switches_off_only_what_a_mode_cannot_act_on() {
        let args = quant_args(&[
            "--discardOrphans",
            "--fldPolicy",
            "prior",
            "--fldMean",
            "200",
            "--gcBias",
        ])
        .unwrap();
        let full = inference_options(&args);

        let mut rad = full.clone();
        tailor_to_input(&mut rad, InputMode::Rad);
        assert!(rad.discard_orphans);
        assert_eq!(rad.fld_policy, FldPolicy::Prior);
        assert!(rad.explicit_fld_args.mean);

        let mut reads = full.clone();
        tailor_to_input(&mut reads, InputMode::Reads);
        assert!(!reads.discard_orphans);
        assert_eq!(reads.fld_policy, FldPolicy::Baked);
        // a supplied prior is still known to be the user's, not the default
        assert!(reads.explicit_fld_args.mean);

        let mut aln = full.clone();
        tailor_to_input(&mut aln, InputMode::Alignments);
        assert!(aln.discard_orphans);
        assert_eq!(aln.fld_policy, FldPolicy::Baked);
        assert!(aln.explicit_fld_args.mean);
        assert!(!aln.explicit_fld_args.sd);
        assert!(!aln.explicit_fld_args.max);

        for m in [&rad, &reads, &aln] {
            assert!(m.gc_bias);
            assert_eq!(m.fld_mean, 200.0);
        }
    }

    /// `--writeSam` is a spelling of `--writeMappings`, giving SAM output a
    /// format-named flag to match `--writeBam`.
    #[test]
    /// `--writeSam` is kept as a visible alias for compatibility, so it must land
    /// in the same field rather than being a second, separate option.
    fn write_sam_is_an_alias_for_write_mappings() {
        let expected = Some(PathBuf::from("m.sam"));
        for sam_flag in ["--writeMappings", "--writeSam", "-z"] {
            let (mappings, bam) = write_flags(&[sam_flag, "m.sam"]).unwrap();
            assert_eq!(mappings, expected, "{sam_flag} should set write_mappings");
            assert_eq!(bam, None, "{sam_flag} should not set write_bam");
        }
    }

    /// The alias shares `write_mappings`' arg id, so it inherits the
    /// `--writeBam` conflict rather than silently allowing both formats.
    #[test]
    /// Asking for both mapping-output formats at once is a usage error, and must
    /// be reported as one instead of silently honouring whichever came last.
    fn write_sam_conflicts_with_write_bam() {
        for sam_flag in ["--writeMappings", "--writeSam", "-z"] {
            let err = write_flags(&[sam_flag, "m.sam", "--writeBam", "m.bam"])
                .expect_err("should conflict with --writeBam");
            assert_eq!(
                err.kind(),
                clap::error::ErrorKind::ArgumentConflict,
                "{sam_flag} + --writeBam"
            );
        }
    }

    /// `--bamCompressThreads` is user-facing but only meaningful with
    /// `--writeBam`: unset means "derive it", and it must reject 0 rather than
    /// silently starting no compression workers.
    #[test]
    fn bam_compress_threads_is_optional_and_positive() {
        let derived = quant_args(&["--writeBam", "m.bam"]).unwrap();
        assert_eq!(
            derived.bam_compress_threads, None,
            "unset must stay None so the derived default applies"
        );

        let explicit = quant_args(&["--writeBam", "m.bam", "--bamCompressThreads", "4"]).unwrap();
        assert_eq!(
            explicit.bam_compress_threads.map(NonZeroUsize::get),
            Some(4)
        );

        let zero = quant_args(&["--writeBam", "m.bam", "--bamCompressThreads", "0"])
            .map(|_| ())
            .expect_err("0 compression workers is not a valid pool size");
        assert_eq!(zero.kind(), clap::error::ErrorKind::ValueValidation);
    }

    /// Without `--writeBam` there is nothing to compress, so the flag is a
    /// usage error rather than a silently ignored value.
    #[test]
    fn bam_compress_threads_requires_write_bam() {
        let err = quant_args(&["--bamCompressThreads", "4"])
            .map(|_| ())
            .expect_err("--bamCompressThreads alone should be rejected");
        assert_eq!(err.kind(), clap::error::ErrorKind::MissingRequiredArgument);

        // SAM output has no compression stage, so pairing the two is a
        // conflict, not a silently ignored value.
        for sam_flag in ["--writeMappings", "--writeSam", "-z"] {
            let err = quant_args(&[sam_flag, "m.sam", "--bamCompressThreads", "4"])
                .map(|_| ())
                .expect_err("--bamCompressThreads needs --writeBam");
            assert_eq!(
                err.kind(),
                clap::error::ErrorKind::ArgumentConflict,
                "{sam_flag} + --bamCompressThreads"
            );
        }
    }

    /// #1062: salmon can only warn "your --fldMean was ignored" if it can tell a
    /// supplied value from an inherited default, which is why these are `Option`
    /// rather than `default_value_t`.
    #[test]
    /// The warning about ignored fragment-length arguments must fire only for
    /// values the user actually typed — warning about a default the user never
    /// set would be noise.
    fn fld_prior_args_distinguish_supplied_from_default() {
        let bare = quant_args(&[]).unwrap();
        assert_eq!(bare.fld_mean, None);
        assert_eq!(bare.fld_sd, None);
        assert_eq!(bare.fld_max, None);

        let given = quant_args(&["--fldMean", "150", "--fldSD", "60"]).unwrap();
        assert_eq!(given.fld_mean, Some(150.0));
        assert_eq!(given.fld_sd, Some(60.0));
        assert_eq!(given.fld_max, None, "--fldMax was not supplied");

        // Supplying the default value explicitly still counts as supplying it:
        // the user asked for it, so an ignored-value warning is warranted.
        let explicit_default = quant_args(&["--fldMean", "250"]).unwrap();
        assert_eq!(explicit_default.fld_mean, Some(DEFAULT_FLD_MEAN));
    }

    /// The policy must default to `baked` so an ordinary requant keeps
    /// reproducing the run that wrote the RAD.
    #[test]
    fn fld_policy_defaults_to_baked_and_parses_all_variants() {
        assert_eq!(quant_args(&[]).unwrap().fld_policy, FldPolicyArg::Baked);
        for (arg, expected) in [
            ("baked", FldPolicyArg::Baked),
            ("derive", FldPolicyArg::Derive),
            ("prior", FldPolicyArg::Prior),
        ] {
            let parsed = quant_args(&["--fldPolicy", arg]).unwrap().fld_policy;
            assert_eq!(parsed, expected, "--fldPolicy {arg}");
            assert_eq!(FldPolicy::from(parsed), FldPolicy::from(expected));
        }
        assert!(
            quant_args(&["--fldPolicy", "bogus"]).map(|_| ()).is_err(),
            "unknown policies must be rejected"
        );
    }

    /// `--geneMap` is read before any quantification work, so an unusable
    /// annotation fails immediately rather than after mapping, inference and
    /// `quant.sf` have all completed (#1074).
    #[test]
    fn gene_map_is_validated_before_the_run() {
        let dir = tempfile::tempdir().unwrap();

        // Absent option: nothing to load, and nothing to complain about.
        assert!(load_gene_map(None, false).unwrap().is_none());

        // A path that does not exist fails here, where no work has been done yet.
        let missing = dir.path().join("nope.gtf");
        let err = load_gene_map(Some(missing.clone()), false).unwrap_err();
        assert!(
            format!("{err:#}").contains("nope.gtf"),
            "the error should name the annotation, got: {err:#}"
        );

        // A usable annotation is parsed once, up front, and carried on the opts.
        let gtf = dir.path().join("genes.gtf");
        std::fs::write(
            &gtf,
            "chr1\tsrc\ttranscript\t1\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
             chr1\tsrc\ttranscript\t1\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\";\n",
        )
        .unwrap();
        let opts = load_gene_map(Some(gtf.clone()), true).unwrap().unwrap();
        assert_eq!(opts.path, gtf);
        assert!(opts.ignore_tx_version);
        assert_eq!(opts.map.get("T1").map(String::as_str), Some("G1"));
        assert_eq!(opts.map.get("T2").map(String::as_str), Some("G1"));
    }
}
