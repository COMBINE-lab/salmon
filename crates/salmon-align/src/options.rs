//! The options every quantification driver shares, and the small per-input
//! structs that go with them.
//!
//! A run has exactly one [`InferenceOptions`]: how fragments become abundances
//! and output files, whatever they were read from. It is built once (the
//! `salmon` binary does it in one function, from the parsed command line) and
//! borrowed by every phase — the pass that produces the RAD (`salmon-quant`'s
//! `map_to_rad`, [`write_alignment_rad`](crate::write_alignment_rad),
//! [`project_genome_bam_to_rad`](crate::project_genome_bam_to_rad)) and the
//! pass that quantifies it ([`quantify_rad`](crate::quantify_rad)). So a knob
//! that affects inference is declared here and forwarded in one place, and
//! cannot be honoured by one input mode and forgotten by another.
//!
//! What differs between input modes is only where the fragments come from, and
//! that is all the per-input structs hold: [`BamInput`] (a transcriptome BAM),
//! [`GenomeProjectOptions`](crate::GenomeProjectOptions) (a genome BAM plus an
//! annotation), `salmon-quant`'s `MapOptions` (reads plus an index). The
//! quantification pass additionally takes a [`QuantRun`]: where to write, and
//! what the run was given ([`RunInput`]), which decides how the metadata
//! describes it.

use std::path::{Path, PathBuf};

use salmon_infer::EmOptions;

/// Where the fragment-length distribution comes from when quantifying a RAD
/// (`--fldPolicy`).
///
/// salmon's own RAD writer always bakes its FLD into the header so a requant
/// reproduces the writing run exactly. That default is right for reproduction
/// but leaves no way to ask a different question of the same file, which is
/// what the other two variants restore.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum FldPolicy {
    /// Use the FLD baked into the RAD header when present (exact parity with
    /// the run that wrote the file); otherwise derive it, or fall back to the
    /// prior for single-end libraries. The default.
    #[default]
    Baked,
    /// Ignore any baked FLD and re-derive it from this RAD's uniquely-mapped
    /// proper pairs, seeded by `--fldMean`/`--fldSD`.
    Derive,
    /// Ignore both the baked FLD and the observations; use `--fldMean`/`--fldSD`
    /// alone. This is the only setting under which those flags fully determine
    /// the distribution, so it is the one to use for a fragment-length
    /// sensitivity analysis.
    Prior,
}

/// Which fragment-length prior flags the user supplied explicitly, as opposed
/// to inheriting their defaults.
///
/// salmon cannot warn "your `--fldMean` was ignored" without knowing the user
/// actually typed it — every run has *some* value for these.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ExplicitFldArgs {
    pub mean: bool,
    pub sd: bool,
    pub max: bool,
}

impl ExplicitFldArgs {
    /// True when at least one fragment-length prior flag was supplied.
    pub fn any(self) -> bool {
        self.mean || self.sd || self.max
    }

    /// The supplied flags, formatted for a message: `--fldMean/--fldSD`.
    pub fn names(self) -> String {
        let mut names = Vec::new();
        if self.mean {
            names.push("--fldMean");
        }
        if self.sd {
            names.push("--fldSD");
        }
        if self.max {
            names.push("--fldMax");
        }
        names.join("/")
    }
}

/// How fragments become abundances and output files: every knob that does not
/// depend on where the fragments came from. One per run; see the module
/// documentation.
///
/// Defaults ([`InferenceOptions::new`]) match salmon's command line.
#[derive(Debug, Clone)]
pub struct InferenceOptions {
    /// library type string (e.g. `"IU"`, `"ISR"`, `"A"` for auto)
    pub lib_type: String,
    /// EM/VBEM inference options
    pub em: EmOptions,
    /// range-factorization bins for equivalence classes (0 = disabled, salmon
    /// default 4)
    pub range_factorization_bins: u32,
    /// soft-weight decay applied to alignment-score differences (`--scoreExp`).
    /// In reads mode the mapper uses the same value when it chooses what to
    /// write, so the two passes cannot disagree.
    pub score_exp: f64,
    /// `--hardFilter`: keep only a fragment's best-scoring placement(s) at
    /// weight 1 instead of soft-weighting the rest by
    /// `exp(-scoreExp * (best - score))`. The two are halves of one policy. In
    /// reads mode the mapper applies it when choosing what to write and the
    /// quantifier applies it again over the RAD's per-hit scores, which is
    /// where the eq-class weights are actually formed.
    pub hard_filter: bool,
    /// weight multiplier for orientation-incompatible placements; `0` drops
    /// them (salmon's default `ignoreIncompat` behavior)
    pub incompat_prior: f64,
    /// drop orphan (single-mate) placements in a paired library instead of
    /// fragment-length-penalizing them (`--discardOrphans`; alignment and RAD
    /// input — reads mode governs orphans in the mapper)
    pub discard_orphans: bool,
    /// model the fragment-length probability of orphan / single-end placements
    /// via the bounded-CMF "ambiguous" weight (salmon default `true`); `false`
    /// = `--noSingleFragProb`: orphans in a paired library take a flat
    /// `LOG_EPSILON` penalty instead (#1140, D14).
    pub model_single_frag_prob: bool,
    /// `--noFragLengthDist`: drop the fragment-length term from a placement's
    /// weight, leaving score and compatibility to decide it.
    pub no_frag_length_dist: bool,
    /// `--noLengthCorrection`: give every transcript the same constant effective
    /// length ([`salmon_model::NO_LENGTH_CORRECTION_EFF_LEN`], as salmon 1.x
    /// did), instead of the fragment-length-derived one.
    ///
    /// For protocols whose read count does not grow with transcript length (3'
    /// tagged-end libraries above all), any length-dependent divisor, the raw
    /// length included, puts back a dependence the data does not have (#1243).
    /// Bias correction is disabled with it, for the same reason: its whole job
    /// is to adjust an effective length this mode is not computing.
    pub no_length_correction: bool,
    /// `--noEffectiveLengthCorrection`: divide by the raw reference length
    /// instead of the fragment-length-derived effective length (C++ salmon's
    /// flag of the same name). `no_length_correction` wins if both are set.
    /// Bias correction is disabled with it too.
    pub no_effective_length_correction: bool,
    /// enable sequence-specific bias correction (`--seqBias`)
    pub seq_bias: bool,
    /// enable fragment-GC bias correction (`--gcBias`)
    pub gc_bias: bool,
    /// enable positional bias correction (`--posBias`)
    pub pos_bias: bool,
    /// EM iterations for the rough abundance seed that weights bias collection
    /// (`--biasSeedEMIters`, hidden); default 11. Rough on purpose —
    /// fully-converged uncorrected estimates over-fit the bias models.
    pub bias_seed_em_iters: u32,
    /// fragment-length sampling stride for the GC bias convolution
    /// (`--biasSpeedSamp`, default 5)
    pub bias_speed_samp: usize,
    /// disable the lower barrier on bias-corrected effective lengths
    /// (`--noBiasLengthThreshold`)
    pub no_bias_length_threshold: bool,
    /// GC bias model bin counts (`--numGCBins` × `--conditionalGCBins`, 25×3)
    pub gc_bins: usize,
    pub cond_gc_bins: usize,
    /// `--dumpBiasModels` (hidden): write the observed+expected seq/GC/pos
    /// bias models to `bias_models.txt` for debugging / C++-parity comparison.
    /// Written by the shared output writer from the pass's
    /// [`BiasDump`](salmon_model::dumps::BiasDump), so it works on every path
    /// that runs bias correction.
    pub dump_bias_models: bool,
    /// fragment-length distribution prior mean, SD, and max tracked length
    /// (`--fldMean` / `--fldSD` / `--fldMax`)
    pub fld_mean: f64,
    pub fld_sd: f64,
    pub fld_max: usize,
    /// where the fragment-length distribution comes from when quantifying a
    /// RAD (`--fldPolicy`). Meaningful only for a RAD the user supplied
    /// ([`RunInput::Rad`]); every other driver bakes the distribution itself
    /// and leaves this at [`FldPolicy::Baked`].
    pub fld_policy: FldPolicy,
    /// which of `--fldMean`/`--fldSD`/`--fldMax` the user actually supplied.
    ///
    /// Two uses. When the fragment-length distribution is only a prior (a
    /// single-end library), a merely *default* prior is widened for the
    /// single-end length term, while a supplied mean or SD is used as given.
    /// And quantifying a user-supplied RAD warns when a baked distribution
    /// makes the supplied flags ineffective, which must stay quiet for a
    /// default-valued run.
    pub explicit_fld_args: ExplicitFldArgs,
    /// number of posterior bootstrap replicates to draw (`--numBootstraps`, 0 = off)
    pub num_bootstraps: u32,
    /// number of posterior Gibbs samples to draw (`--numGibbsSamples`, 0 = off);
    /// ignored when `num_bootstraps > 0` (bootstrap takes precedence)
    pub num_gibbs_samples: u32,
    /// thinning factor for the posterior samples (`--thinningFactor`), when
    /// one was given. `None` takes the engine's own default
    /// ([`salmon_infer::PosteriorSampler::default_thinning`]: 16 Gibbs rounds,
    /// 1 NUTS sweep); read the value in force through [`Self::thinning`].
    pub thinning_factor: Option<u32>,
    /// the engine that draws the `num_gibbs_samples` posterior samples
    /// (`--posteriorSampler`, default Gibbs)
    pub posterior_sampler: salmon_infer::PosteriorSampler,
    /// per-transcript prior for the posterior samples (`--gibbsPrior`), when
    /// one was given; `None` derives it from the optimizer
    /// ([`salmon_infer::GibbsOptions::for_em`])
    pub gibbs_prior: Option<f64>,
    /// seed mixed into the bootstrap / posterior-sample RNGs (`--seed`; 0 =
    /// salmon's fixed seeds)
    pub seed: u64,
    /// `--dumpEq`: write `aux_info/eq_classes.txt.gz`, the equivalence classes
    /// the EM consumed, collapsed by transcript set. The classes are built by
    /// the quantification pass; a pass that only produces a RAD has none.
    pub dump_eq: bool,
    /// `--dumpEqWeights`: the same file with each class's per-transcript
    /// combined weights, and without collapsing range-factorized sub-classes.
    pub dump_eq_weights: bool,
    /// significant digits for the EffectiveLength and NumReads columns of
    /// `quant.sf` (`--sigDigits`, salmon default 3)
    pub sig_digits: u32,
    /// skip abundance estimation and `quant.sf` (salmon's `--skipQuant`).
    /// [`quantify_rad`](crate::quantify_rad) then emits only the library type
    /// and metadata; the reads driver stops after its mapping pass instead,
    /// and the RAD is that run's output.
    pub skip_quant: bool,
}

impl InferenceOptions {
    /// salmon's defaults for the given library type string (`"A"` to
    /// auto-detect).
    pub fn new(lib_type: &str) -> Self {
        Self {
            lib_type: lib_type.to_string(),
            em: EmOptions::default(),
            range_factorization_bins: 4,
            score_exp: 1.0,
            hard_filter: false,
            incompat_prior: 0.0,
            discard_orphans: false,
            model_single_frag_prob: true,
            no_frag_length_dist: false,
            no_length_correction: false,
            no_effective_length_correction: false,
            seq_bias: false,
            gc_bias: false,
            pos_bias: false,
            bias_seed_em_iters: 11,
            bias_speed_samp: 5,
            no_bias_length_threshold: false,
            gc_bins: salmon_model::gcbias::DEFAULT_GC_BINS,
            cond_gc_bins: salmon_model::gcbias::DEFAULT_COND_BINS,
            dump_bias_models: false,
            fld_mean: 250.0,
            fld_sd: 25.0,
            fld_max: 1000,
            fld_policy: FldPolicy::default(),
            explicit_fld_args: ExplicitFldArgs::default(),
            num_bootstraps: 0,
            num_gibbs_samples: 0,
            thinning_factor: None,
            posterior_sampler: salmon_infer::PosteriorSampler::Gibbs,
            gibbs_prior: None,
            seed: 0,
            dump_eq: false,
            dump_eq_weights: false,
            sig_digits: 3,
            skip_quant: false,
        }
    }

    /// The effective-length mode `--noLengthCorrection` and
    /// `--noEffectiveLengthCorrection` select.
    pub fn length_correction(&self) -> salmon_model::LengthCorrection {
        salmon_model::LengthCorrection::from_flags(
            self.no_length_correction,
            self.no_effective_length_correction,
        )
    }

    /// The thinning factor in force: the explicit one, else the default of the
    /// selected engine. The one place that default is resolved.
    pub fn thinning(&self) -> u32 {
        self.thinning_factor
            .unwrap_or_else(|| self.posterior_sampler.default_thinning())
    }

    /// The posterior sampler's configuration for this run: engine, number of
    /// samples, thinning and prior. The one place it is derived, so the check a
    /// caller makes before any work ([`salmon_infer::GibbsOptions::check_sampler_prior`])
    /// reads the same configuration [`quantify_rad`](crate::quantify_rad) samples with.
    pub fn gibbs_options(&self) -> salmon_infer::GibbsOptions {
        salmon_infer::GibbsOptions::for_em(&self.em, self.num_gibbs_samples, self.thinning())
            .with_prior(self.gibbs_prior)
            .with_sampler(self.posterior_sampler)
    }

    /// Whether any of seq/GC/positional bias correction was requested.
    pub fn any_bias(&self) -> bool {
        self.seq_bias || self.gc_bias || self.pos_bias
    }
}

/// A transcriptome BAM as the source of fragments (`salmon quant -a`): what
/// [`write_alignment_rad`](crate::write_alignment_rad) reads.
#[derive(Debug, Clone)]
pub struct BamInput {
    /// BAM/SAM of alignments to the transcriptome (records grouped by read name)
    pub bam: PathBuf,
    /// transcriptome FASTA (`-t`); required to train the alignment error model
    pub transcripts: Option<PathBuf>,
    /// reference sequences (transcript-id order) supplied directly instead of
    /// loading `transcripts`. Takes precedence over [`Self::transcripts`] when
    /// set.
    pub ref_seqs: Option<salmon_core::RefSeqs>,
    /// disable the alignment error model (salmon's `--noErrorModel`)
    pub no_error_model: bool,
    /// opt in to the order-independent error model (`--errorModel`). Off by
    /// default: the pass scores by the BAM `AS` tag, which benchmarks at least
    /// as accurately against truth and runs a single BAM pass; enabling this
    /// trains the model in a second BAM pass, and needs `-t`.
    pub deterministic_error_model: bool,
    /// number of read-position bins in the alignment error model
    /// (`--numErrorBins`, salmon default 4)
    pub num_error_bins: usize,
}

impl BamInput {
    /// The given alignment file with salmon's defaults (score by `AS`).
    pub fn new(bam: PathBuf) -> Self {
        Self {
            bam,
            transcripts: None,
            ref_seqs: None,
            no_error_model: false,
            deterministic_error_model: false,
            num_error_bins: 4,
        }
    }
}

/// How `salmon quant` was invoked on reads: the record `cmd_info.json` keeps
/// for a reads-mode run, and the read files `lib_format_counts.json` names.
#[derive(Debug, Clone, Default)]
pub struct ReadsInvocation {
    /// the index the reads were mapped against
    pub index: PathBuf,
    pub mates1: Vec<PathBuf>,
    pub mates2: Vec<PathBuf>,
    pub unmated: Vec<PathBuf>,
    /// the requested thread count (`0` = all cores)
    pub threads: usize,
    /// whether the reads were pseudoaligned (`--sketch`)
    pub sketch: bool,
}

impl ReadsInvocation {
    /// Every read file, mates first, as text.
    pub fn read_files(&self) -> Vec<String> {
        self.mates1
            .iter()
            .chain(self.mates2.iter())
            .chain(self.unmated.iter())
            .map(|p| p.display().to_string())
            .collect()
    }
}

/// What the run was given, as the user would describe it. The RAD being
/// quantified is an internal handoff in every case but the last, and the
/// metadata must describe the run the user asked for, not that handoff:
/// this decides the shape of `cmd_info.json`, the wording of
/// `logs/salmon_quant.log`, and how `frag_length_source` names a
/// distribution the RAD merely carried.
#[derive(Debug, Clone)]
pub enum RunInput {
    /// Reads, mapped by this run (`salmon-quant`'s `map_to_rad` wrote the RAD).
    Reads(ReadsInvocation),
    /// Alignments this run converted into the RAD (`-a`, or `-a --annotation`
    /// genome projection). `targets` is the `-t` transcriptome FASTA.
    Alignments {
        alignments: PathBuf,
        targets: Option<PathBuf>,
    },
    /// A RAD file the user supplied (`--rad`). `targets` is the `-t`
    /// transcriptome FASTA.
    Rad {
        rad: PathBuf,
        targets: Option<PathBuf>,
    },
}

impl RunInput {
    /// The `-t` transcriptome FASTA, for inputs that take one. (A reads run
    /// has the index's own sequences instead; see [`QuantRun::ref_seqs`].)
    pub fn targets(&self) -> Option<&Path> {
        match self {
            RunInput::Reads(_) => None,
            RunInput::Alignments { targets, .. } | RunInput::Rad { targets, .. } => {
                targets.as_deref()
            }
        }
    }

    /// Whether this run mapped reads itself.
    pub fn is_reads(&self) -> bool {
        matches!(self, RunInput::Reads(_))
    }

    /// Whether this run converted alignments into the RAD it quantifies.
    pub fn is_alignments(&self) -> bool {
        matches!(self, RunInput::Alignments { .. })
    }
}

/// One quantification pass over a RAD: where it writes and what the run
/// around it looks like. Everything about *how* to quantify is in
/// [`InferenceOptions`].
#[derive(Debug, Clone)]
pub struct QuantRun {
    /// output directory
    pub output_dir: PathBuf,
    /// what the run was given
    pub input: RunInput,
    /// reference sequences (transcript-id order, decoys included) supplied
    /// directly instead of loading the `-t` FASTA — a reads run hands over its
    /// index's sequences and genome projection the ones it reconstructed, so
    /// bias correction needs no separate `-t`. Takes precedence over
    /// [`RunInput::targets`] when set.
    pub ref_seqs: Option<salmon_core::RefSeqs>,
    /// wall-clock seconds a driver already spent before this call (the pass
    /// that produced the RAD); added to the reported `total_time_seconds` so
    /// `meta_info.json` covers the whole run rather than only the
    /// quantification pass
    pub prior_seconds: f64,
    /// start time (asctime) of that earlier phase; when set, reported as the
    /// run's `start_time` instead of this pass's own
    pub external_start_time: Option<String>,
    /// diagnostics born in an earlier phase the driver ran (e.g. the
    /// alignment pass's unusable-`AS` verdict), appended to this pass's own in
    /// `meta_info.json` — so a pipeline that only keeps the output directory
    /// sees them, not just whoever read the log (#1140)
    pub extra_diagnostics: Vec<salmon_core::Diagnostic>,
}

impl QuantRun {
    /// A run over the given input, writing to `output_dir`, with no earlier
    /// phase to account for.
    pub fn new(input: RunInput, output_dir: PathBuf) -> Self {
        Self {
            output_dir,
            input,
            ref_seqs: None,
            prior_seconds: 0.0,
            external_start_time: None,
            extra_diagnostics: Vec::new(),
        }
    }
}
