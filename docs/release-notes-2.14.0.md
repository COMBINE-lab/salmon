# salmon 2.14.0

A sampling, robustness and library release. Default results are unchanged apart from the cases listed under [Changes visible in existing workflows](#changes-visible-in-existing-workflows).

- **Posterior sampling** gains an opt-in NUTS engine. Gibbs remains the default.
- **Reruns** use separate staging for automatic RAD files and exclusive temporary files for tables and JSON.
- **Failed runs** can leave partial results. Check the process exit status before consuming any files.
- **`-a` with single-end alignments now honours `--fldMean`/`--fldSD`**, as reads mode does, and a saved RAD replays to the same result.
- **`-a --errorModel` without `-t` is an error.** It used to warn and quantify without the error model.
- **`--softclip` charges for each clip** (`--softclipPenalty`, default 10), so reads no longer gain near-tied extra transcripts where isoforms differ near a read end.
- **Fixes** to mapping-only metadata, the sketch-mode summary log, and the RAD fragment-length encoding.
- **Library crates** share inference options and an output writer across input modes. See the breaking changes below.

### Changes visible in existing workflows
- **`-a` (transcriptome or genome BAM), single-end, with `--fldMean` or `--fldSD`:** `quant.sf` changes; see [Single-end alignments and the fragment-length prior](#single-end-alignments-and-the-fragment-length-prior).
- **`--rad` on a single-end RAD written by 2.14.0, with `--fldMean`/`--fldSD` but without `--fldPolicy prior`:** the flags no longer change the result; the RAD's own record of its prior decides.
- **`--skipQuant` (reads):** `meta_info.json` has the same keys and values in a different order.
- **`--sketch`:** `logs/salmon_quant.log` says `pseudo` where it said `mapping`.
- **`--softclip`:** mappings and `quant.sf` change; see [Soft-clipping charges for each clip](#soft-clipping-charges-for-each-clip). `--softclipPenalty 0` reproduces 2.13.0. The default and `--softclipOverhangs` are unchanged.

No index rebuild is needed. See the replay caveat below before mixing versions.

## Changes to results

### Single-end alignments and the fragment-length prior

Single-end reads carry no fragment length, so salmon weights a placement near a transcript's end by how likely a fragment that short is. With no information about the library it widens the default prior for this term (to an SD of at least 0.4 × the mean), because the default is only a guess. When the user supplies `--fldMean`/`--fldSD`, the distribution is used as given.

Alignment input (`-a`, with or without `--annotation`) never passed on the fact that the flags were supplied. The mean and SD reached the distribution, but the single-end term still widened it as if it were the default. Reads mode did not have this problem. 2.14.0 treats a supplied prior the same way in every mode.

On the chr22 test set (113,500 single-end alignments, `--fldMean 180 --fldSD 40`), 1,893 of 4,033 transcripts change TPM and none change effective length: only the weights of placements near transcript ends move.

Omitting these options restores the widened default. This also changes the mean or SD if you supplied different values. Use the original binary and arguments to reproduce a previous alignment run.

### Replaying a single-end RAD

Whether a single-end run's prior was supplied or default is now recorded in the RAD (file tag `se_prior_explicit`), by all three producers. `--rad` reads the decision from the file, so a replay reproduces the writing run without repeating its flags. Before, the replay command's own `--fldMean`/`--fldSD` decided whether the baked distribution was widened, even though their values were ignored.

`--fldPolicy prior` still replaces the baked distribution with the command line's. A RAD without the tag (written before 2.14.0) is handled as before.

The previous reader tested here opens the new file and ignores this tag. Replaying a supplied prior with that reader can silently change abundances if you omit the flags.

### Soft-clipping charges for each clip

`--softclip` scored each read flank as the better of aligning it and clipping it, and clipping cost nothing. Where isoforms differ near a read end, a read could clip the differing bases and match every isoform equally. On simulated clean reads 3.3% of reads gained near-tied extra transcripts this way, and more pre-mRNA reads mapped.

A clip where the transcript continues now costs `--softclipPenalty` (default `10`, five matches). Bases past a transcript end are still clipped for free, so `--softclipOverhangs` is unchanged. At 10, multimapping on clean reads returns to the level without clipping, and most of the gain on reads with junk tails is kept. `--softclipPenalty 0` gives output byte-identical to 2.13.0. Both soft-clip flags stay off by default; the [mapping guide](https://combine-lab.github.io/salmon/guides/mapping-modes/#soft-clipping-off-by-default) explains why.

`--softclip`, `--softclipOverhangs` and `--softclipPenalty` did nothing under `--fullLengthAlignment`, silently; they now warn. `--softclipPenalty` also warns without `--softclip`, and under `--sketch`, `-a` and `--rad`.

## Behaviour changes

### Reruns and failed runs

In 2.13.0 and earlier, running salmon into a directory that already held results could delete files the new run did not create:
- an intermediate RAD kept by an earlier `--skipQuant` or `--keepRad` run was removed when the new run's mapping pass failed, and replaced then removed by a successful ordinary run;
- on such a failure, any file named `<rad>.partial-*` beside it was removed too;
- `--rad <out>/quant.sf` (or any input, `--writeRad`, `--writeMappings` or `--writeBam` path equal to `<out>/quant.sf` or `<out>/quant.genes.sf`, directly or through a symlink) had the file unlinked before it was read;
- a file named `quant.sf.tmp` was overwritten.

The CLI stages an automatic RAD under `intermediate_rad.staging-*`. A failed mapping pass or a successful run that discards its automatic RAD leaves the earlier kept RAD alone. A run that keeps the RAD can replace it once mapping succeeds, even if a later step fails. Explicitly named outputs may also be replaced.

Give each requested output a separate path. Before writing, `salmon quant` checks input files and side outputs against its tables, JSON records, a requested `bias_models.txt` and the automatic RAD when it will be kept in the output directory. In reads mode the check includes index components. The CLI checks active side outputs against one another and keeps the destination of `--writeRad` and of `--writeMappings`/`--writeBam` off each other's staging names. A previously kept top-level RAD remains a valid `--rad` input.

Keep named paths out of `aux_info`, `logs` and `libParams`. Even a link through a file in one of those directories can make an input or mapping path depend on an entry the run will replace. Use one writer with stable paths. Use a fresh output directory. Any symbolic link used for an output subdirectory must already resolve. Use readable inputs and avoid using an output filename as a directory link.

Salmon stages its own quantification files and renames each into place. A symbolic or hard link at a destination is replaced by a regular file without writing through that link. On Unix, replacements for existing regular logs and auxiliary files use at most the old file’s read and write bits, starting with the temporary file. Salmon removes both abundance tables before a rerun. New tables and staged RAD, SAM and BAM files use the usual creation permissions. For private results, use a private directory and a restrictive umask. To redirect results, point `-o` at the intended directory. `--writeMappings` and `--writeBam` can still stream directly through an existing symbolic link, FIFO or device. Such a stream can be incomplete after a failure. A dangling mapping link is rejected, as is a link to a multiply linked regular file on Unix.

Staging uses exclusive creation and retries occupied names. Examples include `<file>.tmp.<pid>`, `<rad>.partial-<pid>` and `<mapping>.partial`. A failed mapping pass no longer leaves a partially written `unmapped_names.txt` at its final name. An older copy can remain. Remove interrupted runs’ staging files only after verifying ownership and that the writer has stopped.

`salmon quantmerge` checks the destination after creating its parent directories. On Unix it also detects hard links to the sample tables. The merged matrix is written directly, so a failed write can leave it incomplete.

Within the output writer, `cmd_info.json` is written first and `aux_info/meta_info.json` last, both through a temporary name. A run whose supporting outputs fail (replicates, bias dumps, the command record) therefore leaves no new `meta_info.json`. An older metadata file can still exist, and failure to write the command record can leave a finalized RAD. Also keep these limits in mind.
- gene-level aggregation (`-g`) runs after the writer, so its failure leaves a complete transcript-level result and a nonzero exit;
- files from an earlier run with more outputs (replicates, eq-class dumps) are not removed by a later run that requests fewer. Use a fresh output directory per run.

A failure in gene-level aggregation now removes the intermediate RAD as any other failure does (`--keepRad` keeps it). `--dumpEq` reports a failed final flush instead of leaving an empty file.

### `-a --errorModel` needs `-t`

The error model is trained on the reference sequences. `salmon quant -a aln.bam --errorModel` without `-t` used to print a warning and quantify from alignment scores alone, with exit status 0. It now fails during argument checking.

### Metadata and logs

- A reads-mode `--skipQuant` run's `meta_info.json` lists `range_factorization_bins` in the same position as every other run's. `num_valid_targets` and `num_decoy_targets` there are now counted from the rows actually written.
- The summary log of a `--sketch` run reports `pseudo`, matching `meta_info.json`.

### Posterior samples and bootstrap replicates

`--numGibbsSamples N` requests posterior draws from either engine. `--posteriorSampler gibbs` is the default and records a draw every 16 rounds. `--posteriorSampler nuts` opts into the blocked No-U-Turn sampler and records a draw every sweep by default. Use `--thinningFactor` to override either interval. Check chain diagnostics before drawing conclusions from short runs.

- `--gibbsPrior F` sets a positive, finite prior in pseudo-fragments per transcript for the draws. The point estimate uses the original optimizer settings. Without this option the sampler still derives its prior from the optimizer. NUTS accepts any flat prior of at least 0.05 per transcript. A length-scaled prior requires a base `--vbPrior` of at least 0.5. Explicit values of 2^53 or more are rejected, even without samples.
- `--seed N` selects the random streams for bootstraps and posterior samples. Zero retains the fixed seeds. Runs that draw replicates record `replicate_seed` in `aux_info/meta_info.json`.
- **The default prior for these draws may be lowered in a later release.** It is 1 per transcript under VBEM, and in our simulations smaller priors gave better-calibrated draws. Pass `--gibbsPrior 1` to keep today's draws whatever the default becomes. `meta_info.json` records the prior each run used.

- Posterior runs also record `posterior_sampler` with the engine, thinning, prior unit and ordered `chain_lengths`. Gibbs concatenates up to eight chains. Split the rows at the cumulative lengths for diagnostics. NUTS writes one chain and reports additional transition diagnostics.
- Negative or non-finite class weights stop posterior sampling with an error. An equivalence class with fragments but effectively zero weight is left out of the samples, with a warning and the `posterior_sampler.dropped_classes` and `dropped_fragments` counts. Draws that fail validation are not written. The NUTS design and its validation are described in `docs/posterior-sampler.md`.

### RAD fragment lengths

A paired placement with a fragment length of 65,535 or more was stored as 65,535, which is also the marker for "no fragment length". It is now stored as 65,534. Only newly written RADs change.

## Dependencies

- noodles-bgzf 0.54 for salmon's own BAM reading and writing (#1407). noodles-bam still uses 0.52, so both versions are built.
- ahash 0.8.17 and rand 0.10.5 (#1403).
- Website: Astro 7.5 and Starlight 0.43.3 (#1404).

With these updates, `quant.sf`, posterior and bootstrap replicates, SAM/BAM records and indexes are unchanged.

## Library crates

The `salmon-*` crates are versioned with salmon, so these changes ship in 2.14.0 of each crate.

### Breaking changes

- **`salmon_quant::QuantOptions` and `salmon_align::AlignQuantOptions` are gone.** Everything that describes inference and output (optimizer, priors, bias, replicates, FLD policy, dumps) is `salmon_align::InferenceOptions`, the same value for every input mode. What describes the input is separate: `salmon_quant::MapOptions` (reads), `salmon_align::BamInput`, `salmon_align::GenomeProjectOptions`, and `salmon_align::QuantRun` with a `RunInput` for the quantification pass.
- **`map_to_rad` writes no metadata.** A caller that stops after mapping calls `salmon_quant::write_mapping_outputs` itself.
- **New signatures:** `map_to_rad(&MapOptions, &InferenceOptions, rad_path)`, `write_alignment_rad(&BamInput, &InferenceOptions, rad_path, codec)`, `project_genome_bam_to_rad(&GenomeProjectOptions, &InferenceOptions, rad_path)`, `quantify_rad(&InferenceOptions, &QuantRun, rad_path)`.
- **`salmon_align::FragmentSource` and `AlignQuantResult::source` are removed.** Every result comes from a RAD; whether the fragments were alignments is in `AlignQuantResult::provenance.mapping_type`.
- **`MetaInfo::range_factorization_bins` is a `u32`**, not an `Option`.
- `InferenceOptions::thinning_factor` is now `Option<u32>`. Use `None` for the engine default and `thinning()` for the resolved value. The options also include `posterior_sampler`, `gibbs_prior` and `seed`.
- Update struct literals for `AlignQuantResult::posterior_report` and the optional `MetaInfo` fields `replicate_seed` and `posterior_sampler`. Use `salmon_infer::try_posterior_sample` for checked library dispatch.

### Migrating paired reads with GC bias

Replace the two copies of the inference settings with one `InferenceOptions`. This example assumes a fresh output directory, `PathBuf` arguments and an enclosing function that can propagate errors. Sequence and GC bias need the reference bases from the same index. The caller owns the RAD lifecycle.

```rust
use salmon_align::{FldPolicy, InferenceOptions, QuantRun, RunInput};
use salmon_quant::MapOptions;

let mut map = MapOptions::new(index_dir, out_dir.clone());
map.mates1 = vec![r1];
map.mates2 = vec![r2];
map.num_threads = 2;
let mut inf = InferenceOptions::new("A");
inf.gc_bias = true;
inf.discard_orphans = false;
inf.fld_policy = FldPolicy::Baked;
let _mapped = salmon_quant::map_to_rad(&map, &inf, &rad)?;
let mut run = QuantRun::new(RunInput::Reads(map.invocation()), out_dir);
run.ref_seqs = Some(salmon_index::load_ref_seqs(&map.index_dir)?);
let _res = salmon_align::quantify_rad(&inf, &run, &rad)?;
```

For a mapping-only run, stop after `map_to_rad` and call `salmon_quant::write_mapping_outputs(&map, &inf, &_mapped)?`. See `tailor_to_input` in `salmon-cli` for the mode-specific settings.

## Checked

- **Against 2.13.0:** 205 runs on simulated data (the easy, hard, stranded and complex sets, three biased sets, and GENCODE simulations of 25M fragments) and experimental data (GEUVADIS, muscle, SRR21186103, SEQC A and B, and chr22 decoy and genome-projection fixtures). None of these runs used the options listed under [Changes visible in existing workflows](#changes-visible-in-existing-workflows).
  - `quant.sf` is byte-identical in all 62 cells run with both versions, and so are the Gibbs and bootstrap replicates and the indexes.
  - Wall time and peak memory are within 1% on dedicated cores (`-p 16`, median of 3), except `-a` with bias correction: 6.23 → 6.44 s.
- **Dependency updates:** before and after #1403 and #1407, `quant.sf` and the replicates (Gibbs, bootstrap, NUTS, `--seed`) are byte-identical on 15 cells, including GEUVADIS, `-a`, single-end `-a` and genome projection. The SAM and BAM records and the indexes are also identical.
- **Version:** a 2.14.0 build reports its version in the CLI, `cmd_info.json`, `meta_info.json`, the log, the SAM/BAM `@PG` header and the index `info.json`. Nothing else in its output differs.
- **CI:** Linux x86-64 and ARM, and macOS ARM and Intel (#1408).
- **Tests and lints:** `cargo test --release --workspace`: 581 passed, 3 ignored. Clippy (`-D warnings`), fmt and `cargo doc` are clean. The website builds.
- **Publish dry run:** `./scripts/bump_and_publish.sh 2.14.0 --dry-run` packages and verifies all ten crates at 2.14.0.
