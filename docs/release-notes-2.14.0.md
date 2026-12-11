# salmon 2.14.0

> Draft. Covers the option/driver refactor and the fixes that came out of its
> review. Sections for other 2.14.0 work are added as it lands.

A robustness release:
- **A rerun no longer deletes files it does not own.** An earlier kept RAD, files that merely share its name prefix, and an input given under an output table's name all survive.
- **A failed run publishes less.** `meta_info.json` is written last, tables and JSON go through a temporary name, and a run that cannot record its command writes nothing.
- **`-a` with single-end alignments now honours `--fldMean`/`--fldSD`**, as reads mode does, and a saved RAD replays to the same result.
- **`-a --errorModel` without `-t` is an error.** It used to warn and quantify without the error model.
- **Fixes** to mapping-only metadata, the sketch-mode summary log, and the RAD fragment-length encoding.
- **Library crates:** one options struct and one output writer for every input mode (breaking).

**What changes in results.** Runs with default options do not change. Runs with these options do:
- **`-a` (transcriptome or genome BAM), single-end, with `--fldMean` or `--fldSD`:** `quant.sf` changes; see [Single-end alignments and the fragment-length prior](#single-end-alignments-and-the-fragment-length-prior).
- **`--rad` on a single-end RAD written by 2.14.0, with `--fldMean`/`--fldSD` but without `--fldPolicy prior`:** the flags no longer change the result; the RAD's own record of its prior decides.
- **`--skipQuant` (reads):** `meta_info.json` has the same keys and values in a different order.
- **`--sketch`:** `logs/salmon_quant.log` says `pseudo` where it said `mapping`.

No index rebuild is needed. RAD files written by 2.14.0 are read by earlier 2.x versions, with the one caveat described below.

## Changes to results

### Single-end alignments and the fragment-length prior

Single-end reads carry no fragment length, so salmon weights a placement near a transcript's end by how likely a fragment that short is. With no information about the library it widens the default prior for this term (to an SD of at least 0.4 × the mean), because the default is only a guess. When the user supplies `--fldMean`/`--fldSD`, the distribution is used as given.

Alignment input (`-a`, with or without `--annotation`) never passed on the fact that the flags were supplied. The mean and SD reached the distribution, but the single-end term still widened it as if it were the default. Reads mode did not have this problem. 2.14.0 treats a supplied prior the same way in every mode.

On the chr22 test set (113,500 single-end alignments, `--fldMean 180 --fldSD 40`), 1,893 of 4,033 transcripts change TPM and none change effective length: only the weights of placements near transcript ends move.

To get the earlier behaviour, omit `--fldMean`/`--fldSD`; the default prior is still widened.

### Replaying a single-end RAD

Whether a single-end run's prior was supplied or default is now recorded in the RAD (file tag `se_prior_explicit`), by all three producers. `--rad` reads the decision from the file, so a replay reproduces the writing run without repeating its flags. Before, the replay command's own `--fldMean`/`--fldSD` decided whether the baked distribution was widened, even though their values were ignored.

`--fldPolicy prior` still replaces the baked distribution with the command line's. A RAD without the tag (written before 2.14.0) is handled as before.

An older salmon reads a 2.14.0 single-end RAD without complaint but ignores the tag, so for a RAD baked from a supplied prior it gives the pre-2.14.0 numbers unless the flags are repeated.

## Behaviour changes

### Reruns and failed runs

In 2.13.0 and earlier, running salmon into a directory that already held results could delete files the new run did not create:
- an intermediate RAD kept by an earlier `--skipQuant` or `--keepRad` run was removed when the new run's mapping pass failed, and replaced then removed by a successful ordinary run;
- on such a failure, any file named `<rad>.partial-*` beside it was removed too;
- `--rad <out>/quant.sf` (or any input, `--writeRad`, `--writeMappings` or `--writeBam` path equal to `<out>/quant.sf` or `<out>/quant.genes.sf`, directly or through a symlink) had the file unlinked before it was read;
- a file named `quant.sf.tmp` was overwritten.

Now:
- salmon writes its automatic RAD in a separate `intermediate_rad.staging-*` directory and renames it into place only when the run keeps it, so a failed mapping pass leaves a previously kept RAD alone. A later failure can occur after publication.
- a named input or side-output path is rejected before anything is created or removed when it collides with an output table, a JSON record, another side output of the same run, the RAD the run will keep in the output directory, or `bias_models.txt` under `--dumpBiasModels`, or when it lies inside an output subdirectory salmon fills itself (`aux_info`, `logs`, `libParams`). Use a fresh output directory. Any symbolic link used for an output subdirectory must already resolve. Use readable inputs and avoid using an output filename as a directory link. A RAD kept at the top of the output directory by an earlier run is still a valid `--rad` input when the new run does not write one there;
- every file salmon names itself is written under a temporary name and renamed into place. Nothing is opened in place, so a symbolic or hard link left at an output name is replaced by a regular file and the file it pointed to is not touched;
- temporaries and the staged RAD, SAM and BAM files are created exclusively (`<file>.tmp.<pid>`, `<file>.partial`, with a numbered suffix when the name is taken) and never overwrite an existing file. Check ownership and wait for the writer to stop before removing a leftover staging file.
- `--writeMappings` and `--writeBam` still write directly through an existing symbolic link, FIFO or device. A link that dangles, or (on Unix) points to a file with more than one hard link, is rejected;
- in reads mode the same check covers the index files, the links a named path passes through, and the staging names of `--writeRad` and `--writeMappings`/`--writeBam` against each other's destinations;
- On Unix, replacements for existing regular logs and auxiliary files use at most the old file’s read and write bits, starting with the temporary file. Salmon removes both abundance tables before a rerun. New tables and staged RAD, SAM and BAM files use the usual creation permissions. For private results, use a private directory and a restrictive umask.
- `salmon quantmerge` refuses an output that is one of its inputs, compared by file identity on Unix (so through hard links too) after the output's parent directory exists. The merged table is still written directly, so a failed write can leave it incomplete.

Within the output writer, `cmd_info.json` is written first and `aux_info/meta_info.json` last, both through a temporary name. A run whose supporting outputs fail (replicates, bias dumps, the command record) therefore leaves no new `meta_info.json`. Two limits remain:
- gene-level aggregation (`-g`) runs after the writer, so its failure leaves a complete transcript-level result and a nonzero exit;
- files from an earlier run with more outputs (replicates, eq-class dumps) are not removed by a later run that requests fewer. Use a fresh output directory per run.

A failure in gene-level aggregation now removes the intermediate RAD as any other failure does (`--keepRad` keeps it). `--dumpEq` reports a failed final flush instead of leaving an empty file.

### `-a --errorModel` needs `-t`

The error model is trained on the reference sequences. `salmon quant -a aln.bam --errorModel` without `-t` used to print a warning and quantify from alignment scores alone, with exit status 0. It now fails during argument checking.

### Metadata and logs

- A reads-mode `--skipQuant` run's `meta_info.json` lists `range_factorization_bins` in the same position as every other run's. `num_valid_targets` and `num_decoy_targets` there are now counted from the rows actually written.
- The summary log of a `--sketch` run reports `pseudo`, matching `meta_info.json`.

### Replicate metadata and checks

- `meta_info.json` records `replicate_seed` for runs that draw bootstrap replicates or Gibbs samples, and `posterior_sampler.chain_lengths` and `posterior_sampler.prior_unit` for Gibbs samples. Gibbs draws up to 8 chains, written one after another; `chain_lengths` says where each starts.
- The posterior samples are checked before they are written: every value must be finite and non-negative, and each sample must sum to the fragments quantified. A run that fails the check exits with an error instead of writing the samples.
- An equivalence class that holds fragments but gives every one of its transcripts a weight of zero is left out of the samples, with a warning, as it is left out of the point estimate. The Gibbs sampler used to split such a class evenly among its transcripts. No such class occurs in the test data sets.

### RAD fragment lengths

A paired placement with a fragment length of 65,535 or more was stored as 65,535, which is also the marker for "no fragment length". It is now stored as 65,534. Only newly written RADs change.

## Library crates

The `salmon-*` crates are versioned with salmon, so these changes ship in 2.14.0 of each crate.

**Breaking:**
- **`salmon_quant::QuantOptions` and `salmon_align::AlignQuantOptions` are gone.** Everything that describes inference and output (optimizer, priors, bias, replicates, FLD policy, dumps) is `salmon_align::InferenceOptions`, the same value for every input mode. What describes the input is separate: `salmon_quant::MapOptions` (reads), `salmon_align::BamInput`, `salmon_align::GenomeProjectOptions`, and `salmon_align::QuantRun` with a `RunInput` for the quantification pass.
- **`map_to_rad` writes no metadata.** A caller that stops after mapping calls `salmon_quant::write_mapping_outputs` itself.
- **New signatures:** `map_to_rad(&MapOptions, &InferenceOptions, rad_path)`, `write_alignment_rad(&BamInput, &InferenceOptions, rad_path, codec)`, `project_genome_bam_to_rad(&GenomeProjectOptions, &InferenceOptions, rad_path)`, `quantify_rad(&InferenceOptions, &QuantRun, rad_path)`.
- **`salmon_align::FragmentSource` and `AlignQuantResult::source` are removed.** Every result comes from a RAD; whether the fragments were alignments is in `AlignQuantResult::provenance.mapping_type`.
- **`MetaInfo::range_factorization_bins` is a `u32`**, not an `Option`.

Reads to abundances, before and after:

```rust
// 2.13
let mut opts = QuantOptions::new(index_dir, out_dir.clone());
opts.mates1 = vec![r1];
opts.mates2 = vec![r2];
opts.gc_bias = true;
let mapped = salmon_quant::map_to_rad(&opts, &rad)?;
// ...then a second struct, with every shared setting copied across by hand:
let mut aopts = AlignQuantOptions::new(rad.clone(), out_dir);
aopts.gc_bias = opts.gc_bias;
let res = salmon_align::quantify_rad(&aopts, &rad)?;

// 2.14
let mut map = MapOptions::new(index_dir, out_dir.clone());
map.mates1 = vec![r1];
map.mates2 = vec![r2];
let mut inf = InferenceOptions::new("A");
inf.gc_bias = true;
let mapped = salmon_quant::map_to_rad(&map, &inf, &rad)?;
// Stopping here? Write the mapping-only metadata yourself:
// salmon_quant::write_mapping_outputs(&map, &inf, &mapped)?;
let mut run = QuantRun::new(RunInput::Reads(map.invocation()), out_dir);
// Sequence and GC bias read the reference bases; hand over the index's.
run.ref_seqs = Some(salmon_index::load_ref_seqs(&map.index_dir)?);
let res = salmon_align::quantify_rad(&inf, &run, &rad)?; // writes the output directory
```

The `salmon` binary additionally adjusts `InferenceOptions` per input mode (for example, reads and alignment input always use the fragment-length distribution their own pass measured); see `tailor_to_input` in `salmon-cli`.
