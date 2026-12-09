# salmon 2.13.0

An inference and correctness release:
- **Bootstrap replicates run plain EM from a random start.** Differential-expression tests that use them now stay near their nominal false discovery rate.
- **`--useEM` stops on salmon 1.x's 100-iteration minimum**, and warns when a run stops there while estimates are still moving.
- **`--stopRule` is a documented, supported option.**
- **`--writeUnmappedNames` writes the status codes salmon documents** (`u`, `d`, `m1`, `m2`, `m12`) and lists orphans, as 1.x did.
- **`--posBias` alone no longer needs reference sequences**, so `-a` and `--rad` runs don't need `-t`, and genome projection doesn't rebuild transcript sequences.
- **Less memory with `--seqBias`/`--gcBias`**, and smaller speed-ups in the mapping pass and output.
- **Fixes:**
  - `--perNucleotidePrior`'s default prior;
  - `--meta` now honours `--rangeFactorizationBins`;
  - FASTA input with `;` comment lines gives a clear error.
- **New documentation** on what the default optimizer settings favour, and a guide to `--meta`.

**What changes in results.** Runs with default options change in one place:
- **Bootstrap replicates** (`--numBootstraps`): `bootstraps.gz` is different. `quant.sf` is not.

Runs with these options change:
- **`--useEM` on a small run**, such as one Trinity partition: it now runs at least 100 iterations. Whole-transcriptome runs need far more than 100, so their output is unchanged.
- **`--perNucleotidePrior` without `--vbPrior`:** the prior is now 1e-5 per nucleotide, as in salmon 1.x, not 0.01.
- **`--meta --rangeFactorizationBins N`:** `N` is now used. `--meta` alone is unchanged.
- **`--writeUnmappedNames`:** `aux_info/unmapped_names.txt` has new status codes and more lines.

No index rebuild is needed: the index format is unchanged. A FASTA with `;` comment lines that indexed in 2.12.0 now fails with an error; see [FASTA comment lines](#fasta-comment-lines).

## Changes to results

### Bootstrap replicates

Replicates (`--numBootstraps`) used to re-run the point estimate's optimizer, VBEM by default, from the same uniform start. VBEM's sparse prior zeroes some isoforms that are expressed but have almost no reads of their own, and it zeroed them again in every replicate. The replicates then reported those isoforms as certainly absent exactly where the data couldn't tell, and DE tools that trust the replicates over-called: swish and edgeR's `catchSalmon` workflow reported up to 8% false discoveries at a nominal 5% in simulations.

Each replicate now runs plain EM from a uniform-random split of the fragments, whichever optimizer produced the point estimate. Each connected component stops on its own once salmon's relative-change test holds over it. (#1377)

Simulated two-group experiments (5 vs 5 samples) on human and mouse GENCODE: actual false discovery rate at a nominal 5%, then power at an actual 5%.

| experiment | method | 2.12.0 replicates | 2.13.0 replicates | Gibbs |
|---|---|---|---|---|
| human (GEUVADIS profile), 10M | swish | 7.9–8.1% → .35–.38 | 4.5–5.4% → **.43–.45** | 4.9–5.1% → .42–.43 |
| | edgeR | 6.4–6.8% → .37–.39 | 3.1–3.4% → .41–.43 | 2.9–3.1% → **.43–.45** |
| human, 3M | swish | 6.7–8.1% → .20–.23 | 4.7–5.6% → **.28–.29** | 3.8–6.1% → .23–.25 |
| | edgeR | 5.5–6.8% → .19 | 2.0–3.4% → .21 | 1.9–2.3% → **.24–.25** |
| mouse GENCODE vM39, 10M / 3M | swish | 4.1 / 4.7% → .54 / .36 | 3.8 / 4.8% → **.55 / .37** | 3.7 / 4.9% → .53 / .33 |
| | edgeR | 4.2 / 3.3% → .53 / .28 | 3.9 / 3.1% → .55 / .31 | 3.6 / 2.6% → **.57 / .33** |

On real data (two lung cancer cell lines, 3 vs 3, checked against long-read DE calls on the same samples), the new replicates recover slightly more of the long-read calls (swish .281 → .285, edgeR .393 → .402), at the same rate of calls the long reads contradict.

**The trade-off.**
- **Absolute calibration is slightly worse:** the 95% replicate intervals cover the true counts 1–2 points less often than before (simA at 2M: .864 → .844). The gain is in where the uncertainty sits, not in overall coverage.
- **Replicates take longer:** 30 replicates on 10M GEUVADIS pairs add 4.2 s to the run (22.4 → 26.6 s at `-p 16`), and peak memory is 7% lower.

`quant.sf` is unchanged, and so is Gibbs sampling. The hidden `--legacyBootstraps` reproduces 2.12.0's replicates exactly.

### `--useEM` and `--stopRule`

`--stopRule global` (the default with `--useEM`) stops all transcripts together at the first iteration where every one has changed by less than 1%. 2.x used a minimum of 50 iterations there. Salmon 1.x's main estimate used 100.

On a small run, the test can pass at its first check while a family of near-identical isoforms is still moving about 0.8% per iteration, so the minimum alone decides the answer. That is the regime of Trinity's per-partition filter, which passes `--stopRule global`: salmon 1.11 stops at exactly iteration 100 in 98% of Trinity's genome-guided partitions, and 2.12.0 stopped at 50 in 96%.

The global rule's minimum is now 100 (#1378). Replaying Trinity's mouse genome-guided filter (13,754 partitions):

| | transcripts kept | full-length genes / transcripts |
|---|---|---|
| salmon 1.11 | 41,396 | 5,362 / 7,012 |
| 2.12.0 | 41,533 | 5,362 / 7,016 |
| 2.13.0 | 41,501 | **5,362 / 7,012** |

- **Large runs are unchanged.** Whole-transcriptome runs need about 940–1,600 iterations even at 0.5M pairs. On 10M GEUVADIS pairs and 4.65M simulated pairs, `--useEM` output is byte-identical to 2.12.0.
- **New warning.** When a global run stops at its minimum while its last step still moved some transcript by more than a tenth of the tolerance, salmon warns. `meta_info.json` records it as `em_components.stopped_at_min_iter`.
- **The projected rule, the accelerators and bootstrap replicates** keep their own minimums.

`--stopRule global|projected` was a hidden flag. It is now documented, with help text and an entry in the CLI reference. Passing it with `--emAccel` warns, because the accelerators use their own stopping test. (#1374)

### `--perNucleotidePrior` without `--vbPrior`

`--perNucleotidePrior` makes `--vbPrior` a per-nucleotide prior. Without `--vbPrior`, 2.12.0 used the per-transcript default, 0.01, per nucleotide: about 20 pseudo-reads for a 2 kb transcript. Salmon 1.x switches to 1e-5 in this case, and so does 2.13.0. (#1397)

On 4.65M simulated pairs (GENCODE, easy set), TPM against true molar abundance:

| `--perNucleotidePrior` | Spearman | MARD | count L1 | nonzero transcripts |
|---|---|---|---|---|
| 2.12.0 (0.01 per nucleotide) | 0.7854 | 0.5481 | 0.409 | 174,070 |
| 2.13.0 (1e-5 per nucleotide) | 0.9084 | 0.2352 | 0.144 | 90,956 |
| default prior (0.01 per transcript), for comparison | 0.9092 | 0.2335 | 0.144 | 90,680 |

An explicit `--vbPrior` is used as given. Runs without `--perNucleotidePrior` are unchanged.

### `--writeUnmappedNames`

2.x wrote every line of `aux_info/unmapped_names.txt` as `u`, and listed only fragments with no placement at all. Each listed fragment now gets the status salmon documents (#1393, fixes #1392):

| code | meaning |
|---|---|
| `u` | no placement (nothing mapped, or more than `--maxReadOcc` places) |
| `d` | discarded as decoy-dominated; the `d` lines always equal `num_decoy_fragments` |
| `m1` / `m2` | only mate 1 / only mate 2 placed |
| `m12` | both mates placed, but only as orphans (for example on different transcripts) |

Concordant pairs and mapped single-end reads are still not listed. Salmon 1.x documents `m12` but never writes it, because it takes the status of the first surviving alignment.

On 2M GEUVADIS pairs against a cDNA index with three chromosomes as decoys, the 169,940 `u` lines of 2.12.0 become 130,768 `u` and 39,172 `d`, plus 60,800 `m1`, 42,597 `m2` and 6,185 `m12`. `quant.sf` is unchanged.

### `--meta` and range factorization

`--meta` turned range factorization off even when `--rangeFactorizationBins` was given, so `--meta --rangeFactorizationBins 4` silently ran without it. An explicit value is now used; `--meta` alone still runs without range factorization. (#1398)

That default is a trade-off. On four real ZymoBIOMICS mock-community runs quantified against a database of related genomes:
- **with range factorization**, the five *E. coli* strains of the Gut standard were split more accurately;
- **without it**, absent near-relatives got 2–5× fewer reads, and overall error was slightly lower.

The new [Metagenomic quantification](https://combine-lab.github.io/salmon/guides/metagenomics/) guide has the numbers and says when to turn range factorization on.

Salmon 1.x's `--meta` never turned range factorization off. It ignored the alignment-score and fragment-length weights inside each equivalence class instead (`noRichEqClasses`). 2.x keeps those weights; the C++ migration notes now say so.

## Fixes

### FASTA comment lines

`salmon index` doesn't read old-style `;` FASTA comment lines. Both ways they can appear now fail clearly (#1394):
- **Leading `;` lines** gave needletail's `Expected '@' or '>' at the start of the file but found ';'`. The error now names the file and says how to remove the lines (for example with `grep -v '^;'`).
- **A `;` line after a record** was read as more of that record's sequence. Its characters were then replaced with pseudo-random bases, so the index built without complaint from a corrupted reference. The build now fails and names the record. This applies to decoys too.

The check only looks at sequences that aren't pure ACGT, so clean references pay nothing for it.

### `--posBias` without reference sequences

Positional bias needs only transcript lengths, but every path loaded reference sequences for it (#1385):
- **`-a` and `--rad`** required `-t` for `--posBias` alone. They now require it only for `--seqBias` or `--gcBias`.
- **Genome projection** rebuilt every transcript's sequence from the genome. It now does so only for `--seqBias` or `--gcBias`.
- **`-a` without `--errorModel`** no longer loads `-t`.

`quant.sf` is unchanged, with or without `-t`. Peak memory with `--posBias` alone: `-a -t` 1.47 → 0.43 GB, `--rad` 1.29 → 0.52 GB, a decoy-aware reads run 2.12 → 1.41 GB.

## Speed and memory

Compared with 2.12.0: release builds, x86, `-p 16` unless noted, median of 3 runs. `quant.sf` is byte-identical in every row.

| run | 2.12.0 | 2.13.0 | peak memory |
|---|---|---|---|
| selective alignment, full muscle / 10M GEUVADIS | 8.63 / 9.87 s | 8.62 / 9.93 s | unchanged |
| selective alignment, 500k muscle, `-p 1` | 13.12 s | 12.93 s | unchanged |
| `--sketch`, 10M GEUVADIS | 4.13 s | 4.11 s | unchanged |
| decoy-aware index, 10M GEUVADIS | 18.59 s | 17.86 s | unchanged |
| `--seqBias --gcBias --posBias`, 10M GEUVADIS | 21.92 s | 21.24 s | 1.40 → 1.14 GB |
| `--gcBias`, GC simulation | 5.96 s | 5.69 s | 1.37 → 1.03 GB |
| `--posBias`, 3′ simulation | 4.32 s | 4.12 s | 1.60 → 0.89 GB |
| `--numGibbsSamples 100` | 17.74 s | 17.70 s | unchanged |
| `--useEM`, 10M GEUVADIS | 9.75 s | 9.68 s | unchanged |

`-a` with a 10M-pair BAM is unchanged within noise. Bootstrap replicates are covered under [Bootstrap replicates](#bootstrap-replicates).

- **`--seqBias`/`--gcBias`** (#1385): the mapping pass no longer holds a byte-per-base copy of every reference, and the RAD pass borrows the sequences instead of copying them. Peak memory drops 19–44% in the runs above.
- **Mapping pass** (#1386): the mapped count is tallied per worker, the RAD chunk buffer keeps its size between flushes, and each record reuses its hit buffer.
- **Equivalence-class hashing** (#1387): one-shot hashing of class labels.
- **`quant.sf`** is formatted in parallel (#1390): about 0.1 s per run on a full human transcriptome.
- **`salmon index`** no longer spawns `ps` to report memory (cf1-rs 0.6.2, #1379): about 0.4 s per build, which adds up for Trinity's genome-guided mode, where each partition builds its own index.

## Dependencies

- cf1-rs 0.6.2 (#1379), sshash-lib 0.8.3 and rapidgzip-core 0.3.2 (#1399).
  - sshash-lib 0.8.3 no longer silently drops sequences when an index has 2³² or more unitigs.
  - rapidgzip-core 0.3.2 decodes single-member gzip in parallel faster.
- jiff 1.0 (#1372) and the rest of the lockfile at its latest compatible versions (#1389, #1395, #1399), including serde 1.0.230 (1.0.229 was yanked).
- Website dependencies (#1391).

The index is byte-identical to 2.12.0's and outputs are unchanged by these updates.

## Documentation

- **[Optimizer defaults](https://combine-lab.github.io/salmon/guides/optimizers/)** (#1396) covers:
  - why the VB prior stays at 0.01;
  - why `--useEM` stops on the global rule without an accelerator;
  - what the new bootstrap replicates trade.
- **[Metagenomic quantification](https://combine-lab.github.io/salmon/guides/metagenomics/)** (#1398).
- **The determinism guide** now states the guarantee as shipped since 2.6.0: `quant.sf` is byte-identical across repeated runs and across thread counts (#1383).
- **The CLI reference** documents `--stopRule`, `--vbPrior`, `--perTranscriptPrior` and `--perNucleotidePrior`.

## For library users

The `salmon-*` crates are versioned with salmon, so these changes ship in 2.13.0 of each crate.

**Breaking:**
- `salmon_align::genome_project::GenomeProjectOptions` has a new public field, `needs_ref_seqs`. Set it when the bias models need sequences (`--seqBias`/`--gcBias`). (#1385)
- `salmon_infer::EmStop` has a new variant, `Componentwise`, used by bootstrap replicates. (#1377)
- `salmon_infer::EmOptions` has a new field, `bootstrap: BootstrapMode`. The default, `RandomStartEm`, changes what replicates compute; `BootstrapMode::Legacy` gives 2.12.0's. (#1377)
- `salmon_infer::ComponentSummary` and `salmon_core::diagnostics::EmComponentsMeta` have a new field, `stopped_at_min_iter`. (#1378)

**Added:**
- `salmon_infer::BootstrapMode`, re-exported from `salmon_quant`. (#1377)

**Behaviour:**
- `EmOptions::default().min_iter` is still 50. The 100-iteration minimum for the global rule is applied by the `salmon` CLI, so set `min_iter` yourself to match it. (#1378)
- `salmon_align::quantify_rad` needs reference sequences only for seq/GC bias. (#1385)

## Checked

- **Unchanged outputs:** `quant.sf` is byte-identical to 2.12.0 on 18 of 19 benchmark runs. These are:
  - selective alignment, sketch and single-end;
  - `--recoverOrphans`, the decoy-aware index and all three bias flags;
  - Gibbs, `--useEM` and `-a`;
  - four simulations.

  The exception is `--perNucleotidePrior`, which is meant to change.
- **Unmapped names:** on 500k muscle pairs against the decoy-aware index, the `d` lines in `unmapped_names.txt` equal `num_decoy_fragments` (15,770).
- **Dependency updates:** with #1399, the GRCh38 cDNA index is byte-identical to 2.12.0's, and `quant.sf` is identical for selective alignment and `--sketch`.
- **Tests and lints:** `cargo test --release --workspace`: 490 passed. Clippy (`-D warnings`), fmt and `cargo doc` are clean.
- **Publish dry run:** `./scripts/bump_and_publish.sh 2.13.0 --dry-run` packages and verifies all ten crates at 2.13.0.

## Acknowledgements

- **Benjamin Demaille:** the memory and speed changes (#1385, #1386, #1387, #1390) and the determinism docs fix (#1383).
- **musharna:** reported the `--writeUnmappedNames` regression (#1392).
