# Bootstrap replicates: developer notes

These notes record how bootstrap replicates are computed since salmon 2.13.0
(#1377) and the evaluation behind the change. The user guide
(`website/src/content/docs/guides/inferential-replicates.mdx`) states what was
found. This file holds the numbers.

## Method

- **Optimizer.** Each replicate (`--numBootstraps`) resamples the
  equivalence-class counts and runs plain EM, whichever optimizer produced the
  point estimate (`BootstrapMode::RandomStartEm`).
- **Start.** Each replicate starts from a uniform-random split of the
  fragments over the transcripts.
- **Stopping.** Each connected component stops on its own once salmon's
  relative-change test holds over it (`EmStop::Componentwise`).
- **Legacy mode.** Up to 2.12.0, each replicate re-ran the point estimate's
  optimizer, VBEM by default, from the same uniform start. The hidden
  `--legacyBootstraps` (`BootstrapMode::Legacy`) reproduces those replicates
  exactly.

**Why not VBEM.** VBEM's sparse prior zeroes some isoforms that are expressed
but have almost no reads of their own, and it zeroes them again in every
replicate. The replicates then report those isoforms as certainly absent
exactly where the data cannot tell. DE tools that trust the replicates
over-call as a result.

**Why not VBEM from random starts.** VBEM's objective has many optima, one for
each choice of winners among near-identical isoforms. Random starts would make
replicates jump between those choices even where the data decide them. Plain
EM's objective has no such spurious optima.

## Evaluation

The evaluation used simulated two-group experiments (5 vs 5 samples) on human
and mouse GENCODE. Each cell gives the actual false discovery rate at a nominal
5%, then the power at an actual 5%.

| experiment | method | 2.12.0 replicates | 2.13.0 replicates | Gibbs |
|---|---|---|---|---|
| human (GEUVADIS profile), 10M | swish | 7.9–8.1% → .35–.38 | 4.5–5.4% → **.43–.45** | 4.9–5.1% → .42–.43 |
| | edgeR | 6.4–6.8% → .37–.39 | 3.1–3.4% → .41–.43 | 2.9–3.1% → **.43–.45** |
| human, 3M | swish | 6.7–8.1% → .20–.23 | 4.7–5.6% → **.28–.29** | 3.8–6.1% → .23–.25 |
| | edgeR | 5.5–6.8% → .19 | 2.0–3.4% → .21 | 1.9–2.3% → **.24–.25** |
| mouse GENCODE vM39, 10M / 3M | swish | 4.1 / 4.7% → .54 / .36 | 3.8 / 4.8% → **.55 / .37** | 3.7 / 4.9% → .53 / .33 |
| | edgeR | 4.2 / 3.3% → .53 / .28 | 3.9 / 3.1% → .55 / .31 | 3.6 / 2.6% → **.57 / .33** |

- **Human.** The old replicates exceeded the nominal rate by up to 3 points.
  The new ones stay at or below it (at most 5.6%) and have more power.
- **Mouse.** The old replicates did not overshoot, and the new ones still have
  slightly more power.
- **Gibbs.** Gibbs samples also stay near the nominal rate. They give edgeR
  slightly more power than either kind of bootstrap.

**Real data.** The real-data check used two lung cancer cell lines, 3 vs 3,
checked against long-read DE calls on the same samples. The new replicates
recover slightly more of the long-read calls (swish .281 → .285, edgeR .393 →
.402), at the same rate of calls the long reads contradict.

## Trade-offs

- **Absolute calibration is slightly worse.** The 95% replicate intervals cover
  the true counts 1–2 points less often than before (simA at 2M: .864 → .844).
  The gain is in where the uncertainty sits, not in overall coverage.
- **Replicates take longer.** On 10M GEUVADIS pairs at `-p 16`, 30 replicates
  add 4.2 s to the run (22.4 → 26.6 s). Peak memory is 7% lower.
- **`quant.sf` and Gibbs sampling are unchanged.**
