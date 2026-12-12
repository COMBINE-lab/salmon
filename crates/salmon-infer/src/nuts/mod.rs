//! Blocked NUTS posterior sampler: an opt-in engine for the samples
//! `--numGibbsSamples` asks for (`--posteriorSampler nuts`).
//!
//! # Why a second engine
//!
//! salmon's Gibbs sampler ([`crate::gibbs_sample`]) alternates between
//! reallocating each class's fragments and redrawing every transcript's rate.
//! Where transcripts share most of their fragments — highly expressed families
//! of near-identical isoforms — the two steps constrain each other tightly and
//! the chain moves along the shared direction in tiny steps. On real and
//! simulated human samples 5–9% of expressed transcripts come out
//! under-dispersed, with integrated autocorrelation times of 5,000–16,000
//! sweeps on families such as *ACTG1*, *IGHG1*, *RPS\** and *HLA-DRB1*: a
//! thinning factor of 16 cannot reach that.
//!
//! This engine samples the **same posterior** (in coordinates where every
//! transcript's rate is 1: `ν_t = (0.1 + effLen_t) μ_t`, class weights
//! `w / (0.1 + effLen)`) with Hamiltonian Monte Carlo, which moves along
//! correlated directions in one trajectory. Per connected component:
//!
//! 1. find the mode in `log ν` (a fixed-point iteration);
//! 2. group strongly coupled transcripts into blocks of at most 400 by their
//!    Laplace-precision correlation, and colour the blocks so that blocks of
//!    one colour share no class;
//! 3. sweep: update every block conditional on the rest — one NUTS transition
//!    in coordinates whitened by the block's dense Laplace precision, or, for a
//!    weakly coupled singleton, its exact data-augmentation Gibbs update;
//!    blocks of one colour in parallel. A few adaptation sweeps tune each
//!    block's step size; after them every sweep (times the thinning factor) is
//!    a recorded sample.
//!
//! Every kernel leaves its block's conditional invariant, so the sweep is a
//! valid MCMC kernel for the component's posterior. Each block owns its RNG
//! stream (seeded from the run seed, the component and the block), and every
//! parallel reduction runs over fixed chunks, so the samples are identical at
//! any thread count.
//!
//! # The prior floor
//!
//! HMC needs the posterior to be smooth where it has mass. Under a sparse
//! prior (well below one pseudo-fragment per transcript) a transcript with no
//! unique fragments has a density that diverges at `ν = 0` and most of its
//! mass piled against it; no smooth reparameterisation makes that easy to
//! integrate, and the sampler stops being exact in practice.
//! [`NUTS_MIN_PRIOR`] is the smallest per-transcript prior the engine is
//! validated for; [`crate::GibbsOptions::check_sampler_prior`] enforces it
//! before any work is done, and [`nuts_sample`] asserts it.

mod hmc;
mod model;
mod sampler;
mod target;

use std::sync::Mutex;

use rayon::prelude::*;

use crate::packed::PackedEqClasses;
use crate::uncertainty::{block_rng, GibbsOptions};

/// The smallest per-transcript prior (pseudo-fragments) NUTS supports.
///
/// Evidence: this engine on a 10M-fragment human simulation (GENCODE, every
/// multi-transcript component, 4 chains × 500 sweeps per prior), compared
/// with exact quadrature on the 3,794 transcripts of two-transcript components
/// and with a long Gibbs reference (4 chains × 10,000–20,000 sweeps) on all
/// 468,663 transcripts of multi-transcript components. `z` is a difference
/// standardised by both runs' Monte Carlo error (for variances with a
/// Gaussian standard error, which overstates |z| for skewed posteriors in
/// every comparison alike).
///
/// | prior | means vs quadrature: \|z\|>3, rms | variances vs Gibbs: \|z\|>5, sd ratio 5–95% | leapfrogs/chain |
/// |---|---|---|---|
/// | 1    | 0.42%, 1.03 | 1.1%, 0.94–1.06 | 148M |
/// | 0.5  | 0.40%, 1.02 | 3.0%, 0.92–1.08 | 187M |
/// | 0.25 | 0.63%, 1.06 | (no reference)  | 286M |
/// | 0.1  | 0.69%, 1.08 | 19%, 0.83–1.18  | 722M |
///
/// Down to 0.5 the posterior means match quadrature as well as the Gibbs
/// reference does (0.26–0.45% beyond 3σ) and variances agree with it as
/// closely as two exact samplers can given the reference's own slow mixing.
/// At 0.25 the variance tails against quadrature double (|z| > 5: 2.1% against
/// 0.9% at 0.5) and the cost rises; at 0.1 trees hit the depth cap about
/// 22,000 times per 500 sweeps, the cost is five times that at prior 1, and
/// one transcript in ten has a posterior sd more than 17% away from the
/// reference's. Under a prior this sparse such a transcript's
/// density diverges at zero with most of its mass piled against it, which no
/// smooth reparameterisation makes easy for Hamiltonian dynamics.
///
/// salmon's defaults put the Gibbs prior at `max(1, vbPrior)` per transcript
/// under VBEM, which is always above this floor.
pub const NUTS_MIN_PRIOR: f64 = 0.5;

/// What the NUTS engine did, summed over components (sampling sweeps only;
/// the adaptation sweeps are not counted).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct NutsStats {
    /// connected components sampled (including single-transcript ones)
    pub components: u64,
    /// components of one transcript, drawn directly from their Gamma posterior
    pub direct_components: u64,
    /// transcript blocks over all multi-transcript components
    pub blocks: u64,
    /// blocks updated by NUTS
    pub nuts_blocks: u64,
    /// NUTS blocks whose dense Laplace precision was not numerically positive
    /// definite and that use the diagonal metric instead
    pub diag_metric_blocks: u64,
    /// blocks updated by their exact data-augmentation Gibbs conditional
    pub gibbs_blocks: u64,
    /// NUTS transitions
    pub transitions: u64,
    /// transitions whose trajectory diverged (energy error > 1000)
    pub divergences: u64,
    /// transitions that stopped at the tree-depth cap
    pub max_depth_hits: u64,
    /// sum of the tree depths reached
    pub tree_depth_sum: u64,
    /// leapfrog steps (gradient evaluations) taken
    pub leapfrog_steps: u64,
}

impl NutsStats {
    fn add(&mut self, o: &NutsStats) {
        self.components += o.components;
        self.direct_components += o.direct_components;
        self.blocks += o.blocks;
        self.nuts_blocks += o.nuts_blocks;
        self.diag_metric_blocks += o.diag_metric_blocks;
        self.gibbs_blocks += o.gibbs_blocks;
        self.transitions += o.transitions;
        self.divergences += o.divergences;
        self.max_depth_hits += o.max_depth_hits;
        self.tree_depth_sum += o.tree_depth_sum;
        self.leapfrog_steps += o.leapfrog_steps;
    }

    /// Mean tree depth of the NUTS transitions (0 when there were none).
    pub fn mean_tree_depth(&self) -> f64 {
        if self.transitions == 0 {
            0.0
        } else {
            self.tree_depth_sum as f64 / self.transitions as f64
        }
    }

    /// The tree-depth cap (each transition takes at most 2^this leapfrog steps).
    pub fn max_tree_depth() -> usize {
        sampler::MAX_DEPTH
    }

    /// Step-size adaptation sweeps run before the first recorded sample.
    pub fn warmup_sweeps() -> usize {
        sampler::WARMUP
    }
}

/// A component's seed (splitmix64 finalizer of the run seed and component id).
fn comp_seed(seed: u64, c: usize) -> u64 {
    let mut z = seed ^ (c as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Raw per-transcript draws in the engine's `ν` coordinates (`num_samples ×
/// num_txps`, zero for inactive transcripts), with the run's statistics:
/// `prior` is each transcript's prior, and class weights enter as `w / (0.1 +
/// effLen)`. [`nuts_sample`] converts and normalises these. Public only for
/// validation harnesses that compare against reference posteriors; not a
/// stable API.
#[doc(hidden)]
pub fn nuts_draws(
    p: &PackedEqClasses,
    eff_lens: &[f64],
    prior: &[f64],
    num_samples: usize,
    thinning: usize,
    seed: u64,
) -> (Vec<Vec<f64>>, NutsStats) {
    let nt = p.num_txps;
    let layout = model::Layout::new(p);
    let ncomp = layout.num_components();
    // Defensive: the CLI rejects configurations that can give a transcript a
    // prior below the floor before any work starts, so this cannot fire from
    // a real run. Checked over the transcripts actually sampled.
    for c in 0..ncomp {
        for &t in layout.comp_txps(c) {
            let a = prior[t as usize];
            assert!(
                a >= NUTS_MIN_PRIOR * (1.0 - 1e-12),
                "internal error: the NUTS posterior sampler was called with a prior of {a} for \
                 transcript {t}, below its supported minimum of {NUTS_MIN_PRIOR} per transcript; \
                 the configuration should have been rejected at argument validation"
            );
        }
    }
    let mut order: Vec<(usize, usize)> = (0..ncomp).map(|c| (layout.comp_nnz(p, c), c)).collect();
    // largest first, so the giant components start immediately
    order.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
    let out = Mutex::new(vec![vec![0.0f64; nt]; num_samples]);
    let total = Mutex::new(NutsStats::default());
    order.par_iter().with_max_len(1).for_each(|&(_, c)| {
        let seed_c = comp_seed(seed, c);
        let txps = layout.comp_txps(c);
        let mut st = NutsStats {
            components: 1,
            ..Default::default()
        };
        let draws: Vec<f64> = if txps.len() == 1 {
            // one transcript: its posterior is Gamma(shape, 1), drawn directly
            st.direct_components = 1;
            let t = txps[0] as usize;
            // A multi-entry row can still name only this transcript.
            let repeated: f64 = layout
                .comp_classes(c)
                .iter()
                .map(|&ci| p.counts[ci as usize] as f64)
                .sum();
            let shape = prior[t] + layout.unique[t] + repeated;
            let mut rng = block_rng(seed_c, 0, 0);
            let g = rand_distr::Gamma::new(shape, 1.0).expect("Gamma shape must be positive");
            (0..num_samples)
                .map(|_| rand_distr::Distribution::sample(&g, &mut rng))
                .collect()
        } else {
            let comp = layout.build(p, eff_lens, prior, c);
            sampler::run_component(&comp, seed_c, num_samples, thinning, &mut st)
        };
        let k = txps.len();
        {
            let mut o = out.lock().unwrap();
            for (d, row) in o.iter_mut().enumerate() {
                for (i, &t) in txps.iter().enumerate() {
                    row[t as usize] = draws[d * k + i];
                }
            }
        }
        total.lock().unwrap().add(&st);
    });
    (out.into_inner().unwrap(), total.into_inner().unwrap())
}

/// Draw `opts.num_samples` posterior samples with the NUTS engine. Same
/// contract as [`crate::gibbs_sample`]: one abundance vector per sample,
/// `μ_t · effLen_t` per transcript (zero for transcripts no class names),
/// values at or below 1e-8 truncated, scaled to sum to `p.total_count`.
/// `opts.thinning` sweeps separate consecutive samples.
///
/// # Panics
///
/// If the configuration gives a sampled transcript a prior below
/// [`NUTS_MIN_PRIOR`] (callers validate first with
/// [`GibbsOptions::check_sampler_prior`]).
pub fn nuts_sample(
    p: &PackedEqClasses,
    eff_lens: &[f64],
    opts: &GibbsOptions,
    seed: u64,
) -> (Vec<Vec<f64>>, NutsStats) {
    let nt = p.num_txps;
    let num_samples = opts.num_samples as usize;
    if num_samples == 0 {
        return (Vec::new(), NutsStats::default());
    }
    let prior = opts.prior_alphas(eff_lens, nt);
    let (mut samples, stats) = nuts_draws(
        p,
        eff_lens,
        &prior,
        num_samples,
        opts.thinning.max(1) as usize,
        seed,
    );
    samples.par_iter_mut().for_each(|s| {
        // ν_t effLen_t / (β + effLen_t) = μ_t effLen_t, the Gibbs path's
        // expected fragment count; then its truncation and normalisation
        let mut denom = 0.0;
        for (t, v) in s.iter_mut().enumerate() {
            let el = eff_lens[t];
            let ext = *v * el / (model::BETA + el);
            if ext > 1e-8 {
                *v = ext;
                denom += ext;
            } else {
                *v = 0.0;
            }
        }
        if denom > 0.0 {
            let scale = p.total_count as f64 / denom;
            for v in s.iter_mut() {
                *v *= scale;
            }
        }
    });
    (samples, stats)
}

#[cfg(test)]
mod tests;
