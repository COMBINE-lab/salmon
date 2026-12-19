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
//! correlated directions in one trajectory. Draw singletons and eligible
//! simple components independently. Integrate identical columns exactly. For each remaining component,
//!
//! 1. fit a centre in `log ν` coordinates,
//! 2. group strongly coupled transcripts into blocks of at most 400 and
//!    colour them so that blocks of one colour share no class,
//! 3. update each block conditional on the rest. Coupled blocks use a
//!    dense Laplace metric, in compressed log/linear coordinates when a
//!    member is highly expressed; sparse blocks and blocks with a weakly
//!    anchored pair use local diagonal scales instead. Some blocks use
//!    exact or conditional Gibbs updates. Sparse blocks and weakly
//!    anchored ordinary blocks also try Metropolis transfers. Sparse
//!    components refresh allocations and abundances every sweep. Step
//!    sizes adapt only during warmup. Thinning applies to subsequent sweeps.
//!
//! Every kernel leaves its block's conditional invariant, so the sweep is a
//! valid MCMC kernel for the component's posterior. Each block owns its RNG
//! stream (seeded from the run seed, the component and the block), and every
//! parallel reduction runs over fixed chunks, so the samples are identical at
//! any thread count.
//!
//! # The prior floor
//!
//! A prior that varies by transcript (`--perNucleotidePrior`) must give every
//! transcript at least [`NUTS_MIN_PRIOR`]. A flat per-transcript prior may go
//! down to [`NUTS_SPARSE_MIN_PRIOR`]; below [`NUTS_MIN_PRIOR`] blocks with
//! shapes under 0.5 use the sparse configuration (compressed coordinates,
//! split moves, an allocation refresh every sweep). See
//! [`GibbsOptions::check_sampler_prior`].

mod aliases;
mod hmc;
mod model;
mod sampler;
mod simplex;
mod target;

use std::sync::Mutex;

use rayon::prelude::*;

use crate::packed::PackedEqClasses;
use crate::uncertainty::{block_rng, GibbsOptions};

/// Smallest prior NUTS accepts when the prior varies by transcript, and the
/// boundary of the sparse configuration for a flat prior.
///
/// Historical evidence for the original geometry: this engine on a 10M-fragment human simulation (GENCODE, every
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

/// Smallest flat per-transcript prior NUTS accepts. Flat priors in
/// `[NUTS_SPARSE_MIN_PRIOR, NUTS_MIN_PRIOR)` use the sparse configuration;
/// they were validated against long dispersed-start references at 0.05 and
/// 0.15 and against long references at 0.1 and 0.25 (first 30 draws of
/// independent runs, whole samples).
pub const NUTS_SPARSE_MIN_PRIOR: f64 = 0.05;

/// Below this flat prior, sparse components adapt for longer.
const LONG_WARMUP_BELOW: f64 = 0.1;
/// Adaptation sweeps below [`LONG_WARMUP_BELOW`].
const LONG_WARMUP: usize = 12;

pub(crate) fn sparse_prior(a: f64) -> bool {
    (NUTS_SPARSE_MIN_PRIOR..NUTS_MIN_PRIOR).contains(&a)
}

/// What the NUTS engine did, summed over components (sampling sweeps only;
/// the adaptation sweeps are not counted).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct NutsStats {
    /// connected components sampled (including single-transcript ones)
    pub components: u64,
    /// components of one transcript, drawn directly from their Gamma posterior
    pub direct_components: u64,
    /// Components sampled with an exact Dirichlet proposal.
    pub dirichlet_components: u64,
    /// Unequal one-row pairs drawn from a finite Gamma mixture.
    pub exact_pair_components: u64,
    /// Number of redundant columns integrated out before sampling.
    pub collapsed_columns: u64,
    /// transcript blocks over components requiring MCMC
    pub blocks: u64,
    /// blocks updated by NUTS
    pub nuts_blocks: u64,
    /// NUTS blocks where a dense metric was attempted but the local scale
    /// or precision failed a numerical check. Can overlap compressed_blocks.
    pub diag_metric_blocks: u64,
    /// Conditional Gibbs blocks, including tangent draws with DA fallback
    pub gibbs_blocks: u64,
    /// Adaptation sweeps per MCMC component, zero if none.
    pub warmup: usize,
    /// NUTS blocks in the compressed log/linear coordinates (sparse blocks,
    /// and ordinary coupled blocks with a member above 100)
    pub compressed_blocks: u64,
    pub tangent_blocks: u64,
    /// Singletons drawn directly from a conditional Gamma mixture.
    pub exact_scalar_blocks: u64,
    /// Sparse NUTS blocks taking multiple transitions per sweep.
    pub repeated_blocks: u64,
    /// Retained-phase transitions beyond one per NUTS block per sweep.
    pub extra_transitions: u64,
    pub pair_proposals: u64,
    pub pair_acceptances: u64,
    pub triplet_proposals: u64,
    pub quartet_proposals: u64,
    /// Joint mixture, chord and permutation proposals and acceptances, excluding warmup.
    pub exchange_proposals: u64,
    pub exchange_acceptances: u64,
    pub global_da_sweeps: u64,

    /// NUTS transitions
    pub transitions: u64,
    /// transitions whose trajectory diverged (energy error > 1000)
    pub divergences: u64,
    /// Largest number of retained divergent transitions in any one block.
    pub max_block_divergences: u64,
    /// Most depth-cap hits in one block, excluding warmup.
    pub max_block_depth_hits: u64,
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
        self.dirichlet_components += o.dirichlet_components;
        self.exact_pair_components += o.exact_pair_components;
        self.collapsed_columns += o.collapsed_columns;
        self.warmup = self.warmup.max(o.warmup);
        self.compressed_blocks += o.compressed_blocks;
        self.tangent_blocks += o.tangent_blocks;
        self.exact_scalar_blocks += o.exact_scalar_blocks;
        self.repeated_blocks += o.repeated_blocks;
        self.extra_transitions += o.extra_transitions;
        self.pair_proposals += o.pair_proposals;
        self.pair_acceptances += o.pair_acceptances;
        self.triplet_proposals += o.triplet_proposals;
        self.quartet_proposals += o.quartet_proposals;
        self.exchange_proposals += o.exchange_proposals;
        self.exchange_acceptances += o.exchange_acceptances;
        self.global_da_sweeps += o.global_da_sweeps;
        self.blocks += o.blocks;
        self.nuts_blocks += o.nuts_blocks;
        self.diag_metric_blocks += o.diag_metric_blocks;
        self.gibbs_blocks += o.gibbs_blocks;
        self.transitions += o.transitions;
        self.divergences += o.divergences;
        self.max_block_divergences = self.max_block_divergences.max(o.max_block_divergences);
        self.max_depth_hits += o.max_depth_hits;
        self.max_block_depth_hits = self.max_block_depth_hits.max(o.max_block_depth_hits);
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

    /// Default adaptation length. Read `warmup` for the actual run.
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

/// In a complete component the total is independent of the shares.
/// Try exact draws with a bounded budget. Conditional on all draws
/// succeeding, the accepted values are independent target draws.
/// Discard the entire batch on failure and use an independent stream
/// for the general sampler. No state-dependent switching during a chain.
fn direct_simplex(c: &model::Comp, seed: u64, draws: usize) -> Option<Vec<f64>> {
    use rand_distr::{Distribution, Gamma};
    #[cfg(test)]
    if sampler::FORCE_KERNEL.load(std::sync::atomic::Ordering::SeqCst) != 0 {
        return None;
    }
    if c.nnz() != c.k().saturating_mul(c.ncls()) {
        return None;
    }
    let split = simplex::Simplex::new(&c.shape, &c.starts, &c.labels, &c.aw, &c.n)?;
    let rates = split.rates(&c.shape);
    let total = Gamma::new(c.shape.iter().sum::<f64>() + c.n.iter().sum::<f64>(), 1.).unwrap();
    let mut rng = block_rng(seed, u64::MAX, 1);
    let mut out = vec![0.; c.k() * draws];
    for row in out.chunks_mut(c.k()) {
        let t = total.sample(&mut rng);
        if !split.draw(row, t, &[], &mut rng, rates.as_ref(), 64) {
            return None;
        }
    }
    Some(out)
}

/// Exact finite mixture for a complete isolated pair with one ambiguous row.
/// Expanding (A x + B y)^n and integrating the two unit-rate Gammas gives
/// p(k+1)/p(k) = (A/B) (n-k)/(k+1) (a+k)/(b+n-k-1). Conditional on k,
/// draw independent Gammas. Limit the CDF to about 512 KiB per worker.
/// Larger counts and rows with a zero coefficient use the general sampler.
fn direct_pair(c: &model::Comp, seed: u64, draws: usize) -> Option<Vec<f64>> {
    use rand_distr::{Distribution, Gamma, Open01};
    #[cfg(test)]
    if sampler::FORCE_KERNEL.load(std::sync::atomic::Ordering::SeqCst) != 0 {
        return None;
    }
    if c.k() != 2
        || c.ncls() != 1
        || c.nnz() != 2
        || c.n[0] > 65536.
        || !c.aw.iter().all(|&w| w.is_finite() && w > 0.)
    {
        return None;
    }
    let i = c.labels[0] as usize;
    let j = c.labels[1] as usize;
    if i == j {
        return None;
    }
    let n = c.n[0] as usize;
    let (a, b) = (c.shape[i], c.shape[j]);
    let log_r = c.aw[0].ln() - c.aw[1].ln();
    let mut w = vec![0.; n + 1];
    for k in 0..n {
        w[k + 1] = w[k] + log_r + ((n - k) as f64).ln() - ((k + 1) as f64).ln()
            + (a + k as f64).ln()
            - (b + (n - k - 1) as f64).ln();
    }
    let max = w.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut mass = 0.;
    for v in &mut w {
        mass += (*v - max).exp();
        *v = mass;
    }
    if !mass.is_finite() || mass <= 0. {
        return None;
    }
    let mut rng = block_rng(seed, 0, 0);
    let mut out = vec![0.; 2 * draws];
    for row in out.chunks_mut(2) {
        let u: f64 = Open01.sample(&mut rng);
        let k = w.partition_point(|&v| v < u * mass);
        row[i] = Gamma::new(a + k as f64, 1.).unwrap().sample(&mut rng);
        row[j] = Gamma::new(b + (n - k) as f64, 1.).unwrap().sample(&mut rng);
    }
    Some(out)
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
    // Warmup is chosen once for the sample from the configured
    // prior (not from shapes, which unique counts can lift above 0.5).
    // A sparse prior must be flat; callers check this first.
    let min_prior = (0..ncomp)
        .flat_map(|c| layout.comp_txps(c).iter())
        .map(|&t| prior[t as usize])
        .fold(f64::INFINITY, f64::min);
    let sparse = sparse_prior(min_prior);
    let warmup = if sparse && min_prior < LONG_WARMUP_BELOW {
        LONG_WARMUP
    } else {
        sampler::WARMUP
    };
    for c in 0..ncomp {
        for &t in layout.comp_txps(c) {
            let a = prior[t as usize];
            assert!(
                if sparse {
                    a == min_prior
                } else {
                    a.is_finite() && a >= NUTS_MIN_PRIOR
                },
                "internal error: unsupported NUTS prior {a} for transcript {t}"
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
            let (comp, groups) = aliases::Groups::collapse(comp);
            let reduced = &comp;
            st.collapsed_columns = (txps.len() - reduced.k()) as u64;
            let totals = if let Some(x) = direct_pair(reduced, seed_c, num_samples) {
                st.exact_pair_components = 1;
                x
            } else if let Some(x) = direct_simplex(reduced, seed_c, num_samples) {
                st.dirichlet_components = 1;
                x
            } else {
                sampler::run_component(reduced, seed_c, num_samples, thinning, warmup, &mut st)
            };
            match groups {
                Some(g) => g.expand(&totals, seed_c),
                None => totals,
            }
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
/// If the configuration is outside the supported prior set (callers validate first with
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
    assert!(
        opts.per_transcript_prior || opts.prior >= NUTS_MIN_PRIOR,
        "internal error: unsupported per-nucleotide prior"
    );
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
