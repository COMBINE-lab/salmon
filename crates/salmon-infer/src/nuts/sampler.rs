//! Blocked NUTS-within-Gibbs over one connected component.
//!
//! A sweep updates every block of the component once, each conditional on the
//! rest (whose mass enters the block's class denominators as constants):
//!
//! * a block of strongly coupled transcripts takes one NUTS transition in
//!   coordinates whitened by its Laplace precision;
//! * a singleton block whose data-augmentation Gibbs update already mixes
//!   fast (missing-information fraction below [`EASY_LAMBDA`]) takes that exact
//!   conditional update instead, at a fraction of the cost;
//! * a block whose Laplace precision is not numerically positive definite is
//!   whitened by its diagonal instead.
//!
//! Each of these kernels leaves the block's conditional posterior invariant, so
//! the sweep leaves the component's posterior invariant. Blocks are coloured
//! so that blocks of one colour share no class and run concurrently; each block
//! owns its RNG stream, so the draws do not depend on the thread count. Under
//! a prior below 1 a component also takes a global data-augmentation Gibbs
//! sweep every [`GIBBS_EVERY`] sweeps, which moves weakly supported transcripts
//! near zero (where the softplus map is power-law) more freely.

use rand_distr::{Distribution, Gamma};
use rayon::prelude::*;

use super::hmc::{norm, DualAvg, Nuts, Pt, Rng};
use super::model::{
    block_precision, build_blocks, cholesky, class_denoms, class_denoms_into, colour_blocks,
    find_mode, partition, Block, Comp,
};
use super::target::{Metric, Sp, Target};
use super::NutsStats;
use crate::uncertainty::{block_rng, multinomial_into};

/// Fixed-point iterations of the mode search.
const MODE_ITERS: usize = 100;
/// Further restarted inertial EM passes for a component whose centre has not
/// settled after `MODE_ITERS` (see [`find_mode`]).
const CENTRE_REFINE: usize = 300;
/// Laplace-correlation threshold for joining two transcripts into a block.
const BLOCK_TAU: f64 = 0.05;
/// Largest block (dense metric cost is cubic in this once, quadratic per step).
const BLOCK_MAX: usize = 400;
/// NUTS tree-depth cap (at most 2^10 leapfrog steps per transition).
pub(crate) const MAX_DEPTH: usize = 10;
/// Step-size adaptation target acceptance statistic.
const DELTA: f64 = 0.8;
/// Initial step size, in whitened coordinates.
const EPS0: f64 = 1.0;
/// Step-size adaptation sweeps before the first recorded draw.
pub(crate) const WARMUP: usize = 8;
/// Softplus bend: `ts = max(MIX_THR, SPK·√ν*)`.
const MIX_THR: f64 = 10.0;
const SPK: f64 = 1.5;
/// Singletons whose data-augmentation update has a missing-information
/// fraction below this are updated by it instead of NUTS.
const EASY_LAMBDA: f64 = 0.5;
/// Under a prior below 1, a global data-augmentation sweep every this many
/// sweeps.
const GIBBS_EVERY: usize = 4;
/// Colours with at least this many blocks are updated in parallel.
const PAR_BLOCKS: usize = 8;
/// Class denominators are recomputed from scratch this often (sweeps), so the
/// incremental updates cannot drift.
const REFRESH_EVERY: usize = 50;
/// Fixed work blocks of the global data-augmentation sweep (classes,
/// transcripts), independent of the thread count.
const DA_CLASS_BLOCK: usize = 2048;
const DA_TXP_BLOCK: usize = 4096;

/// How a block is updated.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Kernel {
    /// NUTS with the dense Laplace metric
    Nuts,
    /// NUTS with the diagonal metric (dense precision not positive definite)
    NutsDiag,
    /// the exact data-augmentation conditional update
    Gibbs,
}

/// Tests force every block onto one kernel to check each one's exactness
/// (0 = no override, else `1 + Kernel as u8`). Process-wide, because blocks
/// are set up on rayon's workers; the tests that set it serialise on a lock.
#[cfg(test)]
pub(crate) static FORCE_KERNEL: std::sync::atomic::AtomicU8 = std::sync::atomic::AtomicU8::new(0);

/// How to update a block, given whether it is an easy singleton, its dense
/// Laplace precision `g` (consumed: factored in place) and that matrix's
/// diagonal. Dense NUTS when `g` factors; NUTS with the diagonal metric when it
/// is not numerically positive definite but its diagonal is usable; the exact
/// data-augmentation update otherwise (or for an easy singleton). Every choice
/// leaves the block's conditional invariant; they differ only in efficiency.
pub(crate) fn choose_kernel(easy: bool, mut g: Vec<f64>, gdiag: &[f64]) -> (Kernel, Metric) {
    let kb = gdiag.len();
    #[cfg(test)]
    let forced = match FORCE_KERNEL.load(std::sync::atomic::Ordering::SeqCst) {
        1 => Some(Kernel::Nuts),
        2 => Some(Kernel::NutsDiag),
        3 => Some(Kernel::Gibbs),
        _ => None,
    };
    #[cfg(test)]
    if let Some(k) = forced {
        return match k {
            Kernel::Nuts => {
                assert!(cholesky(&mut g, kb), "forced dense metric is not PD");
                (Kernel::Nuts, Metric::Dense(g))
            }
            Kernel::NutsDiag => (
                Kernel::NutsDiag,
                Metric::Diag(gdiag.iter().map(|v| 1.0 / v.sqrt()).collect()),
            ),
            Kernel::Gibbs => (Kernel::Gibbs, Metric::Diag(vec![1.0; kb])),
        };
    }
    if easy {
        (Kernel::Gibbs, Metric::Diag(vec![1.0; kb]))
    } else if cholesky(&mut g, kb) {
        (Kernel::Nuts, Metric::Dense(g))
    } else if gdiag.iter().all(|&v| v > 0.0 && v.is_finite()) {
        (
            Kernel::NutsDiag,
            Metric::Diag(gdiag.iter().map(|v| 1.0 / v.sqrt()).collect()),
        )
    } else {
        (Kernel::Gibbs, Metric::Diag(vec![1.0; kb]))
    }
}

struct BState<'a> {
    tgt: Target<'a>,
    pt: Pt,
    nuts: Nuts,
    da: DualAvg,
    rng: Rng,
    /// the block's contribution to its classes' denominators after an update
    newd: Vec<f64>,
    /// whether `pt.g`/`pt.lp` are current (single-block components keep them
    /// between sweeps)
    fresh: bool,
    kernel: Kernel,
    // sampling-phase counters
    transitions: u64,
    divergences: u64,
    max_depth_hits: u64,
    depth_sum: u64,
    leapfrogs: u64,
}

/// `Gamma(shape, 1)`; `shape > 0` holds because every prior is at least the
/// enforced minimum.
#[inline]
fn gamma1(shape: f64, rng: &mut Rng) -> f64 {
    Gamma::new(shape, 1.0)
        .expect("Gamma shape must be positive and finite")
        .sample(rng)
        .max(1e-300)
}

/// The exact conditional data-augmentation update of a block: split each
/// class's count multinomially between the block's members and "the rest of
/// the class" (whose mass is held fixed), then redraw the members from their
/// Gamma conditionals. Leaves `p(ν_block | ν_rest)` invariant.
fn da_block_update(st: &mut BState, b: &Block, dall: &[f64], single: bool) {
    let tg = &mut st.tgt;
    let kb = b.k();
    let mut alloc = vec![0.0f64; kb];
    let mut w: Vec<f64> = Vec::new();
    let mut draws: Vec<u64> = Vec::new();
    for ci in 0..b.ncls() {
        let (s, e) = b.span(ci);
        w.clear();
        let mut ins = 0.0;
        for j in s..e {
            let v = tg.theta[b.labels[j] as usize] * b.aw[j];
            w.push(v);
            ins += v;
        }
        let other = if single {
            0.0
        } else {
            (dall[b.cls[ci] as usize] - ins).max(0.0)
        };
        tg.off[ci] = other;
        w.push(other);
        multinomial_into(b.n[ci] as u64, &w, &mut st.rng, &mut draws);
        for j in s..e {
            alloc[b.labels[j] as usize] += draws[j - s] as f64;
        }
    }
    for i in 0..kb {
        tg.theta[i] = gamma1(b.shape[i] + alloc[i], &mut st.rng);
    }
    for ci in 0..b.ncls() {
        let (s, e) = b.span(ci);
        let mut ins = 0.0;
        for j in s..e {
            ins += tg.theta[b.labels[j] as usize] * b.aw[j];
        }
        st.newd[ci] = tg.off[ci] + ins;
    }
}

fn update_block(st: &mut BState, b: &Block, dall: &[f64], warm: bool, single: bool) {
    if st.kernel == Kernel::Gibbs {
        da_block_update(st, b, dall, single);
        return;
    }
    let tg = &mut st.tgt;
    if !single {
        // out-of-block offsets are refreshed inside the first gradient pass
        st.pt.lp = tg.eval_fused(&st.pt.z, &mut st.pt.g, dall, &b.cls);
    } else if !st.fresh {
        st.pt.lp = tg.eval(&st.pt.z, &mut st.pt.g);
        st.fresh = true;
    }
    let (a, depth) = st.nuts.transition(tg, &mut st.pt, &mut st.rng);
    if warm {
        st.nuts.eps = st.da.update(a);
    } else {
        st.transitions += 1;
        st.depth_sum += depth as u64;
        st.leapfrogs += st.nuts.n_leap;
        if st.nuts.divergent {
            st.divergences += 1;
        }
        if depth >= st.nuts.max_depth {
            st.max_depth_hits += 1;
        }
    }
    tg.set_theta(&st.pt.z);
    if !single {
        for ci in 0..b.ncls() {
            let (s, e) = b.span(ci);
            let mut ins = 0.0;
            for j in s..e {
                ins += tg.theta[b.labels[j] as usize] * b.aw[j];
            }
            st.newd[ci] = tg.off[ci] + ins;
        }
    }
}

/// One global data-augmentation Gibbs sweep over the whole component
/// (allocate | ν, then ν | allocation), in fixed blocks of classes and
/// transcripts that each draw from their own stream seeded from (component,
/// sweep, block).
fn global_da_sweep(c: &Comp, theta: &mut [f64], seed: u64, sweep: u64) {
    let ncl = c.ncls();
    let k = c.k();
    let th: &[f64] = theta;
    // Keep the stream for each block and the global fold order fixed.
    // Limit peak scratch to a few blocks per worker even for giant components.
    let mut alloc = vec![0.0; k];
    let mut j = 0usize;
    let blocks = ncl.div_ceil(DA_CLASS_BLOCK);
    let window = 4 * rayon::current_num_threads();
    for first in (0..blocks).step_by(window) {
        let draws: Vec<Vec<u64>> = (first..(first + window).min(blocks))
            .into_par_iter()
            .map(|bi| {
                let mut rng = block_rng(seed, sweep, 2 * bi as u64 + 1);
                let (c0, c1) = (bi * DA_CLASS_BLOCK, ((bi + 1) * DA_CLASS_BLOCK).min(ncl));
                let mut out: Vec<u64> = Vec::with_capacity(c.starts[c1] - c.starts[c0]);
                let mut probs: Vec<f64> = Vec::new();
                let mut dr: Vec<u64> = Vec::new();
                for ci in c0..c1 {
                    let (s, e) = c.span(ci);
                    probs.clear();
                    for j in s..e {
                        probs.push(th[c.labels[j] as usize] * c.aw[j]);
                    }
                    multinomial_into(c.n[ci] as u64, &probs, &mut rng, &mut dr);
                    // Packed counts and multinomial allocations are u64.
                    out.extend_from_slice(&dr);
                }
                out
            })
            .collect();
        for blk in draws {
            for x in blk {
                alloc[c.labels[j] as usize] += x as f64;
                j += 1;
            }
        }
    }
    let al: &[f64] = &alloc;
    theta
        .par_chunks_mut(DA_TXP_BLOCK)
        .enumerate()
        .for_each(|(bi, ch)| {
            let mut rng = block_rng(seed, sweep, 2 * bi as u64);
            for (t, v) in ch.iter_mut().enumerate() {
                let i = bi * DA_TXP_BLOCK + t;
                *v = gamma1(c.shape[i] + al[i], &mut rng);
            }
        });
}

/// Draw `draws` samples of component `c` (row-major `draws × k`), recording
/// one every `thin` sweeps after [`WARMUP`] adaptation sweeps. `seed` is the
/// component's seed; every stream used here derives from it.
pub(crate) fn run_component(
    c: &Comp,
    seed: u64,
    draws: usize,
    thin: usize,
    stats: &mut NutsStats,
) -> Vec<f64> {
    let k = c.k();
    let (theta0, _) = find_mode(c, MODE_ITERS, CENTRE_REFINE);
    let part = partition(c, &theta0, BLOCK_TAU, BLOCK_MAX);
    let mut blocks = build_blocks(c, &part);
    drop(part);
    let (colour, ncol) = colour_blocks(c.ncls(), &blocks);
    // blocks sorted by colour so each colour is one contiguous range
    let mut ord: Vec<usize> = (0..blocks.len()).collect();
    ord.sort_by_key(|&b| (colour[b], b));
    let mut tmp: Vec<Option<Block>> = blocks.drain(..).map(Some).collect();
    let blocks: Vec<Block> = ord.iter().map(|&b| tmp[b].take().unwrap()).collect();
    drop(tmp);
    let cols: Vec<u32> = ord.iter().map(|&b| colour[b]).collect();
    let mut ranges: Vec<(usize, usize)> = Vec::with_capacity(ncol);
    let mut s0 = 0;
    for i in 1..=blocks.len() {
        if i == blocks.len() || cols[i] != cols[s0] {
            ranges.push((s0, i));
            s0 = i;
        }
    }
    let single = blocks.len() == 1;
    let d0 = class_denoms(c, &theta0);
    // A transcript with shape (prior + unique fragments) below 1 has a density
    // that rises toward ν = 0; the global data-augmentation sweep helps there.
    // Never the case under the per-transcript VBEM prior (≥ 1).
    let gibbs_every = c.shape.iter().any(|&s| s < 1.0);
    let mut states: Vec<BState> = blocks
        .par_iter()
        .enumerate()
        .map(|(bi, b)| {
            let kb = b.k();
            let th: Vec<f64> = b.parent.iter().map(|&i| theta0[i as usize]).collect();
            let off: Vec<f64> = if single {
                vec![0.0; b.ncls()]
            } else {
                (0..b.ncls())
                    .map(|ci| {
                        let (s, e) = b.span(ci);
                        let ins: f64 = (s..e).map(|j| th[b.labels[j] as usize] * b.aw[j]).sum();
                        (d0[b.cls[ci] as usize] - ins).max(0.0)
                    })
                    .collect()
            };
            let g = block_precision(b, &th, &off);
            let gdiag: Vec<f64> = (0..kb).map(|i| g[i * kb + i]).collect();
            // the missing-information fraction of a singleton's
            // data-augmentation update: 1 − G / (shape + expected allocation)
            let easy = kb == 1 && !single && {
                let mut r = 0.0;
                for ci in 0..b.ncls() {
                    let (s, _) = b.span(ci);
                    let mine = th[0] * b.aw[s];
                    if mine + off[ci] > 0.0 {
                        r += b.n[ci] * mine / (mine + off[ci]);
                    }
                }
                let lam = 1.0 - gdiag[0] / (b.shape[0] + r);
                lam < EASY_LAMBDA
            };
            let (kernel, metric) = choose_kernel(easy, g, &gdiag);
            let map: Vec<Sp> = th
                .iter()
                .zip(&b.shape)
                .map(|(&t, &sh)| Sp::new(t, MIX_THR.max(SPK * t.sqrt()), sh.min(1.0)))
                .collect();
            let mut rng = block_rng(seed, 0, bi as u64);
            let mut tgt = Target::new(b, map, metric, off);
            let z: Vec<f64> = if kernel == Kernel::Gibbs {
                // start at the mode; the first update draws from its conditional
                let mut z = vec![0.0; kb];
                tgt.z_of_theta(&th, &mut z);
                z
            } else {
                // a draw from the whitened Laplace approximation
                (0..kb).map(|_| norm(&mut rng)).collect()
            };
            tgt.set_theta(&z);
            if kernel == Kernel::Gibbs {
                tgt.theta.copy_from_slice(&th);
            }
            BState {
                tgt,
                pt: Pt::new(z),
                nuts: Nuts::new(EPS0, MAX_DEPTH),
                da: DualAvg::new(EPS0, DELTA),
                rng,
                newd: vec![0.0; b.ncls()],
                fresh: false,
                kernel,
                transitions: 0,
                divergences: 0,
                max_depth_hits: 0,
                depth_sum: 0,
                leapfrogs: 0,
            }
        })
        .collect();
    drop(d0);
    let mut theta = theta0;
    let gather = |states: &[BState], theta: &mut [f64]| {
        for (st, b) in states.iter().zip(&blocks) {
            for (t, &i) in b.parent.iter().enumerate() {
                theta[i as usize] = st.tgt.theta[t];
            }
        }
    };
    gather(&states, &mut theta);
    let mut dall = class_denoms(c, &theta);
    let mut nsweep = 0usize;
    let mut sweep =
        |warm: bool, states: &mut Vec<BState>, theta: &mut Vec<f64>, dall: &mut Vec<f64>| {
            if nsweep % REFRESH_EVERY == REFRESH_EVERY - 1 && !single {
                class_denoms_into(c, theta, dall);
            }
            for &(r0, r1) in &ranges {
                let dref: &[f64] = dall;
                if r1 - r0 >= PAR_BLOCKS {
                    states[r0..r1]
                        .par_iter_mut()
                        .zip(blocks[r0..r1].par_iter())
                        .with_min_len(4)
                        .for_each(|(st, b)| update_block(st, b, dref, warm, single));
                } else {
                    for (st, b) in states[r0..r1].iter_mut().zip(&blocks[r0..r1]) {
                        update_block(st, b, dref, warm, single);
                    }
                }
                if !single {
                    for (st, b) in states[r0..r1].iter().zip(&blocks[r0..r1]) {
                        for (ci, &pc) in b.cls.iter().enumerate() {
                            dall[pc as usize] = st.newd[ci];
                        }
                    }
                }
            }
            gather(states, theta);
            nsweep += 1;
            if gibbs_every && nsweep.is_multiple_of(GIBBS_EVERY) {
                global_da_sweep(c, theta, seed, nsweep as u64);
                let th: &[f64] = theta;
                states
                    .par_iter_mut()
                    .zip(blocks.par_iter())
                    .for_each(|(st, b)| {
                        for (t, &i) in b.parent.iter().enumerate() {
                            st.tgt.theta[t] = th[i as usize];
                        }
                        let tb = st.tgt.theta.clone();
                        st.tgt.z_of_theta(&tb, &mut st.pt.z);
                        st.fresh = false;
                    });
                class_denoms_into(c, theta, dall);
            }
        };
    for _ in 0..WARMUP {
        sweep(true, &mut states, &mut theta, &mut dall);
    }
    for st in states.iter_mut() {
        if WARMUP > 0 {
            st.nuts.eps = st.da.final_eps();
        }
    }
    let mut out = vec![0.0; draws * k];
    for d in 0..draws {
        for _ in 0..thin.max(1) {
            sweep(false, &mut states, &mut theta, &mut dall);
        }
        out[d * k..(d + 1) * k].copy_from_slice(&theta);
    }
    stats.blocks += blocks.len() as u64;
    for st in &states {
        match st.kernel {
            Kernel::Nuts => stats.nuts_blocks += 1,
            Kernel::NutsDiag => {
                stats.nuts_blocks += 1;
                stats.diag_metric_blocks += 1;
            }
            Kernel::Gibbs => stats.gibbs_blocks += 1,
        }
        stats.transitions += st.transitions;
        stats.divergences += st.divergences;
        stats.max_depth_hits += st.max_depth_hits;
        stats.tree_depth_sum += st.depth_sum;
        stats.leapfrog_steps += st.leapfrogs;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn global_refresh_keeps_allocations_above_u32_max() {
        // The only nonzero weight gets all 2^32 + 7 assignments. A
        // narrowing cast would draw Gamma(7.5, 1) instead of Gamma(2^32 + 7.5, 1).
        let n = (1_u64 << 32) as f64 + 7.0;
        let c = Comp {
            shape: vec![0.5; 2],
            starts: vec![0, 2],
            labels: vec![0, 1],
            aw: vec![1.0, 0.0],
            n: vec![n],
        };
        let mut theta = [1.0, 1.0];
        global_da_sweep(&c, &mut theta, 7, 4);
        assert!((theta[0] - n).abs() < 10.0 * n.sqrt(), "{theta:?}");
    }
}

#[cfg(test)]
mod window_tests {
    use super::*;

    #[test]
    fn allocation_order_is_independent_of_window_size() {
        let n = DA_CLASS_BLOCK * 9 + 1;
        let c = Comp {
            shape: vec![0.5, 0.5],
            starts: (0..=n).map(|x| 2 * x).collect(),
            labels: [0, 1].repeat(n),
            aw: [1.0, 0.5].repeat(n),
            n: vec![3.0; n],
        };
        let at = |threads| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    let mut theta = [1.0, 1.0];
                    global_da_sweep(&c, &mut theta, 7, 4);
                    theta
                })
        };
        assert_eq!(at(1), at(4));
    }
}
