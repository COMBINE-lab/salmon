//! Blocked NUTS-within-Gibbs over one connected component.
//!
//! A sweep updates every block of the component once, each conditional on the
//! rest (whose mass enters the block's class denominators as constants):
//!
//! * a coupled block takes one or more NUTS transitions (a fixed count chosen
//!   at setup) under a dense Laplace metric, in softplus or, with a highly
//!   expressed member, compressed log/linear coordinates; sparse blocks and
//!   blocks with a weakly anchored pair use local diagonal scales;
//! * a singleton with very few observations uses a finite Gamma mixture.
//!   A singleton whose data-augmentation Gibbs update already mixes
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
//! near zero (where the softplus map is power-law) more freely. At shapes below 0.5 we
//! refresh the component every sweep. Sparse blocks use a compressed
//! tail, diagonal metric and step-size cap of one. Choose the extra moves
//! and all geometry once, before step-size adaptation.

mod faces;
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
pub(super) const BLOCK_MAX: usize = 400;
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
    /// NUTS with a diagonal metric (by design or as a fallback)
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

/// Coordinates for sparse blocks and coupled multi-member blocks.
/// Build the tail-compressed log/linear map and diagonal scale
/// from the class denominators at the mode `th`.
///
/// * `h_i = Σ_c n_c (A_ci / d_c)²` is the likelihood's curvature in `ν_i`, so
///   `1/√h_i` is the width of member `i`'s conditional when it carries
///   fragments, wherever its own mode is; `1 − r_i`, `r_i = Σ_c n_c A_ci /
///   d_c`, is the net exponential rate of its conditional near zero. The map
///   is logarithmic below `ts_i = max(MIX_THR, min(SPK/√h_i, 2/(1 − r_i)))`
///   and linear above, which keeps the curvature in the map's argument `O(1)`
///   in both regimes.
/// * the scale is `1/√(1 + m_i)`, `m_i` the likelihood curvature in the
///   linear regime in units of `ts`: the member's own (`Σ_c n_c q_ci²`, `q_ci
///   = A_ci ts_i / d_c`).
fn safe_coordinates(b: &Block, th: &[f64], off: &[f64]) -> (Vec<Sp>, Vec<f64>) {
    let kb = b.k();
    let mut h = vec![0.0f64; kb];
    let mut r = vec![0.0f64; kb];

    for ci in 0..b.ncls() {
        let (s, e) = b.span(ci);
        let mut d = off[ci];
        for j in s..e {
            d += th[b.labels[j] as usize] * b.aw[j];
        }

        if d <= 0.0 {
            continue;
        }
        for j in s..e {
            let a = b.aw[j] / d;
            h[b.labels[j] as usize] += b.n[ci] * a * a;
            r[b.labels[j] as usize] += b.n[ci] * a;
        }
    }
    let ts: Vec<f64> = (0..kb)
        .map(|i| {
            let lin = if h[i] > 0.0 {
                SPK / h[i].sqrt()
            } else {
                f64::INFINITY
            };
            let rate = (1.0 - r[i]).max(1e-12);
            MIX_THR.max(lin.min(2. / rate))
        })
        .collect();
    let map: Vec<Sp> = (0..kb)
        .map(|i| {
            let sh = b.shape[i];
            let delta = 2. / sh.min(1.0).sqrt();
            Sp::compressed(th[i], ts[i], sh, (-0.5 * delta).exp(), delta)
        })
        .collect();
    let sc: Vec<f64> = h
        .iter()
        .zip(&ts)
        .map(|(&v, &t)| 1.0 / (1.0 + v * t * t).sqrt())
        .collect();
    (map, sc)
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
    tangent: f64,
    steps: usize,
    scalar: bool,
    compressed: bool,
    split: Option<Box<super::simplex::Simplex<'a>>>,
    /// whether this block uses the small-prior set-up
    low: bool,
    /// Largest step size the adaptation may settle on.
    eps_max: f64,
    /// conditional split moves, with selection fixed at setup
    swaps: Option<Swaps>,
    swap_buf: Vec<(u32, f64)>,
    swap_tried: u64,
    swap_acc: u64,
    exchange_acc: u64,
    // sampling-phase counters
    transitions: u64,
    divergences: u64,
    max_depth_hits: u64,
    depth_sum: u64,
    leapfrogs: u64,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum PairDraw {
    Beta,
    Uniform,
    Sparse,
}

/// Pair moves of a block, for the pairs `(i, j, ρ)` fixed at set-up. With
/// near-identical siblings under a sparse prior the posterior has one mode per
/// choice of the sibling that carries the fragments; these moves go between
/// the modes directly.
///
/// With `P = ν_i + ρ ν_j` held fixed, write `ν_i = f P`,
///   `ν_j = (1 − f) P / ρ` (Jacobian `P / ρ`, constant in `f`). With `ρ = A_j /
///   A_i` a shared class's denominator `A_i ν_i + A_j ν_j = A_i P` does not
///   depend on `f`. The conditional of
///   `f` is `f^{shape_i − 1} (1 − f)^{shape_j − 1} · e^{−ν_i − ν_j} ·
///   likelihood`; `f` is proposed from `Beta(shape_i, shape_j)` independently
///   of the current state and accepted with the ratio of the remaining
///   factors — a Metropolis independence sampler for `p(f | P, rest)`.
///   Selected pairs also get a uniform independence proposal with both
///   powers included explicitly in its acceptance ratio. For a sparse
///   member favoured by the shared classes, also try Beta(shape_i, 1)
///   at fixed unweighted total. Only the j power remains in that ratio.
struct Swaps {
    triples: Vec<Triplet>,
    cycles: Vec<Cycle>,
    exchange: Option<Box<faces::Exchange>>,
    pairs: Vec<(u32, u32, f64, PairDraw)>,
    /// member → its classes `(block class, A)`, ascending in block class
    starts: Vec<usize>,
    items: Vec<(u32, f64)>,
}

/// A sparse transcript can carry two different classes whose alternatives
/// are disjoint. A pair resplit cannot remove both alternatives together.
/// Hold u=x_i/(x_i+x_j) and S=x_i+x_j+x_k fixed, and redraw t=(x_i+x_j)/S.
/// The Jacobian is S² t, so the prior conditional is Beta(s_i+s_j,s_k).
/// Only the likelihood remains in the independence Metropolis ratio.
struct Triplet {
    ids: [usize; 3],
    rows: Vec<u32>,
}

// Each direction gets eight paired attempts. The conditional draw preserves
// a good split, the joint draw can reset one that traps the total on a face.
const TRIPLE_REPEATS: usize = 8;

impl Triplet {
    fn discover(b: &Block, th: &[f64], g: &[f64], sw: &Swaps) -> Vec<Self> {
        let k = b.k();
        let mut members: Vec<_> = (0..k).filter(|&i| th[i] >= 1.).collect();
        members.sort_by(|&i, &j| th[j].total_cmp(&th[i]));
        members.truncate(12);
        let h = |i: usize, j: usize| {
            (g[i * k + j] - if i == j { b.shape[i] } else { 0. }) / (th[i] * th[j])
        };
        let mut found = Vec::new();
        // Screen the actual rescaling direction at the fixed centre.
        // Use the quartet cost and information cutoffs and the same cap.
        for (m, &i) in members.iter().enumerate() {
            for &j in &members[..m] {
                // Nearly collinear alternatives can already trade directly.
                // Reserve this move for distinct alternatives (squared
                // likelihood-column cosine at most 0.8).
                if h(i, j).powi(2) > 0.8 * h(i, i) * h(j, j) {
                    continue;
                }
                let u = th[i] / (th[i] + th[j]);
                // The cost below already measures departure from the ridge.
                // Even a very unequal split can be almost exactly flat.
                let v = 1. - u;
                for &r in &members {
                    if r == i || r == j || h(i, r) <= 0. || h(j, r) <= 0. {
                        continue;
                    }
                    // An aggregate or a unique-supported member can
                    // still be part of a ridge with sparse alternatives.
                    if b.shape[i].min(b.shape[j]).min(b.shape[r]) >= 0.5 {
                        continue;
                    }
                    let d = u * u * h(i, i) + v * v * h(j, j) + h(r, r);
                    let cost = (d + 2. * (u * v * h(i, j) - u * h(i, r) - v * h(j, r))).max(0.);
                    let span = (th[i] + th[j]).max(th[r]).powi(2);
                    if cost * span <= 6. && d * span > 16. * (1. + cost * span) {
                        found.push((d * span / (1. + cost * span), [i, j, r]));
                    }
                }
            }
        }
        found.sort_by(|a, b| b.0.total_cmp(&a.0));
        found
            .into_iter()
            .take(8)
            .map(|(_, ids)| {
                let mut rows: Vec<_> = ids
                    .iter()
                    .flat_map(|&i| sw.classes(i).iter().map(|p| p.0))
                    .collect();
                rows.sort_unstable();
                rows.dedup();
                Self { ids, rows }
            })
            .collect()
    }

    fn apply<const JOINT: bool>(
        &self,
        x: &mut [f64],
        b: &Block,
        off: &[f64],
        den: &mut [f64],
        buf: &mut Vec<(u32, f64)>,
        rng: &mut Rng,
    ) -> bool {
        let [i, j, r] = self.ids;
        let old = self.ids.map(|l| x[l]);
        if !old.iter().all(|&v| v > 0. && v.is_finite()) {
            return false;
        }
        let pair = x[i] + x[j];
        let sum = pair + x[r];
        let a = ln_gamma_draw(b.shape[i] + b.shape[j], rng);
        let c = ln_gamma_draw(b.shape[r], rng);
        let group = (sum.ln() - softplus(c - a)).exp();
        // Conditional on S, the prior factorizes in t and u. For a joint
        // proposal also draw u ~ Beta(s_i,s_j). The same MH ratio applies.
        let (fi, fj) = if JOINT {
            let li = ln_gamma_draw(b.shape[i], rng);
            let lj = ln_gamma_draw(b.shape[j], rng);
            ((-softplus(lj - li)).exp(), (-softplus(li - lj)).exp())
        } else {
            (x[i] / pair, x[j] / pair)
        };
        let next = [group * fi, group * fj, (sum.ln() - softplus(a - c)).exp()];
        if !next.iter().all(|&v| v > 0. && v.is_finite()) {
            return false;
        }
        accept_split(
            &self.ids, &self.rows, &old, &next, 0., x, b, off, den, buf, rng,
        )
    }
}

/// A mass-preserving line through four sparse members, chosen at setup.
struct Cycle {
    ids: [usize; 4],
    dir: [f64; 4],
    rows: Vec<u32>,
}

impl Cycle {
    /// H is the likelihood precision in linear coordinates. Minimise
    /// v'Hv for v=(1,a,b,-1-a-b) by a two-variable least-squares solve.
    /// Rank by the marginal information bypassed by the joint move.
    fn discover(b: &Block, th: &[f64], g: &[f64], sw: &Swaps) -> Vec<Self> {
        let k = b.k();
        let mut ids: Vec<_> = (0..k)
            .filter(|&i| (0.05..0.5).contains(&b.shape[i]) && th[i] >= 1.)
            .collect();
        if ids.len() < 4 {
            return Vec::new();
        }
        ids.sort_by(|&i, &j| th[j].total_cmp(&th[i]));
        // At most 495 quartets per block, with at most eight
        // accepted into the fixed schedule below.
        ids.truncate(12);
        let h = |i: usize, j: usize| {
            (g[i * k + j] - if i == j { b.shape[i] } else { 0. }) / (th[i] * th[j])
        };
        let mut found = Vec::new();
        for l in 3..ids.len() {
            let r = ids[l];
            let q = |i, j| h(i, j) + h(r, r) - h(i, r) - h(j, r);
            for k in 2..l {
                let z = ids[k];
                let zz = q(z, z);
                for j in 1..k {
                    let y = ids[j];
                    let (yy, yz) = (q(y, y), q(y, z));
                    let det = yy * zz - yz * yz;
                    if det <= 1e-10 * yy * zz {
                        continue;
                    }
                    for &x in &ids[..j] {
                        let (xy, xz) = (q(x, y), q(x, z));
                        let a = (xz * yz - xy * zz) / det;
                        let c = (xy * yz - xz * yy) / det;
                        let d = -1. - a - c;
                        let dir = [1., a, c, d];
                        if !dir.iter().all(|w| (0.1..=5.).contains(&w.abs())) {
                            continue;
                        }
                        let mut pos = th[x];
                        let mut neg = f64::INFINITY;
                        for (t, w) in [(y, a), (z, c), (r, d)] {
                            if w > 0. {
                                pos = pos.min(th[t] / w);
                            } else {
                                neg = neg.min(-th[t] / w);
                            }
                        }
                        let step = pos.max(neg).powi(2);
                        let cost = (q(x, x) + a * xy + c * xz).max(0.) * step;
                        let diag =
                            (h(x, x) + a * a * h(y, y) + c * c * h(z, z) + d * d * h(r, r)) * step;
                        // Keep only directions where the joint likelihood
                        // penalty over the longer half-line is modest and
                        // much smaller than separate coordinate penalties.
                        if cost <= 6. && diag > 16. * (1. + cost) {
                            found.push((diag / (1. + cost), [x, y, z, r], dir));
                        }
                    }
                }
            }
        }
        found.sort_by(|a, b| b.0.total_cmp(&a.0));
        found
            .into_iter()
            .take(8)
            .map(|(_, ids, dir)| {
                let mut rows: Vec<_> = ids
                    .iter()
                    .flat_map(|&i| sw.classes(i).iter().map(|r| r.0))
                    .collect();
                rows.sort_unstable();
                rows.dedup();
                Self { ids, dir, rows }
            })
            .collect()
    }

    fn apply(
        &self,
        x: &mut [f64],
        b: &Block,
        off: &[f64],
        den: &mut [f64],
        buf: &mut Vec<(u32, f64)>,
        rng: &mut Rng,
    ) -> bool {
        chord::<4>(&self.ids, &self.dir, &self.rows, x, b, off, den, buf, rng)
    }
}

/// On a fixed line, the two limiting coordinates and the interval
/// length are invariant. A Beta proposal for position on that interval
/// cancels both limiting powers. Keep the other powers and all affected
/// likelihood ratios. The rate-one exponential cancels since sum v = 0.
fn chord<const K: usize>(
    ids: &[usize],
    dir: &[f64],
    rows: &[u32],
    x: &mut [f64],
    b: &Block,
    off: &[f64],
    den: &mut [f64],
    buf: &mut Vec<(u32, f64)>,
    rng: &mut Rng,
) -> bool {
    let n = ids.len();
    let mut old = [0.; K];
    let mut shape = [0.; K];
    for (i, &id) in ids.iter().enumerate() {
        old[i] = x[id];
        shape[i] = b.shape[id];
    }
    let Some((next, lr)) = chord_proposal(old, &shape[..n], dir, rng) else {
        return false;
    };
    accept_split(
        ids,
        rows,
        &old[..n],
        &next[..n],
        lr,
        x,
        b,
        off,
        den,
        buf,
        rng,
    )
}

fn chord_proposal<const K: usize>(
    old: [f64; K],
    shape: &[f64],
    dir: &[f64],
    rng: &mut Rng,
) -> Option<([f64; K], f64)> {
    let n = shape.len();
    let mut distances = [0.; K];
    let (mut p, mut m) = (n, n);
    for i in 0..n {
        if !(old[i] > 0. && old[i].is_finite()) {
            return None;
        }
        if dir[i] == 0. {
            continue;
        }
        distances[i] = old[i] / dir[i].abs();
        let limit = if dir[i] > 0. { &mut p } else { &mut m };
        if *limit == n || distances[i] < distances[*limit] {
            *limit = i;
        }
    }
    if p == n || m == n {
        return None;
    }
    let pool = distances[p] + distances[m];
    let a = ln_gamma_draw(shape[p], rng);
    let d = ln_gamma_draw(shape[m], rng);
    let lo = (pool.ln() - softplus(d - a)).exp();
    let hi = (pool.ln() - softplus(a - d)).exp();
    let mut lr = 0.;
    let mut next = old;
    for k in 0..n {
        let w = dir[k];
        if w == 0. {
            continue;
        }
        let value = if w > 0. {
            distances[k] - distances[p] + lo
        } else {
            distances[k] - distances[m] + hi
        };
        next[k] = w.abs() * value;
        if !(next[k] > 0. && next[k].is_finite()) {
            return None;
        }
        if k != p && k != m {
            lr += (shape[k] - 1.) * (next[k].ln() - old[k].ln());
        }
    }
    Some((next, lr))
}

/// Complete a joint Metropolis step. The caller supplies the log prior
/// and reverse proposal ratio. Rebuild every touched denominator from
/// nonnegative terms and commit the new cache only on acceptance.
fn accept_split(
    ids: &[usize],
    rows: &[u32],
    old: &[f64],
    next: &[f64],
    mut lr: f64,
    x: &mut [f64],
    b: &Block,
    off: &[f64],
    den: &mut [f64],
    buf: &mut Vec<(u32, f64)>,
    rng: &mut Rng,
) -> bool {
    for (&i, &v) in ids.iter().zip(next) {
        x[i] = v;
    }
    buf.clear();
    for &row in rows {
        let ci = row as usize;
        let (l, r) = b.span(ci);
        let y = off[ci]
            + (l..r)
                .map(|h| x[b.labels[h] as usize] * b.aw[h])
                .sum::<f64>();
        lr += b.n[ci] * (y / den[ci]).ln();
        buf.push((row, y));
    }
    let u: f64 = rand_distr::Open01.sample(rng);
    if lr.is_finite() && u.ln() < lr {
        for &(row, d) in buf.iter() {
            den[row as usize] = d;
        }
        true
    } else {
        for (&i, &v) in ids.iter().zip(old) {
            x[i] = v;
        }
        false
    }
}

impl Swaps {
    fn classes(&self, i: usize) -> &[(u32, f64)] {
        &self.items[self.starts[i]..self.starts[i + 1]]
    }

    /// A large fitted rate and nearly collinear columns can leave a
    /// narrow curved ridge even at ordinary priors. Use the same fixed
    /// split proposals for strongly coupled pairs with a weakly anchored
    /// member. For an isolated block with five or more such large rates,
    /// also check for a joint direction across the block.
    fn ordinary(b: &Block, th: &[f64], off: &[f64], g: &[f64], single: bool) -> Option<Self> {
        let k = b.k();
        // Match Exchange::discover for the joint move. Alias sums can
        // also round just above one, e.g. twenty copies at 0.05.
        let joint = single
            && (0..k)
                .filter(|&i| b.shape[i] < 2. && th[i] > MIX_THR * MIX_THR)
                .count()
                >= 5;
        if !joint
            && !(0..k).any(|i| {
                b.shape[i] <= 1. && (0..k).any(|j| i != j && Self::strong_pair(g, k, i, j))
            })
        {
            return None;
        }
        let mut sw = Self::build(b, th, off, g, true);
        if joint {
            sw.exchange = faces::Exchange::discover(b, th, g, &sw).map(Box::new);
        }
        (!sw.pairs.is_empty() || sw.exchange.is_some()).then_some(sw)
    }

    /// Above 90% squared correlation, one partner alone can inflate
    /// the local marginal variance by more than a factor of ten.
    fn strong_pair(g: &[f64], k: usize, i: usize, j: usize) -> bool {
        g[i * k + j].powi(2) >= 0.9 * g[i * k + i] * g[j * k + j]
    }

    /// For each member with shape below 0.5, a pair with each of the
    /// `partners` members it is most strongly coupled to in the Laplace
    /// precision `g` (row-major `k × k`), scaled so the pair's class
    /// denominators change least: `ρ = Σ n A_cj / d_c` over `Σ n A_ci / d_c` on
    /// the shared classes, about `A_j / A_i`. Use at most three partners per sparse member.
    fn new(b: &Block, th: &[f64], off: &[f64], g: &[f64]) -> Option<Self> {
        let kb = b.k();
        if kb < 2 {
            return None;
        }
        let sw = Self::build(b, th, off, g, false);
        (!sw.pairs.is_empty()).then_some(sw)
    }

    fn build(b: &Block, th: &[f64], off: &[f64], g: &[f64], ordinary: bool) -> Self {
        let kb = b.k();
        let mut starts = vec![0usize; kb + 1];
        for &l in &b.labels {
            starts[l as usize + 1] += 1;
        }
        for i in 0..kb {
            starts[i + 1] += starts[i];
        }
        let mut fill = starts.clone();
        let mut items = vec![(0u32, 0.0f64); b.labels.len()];
        for ci in 0..b.ncls() {
            let (s, e) = b.span(ci);
            for j in s..e {
                let l = b.labels[j] as usize;
                items[fill[l]] = (ci as u32, b.aw[j]);
                fill[l] += 1;
            }
        }
        // a class may list a transcript more than once: one entry per
        // (member, class), with the weights summed
        let mut merged: Vec<(u32, f64)> = Vec::with_capacity(items.len());
        let mut mstarts = vec![0usize; kb + 1];
        for i in 0..kb {
            let first = merged.len();
            for &(ci, a) in &items[starts[i]..starts[i + 1]] {
                let n = merged.len();
                if n > first && merged[n - 1].0 == ci {
                    merged[n - 1].1 += a;
                } else {
                    merged.push((ci, a));
                }
            }
            mstarts[i + 1] = merged.len();
        }
        let mut sw = Self {
            triples: Vec::new(),
            cycles: Vec::new(),
            exchange: None,
            pairs: Vec::new(),
            starts: mstarts,
            items: merged,
        };
        let mut seen = std::collections::BTreeSet::new();
        let mut cand: Vec<(f64, usize)> = Vec::new();
        for i in 0..kb {
            if (ordinary && b.shape[i] > 1.) || (!ordinary && b.shape[i] >= 0.5) {
                continue;
            }
            // the `partners` most strongly coupled members (ties: lowest index)
            cand.clear();
            cand.extend(
                (0..kb)
                    .filter(|&j| {
                        j != i
                            && g[i * kb + j] > 0.0
                            && (!ordinary || Self::strong_pair(g, kb, i, j))
                    })
                    .map(|j| (g[i * kb + j], j)),
            );
            cand.sort_by(|x, y| y.0.total_cmp(&x.0).then(x.1.cmp(&y.1)));
            for &(_, j) in cand.iter().take(3) {
                if !seen.insert((i.min(j), i.max(j))) {
                    continue;
                }
                // ρ = Σ n A_cj / d_c over Σ n A_ci / d_c on the shared classes
                let (ci, cj) = (sw.classes(i), sw.classes(j));
                let (mut a, mut c, mut si, mut sj) = (0, 0, 0.0, 0.0);
                while a < ci.len() && c < cj.len() {
                    if ci[a].0 < cj[c].0 {
                        a += 1;
                    } else if ci[a].0 > cj[c].0 {
                        c += 1;
                    } else {
                        let k = ci[a].0 as usize;
                        let (s, e) = b.span(k);
                        let d: f64 = off[k]
                            + (s..e)
                                .map(|q| th[b.labels[q] as usize] * b.aw[q])
                                .sum::<f64>();
                        if d > 0.0 {
                            si += b.n[k] * ci[a].1 / d;
                            sj += b.n[k] * cj[c].1 / d;
                        }
                        a += 1;
                        c += 1;
                    }
                }
                if si > 0.0 && sj > 0.0 {
                    sw.pairs.push((i as u32, j as u32, sj / si, PairDraw::Beta));
                    if b.shape[j] < 1. || th[i].min(th[j]) < 1. {
                        continue;
                    }
                    // When the shared classes favour i but the unique
                    // observations favour j, holding their weighted sum
                    // fixed can make a transfer too costly in total rate.
                    // Keep the boundary power of i and span the raw total.
                    if sj < si {
                        sw.pairs.push((i as u32, j as u32, 1., PairDraw::Sparse));
                    }
                    // A unique count can pull the Beta proposal toward j
                    // even when the shared reads favour i. For strongly
                    // coupled pairs with appreciable fitted mass on both
                    // sides, add a uniform proposal across the same interval.
                    if g[i * kb + j].powi(2) >= 0.5 * g[i * kb + i] * g[j * kb + j] {
                        sw.pairs
                            .push((i as u32, j as u32, sj / si, PairDraw::Uniform));
                    }
                }
            }
        }
        sw
    }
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

/// `ln(1 + e^d)`.
#[inline]
fn softplus(d: f64) -> f64 {
    if d > 36.0 {
        d
    } else {
        d.exp().ln_1p()
    }
}

/// `ln` of a `Gamma(shape, 1)` draw, without underflow for small shapes:
/// `Gamma(s) = Gamma(s + 1) · U^{1/s}`.
#[inline]
fn ln_gamma_draw(shape: f64, rng: &mut Rng) -> f64 {
    if shape < 1.0 {
        let g: f64 = Gamma::new(shape + 1.0, 1.0)
            .expect("Gamma shape must be positive and finite")
            .sample(rng);
        let u: f64 = rand_distr::Open01.sample(rng);
        g.ln() + u.ln() / shape
    } else {
        Gamma::new(shape, 1.0)
            .expect("Gamma shape must be positive and finite")
            .sample(rng)
            .ln()
    }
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
    if kb > 1 {
        refresh_shares(st, b);
    }
    let tg = &mut st.tgt;
    for ci in 0..b.ncls() {
        let (s, e) = b.span(ci);
        let mut ins = 0.0;
        for j in s..e {
            ins += tg.theta[b.labels[j] as usize] * b.aw[j];
        }
        st.newd[ci] = tg.off[ci] + ins;
    }
}

/// One rejection attempt for the conditional density of a singleton.
/// At a fixed m, concavity of log(off + a*x) gives a tangent envelope
/// Gamma(shape, rate=1-sum n*a/(off+a*m)). Its normalising integral
/// is finite only for positive rate. Conditional on the other blocks the
/// rejection probability is independent of the incoming value, so a
/// conditional DA step on failure also leaves the target invariant.
fn tangent_draw(st: &mut BState, b: &Block, dall: &[f64]) -> bool {
    let m = st.tangent;
    let x = st.tgt.theta[0];
    let mut rate = 1.0;
    for ci in 0..b.ncls() {
        let (lo, hi) = b.span(ci);
        let a: f64 = b.aw[lo..hi].iter().sum();
        let off = (dall[b.cls[ci] as usize] - x * a).max(0.0);
        st.tgt.off[ci] = off;
        let q = a / (off + a * m);
        st.newd[ci] = q;
        rate -= b.n[ci] * q;
    }
    if !(rate > 0.0 && rate.is_finite()) {
        return false;
    }
    let y = ln_gamma_draw(b.shape[0], &mut st.rng).exp() / rate;
    if !(y > 0. && y.is_finite()) {
        return false;
    }
    let mut lr = 0.0;
    for (n, &q) in b.n.iter().zip(&st.newd) {
        let t = q * (y - m);
        lr += n * (t.ln_1p() - t);
    }
    let u: f64 = rand_distr::Open01.sample(&mut st.rng);
    if lr.is_finite() && u.ln() < lr {
        st.tgt.theta[0] = y;
        for ci in 0..b.ncls() {
            let (lo, hi) = b.span(ci);
            let a: f64 = b.aw[lo..hi].iter().sum();
            st.newd[ci] = st.tgt.off[ci] + a * y;
        }
        return true;
    }
    false
}

/// Given the other blocks, a singleton with n touching observations has
/// density Gamma(s,1) times a degree-n polynomial with nonnegative
/// coefficients. Multiply in each linear factor in the normalized Gamma
/// basis. Lifting the allocation by one multiplies its weight by s+j.
/// This gives an independent conditional draw with no trajectory or chain
/// autocorrelation at fixed offsets. Bound the quadratic work per update.
const EXACT_COUNT: usize = 8;

fn exact_scalar(st: &mut BState, b: &Block, dall: &[f64]) {
    let s = b.shape[0];
    let mut mass = [0.; EXACT_COUNT + 1];
    mass[0] = 1.;
    let mut degree = 0;
    for ci in 0..b.ncls() {
        let (lo, hi) = b.span(ci);
        let a: f64 = b.aw[lo..hi].iter().sum();
        let offset = (dall[b.cls[ci] as usize] - a * st.tgt.theta[0]).max(0.);
        st.tgt.off[ci] = offset;
        let scale = offset.max(a * (s + EXACT_COUNT as f64));
        if scale == 0. {
            continue;
        }
        let d = offset / scale;
        let w = a / scale;
        for _ in 0..b.n[ci] as usize {
            degree += 1;
            for j in (1..=degree).rev() {
                mass[j] = d * mass[j] + w * (s + (j - 1) as f64) * mass[j - 1];
            }
            mass[0] *= d;
        }
    }
    let u: f64 = rand_distr::Open01.sample(&mut st.rng);
    let mut cut = u * mass[..=degree].iter().sum::<f64>();
    let mut j = 0;
    while j < degree && cut >= mass[j] {
        cut -= mass[j];
        j += 1;
    }
    let x = gamma1(s + j as f64, &mut st.rng);
    st.tgt.theta[0] = x;
    for ci in 0..b.ncls() {
        let (lo, hi) = b.span(ci);
        st.newd[ci] = st.tgt.off[ci] + b.aw[lo..hi].iter().sum::<f64>() * x;
    }
}

/// A bounded rejection refresh at fixed total. Conditional on the
/// current offsets and total, failure is an identity step. The mixture
/// of identity and an exact conditional draw preserves that conditional.
fn refresh_shares(st: &mut BState, b: &Block) -> bool {
    let tg = &mut st.tgt;
    let Some(split) = &st.split else {
        return false;
    };
    let total = tg.theta.iter().sum();
    let mut proposal = vec![0.; b.k()];
    if !split.draw(&mut proposal, total, &tg.off, &mut st.rng, None, 8) {
        return false;
    }
    tg.theta = proposal;
    true
}

/// Spend more transitions on sparse blocks dominated by several
/// weakly identified members. At the initial fit, t estimates complete
/// information in log coordinates and G_ii the conditional information.
/// This is a work heuristic, not a convergence test. Never inspect a
/// chain state to decide how long to run a retained update.
fn sparse_steps(shape: &[f64], th: &[f64], diag: &[f64]) -> usize {
    let mut active = 0;
    let mut mass = 0.;
    for ((&s, &t), &g) in shape.iter().zip(th).zip(diag) {
        if s < 0.5 && t >= 2. * MIX_THR && g < (1. - EASY_LAMBDA) * t {
            active += 1;
            mass += t;
        }
    }
    if active < 6 || 3. * mass < 2. * th.iter().sum::<f64>() {
        1
    } else if shape.iter().any(|&s| s < 0.1) {
        6
    } else {
        2
    }
}

fn update_block(st: &mut BState, b: &Block, dall: &[f64], warm: bool, single: bool) {
    if st.kernel == Kernel::Gibbs {
        if st.scalar {
            exact_scalar(st, b, dall);
        } else if st.tangent == 0.0 || !tangent_draw(st, b, dall) {
            da_block_update(st, b, dall, single);
        }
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
    // The other blocks and therefore this conditional stay fixed. Only
    // NUTS runs inside this loop. Split moves and allocation refreshes
    // still run on their original outer sweep schedule.
    for _ in 0..st.steps {
        let (a, depth) = st.nuts.transition(tg, &mut st.pt, &mut st.rng);
        if warm {
            // Sparse blocks cap the step size at one throughout.
            let proposal = st.da.update(a);
            st.nuts.eps = if st.low {
                proposal.min(st.eps_max)
            } else {
                proposal
            };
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
    }
    tg.set_theta(&st.pt.z);
    if !single && !st.low && b.k() > 1 && refresh_shares(st, b) {
        st.tgt.z_of_theta(&st.tgt.theta, &mut st.pt.z);
        st.fresh = false;
    }
    if !single || st.swaps.is_some() {
        update_splits(st, b, warm);
        // Sparse blocks immediately refresh from log Gamma draws.
        // Ordinary blocks need the post-split state for the next
        // transition even on sweeps without a global refresh.
        if !st.low && st.swaps.is_some() {
            st.tgt.z_of_theta(&st.tgt.theta, &mut st.pt.z);
        }
    }
}

/// Rebuild class sums, then maintain them across split proposals.
/// Split moves invalidate the cached gradient, including in an isolated
/// block. The caller restores coordinates before the next trajectory.
fn update_splits(st: &mut BState, b: &Block, warm: bool) {
    let tg = &mut st.tgt;
    {
        for ci in 0..b.ncls() {
            let (s, e) = b.span(ci);
            let mut ins = 0.0;
            for j in s..e {
                ins += tg.theta[b.labels[j] as usize] * b.aw[j];
            }
            st.newd[ci] = tg.off[ci] + ins;
        }
    }
    if let Some(sw) = &st.swaps {
        st.fresh = false;
        for &(i, j, rho, draw) in &sw.pairs {
            let (i, j) = (i as usize, j as usize);
            let (ti, tj) = (tg.theta[i], tg.theta[j]);
            if !(ti.is_finite() && tj.is_finite()) {
                continue;
            }
            let pool = ti + rho * tj;
            if !(pool > 0.0 && pool.is_finite()) {
                continue;
            }
            let (ni, nj, power) = if draw != PairDraw::Beta {
                let u: f64 = rand_distr::Open01.sample(&mut st.rng);
                let f = if draw == PairDraw::Sparse {
                    u.powf(b.shape[i].recip())
                } else {
                    u
                };
                let ni = pool * f;
                let nj = (pool / rho) * (1. - f);
                if !(ni > 0. && nj > 0.) {
                    continue;
                }
                let mut lp = (b.shape[j] - 1.) * (nj.ln() - tj.ln());
                if draw == PairDraw::Uniform {
                    lp += (b.shape[i] - 1.) * (ni.ln() - ti.ln());
                }
                (ni, nj, lp)
            } else {
                // Beta(shape_i, shape_j) cancels both prior powers.
                let (l1, l2) = (
                    ln_gamma_draw(b.shape[i], &mut st.rng),
                    ln_gamma_draw(b.shape[j], &mut st.rng),
                );
                let lni = pool.ln() - softplus(l2 - l1);
                let lnj = (pool / rho).ln() - softplus(l1 - l2);
                (lni.exp(), lnj.exp(), 0.)
            };
            let (di, dj) = (ni - ti, nj - tj);
            let mut lr = -di - dj + power;
            // merge the two members' class lists (each ascending in block
            // class, one entry per class: `Swaps::new` sums a member listed
            // twice in a class)
            let (ci, cj) = (sw.classes(i), sw.classes(j));
            let (mut a, mut c) = (0, 0);
            st.swap_buf.clear();
            while a < ci.len() || c < cj.len() {
                let ka = ci.get(a).map_or(u32::MAX, |v| v.0);
                let kc = cj.get(c).map_or(u32::MAX, |v| v.0);
                let k = ka.min(kc);
                let mut delta = 0.0;
                if ka == k {
                    delta += ci[a].1 * di;
                    a += 1;
                }
                if kc == k {
                    delta += cj[c].1 * dj;
                    c += 1;
                }
                let d0 = st.newd[k as usize];
                // Recover digits lost to cancellation in a nearly complete transfer.
                let d1 = if d0 + delta < 1e-8 * d0 {
                    let (lo, hi) = b.span(k as usize);
                    tg.off[k as usize]
                        + (lo..hi)
                            .map(|h| {
                                let l = b.labels[h] as usize;
                                let x = if l == i {
                                    ni
                                } else if l == j {
                                    nj
                                } else {
                                    tg.theta[l]
                                };
                                x * b.aw[h]
                            })
                            .sum::<f64>()
                } else {
                    d0 + delta
                };
                if !(d0 > 0.0 && d1 > 0.0) {
                    lr = f64::NEG_INFINITY;
                    break;
                }
                lr += b.n[k as usize] * (d1 / d0).ln();
                st.swap_buf.push((k, d1));
            }
            st.swap_tried += !warm as u64;
            let u: f64 = rand_distr::Open01.sample(&mut st.rng);
            if lr.is_finite() && u.ln() < lr {
                tg.theta[i] = ni;
                tg.theta[j] = nj;
                for &(k, d1) in &st.swap_buf {
                    st.newd[k as usize] = d1;
                }
                st.swap_acc += !warm as u64;
            }
        }
        for tri in &sw.triples {
            for _ in 0..TRIPLE_REPEATS {
                tri.apply::<false>(
                    &mut tg.theta,
                    b,
                    &tg.off,
                    &mut st.newd,
                    &mut st.swap_buf,
                    &mut st.rng,
                );
                tri.apply::<true>(
                    &mut tg.theta,
                    b,
                    &tg.off,
                    &mut st.newd,
                    &mut st.swap_buf,
                    &mut st.rng,
                );
            }
        }
        for cycle in &sw.cycles {
            cycle.apply(
                &mut tg.theta,
                b,
                &tg.off,
                &mut st.newd,
                &mut st.swap_buf,
                &mut st.rng,
            );
        }
        if let Some(ex) = &sw.exchange {
            let accepted = ex.apply(
                &mut tg.theta,
                b,
                &tg.off,
                &mut st.newd,
                &mut st.swap_buf,
                &mut st.rng,
            );
            if !warm {
                st.exchange_acc += accepted;
            }
        }
    }
}

/// One global data-augmentation Gibbs sweep over the whole component
/// (allocate | ν, then ν | allocation), in fixed blocks of classes and
/// transcripts that each draw from their own stream seeded from (component,
/// sweep, block).
///
/// Sparse components hand the next transition the log of the Gamma
/// draw, avoiding an artificial lower bound in the compressed coordinates.
fn global_da_sweep(
    c: &Comp,
    theta: &mut [f64],
    seed: u64,
    sweep: u64,
    ln_theta: Option<&mut [f64]>,
) {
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
    match ln_theta {
        None => theta
            .par_chunks_mut(DA_TXP_BLOCK)
            .enumerate()
            .for_each(|(bi, ch)| {
                let mut rng = block_rng(seed, sweep, 2 * bi as u64);
                for (t, v) in ch.iter_mut().enumerate() {
                    let i = bi * DA_TXP_BLOCK + t;
                    *v = gamma1(c.shape[i] + al[i], &mut rng);
                }
            }),
        Some(ln) => theta
            .par_chunks_mut(DA_TXP_BLOCK)
            .zip(ln.par_chunks_mut(DA_TXP_BLOCK))
            .enumerate()
            .for_each(|(bi, (ch, lch))| {
                let mut rng = block_rng(seed, sweep, 2 * bi as u64);
                for (t, (v, l)) in ch.iter_mut().zip(lch.iter_mut()).enumerate() {
                    let i = bi * DA_TXP_BLOCK + t;
                    let sh = c.shape[i] + al[i];
                    if sh < 1.0 {
                        *l = ln_gamma_draw(sh, &mut rng);
                        *v = l.exp();
                    } else {
                        *v = gamma1(sh, &mut rng);
                        *l = v.ln();
                    }
                }
            }),
    }
}

/// Draw `draws` samples of component `c` (row-major `draws × k`), recording
/// one every `thin` sweeps after `warmup` adaptation sweeps. `seed` is the
/// component's seed; every stream used here derives from it.
pub(crate) fn run_component(
    c: &Comp,
    seed: u64,
    draws: usize,
    thin: usize,
    warmup: usize,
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
    let low_comp = c.shape.iter().any(|&s| s < 0.5);
    // Sparse splits rely on a full refresh every sweep, including warmup.
    // Ordinary splits restore coordinates immediately in update_block.
    let da_period = if low_comp { 1 } else { GIBBS_EVERY };
    let mut ln_theta = low_comp.then(|| vec![0.0; c.k()]);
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
            #[cfg(test)]
            let force = FORCE_KERNEL.load(std::sync::atomic::Ordering::SeqCst) != 0;
            #[cfg(not(test))]
            let force = false;
            let scalar = !force
                && kb == 1
                && !single
                && b.ncls() <= EXACT_COUNT
                && b.n.iter().sum::<f64>() <= EXACT_COUNT as f64;
            let g = block_precision(b, &th, &off);
            let gdiag: Vec<f64> = (0..kb).map(|i| g[i * kb + i]).collect();
            // the missing-information fraction of a singleton's
            // data-augmentation update: 1 − G / (shape + expected allocation)
            let easy = scalar
                || (kb == 1 && !single && {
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
                });
            // In the direction scaling all members together, the sum
            // of G is the observed information and sum(th) approximates
            // complete information at the fit. Apply the singleton test
            // to that total only when shares can be sampled directly.
            let split = if !force && !single && kb > 1 {
                super::simplex::Simplex::new(&b.shape, &b.starts, &b.labels, &b.aw, &b.n)
                    .map(Box::new)
            } else {
                None
            };
            let easy = easy
                || (!single
                    && kb > 1
                    && g.iter().sum::<f64>() > (1. - EASY_LAMBDA) * th.iter().sum::<f64>()
                    && split.as_ref().is_some_and(|s| s.efficient));
            let low = b.shape.iter().any(|&sh| sh < 0.5);
            // The likelihood curvature on one Gamma scale m/s is (G_ii-s)/s².
            let sh = b.shape[0];
            let tangent = if !force
                && !scalar
                && kb == 1
                && !single
                && ((!easy && low) || (!low && sh <= 2.))
                && gdiag[0] <= sh + sh * sh
            {
                th[0]
            } else {
                0.0
            };
            let high = kb > 1 && th.iter().any(|&t| t > MIX_THR * MIX_THR);
            // Exact alias collapse adds shapes. Even under a small flat
            // prior a block can now need ordinary transfers, e.g. four
            // identical columns at 0.15 give one rate of shape 0.6.
            let mut swaps = if !low && !force && !easy && high {
                Swaps::ordinary(b, &th, &off, &g, single)
            } else {
                None
            };
            // Above this scale the ordinary softplus becomes essentially
            // linear in the major member while weak partners sit in its
            // log tail. Use the log/linear compressed map. Its metric is set
            // below: dense unless the block has a weakly anchored pair.
            let compressed = !force && (low || (high && (!single || swaps.is_some())));
            let (kernel, metric, map) = if !force && low && (easy || tangent > 0.) {
                (Kernel::Gibbs, Metric::Diag(Vec::new()), Vec::new())
            } else if !force && low {
                let (map, sc) = safe_coordinates(b, &th, &off);
                swaps = Swaps::new(b, &th, &off, &g);
                if kb >= 3 {
                    if let Some(sw) = swaps.as_mut() {
                        sw.triples = Triplet::discover(b, &th, &g, sw);
                        sw.cycles = Cycle::discover(b, &th, &g, sw);
                        sw.exchange = faces::Exchange::discover(b, &th, &g, sw).map(Box::new);
                    }
                }
                (Kernel::NutsDiag, Metric::Diag(sc), map)
            } else if !easy && compressed {
                let (map, sc) = safe_coordinates(b, &th, &off);
                // Well-identified coupled blocks keep the correlations of
                // the Laplace precision: express it in the compressed
                // coordinates (`J G J`, `J = d ln ν / dw` at the fit). A
                // block with a weakly anchored pair uses the local diagonal
                // scales, because a dense metric frozen at the joint fit is
                // optimistic in the weak direction and diverges there.
                let dense = if swaps.is_none() {
                    let jac: Vec<f64> = map.iter().map(|m| m.dln_theta(0.0)).collect();
                    let mut gw = g;
                    for i in 0..kb {
                        for j in 0..kb {
                            gw[i * kb + j] *= jac[i] * jac[j];
                        }
                    }
                    (jac.iter().all(|v| v.is_finite() && *v > 0.0) && cholesky(&mut gw, kb))
                        .then_some(gw)
                } else {
                    None
                };
                match dense {
                    Some(l) => (Kernel::Nuts, Metric::Dense(l), map),
                    None => (Kernel::NutsDiag, Metric::Diag(sc), map),
                }
            } else {
                let (kernel, metric) = choose_kernel(easy || tangent > 0., g, &gdiag);
                let map: Vec<Sp> = if kernel == Kernel::Gibbs {
                    Vec::new()
                } else {
                    th.iter()
                        .zip(&b.shape)
                        .map(|(&t, &sh)| Sp::new(t, MIX_THR.max(SPK * t.sqrt()), sh.min(1.0)))
                        .collect()
                };
                (kernel, metric, map)
            };
            let mut rng = block_rng(seed, 0, bi as u64);
            let mut tgt = if kernel == Kernel::Gibbs {
                Target::conditional(b, off)
            } else {
                Target::new(b, map, metric, off)
            };
            let z: Vec<f64> = if kernel == Kernel::Gibbs {
                // start at the mode; the first update draws from its conditional
                Vec::new()
            } else {
                // a draw from the whitened Laplace approximation
                (0..kb).map(|_| norm(&mut rng)).collect()
            };
            if kernel == Kernel::Gibbs {
                tgt.theta.copy_from_slice(&th);
            } else {
                tgt.set_theta(&z);
            }
            BState {
                tgt,
                pt: Pt::new(z),
                nuts: Nuts::new(EPS0, MAX_DEPTH),
                da: DualAvg::new(EPS0, DELTA),
                rng,
                newd: vec![0.0; b.ncls()],
                fresh: false,
                eps_max: if low { 1.0 } else { f64::INFINITY },
                low,
                swaps: if kernel == Kernel::Gibbs { None } else { swaps },
                swap_buf: Vec::new(),
                swap_tried: 0,
                swap_acc: 0,
                exchange_acc: 0,
                tangent,
                steps: if !force && low && kernel != Kernel::Gibbs {
                    sparse_steps(&b.shape, &th, &gdiag)
                } else {
                    1
                },
                scalar,
                compressed,
                split,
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
            if low_comp || (gibbs_every && nsweep.is_multiple_of(da_period)) {
                global_da_sweep(c, theta, seed, nsweep as u64, ln_theta.as_deref_mut());
                let th: &[f64] = theta;
                let lth: Option<&[f64]> = ln_theta.as_deref();
                states
                    .par_iter_mut()
                    .zip(blocks.par_iter())
                    .for_each(|(st, b)| {
                        for (t, &i) in b.parent.iter().enumerate() {
                            st.tgt.theta[t] = th[i as usize];
                        }
                        match lth {
                            // a small-prior block takes its coordinates
                            // from the logs
                            Some(l) if st.low && st.kernel != Kernel::Gibbs => {
                                for (t, &i) in b.parent.iter().enumerate() {
                                    st.tgt.z_of_ln_at(t, l[i as usize], &mut st.pt.z);
                                }
                            }
                            // A Gibbs block uses theta directly until its next refresh.
                            _ if st.kernel == Kernel::Gibbs => {}
                            _ => {
                                st.tgt.z_of_theta(&st.tgt.theta, &mut st.pt.z);
                            }
                        }
                        st.fresh = false;
                    });
                class_denoms_into(c, theta, dall);
            }
        };
    for _ in 0..warmup {
        sweep(true, &mut states, &mut theta, &mut dall);
    }
    for st in states.iter_mut() {
        if warmup > 0 {
            st.nuts.eps = st.da.final_eps().min(st.eps_max);
        }
    }
    let mut out = vec![0.0; draws * k];
    for d in 0..draws {
        for _ in 0..thin.max(1) {
            sweep(false, &mut states, &mut theta, &mut dall);
        }
        out[d * k..(d + 1) * k].copy_from_slice(&theta);
    }

    stats.warmup = warmup;
    if gibbs_every {
        stats.global_da_sweeps +=
            ((warmup + draws * thin.max(1)) / da_period - warmup / da_period) as u64;
    }
    stats.blocks += blocks.len() as u64;
    for st in &states {
        let compressed = st.compressed;
        stats.compressed_blocks += (compressed && st.kernel != Kernel::Gibbs) as u64;
        stats.max_block_divergences = stats.max_block_divergences.max(st.divergences);
        stats.exact_scalar_blocks += st.scalar as u64;
        if st.steps > 1 {
            stats.repeated_blocks += 1;
            stats.extra_transitions += st.transitions - st.transitions / st.steps as u64;
        }
        stats.tangent_blocks += (st.tangent > 0.) as u64;
        stats.pair_proposals += st.swap_tried;
        stats.pair_acceptances += st.swap_acc;
        stats.exchange_acceptances += st.exchange_acc;
        if let Some(sw) = &st.swaps {
            stats.triplet_proposals +=
                (2 * TRIPLE_REPEATS * sw.triples.len() * draws * thin.max(1)) as u64;
            stats.quartet_proposals += (sw.cycles.len() * draws * thin.max(1)) as u64;
            if sw.exchange.is_some() {
                stats.exchange_proposals += (faces::ATTEMPTS * draws * thin.max(1)) as u64;
            }
        }
        match st.kernel {
            Kernel::Nuts => stats.nuts_blocks += 1,
            Kernel::NutsDiag => {
                stats.nuts_blocks += 1;
                // Count only failed dense attempts. The sparse and weak-pair
                // paths deliberately use diagonal scales.
                stats.diag_metric_blocks +=
                    u64::from(!compressed || (!st.low && st.swaps.is_none()));
            }
            Kernel::Gibbs => stats.gibbs_blocks += 1,
        }
        stats.transitions += st.transitions;
        stats.divergences += st.divergences;
        stats.max_depth_hits += st.max_depth_hits;
        stats.max_block_depth_hits = stats.max_block_depth_hits.max(st.max_depth_hits);
        stats.tree_depth_sum += st.depth_sum;
        stats.leapfrog_steps += st.leapfrogs;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture<'a>(b: &'a Block, th: &[f64], off: Vec<f64>) -> BState<'a> {
        let (map, sc) = safe_coordinates(b, th, &off);
        let swaps = Swaps::new(b, th, &off, &block_precision(b, th, &off));
        let mut tgt = Target::new(b, map, Metric::Diag(sc), off);
        tgt.theta.copy_from_slice(th);
        BState {
            tgt,
            pt: Pt::new(vec![0.; b.k()]),
            nuts: Nuts::new(EPS0, MAX_DEPTH),
            da: DualAvg::new(EPS0, DELTA),
            rng: block_rng(2149711, 34, 12),
            newd: vec![0.; b.ncls()],
            fresh: false,
            eps_max: 1.,
            low: true,
            steps: 1,
            scalar: false,
            compressed: true,
            split: None,
            swaps,
            swap_buf: Vec::new(),
            swap_tried: 0,
            swap_acc: 0,
            exchange_acc: 0,
            tangent: 3.,
            kernel: Kernel::Gibbs,
            transitions: 0,
            divergences: 0,
            max_depth_hits: 0,
            depth_sum: 0,
            leapfrogs: 0,
        }
    }

    #[test]
    fn fixed_total_sparse_split_matches_integrated_pair() {
        // Member 2 in the other block contributes 4. With total 30,
        // expanding (f + rho(1-f))^15 gives a mixture of Betas.
        // The negative control omits the external mass in the update.
        let weight = 0.29623496248;
        let rho = (30. * weight + 4.) / 34.;
        for (s, broken) in [(0.05, false), (0.15, false), (0.05, true)] {
            let c = Comp {
                shape: vec![s, 15. + s, 1.],
                starts: vec![0, 3],
                labels: vec![0, 1, 2],
                aw: vec![1., weight, 4.],
                n: vec![15.],
            };
            let b = &build_blocks(&c, &[vec![0, 1], vec![2]])[0];
            let mut st = fixture(b, &[9., 21.], vec![if broken { 0. } else { 4. }]);
            let pairs = &mut st.swaps.as_mut().unwrap().pairs;
            pairs.retain(|p| p.3 == PairDraw::Sparse);
            assert_eq!(pairs.len(), 1);
            let (mut w, mut z, mut m, mut m2) = (1., 0., 0., 0.);
            let t = 30. + 2. * s;
            for k in 0..=15 {
                let h = k as f64;
                z += w;
                m += w * (s + h) / t;
                m2 += w * (s + h) * (s + h + 1.) / (t * (t + 1.));
                w *= (15. - h) * (s + h) / ((h + 1.) * rho * (29. + s - h));
            }
            let (mut first, mut second) = (0., 0.);
            const N: usize = 120000;
            for _ in 0..N {
                update_splits(&mut st, b, false);
                let x = st.tgt.theta[0] / 30.;
                first += x;
                second += x * x;
            }
            assert!((st.tgt.theta.iter().sum::<f64>() - 30.).abs() < 1e-8);
            let error = (first / N as f64 - m / z).abs();
            if broken {
                assert!(error > 0.05);
                continue;
            }
            assert!(error < 0.009);
            assert!((second / N as f64 - m2 / z).abs() < 0.005);
        }
    }

    #[test]
    fn uniform_and_beta_splits_preserve_conditional_moments() {
        // The shared row is constant on the interval. Each Beta draw
        // resets the split to stationarity before the uniform proposal.
        for s in [0.05, 0.15] {
            let c = Comp {
                shape: vec![s, 2. + s],
                starts: vec![0, 2],
                labels: vec![0, 1],
                aw: vec![1.; 2],
                n: vec![3200.],
            };
            let b = &build_blocks(&c, &[vec![0, 1]])[0];
            let mut st = fixture(b, &[2000., 1200.], vec![0.]);
            let (mut m, mut v) = (0., 0.);
            const N: usize = 60000;
            for _ in 0..N {
                update_splits(&mut st, b, false);
                let x = st.tgt.theta[0] / 3200.;
                m += x;
                v += x * x;
            }
            assert!((st.newd[0] - 3200.).abs() < 1e-6);
            let total = 2. + 2. * s;
            assert!((m / N as f64 - s / total).abs() < 0.003);
            assert!((v / N as f64 - s * (1. + s) / (total * (1. + total))).abs() < 0.002);
            assert_eq!(st.swap_tried, 2 * N as u64);
            assert!(st.swap_acc > N as u64);
        }
    }

    #[test]
    fn split_proposals_move_across_both_totals() {
        // A small tilt toward the sparse member competes with 25
        // unique counts for its partner. From the interior measure
        // mobility of one split update, resetting between trials.
        let c = Comp {
            shape: vec![0.05, 25.05],
            starts: vec![0, 2],
            labels: vec![0, 1],
            aw: vec![1.00045, 1.],
            n: vec![100000.],
        };
        let b = &build_blocks(&c, &[vec![0, 1]])[0];
        let start = [45000., 55000.];
        let mut st = fixture(b, &start, vec![0.]);
        let (mut jumps, mut shifts) = (0, 0);
        for _ in 0..10000 {
            st.tgt.theta.copy_from_slice(&start);
            update_splits(&mut st, b, false);
            let dx = st.tgt.theta[0] - start[0];
            let dy = st.tgt.theta[1] - start[1];
            // A uniform weighted split can reach distant interior points.
            jumps += usize::from(dx.abs() > 5000.);
            // Only a split preserving the raw total can change this row.
            shifts += usize::from((1.00045 * dx + dy).abs() > 0.1);
        }
        assert!(jumps > 1000, "large jumps {jumps}");
        assert!(shifts > 100, "weighted total changes {shifts}");
    }

    #[test]
    fn conditional_singleton_mixture_with_changing_offsets() {
        // The density is Gamma(s,1) times (x+d)^2 (2x+1). Alternate
        // offsets to catch reuse of the previous conditional. Include
        // a repeated label and a row with zero outside contribution.
        let c = Comp {
            shape: vec![0.5; 2],
            starts: vec![0, 3, 5],
            labels: vec![0, 0, 1, 0, 1],
            aw: vec![0.25, 0.75, 1., 2., 1.],
            n: vec![2., 1.],
        };
        let b = &build_blocks(&c, &[vec![0], vec![1]])[0];
        let mut st = fixture(b, &[1.], vec![0.; 2]);
        st.scalar = true;
        st.kernel = Kernel::Gibbs;
        let mut sums = [0.; 2];
        let s = b.shape[0];
        for _ in 0..60000 {
            for (i, d) in [0., 4.].into_iter().enumerate() {
                let old = st.tgt.theta[0];
                update_block(&mut st, b, &[old + d, 2. * old + 1.], false, false);
                let x = st.tgt.theta[0];
                for (ci, &id) in b.cls.iter().enumerate() {
                    let y = if id == 0 { x + d } else { 2. * x + 1. };
                    assert!((st.newd[ci] - y).abs() < 1e-12);
                }
                sums[i] += x;
            }
        }
        for (i, d) in [0., 4.].into_iter().enumerate() {
            let w = [
                d * d,
                (2. * d + 2. * d * d) * s,
                (1. + 4. * d) * s * (s + 1.),
                2. * s * (s + 1.) * (s + 2.),
            ];
            let mean = s + (w[1] + 2. * w[2] + 3. * w[3]) / w.iter().sum::<f64>();
            assert!((sums[i] / 60000. - mean).abs() < 0.035);
        }
    }

    #[test]
    fn tangent_and_fallback_match_conditional_gamma_mixture() {
        // Conditional on x1=1, the row contributes (x0+4)^3.
        let c = Comp {
            shape: vec![0.05; 2],
            starts: vec![0, 3],
            labels: vec![0, 0, 1],
            aw: vec![0.3, 0.7, 4.],
            n: vec![3.],
        };
        let b = &build_blocks(&c, &[vec![0], vec![1]])[0];
        let s = 0.05;
        let w = [64., 48. * s, 12. * s * (s + 1.), s * (s + 1.) * (s + 2.)];
        let mean = s + (w[1] + 2. * w[2] + 3. * w[3]) / w.iter().sum::<f64>();
        for broken in [false, true] {
            let mut st = fixture(b, &[1.], vec![4.]);
            let mut total = 0.;
            let mut accepted = 0;
            for _ in 0..100000 {
                // Negative control gives the outside label only 1/4 its weight.
                let d = [st.tgt.theta[0] + if broken { 1. } else { 4. }];
                if tangent_draw(&mut st, b, &d) {
                    accepted += 1;
                } else {
                    da_block_update(&mut st, b, &d, false);
                }
                total += st.tgt.theta[0];
            }
            assert!((1000..99999).contains(&accepted));
            let error = (total / 100000. - mean).abs();
            if broken {
                assert!(error > 0.1);
            } else {
                assert!(error < 0.01);
            }
        }
    }

    #[test]
    fn grouped_split_with_fixed_outside_mass() {
        // x0=x1 on this line, so the two rows are invariant and the
        // conditional mean fraction is 2/3. Removing one power from
        // the proposal would give 1/2.
        let c = Comp {
            shape: vec![0.05; 4],
            starts: vec![0, 4, 7],
            labels: vec![0, 0, 2, 3, 1, 2, 3],
            aw: vec![0.3, 0.7, 0.5, 1., 1., 0.5, 1.],
            n: vec![1000., 1000.],
        };
        let b = build_blocks(&c, &[vec![0, 1, 2], vec![3]]).remove(0);
        let mut st = fixture(&b, &[600.; 3], vec![1.; 2]);
        let g = block_precision(&b, &st.tgt.theta, &st.tgt.off);
        let sw = st.swaps.as_mut().unwrap();
        sw.pairs.clear();
        sw.triples = Triplet::discover(&b, &st.tgt.theta, &g, sw);
        assert_eq!(sw.triples.len(), 1);
        st.newd.fill(901.);
        let mut f = 0.;
        for _ in 0..20000 {
            sw.triples[0].apply::<false>(
                &mut st.tgt.theta,
                &b,
                &st.tgt.off,
                &mut st.newd,
                &mut st.swap_buf,
                &mut st.rng,
            );
            assert!((st.tgt.theta.iter().sum::<f64>() - 1800.).abs() < 1e-6);
            f += st.tgt.theta[2] / 1800.;
        }
        assert!((f / 20000. - 1. / 3.).abs() < 0.015);
    }

    #[test]
    fn three_member_ambiguity_with_outside_block() {
        // On the simplex of sum 1800, t has a Beta(0.1,0.05) prior,
        // tilted by [1-(900/901)^2 t² (2u-1)²]^1000, u~Beta(0.05,0.05).
        // Quadrature gives E[t] ~ 0.01114. Suppressing the likelihood
        // ratio (zero row powers) instead gives 2/3.
        for broken in [false, true] {
            let c = Comp {
                shape: vec![0.05; 4],
                starts: vec![0, 4, 7],
                labels: vec![0, 0, 2, 3, 1, 2, 3],
                aw: vec![0.3, 0.7, 0.5, 1., 1., 0.5, 1.],
                n: vec![1000., 1000.],
            };
            let mut b = build_blocks(&c, &[vec![0, 1, 2], vec![3]]).remove(0);
            let g = block_precision(&b, &[600.; 3], &[1.; 2]);
            let mut sw = Swaps::new(&b, &[600.; 3], &[1.; 2], &g).unwrap();
            if broken {
                b.n.fill(0.);
            }
            let mut st = fixture(&b, &[600.; 3], vec![1.; 2]);
            sw.pairs.clear();
            sw.triples = Triplet::discover(&b, &st.tgt.theta, &g, &sw);
            assert_eq!(sw.triples.len(), 1);
            st.swaps = Some(sw);
            let mut f = 0.;
            for _ in 0..10000 {
                update_splits(&mut st, &b, false);
                f += (st.tgt.theta[0] + st.tgt.theta[1]) / 1800.;
            }
            assert!((f / 10000. - if broken { 2. / 3. } else { 0.01114 }).abs() < 0.015);
        }
    }

    #[test]
    fn pair_matches_conditional_quadrature() {
        // Hold P=x0+0.8*x1=2 and outside x2=1 fixed. The first row
        // cancels on this line. The second must stay in the MH ratio.
        let mut mo = [0.; 3];
        for i in 0..10000 {
            let u = (i as f64 + 0.5) / 10000.;
            let h = 0.5 * u.powi(20);
            for (f, g) in [(h, 1. - h), (1. - h, h)] {
                let w = (-2. * f - 2.5 * g).exp()
                    * (1. + 2. * f).powi(3)
                    * (f * g).powf(-0.95)
                    * u.powi(19);
                mo[0] += w;
                mo[1] += w * f;
                mo[2] += w * f * f;
            }
        }
        for broken in [false, true] {
            let c = Comp {
                shape: vec![0.05; 3],
                starts: vec![0, 4, 6],
                labels: vec![0, 0, 1, 2, 0, 2],
                aw: vec![0.3, 0.7, 0.8, 1., 1., 1.],
                n: vec![2., if broken { 0. } else { 3. }],
            };
            let b = &build_blocks(&c, &[vec![0, 1], vec![2]])[0];
            let mut st = fixture(b, &[0.4, 2.], vec![1.; 2]);
            assert!((st.swaps.as_ref().unwrap().pairs[0].2 - 0.8).abs() < 1e-12);
            let mut mean = [0.; 2];
            for _ in 0..100000 {
                update_splits(&mut st, b, false);
                let x = &st.tgt.theta;
                assert!((x[0] + 0.8 * x[1] - 2.).abs() < 1e-8);
                mean[0] += x[0] / 2.;
                mean[1] += (x[0] / 2.).powi(2);
            }
            for j in 0..2 {
                let err = (mean[j] / 100000. - mo[j + 1] / mo[0]).abs();
                if broken {
                    assert!(err > 0.1);
                } else {
                    assert!(err < 0.01);
                }
            }
        }
    }

    #[test]
    fn joint_cycle_with_offsets_and_a_repeated_label() {
        // Transcript 4 lives in the other block and is held fixed at one.
        let c = Comp {
            shape: vec![0.05; 5],
            n: vec![100., 4., 4., 4., 4., 3.],
            starts: vec![0, 4, 7, 10, 13, 15, 19],
            labels: vec![0, 1, 2, 3, 0, 2, 4, 0, 3, 4, 1, 2, 4, 1, 3, 0, 0, 1, 4],
            aw: vec![
                1., 1., 1., 1., 1., 1., 1., 1., 1., 0.5, 1., 1., 1., 1., 1., 0.1, 0.2, 0.15, 100.,
            ],
        };
        let b = build_blocks(&c, &[vec![0, 1, 2, 3], vec![4]]).remove(0);
        let off = b
            .cls
            .iter()
            .map(|&i| [0., 1., 0.5, 1., 0., 100.][i as usize])
            .collect::<Vec<_>>();
        let mut x = [10., 14., 10., 12.];
        let mut buf = Vec::new();
        let denoms = |z: &[f64]| {
            (0..b.ncls())
                .map(|r| {
                    let (s, e) = b.span(r);
                    off[r]
                        + (s..e)
                            .map(|j| b.aw[j] * z[b.labels[j] as usize])
                            .sum::<f64>()
                })
                .collect::<Vec<_>>()
        };
        let g = block_precision(&b, &x, &off);
        let sw = Swaps::new(&b, &x, &off, &g).unwrap();
        let cycles = Cycle::discover(&b, &x, &g, &sw);
        assert_eq!(cycles.len(), 1);
        let check = &cycles[0];
        // This fixture produces non-unit slopes. Derive the two endpoints
        // independently of the proposal code and integrate along the line.
        let mut v = [0.0; 4];
        for (i, d) in check.ids.into_iter().zip(check.dir) {
            v[i] = d;
        }
        assert!(v.iter().any(|d| (d.abs() - 1.).abs() > 1.0e-7));
        let (mut left, mut right) = (f64::NEG_INFINITY, f64::INFINITY);
        for i in 0..4 {
            if v[i] > 0. {
                left = left.max(-x[i] / v[i]);
            } else {
                right = right.min(-x[i] / v[i]);
            }
        }
        let base = x;
        let mut den = denoms(&x);
        let mut rng = block_rng(2149722, 34, 12);
        // Parameterise each half by h = u^20/2, so the singular
        // power of the member that vanishes at that end cancels the Jacobian.
        let mut mo = [0.; 3];
        for i in 0..10000 {
            let u = (i as f64 + 0.5) / 10000.;
            let h = 0.5 * u.powi(20);
            for (end, other) in [(left, right), (right, left)] {
                let mut z = base;
                for k in 0..4 {
                    let edge = if -base[k] / v[k] == end {
                        0.
                    } else {
                        base[k] + end * v[k]
                    };
                    z[k] = edge + h * (other - end) * v[k];
                }
                let w = z.iter().map(|v| v.powf(-0.95)).product::<f64>()
                    * denoms(&z)
                        .iter()
                        .zip(&b.n)
                        .map(|(d, n)| d.powf(*n))
                        .product::<f64>()
                    * u.powi(19);
                let f = (end + h * (other - end) - left) / (right - left);
                for (a, b) in mo.iter_mut().zip([1., f, f * f]) {
                    *a += b * w;
                }
            }
        }
        // Negative control uses a wrong prior power on the positive limiter.
        let mut bad = build_blocks(&c, &[vec![0, 1, 2, 3], vec![4]]).remove(0);
        let p = (0..4)
            .find(|&k| v[k] > 0. && -base[k] / v[k] == left)
            .unwrap();
        bad.shape[p] = 2.;
        let mut z = base;
        let mut dz = den.clone();
        let mut bad_mean = 0.;
        for _ in 0..60000 {
            check.apply(&mut z, &bad, &off, &mut dz, &mut buf, &mut rng);
            bad_mean += ((z[0] - base[0]) / v[0] - left) / (right - left);
        }
        assert!((bad_mean / 60000. - mo[1] / mo[0]).abs() > 0.05);
        let mut mean = [0.; 2];
        let mut accepted = 0;
        for i in 0..120000 {
            accepted += check.apply(&mut x, &b, &off, &mut den, &mut buf, &mut rng) as usize;
            if i % 1000 == 0 {
                assert_eq!(den, denoms(&x));
                assert!((x.iter().sum::<f64>() - 46.).abs() < 1e-7);
            }
            let f = ((x[0] - base[0]) / v[0] - left) / (right - left);
            mean[0] += f;
            mean[1] += f * f;
        }
        assert!((10000..115000).contains(&accepted));
        for j in 0..2 {
            let estimate = mean[j] / 120000.;
            eprintln!(
                "cycle moment {} accepted {} actual {} expected {}",
                j + 1,
                accepted,
                estimate,
                mo[j + 1] / mo[0]
            );
            assert!((estimate - mo[j + 1] / mo[0]).abs() < 0.012);
        }
    }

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
        global_da_sweep(&c, &mut theta, 7, 4, None);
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
                    global_da_sweep(&c, &mut theta, 7, 4, None);
                    theta
                })
        };
        assert_eq!(at(1), at(4));
    }
}
