//! The per-component posterior the NUTS engine samples, and the set-up work
//! done once per component: the mode, the transcript blocks, their colouring.
//!
//! # Coordinates
//!
//! salmon's Gibbs sampler draws a rate `μ_t ~ Gamma(count_t + a_t, scale
//! 1/(β + effLen_t))` and reallocates each class's fragments in proportion to
//! `μ_t w_ct` (raw weights). Integrating the allocation out, the posterior over
//! `μ` is
//!
//! ```text
//! p(μ) ∝ Π_t μ_t^{a_t - 1} e^{-(β + effLen_t) μ_t} · Π_c (Σ_{t∈c} μ_t w_ct)^{n_c}
//! ```
//!
//! (single-transcript classes fold into the first product as unique counts).
//! The engine works in `ν_t = (β + effLen_t) μ_t`, where every transcript has
//! rate 1:
//!
//! ```text
//! p(ν) ∝ Π_t ν_t^{a_t + u_t - 1} e^{-ν_t} · Π_c (Σ_{t∈c} ν_t A_ct)^{n_c},
//!                                     A_ct = w_ct / (β + effLen_t)
//! ```
//!
//! which is the same distribution, so the two engines sample one posterior.
//! `shape_t = a_t + u_t` (prior plus unique fragments) is all of a transcript's
//! own data the sampler needs. A sample is reported as `ν_t effLen_t / (β +
//! effLen_t) = μ_t effLen_t`, the quantity the Gibbs path reports.
//!
//! Only multi-transcript classes with a nonzero count couple transcripts, so
//! they define the connected components; each component is sampled on its own.

use rayon::prelude::*;

use crate::packed::{PackedEqClasses, MIN_EQ_CLASS_WEIGHT};

/// salmon's Gibbs rate offset (`GIBBS_BETA` in `uncertainty.rs`): the rate of
/// the Gamma prior on each transcript's expression rate.
pub(crate) const BETA: f64 = 0.1;

/// The transcripts and classes of every connected component, as indices into
/// the packed classes. A component's own arrays ([`Comp`]) are built from this
/// only while it is being sampled, so at most the components in flight are
/// materialised at once.
pub(crate) struct Layout {
    /// per component, its transcripts (ascending global ids):
    /// `txps[txp_start[c]..txp_start[c + 1]]`
    pub txp_start: Vec<usize>,
    pub txps: Vec<u32>,
    /// per component, its multi-transcript classes (ascending class ids)
    pub cls_start: Vec<usize>,
    pub cls: Vec<u32>,
    /// position of each active transcript within its component
    pub local: Vec<u32>,
    /// fragments in single-transcript classes, per transcript
    pub unique: Vec<f64>,
}

fn find(p: &mut [u32], mut x: u32) -> u32 {
    while p[x as usize] != x {
        p[x as usize] = p[p[x as usize] as usize];
        x = p[x as usize];
    }
    x
}

impl Layout {
    /// Split `p` into connected components. A transcript is *active* (sampled)
    /// when any class names it, exactly the Gibbs path's rule; one that only
    /// zero-count or single-transcript classes name forms a component of its
    /// own. Components are numbered by their smallest transcript id, so the
    /// numbering (and every seed derived from it) depends only on the data.
    pub fn new(p: &PackedEqClasses) -> Self {
        let nt = p.num_txps;
        let mut active = vec![false; nt];
        for &t in &p.labels {
            active[t as usize] = true;
        }
        let mut unique = vec![0.0f64; nt];
        let mut par: Vec<u32> = (0..nt as u32).collect();
        let ncls = p.num_classes();
        for ci in 0..ncls {
            let s = p.starts[ci] as usize;
            let e = p.starts[ci + 1] as usize;
            if e == s || p.counts[ci] == 0 {
                continue;
            }
            if e - s == 1 {
                unique[p.labels[s] as usize] += p.counts[ci] as f64;
                continue;
            }
            let a = find(&mut par, p.labels[s]);
            for j in s + 1..e {
                let b = find(&mut par, p.labels[j]);
                if a != b {
                    par[b as usize] = a;
                }
            }
        }
        // component ids in order of first (smallest) member
        let mut comp_of_root = vec![u32::MAX; nt];
        let mut comp_of = vec![u32::MAX; nt];
        let mut ncomp = 0u32;
        let mut sizes: Vec<usize> = Vec::new();
        for t in 0..nt {
            if !active[t] {
                continue;
            }
            let r = find(&mut par, t as u32) as usize;
            if comp_of_root[r] == u32::MAX {
                comp_of_root[r] = ncomp;
                ncomp += 1;
                sizes.push(0);
            }
            comp_of[t] = comp_of_root[r];
            sizes[comp_of[t] as usize] += 1;
        }
        drop(comp_of_root);
        drop(par);
        let nc = ncomp as usize;
        let mut txp_start = vec![0usize; nc + 1];
        for c in 0..nc {
            txp_start[c + 1] = txp_start[c] + sizes[c];
        }
        let mut fill = txp_start.clone();
        let mut txps = vec![0u32; txp_start[nc]];
        let mut local = vec![u32::MAX; nt];
        for t in 0..nt {
            let c = comp_of[t];
            if c == u32::MAX {
                continue;
            }
            let at = fill[c as usize];
            local[t] = (at - txp_start[c as usize]) as u32;
            txps[at] = t as u32;
            fill[c as usize] += 1;
        }
        // multi-transcript classes, grouped by component (counting sort keeps
        // ascending class order within a component)
        let mut ccount = vec![0usize; nc + 1];
        let multi = |ci: usize| {
            let s = p.starts[ci] as usize;
            let e = p.starts[ci + 1] as usize;
            (e - s >= 2 && p.counts[ci] > 0).then(|| comp_of[p.labels[s] as usize] as usize)
        };
        for ci in 0..ncls {
            if let Some(c) = multi(ci) {
                ccount[c + 1] += 1;
            }
        }
        for c in 0..nc {
            ccount[c + 1] += ccount[c];
        }
        let cls_start = ccount.clone();
        let mut cls = vec![0u32; cls_start[nc]];
        for ci in 0..ncls {
            if let Some(c) = multi(ci) {
                cls[ccount[c]] = ci as u32;
                ccount[c] += 1;
            }
        }
        Self {
            txp_start,
            txps,
            cls_start,
            cls,
            local,
            unique,
        }
    }

    pub fn num_components(&self) -> usize {
        self.txp_start.len() - 1
    }

    pub fn comp_txps(&self, c: usize) -> &[u32] {
        &self.txps[self.txp_start[c]..self.txp_start[c + 1]]
    }

    pub fn comp_classes(&self, c: usize) -> &[u32] {
        &self.cls[self.cls_start[c]..self.cls_start[c + 1]]
    }

    /// Incidences of component `c` (its multi-class CSR length), for ordering
    /// the work largest first.
    pub fn comp_nnz(&self, p: &PackedEqClasses, c: usize) -> usize {
        self.comp_classes(c)
            .iter()
            .map(|&ci| (p.starts[ci as usize + 1] - p.starts[ci as usize]) as usize)
            .sum()
    }

    /// Materialise component `c` in `ν` coordinates.
    pub fn build(&self, p: &PackedEqClasses, eff_lens: &[f64], prior: &[f64], c: usize) -> Comp {
        let txps = self.comp_txps(c);
        let classes = self.comp_classes(c);
        let shape: Vec<f64> = txps
            .iter()
            .map(|&t| prior[t as usize] + self.unique[t as usize])
            .collect();
        let nnz = self.comp_nnz(p, c);
        let mut starts = Vec::with_capacity(classes.len() + 1);
        let mut labels = Vec::with_capacity(nnz);
        let mut aw = Vec::with_capacity(nnz);
        let mut n = Vec::with_capacity(classes.len());
        // Repeated incidences of one transcript form a single coefficient.
        // Sum before squaring in the sparse curvature and proposal code.
        // Store the last position per member and keep first-occurrence order.
        let mut last = vec![usize::MAX; txps.len()];
        starts.push(0usize);
        for &ci in classes {
            let ci = ci as usize;
            let s = p.starts[ci] as usize;
            let e = p.starts[ci + 1] as usize;
            let ws = &p.weights[s..e];
            // Gibbs splits a class uniformly when its weighted mass vanishes;
            // the same convention here keeps the class's posterior term finite.
            let uniform = ws.iter().sum::<f64>() <= MIN_EQ_CLASS_WEIGHT;
            // Row weights are defined up to a common multiplier. Leave room
            // for n/d and squared ratios while preserving ordinary rows.
            let largest = ws.iter().copied().fold(0.0_f64, f64::max);
            let scale = if !uniform && !(1e-150..=1e150).contains(&largest) {
                largest
            } else {
                1.0
            };
            let first = labels.len();
            for (&t, &w) in p.labels[s..e].iter().zip(ws) {
                let w = if uniform { 1.0 } else { w / scale };
                let id = self.local[t as usize];
                {
                    let slot = &mut last[id as usize];
                    if *slot != usize::MAX && *slot >= first {
                        aw[*slot] += w;
                        continue;
                    }
                    *slot = labels.len();
                }
                labels.push(id);
                aw.push(w);
            }
            for j in first..labels.len() {
                let t = txps[labels[j] as usize] as usize;
                aw[j] /= BETA + eff_lens[t].max(0.0);
            }
            starts.push(labels.len());
            n.push(p.counts[ci] as f64);
        }
        Comp {
            shape,
            starts,
            labels,
            aw,
            n,
        }
    }
}

/// One connected component in `ν` coordinates (see the module docs).
pub(crate) struct Comp {
    /// prior plus unique fragments, per transcript
    pub shape: Vec<f64>,
    /// CSR over the component's multi-transcript classes
    pub starts: Vec<usize>,
    pub labels: Vec<u32>,
    pub aw: Vec<f64>,
    /// fragment count of each class
    pub n: Vec<f64>,
}

impl Comp {
    pub fn k(&self) -> usize {
        self.shape.len()
    }
    pub fn ncls(&self) -> usize {
        self.n.len()
    }
    pub fn nnz(&self) -> usize {
        self.labels.len()
    }
    #[inline]
    pub fn span(&self, ci: usize) -> (usize, usize) {
        (self.starts[ci], self.starts[ci + 1])
    }
}

/// `Σ_{t∈c} ν_t A_ct` for every class.
pub(crate) fn class_denoms(c: &Comp, theta: &[f64]) -> Vec<f64> {
    let mut d = vec![0.0; c.ncls()];
    class_denoms_into(c, theta, &mut d);
    d
}

/// [`class_denoms`] into an existing buffer. Each class is independent, so the
/// parallel split cannot change any value.
pub(crate) fn class_denoms_into(c: &Comp, theta: &[f64], d: &mut [f64]) {
    let body = |ci: usize, out: &mut f64| {
        let (s, e) = c.span(ci);
        let mut v = 0.0;
        for j in s..e {
            v += theta[c.labels[j] as usize] * c.aw[j];
        }
        *out = v;
    };
    if c.nnz() >= 1 << 16 {
        d.par_iter_mut()
            .enumerate()
            .with_min_len(4096)
            .for_each(|(ci, out)| body(ci, out));
    } else {
        for (ci, out) in d.iter_mut().enumerate() {
            body(ci, out);
        }
    }
}

/// Mode of the density in `log ν`: the fixed point `ν = shape + ν r(ν)` (an
/// EM-like map; `r` is the E-step's expected allocation over `ν`). No
/// transcendental functions. A component larger than `BIG_K` is accumulated in
/// a fixed number of class chunks merged in order, so the result does not
/// depend on the thread count. The mode only centres the coordinate map and
/// the metric; the sampler is exact for any centre, so a cap on the iterations
/// costs efficiency, never correctness. Every entry is at least `shape ≥` the
/// minimum prior, so the mode is strictly positive.
///
/// After `max_iter` passes, a component that still has material drift (some
/// `|g_i| > 0.05 √shape_i`, `g` the fixed-point residual) is refined by up to
/// `refine` further passes of restarted inertial EM. Near the fixed point the
/// EM map's linearisation is similar to `I − D^{-1/2} G D^{-1/2}` (`D =
/// diag(ν)`), whose eigenvalues lie in [0, 1); a nearly redundant family has
/// one close to 1, so plain EM makes tiny steps while many fragments remain on
/// the wrong transcript, and the first draws inherit that error. Momentum
/// accelerates those directions. Each batch of at most 100 passes is accepted
/// only if it strictly improves the log-coordinate objective
/// `F = Σ (shape log ν − ν) + Σ_c n_c log d_c`, and iterates are projected onto
/// `ν ≥ shape`. A settled component keeps the plain fixed-point centre exactly.
/// Returns the centre and the number of passes run.
pub(crate) fn find_mode(c: &Comp, max_iter: usize, refine: usize) -> (Vec<f64>, usize) {
    const NCH: usize = 16;
    const BIG_K: usize = 50_000;
    let k = c.k();
    let tot: f64 = c.shape.iter().sum::<f64>() + c.n.iter().sum::<f64>();
    let mut theta = vec![tot / k as f64; k];
    let mut r = vec![0.0; k];
    let ncl = c.ncls();
    let accumulate = |theta: &[f64], r: &mut [f64], c0: usize, c1: usize| {
        for ci in c0..c1 {
            let (s, e) = c.span(ci);
            let mut d = 0.0;
            for j in s..e {
                d += theta[c.labels[j] as usize] * c.aw[j];
            }
            if d <= 0.0 {
                continue;
            }
            let inv = c.n[ci] / d;
            for j in s..e {
                r[c.labels[j] as usize] += c.aw[j] * inv;
            }
        }
    };
    let big = k > BIG_K;
    let mut parts: Vec<Vec<f64>> = if big {
        (0..NCH).map(|_| vec![0.0; k]).collect()
    } else {
        Vec::new()
    };
    let mut rates = |th: &[f64], r: &mut [f64]| {
        if big {
            parts.par_iter_mut().enumerate().for_each(|(ch, rr)| {
                rr.iter_mut().for_each(|v| *v = 0.0);
                accumulate(th, rr, ch * ncl / NCH, (ch + 1) * ncl / NCH);
            });
            merge_parts(&parts, r);
        } else {
            r.iter_mut().for_each(|v| *v = 0.0);
            accumulate(th, r, 0, ncl);
        }
    };
    let mut steps = 0;
    for _ in 0..max_iter {
        rates(&theta, &mut r);
        steps += 1;
        // Elementwise update; the maximum is order-independent, so the
        // parallel form gives the same result as the serial loop.
        let step = |(th, (rv, sh)): (&mut f64, (&f64, &f64))| {
            let new = sh + *th * rv;
            let rel = if new > 1e-2 {
                ((new - *th) / new).abs()
            } else {
                0.0
            };
            *th = new;
            rel
        };
        let maxrel = if big {
            theta
                .par_iter_mut()
                .zip(r.par_iter().zip(c.shape.par_iter()))
                .with_min_len(4096)
                .map(step)
                .reduce(|| 0.0, f64::max)
        } else {
            theta
                .iter_mut()
                .zip(r.iter().zip(c.shape.iter()))
                .map(step)
                .fold(0.0, f64::max)
        };
        if maxrel < 1e-4 {
            break;
        }
    }
    if refine == 0 {
        return (theta, steps);
    }
    // A screen, not a convergence certificate: G ≥ diag(shape), so √shape is
    // a conservative scale for each coordinate's residual.
    let mut left = refine;
    let (mut g, mut best) = mode_residual(c, &theta);
    while left > 0
        && g.iter()
            .zip(&c.shape)
            .any(|(&v, &s)| v * v > 0.05 * 0.05 * s)
    {
        let mut y = theta.clone();
        let mut prev = theta.clone();
        let batch = left.min(100);
        for j in 0..batch {
            rates(&y, &mut r);
            let momentum = j as f64 / (j + 3) as f64;
            let step = |(yi, (pi, (ri, si))): (&mut f64, (&mut f64, (&f64, &f64)))| {
                let next = si + *yi * ri;
                *yi = (next + momentum * (next - *pi)).max(*si);
                *pi = next;
            };
            if big {
                y.par_iter_mut()
                    .zip(
                        prev.par_iter_mut()
                            .zip(r.par_iter().zip(c.shape.par_iter())),
                    )
                    .with_min_len(4096)
                    .for_each(step);
            } else {
                y.iter_mut()
                    .zip(prev.iter_mut().zip(r.iter().zip(c.shape.iter())))
                    .for_each(step);
            }
        }
        steps += batch;
        left -= batch;
        let (next_g, f) = mode_residual(c, &prev);
        if !f.is_finite() || f <= best {
            break;
        }
        best = f;
        g = next_g;
        theta = prev;
    }
    (theta, steps)
}

/// One pass over a component's classes accumulating `width` values, in a
/// fixed number of class chunks merged in order for large components, so the
/// result does not depend on the thread count.
fn class_pass(c: &Comp, width: usize, f: &(dyn Fn(usize, &mut [f64]) + Sync)) -> Vec<f64> {
    const NCH: usize = 16;
    let ncl = c.ncls();
    if c.nnz() < 1 << 16 {
        let mut out = vec![0.0; width];
        for ci in 0..ncl {
            f(ci, &mut out);
        }
        return out;
    }
    let parts: Vec<Vec<f64>> = (0..NCH)
        .into_par_iter()
        .map(|ch| {
            let mut out = vec![0.0; width];
            for ci in ch * ncl / NCH..(ch + 1) * ncl / NCH {
                f(ci, &mut out);
            }
            out
        })
        .collect();
    let mut out = vec![0.0; width];
    merge_parts(&parts, &mut out);
    out
}

/// `out[i] = 0 + parts[0][i] + parts[1][i] + …`, summed in part order for
/// every element (the serial loop's order), in parallel over elements.
fn merge_parts(parts: &[Vec<f64>], out: &mut [f64]) {
    out.par_iter_mut()
        .enumerate()
        .with_min_len(4096)
        .for_each(|(i, o)| {
            let mut s = 0.0;
            for p in parts {
                s += p[i];
            }
            *o = s;
        });
}

/// The fixed-point residual `g = shape + Σ_c n_c p_c − ν` and the
/// log-coordinate objective `F` at `theta`.
fn mode_residual(c: &Comp, theta: &[f64]) -> (Vec<f64>, f64) {
    let k = c.k();
    let acc = class_pass(c, 2 * k + 1, &|ci, out| {
        let (s, e) = c.span(ci);
        let mut d = 0.0;
        for j in s..e {
            d += theta[c.labels[j] as usize] * c.aw[j];
        }
        if d <= 0.0 {
            return;
        }
        let n = c.n[ci];
        for j in s..e {
            let l = c.labels[j] as usize;
            let p = theta[l] * c.aw[j] / d;
            out[l] += n * p;
            out[k + l] += n * p * p;
        }
        out[2 * k] += n * d.ln();
    });
    let mut f = acc[2 * k];
    let mut g = vec![0.0; k];
    for i in 0..k {
        g[i] = c.shape[i] + acc[i] - theta[i];
        f += c.shape[i] * theta[i].ln() - theta[i];
    }
    (g, f)
}

/// Diagonal of the Gauss–Newton precision in `log ν` at `theta`:
/// `shape_i + Σ_c n_c p_ci²`, `p_ci` the class's share for `i`.
pub(crate) fn precision_diag(c: &Comp, theta: &[f64]) -> Vec<f64> {
    let mut g = c.shape.clone();
    for ci in 0..c.ncls() {
        let (s, e) = c.span(ci);
        let mut d = 0.0;
        for j in s..e {
            d += theta[c.labels[j] as usize] * c.aw[j];
        }
        if d <= 0.0 {
            continue;
        }
        for j in s..e {
            let l = c.labels[j] as usize;
            let p = theta[l] * c.aw[j] / d;
            g[l] += c.n[ci] * p * p;
        }
    }
    g
}

/// In-place lower Cholesky of a row-major `k × k` matrix; `false` if it is not
/// (numerically) positive definite.
pub(crate) fn cholesky(g: &mut [f64], k: usize) -> bool {
    for i in 0..k {
        for j in 0..=i {
            let mut s = g[i * k + j];
            for t in 0..j {
                s -= g[i * k + t] * g[j * k + t];
            }
            if i == j {
                if !(s > 0.0 && s.is_finite()) {
                    return false;
                }
                g[i * k + i] = s.sqrt();
            } else {
                g[i * k + j] = s / g[j * k + j];
            }
        }
        for j in i + 1..k {
            g[i * k + j] = 0.0;
        }
    }
    true
}

/// Partition a component's transcripts into blocks of strongly coupled ones:
/// greedy union of transcript pairs by Laplace-precision correlation
/// `|G_ij| / sqrt(G_ii G_jj) ≥ tau`, strongest pairs first, blocks capped at
/// `maxblock` transcripts. Pairs are found per fixed chunk of classes in
/// parallel, concatenated in class order and aggregated by a stable sort, so
/// the partition does not depend on the thread count.
pub(crate) fn partition(c: &Comp, theta: &[f64], tau: f64, maxblock: usize) -> Vec<Vec<u32>> {
    const CHUNK: usize = 65_536;
    let k = c.k();
    let gd = precision_diag(c, theta);
    // a single class must contribute at least `PRE · tau` to be a candidate
    let pre = 0.1f64;
    let ncl = c.ncls();
    let nch = ncl.div_ceil(CHUNK).max(1);
    let chunks: Vec<Vec<(u64, f32)>> = (0..nch)
        .into_par_iter()
        .map(|ch| {
            let mut out: Vec<(u64, f32)> = Vec::new();
            let mut p: Vec<f64> = Vec::new();
            for ci in ch * CHUNK..((ch + 1) * CHUNK).min(ncl) {
                let (s, e) = c.span(ci);
                p.clear();
                let mut d = 0.0;
                for j in s..e {
                    let v = theta[c.labels[j] as usize] * c.aw[j];
                    p.push(v);
                    d += v;
                }
                if d <= 0.0 {
                    continue;
                }
                let n = c.n[ci];
                for a in 0..e - s {
                    let pa = p[a] / d;
                    if pa < 1e-3 {
                        continue;
                    }
                    let la = c.labels[s + a];
                    for b in a + 1..e - s {
                        let pb = p[b] / d;
                        if pb < 1e-3 {
                            continue;
                        }
                        let lb = c.labels[s + b];
                        if la == lb {
                            continue;
                        }
                        let v = n * pa * pb;
                        if v * v < pre * pre * tau * tau * gd[la as usize] * gd[lb as usize] {
                            continue;
                        }
                        let (x, y) = if la < lb { (la, lb) } else { (lb, la) };
                        out.push((((x as u64) << 32) | y as u64, v as f32));
                    }
                }
            }
            out
        })
        .collect();
    let mut cand: Vec<(u64, f32)> = Vec::with_capacity(chunks.iter().map(|x| x.len()).sum());
    for ch in chunks {
        cand.extend(ch);
    }
    // stable: equal keys keep class order, so the sums below are deterministic
    cand.par_sort_by_key(|x| x.0);
    let mut pairs: Vec<(f64, u32, u32)> = Vec::new();
    let mut i = 0;
    while i < cand.len() {
        let key = cand[i].0;
        let mut v = 0.0f64;
        while i < cand.len() && cand[i].0 == key {
            v += cand[i].1 as f64;
            i += 1;
        }
        let (x, y) = ((key >> 32) as u32, key as u32);
        let cr = v / (gd[x as usize] * gd[y as usize]).sqrt();
        if cr >= tau {
            pairs.push((cr, x, y));
        }
    }
    drop(cand);
    pairs.sort_unstable_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
    let mut par: Vec<u32> = (0..k as u32).collect();
    let mut size = vec![1usize; k];
    for &(_, a, b) in &pairs {
        let (ra, rb) = (find(&mut par, a), find(&mut par, b));
        if ra != rb && size[ra as usize] + size[rb as usize] <= maxblock {
            par[rb as usize] = ra;
            size[ra as usize] += size[rb as usize];
        }
    }
    // For a sparse singleton the centre can be almost zero. In that case
    // even an almost identical carrier can fail the per-class cut above.
    // Estimate its strongest neighbour by accumulating, for each class,
    // just the contribution from the member with the largest share.
    if c.shape.iter().any(|&v| (0.05..0.5).contains(&v)) {
        let eligible: Vec<_> = (0..k)
            .map(|i| {
                size[find(&mut par, i as u32) as usize] == 1
                    && (0.05..0.5).contains(&c.shape[i])
                    && theta[i] >= 2. * c.shape[i]
            })
            .collect();
        let mut edges = vec![Vec::new(); k];
        for ci in 0..ncl {
            let (s, e) = c.span(ci);
            let mut d = 0.;
            let (mut j, mut best) = (0, 0.);
            for a in s..e {
                let l = c.labels[a] as usize;
                let x = theta[l] * c.aw[a];
                d += x;
                if x > best {
                    best = x;
                    j = l;
                }
            }
            if d <= 0. {
                continue;
            }
            for a in s..e {
                let i = c.labels[a] as usize;
                if eligible[i] && i != j && c.aw[a] > 0.0 {
                    edges[i].push((j, c.n[ci] * (c.aw[a] / d) * (best / d)));
                }
            }
        }
        for (i, cs) in edges.iter_mut().enumerate() {
            if cs.is_empty() {
                continue;
            }
            cs.sort_unstable_by_key(|a| a.0);
            let (mut key, mut val) = (cs[0].0, 0.);
            let (mut j, mut best) = (0, 0.);
            for &(idx, x) in cs.iter() {
                if idx != key {
                    key = idx;
                    val = 0.;
                }
                val += x;
                if val > best {
                    best = val;
                    j = idx;
                }
            }
            let s = c.shape[i];
            // A high partner share, or appreciable curvature on one
            // Gamma scale, is enough to try a joint block.
            if best == 0.0 || (best < 0.8 && gd[i] - s < 0.05 * s * s) {
                continue;
            }
            let a = find(&mut par, i as u32) as usize;
            let b = find(&mut par, j as u32) as usize;
            if a != b && size[a] + size[b] <= maxblock {
                par[a] = b as u32;
                size[b] += size[a];
            }
        }
    }
    let mut bid = vec![u32::MAX; k];
    let mut out: Vec<Vec<u32>> = Vec::new();
    for i in 0..k {
        let r = find(&mut par, i as u32) as usize;
        if bid[r] == u32::MAX {
            bid[r] = out.len() as u32;
            out.push(vec![]);
        }
        out[bid[r] as usize].push(i as u32);
    }
    out
}

/// One block of a component for NUTS-within-Gibbs: the block's transcripts and
/// every class touching them. Members outside the block enter each class
/// denominator as a constant offset, refreshed before each update.
pub(crate) struct Block {
    /// prior plus unique fragments of the block's transcripts
    pub shape: Vec<f64>,
    /// block-local CSR over the classes touching the block (sorted by count)
    pub starts: Vec<usize>,
    pub labels: Vec<u32>,
    pub aw: Vec<f64>,
    pub n: Vec<f64>,
    /// the block's transcripts, as component indices
    pub parent: Vec<u32>,
    /// component class id of each block class
    pub cls: Vec<u32>,
}

impl Block {
    pub fn k(&self) -> usize {
        self.shape.len()
    }
    pub fn ncls(&self) -> usize {
        self.n.len()
    }
    #[inline]
    pub fn span(&self, ci: usize) -> (usize, usize) {
        (self.starts[ci], self.starts[ci + 1])
    }
}

/// Lay out the blocks of `part`. Within a block, classes are sorted by count
/// (ties by class id) so the log-density kernel sees long runs of equal counts
/// and can take one logarithm per run.
pub(crate) fn build_blocks(c: &Comp, part: &[Vec<u32>]) -> Vec<Block> {
    let k = c.k();
    let mut bid = vec![0u32; k];
    let mut loc = vec![0u32; k];
    for (b, idx) in part.iter().enumerate() {
        for (t, &i) in idx.iter().enumerate() {
            bid[i as usize] = b as u32;
            loc[i as usize] = t as u32;
        }
    }
    // (block, class) incidence lists, in class order
    let mut per_block: Vec<Vec<u32>> = vec![Vec::new(); part.len()];
    let mut bs: Vec<u32> = Vec::new();
    for ci in 0..c.ncls() {
        let (s, e) = c.span(ci);
        bs.clear();
        for j in s..e {
            bs.push(bid[c.labels[j] as usize]);
        }
        bs.sort_unstable();
        bs.dedup();
        for &b in &bs {
            per_block[b as usize].push(ci as u32);
        }
    }
    part.par_iter()
        .zip(per_block.into_par_iter())
        .enumerate()
        .map(|(b, (idx, mut cls))| {
            cls.sort_by(|&x, &y| c.n[x as usize].total_cmp(&c.n[y as usize]).then(x.cmp(&y)));
            let mut starts = Vec::with_capacity(cls.len() + 1);
            let mut labels = Vec::new();
            let mut aw = Vec::new();
            let mut n = Vec::with_capacity(cls.len());
            // A row lists each member once: a repeated member's
            // coefficients are summed (the layout already coalesces
            // repeats, so this only matters for directly built inputs).
            let mut slot = vec![usize::MAX; idx.len()];
            starts.push(0usize);
            for &ci in &cls {
                let (s, e) = c.span(ci as usize);
                let row = labels.len();
                for j in s..e {
                    let l = c.labels[j] as usize;
                    if bid[l] == b as u32 {
                        let t = loc[l] as usize;
                        if slot[t] != usize::MAX && slot[t] >= row {
                            aw[slot[t]] += c.aw[j];
                            continue;
                        }
                        slot[t] = labels.len();
                        labels.push(loc[l]);
                        aw.push(c.aw[j]);
                    }
                }
                starts.push(labels.len());
                n.push(c.n[ci as usize]);
            }
            // Exact sizes: the blocks together hold a copy of the whole
            // component, so growth slack would cost hundreds of MiB.
            labels.shrink_to_fit();
            aw.shrink_to_fit();
            cls.shrink_to_fit();
            Block {
                shape: idx.iter().map(|&i| c.shape[i as usize]).collect(),
                starts,
                labels,
                aw,
                n,
                parent: idx.clone(),
                cls,
            }
        })
        .collect()
}

/// Greedy colouring of the block conflict graph (two blocks conflict when they
/// share a class), largest blocks first. Blocks of one colour touch disjoint
/// classes, so they can be updated concurrently. Returns each block's colour
/// and the number of colours.
pub(crate) fn colour_blocks(ncls: usize, blocks: &[Block]) -> (Vec<u32>, usize) {
    let nb = blocks.len();
    if nb == 1 {
        return (vec![0], 1);
    }
    let mut colour = vec![u32::MAX; nb];
    // per class: bitset of the colours already used by blocks touching it
    let mut used: Vec<Vec<u64>> = vec![Vec::new(); ncls];
    let mut order: Vec<usize> = (0..nb).collect();
    order.sort_by_key(|&b| (std::cmp::Reverse(blocks[b].cls.len()), b));
    let mut forb: Vec<u64> = Vec::new();
    let mut ncol = 0usize;
    for &b in &order {
        forb.clear();
        for &ci in &blocks[b].cls {
            let u = &used[ci as usize];
            if u.len() > forb.len() {
                forb.resize(u.len(), 0);
            }
            for (w, x) in u.iter().enumerate() {
                forb[w] |= x;
            }
        }
        let mut col = forb.len() * 64;
        for (w, x) in forb.iter().enumerate() {
            if *x != u64::MAX {
                col = w * 64 + (!x).trailing_zeros() as usize;
                break;
            }
        }
        colour[b] = col as u32;
        ncol = ncol.max(col + 1);
        for &ci in &blocks[b].cls {
            let u = &mut used[ci as usize];
            if u.len() <= col / 64 {
                u.resize(col / 64 + 1, 0);
            }
            u[col / 64] |= 1u64 << (col % 64);
        }
    }
    (colour, ncol)
}

/// Dense Gauss–Newton precision in `log ν` for a block at `theta` with
/// out-of-block offsets `off`: `diag(shape) + Σ_c n_c p_c p_cᵀ`, `p_c` the
/// in-block shares of the class's whole denominator.
pub(crate) fn block_precision(b: &Block, theta: &[f64], off: &[f64]) -> Vec<f64> {
    let k = b.k();
    let mut g = vec![0.0; k * k];
    for i in 0..k {
        g[i * k + i] = b.shape[i];
    }
    let mut p: Vec<f64> = Vec::new();
    for ci in 0..b.ncls() {
        let (s, e) = b.span(ci);
        p.clear();
        let mut d = off[ci];
        for j in s..e {
            let v = theta[b.labels[j] as usize] * b.aw[j];
            p.push(v);
            d += v;
        }
        if d <= 0.0 {
            continue;
        }
        let n = b.n[ci];
        for a in 0..e - s {
            let la = b.labels[s + a] as usize;
            let pa = n * p[a] / d;
            for bb in 0..e - s {
                let lb = b.labels[s + bb] as usize;
                g[la * k + lb] += pa * p[bb] / d;
            }
        }
    }
    g
}
