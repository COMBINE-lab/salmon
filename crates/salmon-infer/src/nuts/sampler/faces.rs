//! Joint updates for alternative sparse explanations of the same reads.
//! Several small coordinates may need to increase together while several
//! large ones vanish. A single line through the current point usually cannot
//! reach both boundaries. Mix normalized Gamma proposals near the
//! fitted profiles, adding a correlated normal for wider moves. Follow
//! with chords and, for compatible groups, one member permutation.
//! The quadratic approximation only chooses proposals. Acceptance uses every
//! affected class, including offsets from other blocks.

use super::{cholesky, ln_gamma_draw, Block, Distribution, Rng, Swaps};
use statrs::function::gamma::ln_gamma;

const ENUMERATE: usize = 6;
// Only linear scratch arrays live on the stack. The two dense matrices
// use the actual number of groups, bounded by the existing block size.
use super::BLOCK_MAX as MAX;
const REPEATS: usize = 8;
pub(super) const ATTEMPTS: usize = 2 * REPEATS;

struct Face {
    extra: Vec<f64>,
    log_norm: f64,
    sum_shape: f64,
    inactive_scale: f64,
}

impl Face {
    fn scale(&self, i: usize) -> f64 {
        if self.extra[i] == 0. {
            self.inactive_scale
        } else {
            1.
        }
    }
}

// In a long nearly flat direction, independent Gammas around the
// centre are too narrow. Use the same quadratic in the first n-1
// shares, with the last share determined by their sum.
struct Interior {
    mean: Vec<f64>,
    lower: Vec<f64>,
    log_norm: f64,
}

impl Interior {
    fn new(centre: &[f64], total: f64, g: &[f64]) -> Option<Self> {
        let mean: Vec<_> = centre.iter().map(|&c| c / total).collect();
        let d = mean.len() - 1;
        let h = |i: usize, j: usize| g[i * (d + 1) + j] / (mean[i] * mean[j]);
        let mut lower = vec![0.; d * d];
        for i in 0..d {
            for j in 0..=i {
                lower[i * d + j] = h(i, j) - h(i, d) - h(d, j) + h(d, d);
            }
        }
        if !cholesky(&mut lower, d) {
            return None;
        }
        let log_norm = (0..d).map(|i| lower[i * d + i].ln()).sum::<f64>()
            - 0.5 * (d as f64) * std::f64::consts::TAU.ln();
        Some(Self {
            mean,
            lower,
            log_norm,
        })
    }
    fn draw(&self, total: f64, out: &mut [f64], rng: &mut Rng) {
        let d = out.len() - 1;
        // L L' is the precision. Solve L' delta = z.
        for i in (0..d).rev() {
            let s = (i + 1..d)
                .map(|j| self.lower[j * d + i] * out[j])
                .sum::<f64>();
            out[i] = (super::norm(rng) - s) / self.lower[i * d + i];
        }
        for (v, &p) in out[..d].iter_mut().zip(&self.mean) {
            *v = (*v + p) * total;
        }
        out[d] = total - out[..d].iter().sum::<f64>();
    }
    fn log_density(&self, x: &[f64], total: f64) -> f64 {
        let d = x.len() - 1;
        let mut lp = self.log_norm;
        for i in 0..d {
            let s = (i..d)
                .map(|j| self.lower[j * d + i] * (x[j] / total - self.mean[j]))
                .sum::<f64>();
            lp -= 0.5 * s * s;
        }
        lp
    }
}

pub(super) struct Exchange {
    // Members in group order and exclusive end indices for their totals.
    ids: Vec<usize>,
    ends: Vec<usize>,
    shape: [f64; MAX],
    rows: Vec<u32>,
    mixture: Vec<Face>,
    interior: Option<Interior>,
    flip: Vec<usize>,
    dir: [f64; MAX],
}

impl Exchange {
    pub(super) fn discover(b: &Block, th: &[f64], g: &[f64], sw: &Swaps) -> Option<Self> {
        let k = b.k();
        if !(5..=super::BLOCK_MAX).contains(&k) {
            return None;
        }
        let mut candidates: Vec<_> = (0..k)
            .filter(|&i| b.shape[i] < 2. && g[i * k + i] >= 4.)
            .collect();
        // Keep a successful small proposal. Try a larger direction only
        // if the small fit failed. The final retry admits unique counts
        // when the shape is smaller than the Poisson standard deviation
        // of the fitted allocation at fixed responsibilities.
        if let Some(ex) = Self::select(b, th, g, sw, &candidates, true) {
            return Some(ex);
        }
        let size = candidates.len();
        candidates.extend(
            (0..k).filter(|&i| b.shape[i] >= 2. && b.shape[i].powi(2) <= g[i * k + i] - b.shape[i]),
        );
        if candidates.len() == size {
            return None;
        }
        Self::select(b, th, g, sw, &candidates, false)
    }
    fn select(
        b: &Block,
        th: &[f64],
        g: &[f64],
        sw: &Swaps,
        candidates: &[usize],
        small_first: bool,
    ) -> Option<Self> {
        if candidates.len() < 5 {
            return None;
        }
        let k = b.k();
        // Similar columns can otherwise use every slot. Test the
        // quadratic loss of shifting their combined fitted mass from
        // one to the other. Allow two local standard deviations of
        // change in the fitted data and omit the shape term.
        let similar = |i: usize, j: usize| {
            let h = |p: usize| (g[p * k + p] - b.shape[p]) / th[p].powi(2);
            g[i * k + j] > 0.
                && (th[i] + th[j]).powi(2) * (h(i) + h(j) - 2. * g[i * k + j] / (th[i] * th[j]))
                    <= 4.
        };
        let mut groups: Vec<Vec<usize>> = Vec::new();
        // Put the best-supported representative first when similar
        // neighborhoods overlap, e.g. A~B and B~C with A far from C.
        let mut order = candidates.to_vec();
        if order.len() > ENUMERATE {
            order.sort_by_cached_key(|&i| {
                std::cmp::Reverse(
                    candidates
                        .iter()
                        .filter(|&&j| j != i && similar(i, j))
                        .count(),
                )
            });
        }
        for i in order {
            if candidates.len() > ENUMERATE {
                if let Some(group) = groups.iter_mut().find(|v| similar(i, v[0])) {
                    group.push(i);
                    continue;
                }
            }
            groups.push(vec![i]);
        }
        if groups.len() < 5 {
            groups = candidates.iter().map(|&i| vec![i]).collect();
        }
        let mass = |v: &[usize]| v.iter().map(|&i| th[i]).sum::<f64>();
        groups.sort_by(|v, w| mass(w).total_cmp(&mass(v)));
        if groups.len() <= ENUMERATE || small_first {
            let small = Self::fit(b, th, g, sw, &groups[..groups.len().min(ENUMERATE)]);
            if small.is_some() || groups.len() <= ENUMERATE {
                return small;
            }
        }
        Self::fit(b, th, g, sw, &groups)
    }

    fn fit(b: &Block, th: &[f64], g: &[f64], sw: &Swaps, groups: &[Vec<usize>]) -> Option<Self> {
        let k = b.k();
        let n = groups.len();
        let mut shape = [0.; MAX];
        let mut centre = [0.; MAX];
        let mut ids = Vec::new();
        let mut ends = Vec::new();
        let mut prec = vec![0.; n * n];
        for (p, v) in groups.iter().enumerate() {
            shape[p] = v.iter().map(|&i| b.shape[i]).sum();
            centre[p] = v.iter().map(|&i| th[i]).sum();
            ids.extend_from_slice(v);
            ends.push(ids.len());
            for (q, w) in groups.iter().enumerate() {
                for &i in v {
                    for &j in w {
                        prec[p * n + q] += g[i * k + j];
                    }
                }
            }
        }
        let total: f64 = centre.iter().sum();
        // Avoid an ill-conditioned subtraction of log normalizers
        // at extreme concentrations. Skipping the extra kernel is safe.
        if !(total > 0. && total <= 1e8) {
            return None;
        }
        let h = |i: usize, j: usize| prec[i * n + j];
        // Proposal heuristic in relative coordinates. For width
        // w = 1/sqrt(G_ii), the prior mass near zero is w^s/s,
        // versus roughly w near the centre. Use twice the log ratio
        // as an allowance when dropping this member. This deliberately
        // ignores correlations. The MH step uses the full density.
        let mut allowance = [0.; MAX];
        for i in 0..n {
            let s = shape[i];
            allowance[i] = (1. - s) * h(i, i).ln() - 2. * s.ln();
        }
        let mut mixture = Vec::new();
        let mut masks = Vec::new();

        // With r_i = proposed_i / centre_i, fit each of at most 63
        // supports by minimizing (r-1)'G(r-1) with r=0 off the support.
        // Rescale to the centre's total and keep only nearby fits.
        let solve = |mask: &[bool]| {
            let active: Vec<_> = (0..n).filter(|&i| mask[i]).collect();
            let m = active.len();
            let mut a = vec![0.; m * m];
            for (i, &p) in active.iter().enumerate() {
                for (j, &q) in active.iter().enumerate() {
                    a[m * i + j] = h(p, q);
                }
            }
            if !cholesky(&mut a, m) {
                return None;
            }
            let mut r = [0.; MAX];
            for (i, &p) in active.iter().enumerate() {
                let rhs: f64 = (0..n).map(|j| h(p, j)).sum();
                let lower: f64 = (0..i).map(|j| a[i * m + j] * r[active[j]]).sum();
                r[p] = (rhs - lower) / a[i * m + i];
            }
            for (i, &p) in active.iter().enumerate().rev() {
                let upper: f64 = (i + 1..m).map(|j| a[j * m + i] * r[active[j]]).sum();
                r[p] = (r[p] - upper) / a[i * m + i];
            }
            Some(r)
        };
        // Beyond six groups, avoid exponential enumeration. Project out
        // the largest fitted member, then refit both inferred supports
        // and use a normal in the interior. Weak changes stay on both sides.
        // Only enumerate bit patterns for small sets. For a larger block
        // only two proposals are fitted, independent of machine word size.
        let distinct = |a: &[bool], b: &[bool]| {
            let diff =
                |x: &[bool], y: &[bool]| (0..n).filter(|&i| x[i] && !y[i]).take(2).count() == 2;
            diff(a, b) && diff(b, a)
        };
        let supports: Vec<Vec<bool>> = if n <= ENUMERATE {
            (1..(1usize << n))
                .map(|bits| (0..n).map(|i| bits & (1 << i) != 0).collect())
                .collect()
        } else {
            let mut base = vec![true; n];
            base[0] = false;
            let pilot = solve(&base)?;
            let left: Vec<_> = pilot[..n].iter().map(|&v| v >= 0.5).collect();
            let right: Vec<_> = pilot[..n].iter().map(|&v| v <= 1.5).collect();
            if !distinct(&left, &right) {
                return None;
            }
            vec![left, right]
        };
        for mask in supports {
            let Some(mut r) = solve(&mask) else { continue };
            if !(0..n)
                .filter(|&i| mask[i])
                .all(|i| r[i] > 0. && r[i].is_finite())
            {
                continue;
            }
            let mass: f64 = (0..n).map(|i| r[i] * centre[i]).sum();
            for x in &mut r[..n] {
                *x *= total / mass;
            }
            let cost: f64 = (0..n)
                .map(|i| (r[i] - 1.) * (0..n).map(|j| h(i, j) * (r[j] - 1.)).sum::<f64>())
                .sum();
            let budget: f64 = (0..n).filter(|&i| !mask[i]).map(|i| allowance[i]).sum();
            if !cost.is_finite() || cost > budget.max(12.) {
                continue;
            }
            let mut extra = vec![0.; n];
            let mut log_norm = 0.;
            let mut sum = 0.;
            // The wider fit requires a narrower proposal on the active
            // members and a transverse width of order sqrt(depth) on
            // the omitted members. All mixture terms include these scales.
            let wide = n > ENUMERATE;
            let inactive_scale = if wide {
                (total / n as f64).sqrt().max(1.)
            } else {
                1.
            };
            for i in 0..n {
                extra[i] = (if wide { 1. } else { 0.1 }) * r[i] * centre[i];
                let shape = shape[i] + extra[i];
                if extra[i] == 0. {
                    log_norm -= shape * inactive_scale.ln();
                }
                log_norm -= ln_gamma(shape);
                sum += shape;
            }
            log_norm += ln_gamma(sum);
            masks.push(mask);
            mixture.push(Face {
                extra,
                log_norm,
                sum_shape: sum,
                inactive_scale,
            });
        }
        // Require two plausible explanations differing by multiple
        // members in each direction. Pairs already have a dedicated move.
        if !masks.iter().any(|i| masks.iter().any(|j| distinct(i, j))) {
            return None;
        }
        let mut rows: Vec<_> = ids
            .iter()
            .flat_map(|&i| sw.classes(i).iter().map(|r| r.0))
            .collect();
        rows.sort_unstable();
        rows.dedup();
        // The line is fixed before adaptation. The chord endpoints depend
        // on the current state. The proposed interval spans the full
        // feasible chord even if the fitted profiles span only part of it.
        let mut best = 0.;
        let mut dir = [0.; MAX];
        for (i, f) in mixture.iter().enumerate() {
            for g in &mixture[..i] {
                let mut d = [0.; MAX];
                for (j, v) in d[..n].iter_mut().enumerate() {
                    *v = f.extra[j] - g.extra[j];
                }
                let q = d.iter().map(|v| v * v).sum::<f64>();
                if q > best {
                    best = q;
                    dir = d;
                }
            }
        }
        if !(best > 0. && best.is_finite()) {
            return None;
        }
        // Suppress roundoff in unchanged coordinates, then restore zero sum.
        for d in &mut dir {
            *d /= best.sqrt();
            if d.abs() < 1e-10 {
                *d = 0.;
            }
        }
        let l = (0..n).max_by(|&i, &j| dir[i].abs().total_cmp(&dir[j].abs()))?;
        dir[l] -= dir.iter().sum::<f64>();
        // When both sides contain the same member shapes, one
        // involution can transport the within-group composition too.
        let mut flip = Vec::new();
        if ids.len() > n || n > ENUMERATE {
            let start = |i: usize| if i == 0 { 0 } else { ends[i - 1] };
            let side = |sign: f64| {
                (0..n)
                    .filter(|&i| sign * dir[i] > 0.)
                    .flat_map(|i| start(i)..ends[i])
                    .collect::<Vec<_>>()
            };
            let mut a = side(1.);
            let mut bside = side(-1.);
            // On a wide ridge, independent proposals lose overlap. Pair
            // ungrouped members by walking outwards from one shared edge,
            // following the strongest remaining coupling from each end.
            // This only chooses a fixed involution. Equal shapes cancel
            // the prior and the exact likelihood corrects imperfect matches.
            if ids.len() == n && !a.is_empty() && a.len() == bside.len() {
                let strongest = |i: usize, candidates: &[usize]| {
                    (0..candidates.len())
                        .max_by(|&j, &l| h(i, candidates[j]).total_cmp(&h(i, candidates[l])))
                        .unwrap()
                };
                let j = strongest(a[0], &bside);
                bside.swap(0, j);
                for t in 1..a.len() {
                    let i = strongest(a[t - 1], &bside[t..]);
                    let j = strongest(bside[t - 1], &a[t..]);
                    // Swap the two walks' roles each step, keeping a and
                    // bside on opposite sides of the fitted direction.
                    bside.swap(t, t + i);
                    a.swap(t, t + j);
                }
            }
            if a.len() == bside.len()
                && a.iter()
                    .zip(&bside)
                    .all(|(&i, &j)| b.shape[ids[i]] == b.shape[ids[j]])
            {
                flip = (0..ids.len()).collect();
                for (i, j) in a.into_iter().zip(bside) {
                    flip.swap(i, j);
                }
            }
        }
        Some(Self {
            flip,
            ids,
            ends,
            shape,
            rows,
            mixture,
            interior: if n > ENUMERATE {
                Some(Interior::new(&centre[..n], total, &prec)?)
            } else {
                None
            },
            dir,
        })
    }

    // Log mixture density minus log unnormalized shape powers, up to a constant.
    fn log_ratio(&self, x: &[f64], total: f64) -> f64 {
        let mut logs = [0.; MAX];
        for (i, &v) in x.iter().enumerate() {
            logs[i] = (v / total).ln();
        }
        let mut terms = [0.; 1 << ENUMERATE];
        let mut max = f64::NEG_INFINITY;
        for (f, t) in self.mixture.iter().zip(&mut terms) {
            *t = f.log_norm
                + f.extra
                    .iter()
                    .zip(&logs[..x.len()])
                    .map(|(a, l)| a * l)
                    .sum::<f64>();
            if f.inactive_scale != 1. {
                // Integrating the common Gamma total contributes
                // (sum_i share_i / scale_i)^(-sum_shape).
                let rate = x
                    .iter()
                    .enumerate()
                    .map(|(i, &v)| v / f.scale(i))
                    .sum::<f64>()
                    / total;
                *t -= f.sum_shape * rate.ln();
            }
            max = max.max(*t);
        }
        let mut count = self.mixture.len();
        if let Some(normal) = &self.interior {
            // Divide by the same unnormalized share powers as the faces.
            let lp = normal.log_density(x, total)
                + self
                    .shape
                    .iter()
                    .zip(&logs[..x.len()])
                    .map(|(s, l)| (1. - s) * l)
                    .sum::<f64>();
            terms[count] = lp;
            count += 1;
            max = max.max(lp);
        }
        max + terms[..count]
            .iter()
            .map(|l| (l - max).exp())
            .sum::<f64>()
            .ln()
    }

    /// At fixed total the shape powers form a Dirichlet density and
    /// the rate term is constant. All proposals cover the open simplex.
    /// Evaluate the entire equally weighted mixture in both directions,
    /// including the different Dirichlet normalizers.
    pub(super) fn apply(
        &self,
        x: &mut [f64],
        b: &Block,
        off: &[f64],
        den: &mut [f64],
        buf: &mut Vec<(u32, f64)>,
        rng: &mut Rng,
    ) -> u64 {
        // Mixture and chord moves hold within-group shares fixed. Writing x_i = T_g u_i
        // contributes Jacobian T_g^(size_g-1), hence the exponent
        // of T_g is sum_i(shape_i)-1. Every original coefficient
        // is used below in the acceptance test, even for near matches.
        let n = self.ends.len();
        let mut old = [0.; MAX];
        let mut before = [0.; super::BLOCK_MAX];
        let mut after = [0.; super::BLOCK_MAX];
        for (h, &p) in self.ids.iter().enumerate() {
            before[h] = x[p];
        }
        let mut start = 0;
        for (i, &end) in self.ends.iter().enumerate() {
            old[i] = before[start..end].iter().sum();
            start = end;
        }
        let total: f64 = old[..n].iter().sum();
        if !total.is_finite() || old[..n].iter().any(|&v| v <= 0.) {
            return 0;
        }
        let mut ratio = self.log_ratio(&old[..n], total);
        let mut accepted = 0;
        let choose =
            rand_distr::Uniform::new(0, self.mixture.len() + usize::from(self.interior.is_some()))
                .unwrap();
        // All mixture draws precede the chords. After a chord the
        // cached mixture ratio is stale and must not be used again.
        for step in 0..ATTEMPTS {
            // The permutation is its own inverse with unit Jacobian.
            // It preserves the powers and total. Do this last, as it
            // also changes within-group shares and invalidates totals.
            if step + 1 == ATTEMPTS && !self.flip.is_empty() {
                for (v, &p) in after.iter_mut().zip(&self.flip) {
                    *v = before[p];
                }
                accepted += super::accept_split(
                    &self.ids, &self.rows, &before, &after, 0., x, b, off, den, buf, rng,
                ) as u64;
                break;
            }
            let mut next_ratio = ratio;
            let (next, lr) = if step < REPEATS {
                let mut next = [0.; MAX];
                if let Some(f) = self.mixture.get(choose.sample(rng)) {
                    for (i, v) in next[..n].iter_mut().enumerate() {
                        *v = ln_gamma_draw(self.shape[i] + f.extra[i], rng).exp() * f.scale(i);
                    }
                    let sum: f64 = next[..n].iter().sum();
                    for v in &mut next[..n] {
                        *v *= total / sum;
                    }
                } else {
                    // Reject negative shares without redrawing. Truncation
                    // with retries would change the mixture weights.
                    self.interior
                        .as_ref()
                        .unwrap()
                        .draw(total, &mut next[..n], rng);
                }
                if !next[..n].iter().all(|&v| v > 0. && v.is_finite()) {
                    continue;
                }
                next_ratio = self.log_ratio(&next[..n], total);
                (next, ratio - next_ratio)
            } else if let Some(proposal) =
                super::chord_proposal(old, &self.shape[..n], &self.dir, rng)
            {
                proposal
            } else {
                continue;
            };
            let mut start = 0;
            for (i, &end) in self.ends.iter().enumerate() {
                if end == start + 1 {
                    after[start] = next[i];
                } else {
                    for j in start..end {
                        after[j] = (before[j] / old[i]) * next[i];
                    }
                }
                start = end;
            }
            let len = self.ids.len();
            if after[..len].iter().all(|&v| v > 0. && v.is_finite())
                && super::accept_split(
                    &self.ids,
                    &self.rows,
                    &before[..len],
                    &after[..len],
                    lr,
                    x,
                    b,
                    off,
                    den,
                    buf,
                    rng,
                )
            {
                before[..len].copy_from_slice(&after[..len]);
                old = next;
                ratio = next_ratio;
                accepted += 1;
            }
        }
        accepted
    }
}
#[cfg(test)]
mod tests {
    use super::super::{block_precision, block_rng, run_component, Comp, NutsStats};
    use super::*;

    #[test]
    fn exchange_preserves_tilted_dirichlet_and_cache() {
        // On the unit simplex the large row is constant. A second row
        // contributes (1/k + x0), with a repeated label and an external
        // offset. The exact target is a 50:50 mixture of Dirichlet(s)
        // and Dirichlet(s+e0). Start independently in this distribution
        // so this checks invariance without a convergence assumption.
        for (k, s, broken) in [
            (5, 0.05, false),
            (6, 0.15, false),
            (8, 0.05, false),
            (8, 0.15, false),
            (8, 0.05, true),
            (12, 0.05, false),
            (12, 0.05, true),
        ] {
            let p = 1. / k as f64;
            let mut c = Comp {
                shape: vec![s; k + 1],
                starts: vec![0, k, k + 3],
                labels: (0..k as u32).chain([0, 0, k as u32]).collect(),
                aw: vec![1.; k],
                n: vec![200., 1.],
            };
            c.aw.extend([0.25, 0.75, p]);
            let mut b = super::super::build_blocks(&c, &[(0..k as u32).collect(), vec![k as u32]])
                .remove(0);
            assert_eq!(b.cls, [1, 0]); // Block rows are sorted by count.
            let off = [p, 0.];
            let th = vec![if k == 8 { 0.5 * p } else { p }; k];
            let mut g = block_precision(&b, &th, &off);
            if k >= 8 {
                // Fix the proposal geometry to a cycle of singles or pairs.
                let width = if k == 12 { 2 } else { 1 };
                let groups = k / width;
                let diag = if k == 8 { 1000. } else { 10. };
                // Only member zero is tilted in the actual target.
                // Treating its partner as identical would be incorrect.
                for i in 0..k {
                    for j in 0..k {
                        g[i * k + j] = match (i / width + groups - j / width) % groups {
                            0 => diag + if i == j { s } else { 0. },
                            d if d == 1 || d == groups - 1 => diag / 2.,
                            _ => 0.,
                        };
                    }
                }
            }
            let sw = Swaps::new(&b, &th, &off, &g).unwrap();
            let ex = Exchange::discover(&b, &th, &g, &sw).unwrap();
            if k == 8 {
                assert!(ex.interior.is_some());
            }
            // Negative control drops the cross-block tilt after discovery.
            if broken {
                b.n[0] = 0.;
            }
            if k == 12 {
                assert_eq!(ex.ends, vec![2, 4, 6, 8, 10, 12]);
                assert_eq!(ex.flip.len(), k);
                for (i, &j) in ex.flip.iter().enumerate() {
                    assert_eq!(ex.flip[j], i);
                }
            }
            let mut rng = block_rng(67835, 0, 1);
            let mut buf = Vec::new();
            let (mut mean, mut second, mut jumps) = (0., 0., 0);
            const N: usize = 12000;
            for i in 0..N {
                let mut x: Vec<f64> = (0..k)
                    .map(|j| ln_gamma_draw(s + f64::from(i % 2 == 0 && j == 0), &mut rng).exp())
                    .collect();
                let total: f64 = x.iter().sum();
                for v in &mut x {
                    *v /= total;
                }
                let mut den = [p + x[0], 1.];
                let old = x[0];
                let partner = x[1];
                ex.apply(&mut x, &b, &off, &mut den, &mut buf, &mut rng);
                assert!(x.iter().all(|&v| v > 0.));
                assert!((x.iter().sum::<f64>() - 1.).abs() < 1e-12);
                assert!((den[1] - 1.).abs() < 1e-12 && (den[0] - p - x[0]).abs() < 1e-12);
                if k == 12 {
                    // The pair retains its split, either here or at its
                    // image under the final permutation.
                    let i = ex.ids[ex.flip[0]];
                    let j = ex.ids[ex.flip[1]];
                    assert!(
                        (x[0] * partner - x[1] * old).abs() < 1e-12
                            || (x[i] * partner - x[j] * old).abs() < 1e-12
                    );
                }
                mean += x[0];
                second += x[0] * x[0];
                jumps += usize::from((old - x[0]).abs() > 0.5);
            }
            let t = s * k as f64;
            let shifted = (s + 1.) / (t + 1.);
            let m = 0.5 * (p + shifted);
            let v = 0.5 * shifted * (p + (s + 2.) / (t + 2.));
            let err = (mean / N as f64 - m).abs();
            if broken {
                assert!(err > 0.04, "negative control k={k}, error {err}");
                continue;
            }
            assert!(err < 0.018);
            assert!((second / N as f64 - v).abs() < 0.018);
            assert!(jumps > N / 20, "k={k} jumps={jumps}");
        }
    }

    #[test]
    fn mixture_density_includes_both_normalizers() {
        // On a two-share simplex the normal has variance 1/8. For
        // independent Gamma(2,1) and Gamma(1,3), integrating the
        // total analytically gives 2p / (3 (p+(1-p)/3)^3).
        let prec = [1., 0., 0., 1.];
        let normal = Interior::new(&[1., 1.], 2., &prec).unwrap();
        let mut extra = vec![0.; 2];
        extra[0] = 1.;
        let ex = Exchange {
            ids: vec![0, 1],
            ends: vec![1, 2],
            rows: vec![],
            dir: [0.; MAX],
            flip: vec![],
            shape: [1.; MAX],
            interior: Some(normal),
            mixture: vec![Face {
                extra,
                sum_shape: 3.,
                inactive_scale: 3.,
                log_norm: (2_f64 / 3.).ln(),
            }],
        };
        for p in [0.01f64, 0.2, 0.5, 0.99] {
            let gamma = 2. * p / (3. * (p + (1. - p) / 3.).powi(3));
            let normal = (4. / std::f64::consts::PI).sqrt() * (-4. * (p - 0.5).powi(2)).exp();
            let actual = ex.log_ratio(&[7. * p, 7. * (1. - p)], 7.).exp();
            assert!((actual - gamma - normal).abs() < 1e-12);
        }
    }

    #[test]
    fn wider_and_unique_count_exchanges_mix_in_short_chains() {
        let _guard = crate::nuts::tests::lock();
        // With one tilted row E[T] is near 0.91. With 100 balanced
        // observations on each side, P(0.1<T<0.9) is about 0.246.
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap();
        for (k, s, unique, balanced) in [
            (6, 0.05, 2., false),
            (8, 0.15, 0., true),
            (12, 0.05, 0., false),
            (32, 0.15, 0., false),
        ] {
            let mut c = Comp {
                shape: vec![s; k],
                starts: vec![0],
                labels: vec![],
                aw: vec![],
                n: vec![],
            };
            c.shape[0] += unique;
            c.shape[1] += unique;
            for i in 0..k {
                c.labels.extend([i as u32, ((i + 1) % k) as u32]);
                c.aw.extend([1., 1.]);
                c.n.push(10000.);
                c.starts.push(c.labels.len());
            }
            for side in 0..if balanced { 2 } else { 1 } {
                c.labels.extend(0..k as u32);
                c.aw.extend((0..k).map(|i| {
                    if i % 2 == side {
                        1.
                    } else if balanced {
                        0.5
                    } else {
                        0.1
                    }
                }));
                c.n.push(if balanced { 100. } else { 1. });
                c.starts.push(c.labels.len());
            }
            let mut stats = NutsStats::default();
            let mut sum = 0.;
            let mut central = 0;
            let warm = if s == 0.05 { 12 } else { super::super::WARMUP };
            for seed in 0..96 {
                let samples = pool.install(|| run_component(&c, seed, 30, 1, warm, &mut stats));
                for x in samples.chunks(k) {
                    let t = x.iter().step_by(2).sum::<f64>() / x.iter().sum::<f64>();
                    sum += t;
                    central += usize::from((0.1..0.9).contains(&t));
                }
            }
            if balanced {
                assert!((350..1100).contains(&central), "central draws {central}");
            } else {
                assert!((0.78..0.97).contains(&(sum / 2880.)));
            }
            assert_eq!(stats.exchange_proposals, 96 * 30 * ATTEMPTS as u64);
            assert_eq!(stats.global_da_sweeps, 96 * 30);
        }
    }

    #[test]
    fn sparse_exchange_counts_retained_sweeps() {
        let _guard = crate::nuts::tests::lock();
        let run = |s, threads| {
            let c = Comp {
                shape: vec![s; 5],
                starts: vec![0, 5],
                labels: (0..5).collect(),
                aw: vec![1.; 5],
                n: vec![200.],
            };
            let mut stats = NutsStats::default();
            let draws = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| run_component(&c, 100, 30, 2, 8, &mut stats));
            (draws, stats)
        };
        for s in [0.05, 0.15] {
            let one = run(s, 1);
            assert_eq!(one, run(s, 4));
            let st = one.1;
            assert_eq!(st.exchange_proposals, 60 * ATTEMPTS as u64);
            assert!(
                st.exchange_acceptances > 0 && st.exchange_acceptances <= st.exchange_proposals
            );
        }
        assert_eq!(run(0.5, 1).1.exchange_proposals, 0);
    }

    #[test]
    fn short_chains_leave_the_interior_of_a_tilted_six_cycle() {
        let _guard = crate::nuts::tests::lock();
        // Each edge sees x_i + x_(i+1). The likelihood is flat along
        // alternating transfers until a single row tilts it by 0.1+0.9T,
        // where T is the even share. By symmetry the tilted mean is
        // 1/2 + (0.9/0.55) Var_untilted(T). At this depth the variance
        // is very close to 1/4. Use loose bounds for a mixing regression.
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap();
        // Reference central probabilities for the last four rows are
        // roughly 0.105, 0.022, 0.025 and 0.541. The two neighboring
        // counts used to switch off every exchange at 82.
        for (s, depth, contrast, count, range) in [
            (0.05, 1e6, 0.1, 0., 0..40),
            (0.15, 1e6, 0.1, 0., 0..40),
            (0.05, 1e6, 0.1, 14., 100..800),
            (0.05, 1e4, 0.5, 81., 10..350),
            (0.05, 1e4, 0.5, 82., 10..350),
            (0.15, 1e4, 0.5, 80., 1550..2600),
        ] {
            let mut c = Comp {
                shape: vec![s; 6],
                starts: vec![0, 2, 4, 6, 8, 10, 12, 18],
                labels: (0..6).flat_map(|i| [i, (i + 1) % 6]).chain(0..6).collect(),
                aw: vec![1.; 12]
                    .into_iter()
                    .chain([1., contrast].repeat(3))
                    .collect(),
                n: vec![depth; 6].into_iter().chain([1.]).collect(),
            };
            if count > 0. {
                c.n[6] = count;
                c.n.push(count);
                c.starts.push(24);
                c.labels.extend(0..6);
                c.aw.extend([contrast, 1.].repeat(3));
            }
            let mut stats = NutsStats::default();
            let mut total = 0.;
            let mut central = 0;
            for seed in 0..128 {
                let warmup = if s == 0.05 { 12 } else { super::super::WARMUP };
                let draws = pool.install(|| run_component(&c, seed, 30, 1, warmup, &mut stats));
                for x in draws.as_chunks::<6>().0 {
                    let t = x.iter().step_by(2).sum::<f64>() / x.iter().sum::<f64>();
                    total += t;
                    central += usize::from((0.1..0.9).contains(&t));
                }
            }
            assert!(range.contains(&central), "central draws {central}");
            if count == 0. {
                let mean = total / (128. * 30.);
                assert!((0.84..0.97).contains(&mean), "tilted mean {mean}");
            }
            assert!(stats.exchange_proposals > 0);
        }
    }
}
