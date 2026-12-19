//! On a simplex of fixed total T, the prior proposes Dirichlet shares.
//! For row c with outside mass d the rejection envelope replaces every
//! coefficient by the row maximum M. The acceptance factor is
//! ((d + sum A_i x_i)/(d + MT))^n. Nonnegative offsets only improve the
//! worst-case bound. Failed attempts never replace the current shares.
use super::hmc::Rng;
use rand_distr::{Distribution, Gamma, Open01};

pub(super) struct Simplex<'a> {
    pub efficient: bool,
    labels: &'a [u32],
    weights: &'a [f64],
    shapes: Vec<Gamma<f64>>,
    tilted: Vec<(usize, usize, usize, f64, f64)>,
}

impl<'a> Simplex<'a> {
    // Layout coalesces repeated labels, so a row of length k covers all k.
    pub fn new(
        shape: &[f64],
        starts: &[usize],
        labels: &'a [u32],
        weights: &'a [f64],
        counts: &[f64],
    ) -> Option<Self> {
        // Block rows are ordered by count. Try a joint refresh when
        // the largest row spans the block. Smaller rows may omit labels.
        if !counts.is_empty() && labels.len() - starts[counts.len() - 1] != shape.len() {
            return None;
        }
        let mut limit = 0.;
        let mut tilted = Vec::new();
        for (ci, &n) in counts.iter().enumerate() {
            let (s, e) = (starts[ci], starts[ci + 1]);
            let w = &weights[s..e];
            let max = w.iter().copied().fold(0., f64::max);
            let min = if e - s == shape.len() {
                w.iter().copied().fold(f64::INFINITY, f64::min)
            } else {
                0.
            };
            if !(max > 0. && max.is_finite()) {
                return None;
            }
            if max != min {
                limit += n * ((max - min) / min).ln_1p();
                tilted.push((ci, s, e, max, n));
            }
        }
        let shapes = shape.iter().map(|&s| Gamma::new(s, 1.).unwrap()).collect();
        // A single linear tilt integrates exactly under Dirichlet shares.
        // This flag only chooses the total update, never eligibility.
        let efficient = limit <= std::f64::consts::LN_2
            || matches!(tilted.as_slice(),&[(_,s,e,m,1.)] if
            (s..e).map(|j|shape[labels[j] as usize]*(weights[j]/m)).sum::<f64>() >= 0.5*shape.iter().sum::<f64>());
        Some(Self {
            efficient,
            shapes,
            labels,
            weights,
            tilted,
        })
    }

    /// A tighter envelope for complete components. Rescale each varying
    /// row to max 1, write W for their count-weighted average and B=max W.
    /// With n total varying observations, the weighted AM-GM inequality
    /// bounds the likelihood on shares f by (W.f)^n. Draw independent
    /// Gammas with rates r_i = 1 + n/A - c W_i/B and normalize (A=sum
    /// of shapes). This proposal is proportional to (r.f)^(-A) times
    /// Dirichlet. With u = r.f - 1 the combined acceptance is
    /// (1+u)^A (c A/(n B))^n * likelihood <= (1+u)^A (1-Au/n)^n <= 1.
    /// Choose c so the mean unnormalized Gamma total is A. This improves
    /// overlap but is immaterial to the bound. Store the constant needed for the log ratio.
    pub fn rates(&self, shape: &[f64]) -> Option<(Vec<f64>, f64, f64)> {
        if self.tilted.is_empty() {
            return None;
        }
        let a = shape.iter().sum::<f64>();
        let n = self.tilted.iter().map(|x| x.4).sum::<f64>();
        let mut loss = vec![0.; shape.len()];
        for &(_, s, e, m, count) in &self.tilted {
            for j in s..e {
                loss[self.labels[j] as usize] += count / n * ((m - self.weights[j]) / m);
            }
        }
        let least = loss.iter().copied().fold(1., f64::min);
        if least >= 1. {
            return None;
        }
        for x in &mut loss {
            *x = (*x - least) / (1. - least);
        }
        let (mut lo, mut hi) = (0., 1.);
        for _ in 0..52 {
            let base = 0.5 * (lo + hi);
            let c = 1. - base + n / a;
            if shape
                .iter()
                .zip(&loss)
                .map(|(x, v)| x / (base + c * v))
                .sum::<f64>()
                > a
            {
                lo = base;
            } else {
                hi = base;
            }
        }
        for v in &mut loss {
            *v = hi + (1. - hi + n / a) * *v;
        }
        Some((loss, a, ((1. - hi) * a / n + least) / (1. - least)))
    }

    /// On failure discard the scratch row. Success probability depends only
    /// on the fixed total, offsets and model. It never depends on old shares.
    pub fn draw(
        &self,
        row: &mut [f64],
        total: f64,
        off: &[f64],
        rng: &mut Rng,
        rates: Option<&(Vec<f64>, f64, f64)>,
        attempts: usize,
    ) -> bool {
        for _ in 0..attempts {
            for (v, d) in row.iter_mut().zip(&self.shapes) {
                *v = d.sample(rng);
            }
            if let Some((r, _, _)) = rates {
                debug_assert!(off.is_empty());
                for (v, rate) in row.iter_mut().zip(r) {
                    *v /= rate;
                }
            }
            let sum = row.iter().sum::<f64>();
            let mut log_accept = 0.;
            if let Some((r, a, _)) = rates {
                let u = row
                    .iter()
                    .zip(r)
                    .map(|(x, rate)| x * (rate - 1.))
                    .sum::<f64>()
                    / sum;
                log_accept = a * u.ln_1p();
            }
            for &(ci, s, e, max, n) in &self.tilted {
                let loss = if e - s == row.len() {
                    (s..e)
                        .map(|j| row[self.labels[j] as usize] * ((max - self.weights[j]) / max))
                        .sum::<f64>()
                        / sum
                } else {
                    // Absent labels have zero coefficient. They still
                    // contribute to the block total in the envelope.
                    1. - (s..e)
                        .map(|j| row[self.labels[j] as usize] * (self.weights[j] / max))
                        .sum::<f64>()
                        / sum
                };
                if let Some((_, _, scale)) = rates {
                    log_accept += n * (scale - (1. + scale) * loss).ln_1p();
                } else {
                    let fraction = if off.is_empty() || off[ci] == 0. {
                        1.
                    } else {
                        1. / (1. + off[ci] / max / total)
                    };
                    log_accept += n * (-loss * fraction).ln_1p();
                }
            }
            let u: f64 = Open01.sample(rng);
            if !(sum > 0. && sum.is_finite() && log_accept.is_finite() && u.ln() <= log_accept) {
                continue;
            }
            for v in row {
                *v = total * (*v / sum);
            }
            return true;
        }
        false
    }
}
