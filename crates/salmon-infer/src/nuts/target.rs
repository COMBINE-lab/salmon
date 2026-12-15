//! The log density of one block's conditional posterior, in the whitened
//! coordinates NUTS moves in.
//!
//! Each transcript `i` of a block is mapped from an unconstrained `v` by a
//! scaled softplus, `ν_i = ts·τ·softplus((v0 + c·w_i)/τ)`: power-law in `ν`
//! (`ν ∝ e^{v/τ}`) below about `ts·τ`, linear above, with no boundary. `ts =
//! max(10, 1.5·√ν*)` places the bend relative to the mode `ν*`, and `τ =
//! min(1, shape)` keeps the low-`ν` tail of a weakly supported transcript from
//! getting heavier than an exponential in `v`. `w = L⁻ᵀ z` whitens by the
//! block's Laplace precision (dense Cholesky `L`), or by its diagonal when the
//! dense precision is not numerically positive definite.

use super::model::Block;

/// One coordinate's softplus map: `ν = ts·τ·softplus((v0 + c·w)/τ)`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Sp {
    pub ts: f64,
    // Constant over all leapfrog steps. Compressed maps have tau = 1.
    log_scale: f64,
    pub v0: f64,
    pub c: f64,
    pub tau: f64,
    /// tail compression (small priors, `kap == 0` = none): the softplus
    /// argument is `x(y) = yc + (a·y − b·√(y² + kap·wd²)) / kap`, `y = v0 +
    /// c·w`, `a = (1 + kap)/2`, `b = (1 − kap)/2` — the inverse of the
    /// hyperbola `y = a·t + b·√(t² + wd²)`, `t = x − yc`, whose slope `dy/dx`
    /// falls smoothly from 1 above `yc` to `kap` (the shape) below it
    pub kap: f64,
    pub yc: f64,
    pub wd: f64,
}

/// `softplus(v) = ln(1 + e^v)` with the same branches as
/// [`Target::theta_and_aux`], so a recorded `ν` and the kernel's agree bit for
/// bit.
fn softplus(v: f64) -> f64 {
    if v > 36.0 {
        v
    } else if v < -36.0 {
        v.exp()
    } else {
        let l1 = (-v.abs()).exp().ln_1p();
        if v >= 0.0 {
            v + l1
        } else {
            l1
        }
    }
}

fn sigmoid(v: f64) -> f64 {
    1.0 / (1.0 + (-v).exp())
}

impl Sp {
    /// The map centred on `theta0` (`w = 0` ↦ `theta0`, with unit slope in
    /// `log ν` there).
    pub fn new(theta0: f64, ts: f64, tau: f64) -> Self {
        let x = theta0 / (ts * tau);
        let v0 = tau * if x > 30.0 { x } else { x.exp_m1().ln() };
        let c = theta0 / (ts * sigmoid(v0 / tau));
        Self {
            ts,
            log_scale: (ts * tau).ln(),
            v0,
            c,
            tau,
            kap: 0.0,
            yc: 0.0,
            wd: 1.0,
        }
    }
    /// The tail-compressed map: `ν = ts·softplus(x(y))`, `y = y0 + w` with
    /// `y0 ↦ theta0`. Log-linear below `ts`, linear above; for `shape < 1`
    /// the slope of `log ν` in `y` rises from 1 to `1/shape` around `nu_c`
    /// (over `delta` in `log ν`), so the prior's `ν^shape` tail is `e^y`.
    pub fn compressed(theta0: f64, ts: f64, shape: f64, nu_c: f64, delta: f64) -> Self {
        let mut m = Self {
            ts,
            log_scale: ts.ln(),
            v0: 0.0,
            c: 1.0,
            tau: 1.0,
            kap: 0.0,
            yc: 0.0,
            wd: delta,
        };
        if shape < 1.0 && nu_c > 0.0 {
            m.kap = shape;
            m.yc = (nu_c / ts).ln();
        }
        m.v0 = m.w_of(theta0);
        m
    }
    /// `x(y)`, `x'(y)` and `x''(y)/x'(y)` of the compression.
    #[inline]
    fn compress(&self, y: f64) -> (f64, f64, f64) {
        let s = self.kap;
        let (a, b) = (0.5 * (1.0 + s), 0.5 * (1.0 - s));
        let q2 = y * y + s * self.wd * self.wd;
        let q = q2.sqrt();
        let x = self.yc + (a * y - b * q) / s;
        let xp = (a - b * y / q) / s;
        let xpp = -b * self.wd * self.wd / (q2 * q);
        (x, xp, xpp / xp)
    }
    #[inline]
    pub fn theta(&self, w: f64) -> f64 {
        if self.kap != 0.0 {
            return self.ts * softplus(self.compress(self.v0 + self.c * w).0);
        }
        self.ts * self.tau * softplus((self.v0 + self.c * w) / self.tau)
    }
    /// [`w_of`](Self::w_of) from `ln ν`, exact however small `ν` is: below
    /// `e^-30 · ts` the softplus is its argument's exponential, so the map's
    /// argument is `ln ν − ln ts` without forming `ν`.
    pub fn w_of_ln(&self, ln_theta: f64) -> f64 {
        let lx = ln_theta - self.log_scale;
        if self.kap == 0.0 || lx > -30.0 {
            return self.w_of(ln_theta.exp());
        }
        let s = self.kap;
        let t = self.tau * lx - self.yc;
        let y = 0.5 * (1.0 + s) * t + 0.5 * (1.0 - s) * (t * t + self.wd * self.wd).sqrt();
        (y - self.v0) / self.c
    }
    /// `d ln ν / dw` at `w`: the map's local scale, used to express a
    /// precision in `log ν` coordinates in the map's own coordinates.
    pub fn dln_theta(&self, w: f64) -> f64 {
        let y = (self.v0 + self.c * w) / self.tau;
        let (x, xp) = if self.kap != 0.0 {
            let (x, xp, _) = self.compress(y);
            (x, xp)
        } else {
            (y, 1.0)
        };
        // ν = ts·τ·softplus(x): d ln ν / dx = sigmoid(x) / softplus(x),
        // which tends to 1 as x → −∞ (both factors are e^x there).
        let r = if x < -30.0 {
            1.0
        } else {
            sigmoid(x) / softplus(x)
        };
        self.c / self.tau * xp * r
    }
    #[inline]
    pub fn w_of(&self, theta: f64) -> f64 {
        let x = theta.max(1e-300) / (self.ts * self.tau);
        let v = self.tau * if x > 30.0 { x } else { x.exp_m1().ln() };
        if self.kap != 0.0 {
            let s = self.kap;
            let t = v - self.yc;
            let y = 0.5 * (1.0 + s) * t + 0.5 * (1.0 - s) * (t * t + self.wd * self.wd).sqrt();
            return (y - self.v0) / self.c;
        }
        (v - self.v0) / self.c
    }
}

/// How `w` is obtained from the whitened `z`.
pub(crate) enum Metric {
    /// `w = L⁻ᵀ z` with `L` the lower Cholesky factor (row-major) of the
    /// block's Laplace precision
    Dense(Vec<f64>),
    /// `w_i = s_i z_i`
    Diag(Vec<f64>),
}

/// A block's conditional log density and its state.
pub(crate) struct Target<'a> {
    pub b: &'a Block,
    pub map: Vec<Sp>,
    pub metric: Metric,
    pub w: Vec<f64>,
    /// `ν` at the last evaluated / set point
    pub theta: Vec<f64>,
    gw: Vec<f64>,
    /// gradient evaluations (one class pass each)
    pub evals: u64,
    /// per class, the denominator mass of members outside this block
    pub off: Vec<f64>,
    sg: Vec<f64>,
    lsg: Vec<f64>,
    /// tail-compressed members: `x'` and `x''/x'` at the last point
    gp: Vec<f64>,
    gj: Vec<f64>,
}

impl<'a> Target<'a> {
    pub fn new(b: &'a Block, map: Vec<Sp>, metric: Metric, off: Vec<f64>) -> Self {
        Self::buffers(b, map, metric, off, b.k())
    }

    // Conditional allocation and exact draws need rates and offsets only.
    pub fn conditional(b: &'a Block, off: Vec<f64>) -> Self {
        Self::buffers(b, Vec::new(), Metric::Diag(Vec::new()), off, 0)
    }

    fn buffers(b: &'a Block, map: Vec<Sp>, metric: Metric, off: Vec<f64>, k: usize) -> Self {
        Self {
            b,
            map,
            metric,
            w: vec![0.0; k],
            theta: vec![0.0; b.k()],
            gw: vec![0.0; k],
            evals: 0,
            off,
            sg: vec![1.0; k],
            lsg: vec![0.0; k],
            gp: vec![1.0; k],
            gj: vec![0.0; k],
        }
    }

    /// `w = T z`
    fn w_of(&self, z: &[f64], w: &mut [f64]) {
        let k = z.len();
        match &self.metric {
            Metric::Diag(s) => {
                for i in 0..k {
                    w[i] = s[i] * z[i];
                }
            }
            Metric::Dense(l) => {
                for i in (0..k).rev() {
                    let mut v = z[i];
                    for j in i + 1..k {
                        v -= l[j * k + i] * w[j];
                    }
                    w[i] = v / l[i * k + i];
                }
            }
        }
    }

    /// `z = T⁻¹ w`
    pub fn z_of_w(&self, w: &[f64], z: &mut [f64]) {
        let k = w.len();
        match &self.metric {
            Metric::Diag(s) => {
                for i in 0..k {
                    z[i] = w[i] / s[i];
                }
            }
            Metric::Dense(l) => {
                for i in 0..k {
                    let mut v = 0.0;
                    for j in i..k {
                        v += l[j * k + i] * w[j];
                    }
                    z[i] = v;
                }
            }
        }
    }

    /// The whitened coordinates of `theta`.
    pub fn z_of_theta(&self, theta: &[f64], z: &mut [f64]) {
        let w: Vec<f64> = theta
            .iter()
            .zip(&self.map)
            .map(|(&t, m)| m.w_of(t))
            .collect();
        self.z_of_w(&w, z);
    }

    /// The whitened coordinate of member `i` alone at `ν = exp(ln_theta_i)`
    /// (which may be far below what f64 holds as `ν`), written into
    /// `z[i]`. Only for the diagonal metric, where a member's coordinate does
    /// not depend on the others.
    pub fn z_of_ln_at(&self, i: usize, ln_theta_i: f64, z: &mut [f64]) {
        match &self.metric {
            Metric::Diag(s) => z[i] = self.map[i].w_of_ln(ln_theta_i) / s[i],
            Metric::Dense(_) => unreachable!("pair moves run only under the diagonal metric"),
        }
    }

    /// `ν` from `w`, with the sigmoid and log-sigmoid of each map argument (for
    /// the gradient and the Jacobian): one `exp` and one `ln_1p` per
    /// coordinate, none in the linear regime (`v > 36`, where `softplus(v) ==
    /// v` in f64).
    fn theta_and_aux(&mut self, w: &[f64], theta: &mut [f64]) {
        for i in 0..w.len() {
            let Sp {
                ts,
                v0,
                c,
                tau,
                kap,
                ..
            } = self.map[i];
            let mut v = (v0 + c * w[i]) / tau;
            if kap != 0.0 {
                let (xv, xp, xr) = self.map[i].compress(v);
                self.gp[i] = xp;
                self.gj[i] = xr;
                v = xv;
            }
            if v > 36.0 {
                theta[i] = ts * tau * v;
                self.sg[i] = 1.0;
                self.lsg[i] = 0.0;
            } else if v < -36.0 {
                let e = v.exp();
                theta[i] = ts * tau * e;
                self.sg[i] = e;
                self.lsg[i] = v;
            } else {
                let e = (-v.abs()).exp();
                let l1 = e.ln_1p();
                if v >= 0.0 {
                    theta[i] = ts * tau * (v + l1);
                    self.sg[i] = 1.0 / (1.0 + e);
                    self.lsg[i] = -l1;
                } else {
                    theta[i] = ts * tau * l1;
                    self.sg[i] = e / (1.0 + e);
                    self.lsg[i] = v - l1;
                }
            }
        }
    }

    /// Log density at `self.w` (Jacobian included) and, when `gz` is given, its
    /// gradient with respect to `z`. `fuse` = (the component's class
    /// denominators, this block's component class ids): the out-of-block
    /// offsets are then refreshed inside this pass (`off = dall − in-block
    /// sum` at the current point) instead of a separate one.
    fn eval_w(&mut self, gz: Option<&mut [f64]>, fuse: Option<(&[f64], &[u32])>) -> f64 {
        let b = self.b;
        let k = b.k();
        let w = std::mem::take(&mut self.w);
        let mut theta = std::mem::take(&mut self.theta);
        self.theta_and_aux(&w, &mut theta);
        self.evals += 1;
        let mut lp = 0.0;
        let gw = &mut self.gw;
        gw.iter_mut().for_each(|v| *v = 0.0);
        // One CSR pass. Σ_c n_c ln d_c is accumulated as n · ln(Π d_c) over
        // runs of equal n (the block's classes are sorted by count), flushed
        // before the product can leave [1e-200, 1e200]: one ln per run instead
        // of one per class.
        let mut prod = 1.0f64;
        let mut cur_n = 0.0f64;
        for ci in 0..b.ncls() {
            let (s, e) = b.span(ci);
            let labels = &b.labels[s..e];
            let aw = &b.aw[s..e];
            let mut ins = 0.0;
            for (&l, &a) in labels.iter().zip(aw) {
                ins += theta[l as usize] * a;
            }
            let d = match fuse {
                Some((dall, cls)) => {
                    let o = (dall[cls[ci] as usize] - ins).max(0.0);
                    self.off[ci] = o;
                    o + ins
                }
                None => self.off[ci] + ins,
            };
            let n = b.n[ci];
            let t = prod * d;
            if n == cur_n && t > 1e-200 && t < 1e200 {
                prod = t;
            } else {
                lp += cur_n * prod.ln();
                cur_n = n;
                prod = d;
            }
            let inv = n / d;
            for (&l, &a) in labels.iter().zip(aw) {
                gw[l as usize] += a * inv;
            }
        }
        lp += cur_n * prod.ln();
        // (shape_i − 1) ln ν_i − ν_i, with the same product trick over runs of
        // equal exponents
        let mut pe = 1.0f64;
        let mut cur_al = 0.0f64;
        for i in 0..k {
            let al = b.shape[i] - 1.0;
            let t = theta[i];
            if self.map[i].kap != 0.0 {
                // a tail-compressed member: (shape − 1) ln ν from the map's
                // log-softplus, finite even where ν underflows; the gradient
                // in the log regime without the 0/0 of (al/ν)·(dν/dw)
                let Sp { ts, c, .. } = self.map[i];
                let (sg, lsg, gp) = (self.sg[i], self.lsg[i], self.gp[i]);
                // ln softplus(x): x itself deep in the tail (lsg = x there)
                let lsp = if sg < 1e-15 { lsg } else { (t / ts).ln() };
                lp += al * (self.map[i].log_scale + lsp) - t + lsg + gp.ln();
                // d ln ν / dx = σ(x) / softplus(x) → 1 in the tail
                let dlog = if sg < 1e-15 { 1.0 } else { sg * ts / t };
                gw[i] = c * (gp * (al * dlog + (gw[i] - 1.0) * ts * sg + (1.0 - sg)) + self.gj[i]);
                continue;
            }
            let gth = if al != 0.0 { al / t } else { 0.0 } - 1.0 + gw[i];
            if al != 0.0 {
                let q = pe * t;
                if al == cur_al && q > 1e-200 && q < 1e200 {
                    pe = q;
                } else {
                    lp += cur_al * pe.ln();
                    cur_al = al;
                    pe = t;
                }
            }
            lp -= t;
            let Sp { ts, c, tau, .. } = self.map[i];
            let sg = self.sg[i];
            lp += self.lsg[i];
            gw[i] = gth * ts * sg * c + c * (1.0 - sg) / tau;
        }
        if cur_al != 0.0 {
            lp += cur_al * pe.ln();
        }
        self.w = w;
        self.theta = theta;
        if !lp.is_finite() {
            return f64::NEG_INFINITY;
        }
        if let Some(gz) = gz {
            match &self.metric {
                Metric::Diag(s) => {
                    for i in 0..k {
                        gz[i] = s[i] * self.gw[i];
                    }
                }
                Metric::Dense(l) => {
                    for i in 0..k {
                        let mut v = self.gw[i];
                        let row = &l[i * k..i * k + i];
                        for j in 0..i {
                            v -= row[j] * gz[j];
                        }
                        gz[i] = v / l[i * k + i];
                    }
                }
            }
        }
        lp
    }

    /// Log density and gradient at `z`.
    pub fn eval(&mut self, z: &[f64], gz: &mut [f64]) -> f64 {
        let mut w = std::mem::take(&mut self.w);
        self.w_of(z, &mut w);
        self.w = w;
        self.eval_w(Some(gz), None)
    }

    /// [`eval`](Self::eval), refreshing the out-of-block offsets from the
    /// component's class denominators in the same pass.
    pub fn eval_fused(&mut self, z: &[f64], gz: &mut [f64], dall: &[f64], cls: &[u32]) -> f64 {
        let mut w = std::mem::take(&mut self.w);
        self.w_of(z, &mut w);
        self.w = w;
        self.eval_w(Some(gz), Some((dall, cls)))
    }

    /// `ν` at `z` into `self.theta`.
    pub fn set_theta(&mut self, z: &[f64]) {
        let mut w = std::mem::take(&mut self.w);
        self.w_of(z, &mut w);
        for (i, t) in self.theta.iter_mut().enumerate() {
            *t = self.map[i].theta(w[i]);
        }
        self.w = w;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The tail-compressed map inverts, and the log density's gradient
    /// matches finite differences in every regime (deep tail, compression
    /// zone, logarithmic, bend, linear).
    #[test]
    fn compressed_map_gradient_and_inverse() {
        let b = Block {
            shape: vec![0.05, 0.3, 4.0],
            starts: vec![0, 3, 5],
            labels: vec![0, 1, 2, 0, 2],
            aw: vec![1e-3, 1.2e-3, 0.9e-3, 2e-3, 1e-3],
            n: vec![400.0, 30.0],
            parent: vec![0, 1, 2],
            cls: vec![0, 1],
        };
        let maps = |th: &[f64]| -> Vec<Sp> {
            (0..3)
                .map(|i| Sp::compressed(th[i], 25.0, b.shape[i], 0.02, 2.0 / b.shape[i].sqrt()))
                .collect()
        };
        for th in [
            [1e-250, 1e-3, 300.0],
            [1e-12, 2.0, 80.0],
            [0.003, 1e-40, 500.0],
            [0.5, 24.0, 3.0],
            [30.0, 400.0, 1e-2],
        ] {
            let map = maps(&th);
            for (m, &t) in map.iter().zip(&th) {
                let back = m.theta(m.w_of(t));
                assert!(((back - t) / t).abs() < 1e-10, "{t} -> {back}");
                assert!((m.theta(0.0) - t).abs() < 1e-8 * t);
                for w in [-3.0, -0.4, 0.0, 0.7, 2.5] {
                    let h = 1e-6;
                    let fd = (m.theta(w + h).ln() - m.theta(w - h).ln()) / (2.0 * h);
                    let an = m.dln_theta(w);
                    assert!(
                        (fd - an).abs() < 1e-6 * (1.0 + an.abs()),
                        "{t} at {w}: {an} vs {fd}"
                    );
                }
            }
            let mut tg = Target::new(&b, map, Metric::Diag(vec![0.7, 1.3, 0.4]), vec![0.02, 0.0]);
            let z0 = [0.3, -0.2, 0.1];
            let mut g = vec![0.0; 3];
            let lp = tg.eval(&z0, &mut g);
            assert!(lp.is_finite(), "{th:?}");
            for i in 0..3 {
                let h = 1e-5;
                let mut zp = z0;
                let mut zm = z0;
                zp[i] += h;
                zm[i] -= h;
                let mut scratch = vec![0.0; 3];
                let fd = (tg.eval(&zp, &mut scratch) - tg.eval(&zm, &mut scratch)) / (2.0 * h);
                assert!(
                    (fd - g[i]).abs() < 1e-5 * (1.0 + g[i].abs()),
                    "{th:?} coordinate {i}: gradient {} vs finite difference {fd}",
                    g[i]
                );
            }
        }
    }

    /// The same over a few thousand random points: shapes from 0.001 to 1,
    /// `ν` from 1e-280 to 1e6, and the gradient at random `z`.
    #[test]
    fn compressed_map_random_points() {
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let mut unif = move || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((state >> 11) as f64 + 0.5) / (1u64 << 53) as f64
        };
        for _ in 0..3000 {
            let shape = 10f64.powf(-3.0 * unif());
            let ts = 10f64.powf(1.0 + 2.0 * unif());
            let delta = 2.0 / shape.sqrt();
            let m = Sp::compressed(
                10f64.powf(-3.0 + 6.0 * unif()),
                ts,
                shape,
                (-0.5 * delta).exp(),
                delta,
            );
            let t = 10f64.powf(-280.0 + 286.0 * unif());
            let back = m.theta(m.w_of(t));
            assert!(
                ((back - t) / t).abs() < 1e-9,
                "shape {shape} ts {ts}: {t} -> {back}"
            );
        }
        let b = Block {
            shape: vec![0.004, 0.05, 0.6, 3.0],
            starts: vec![0, 4, 6, 8],
            labels: vec![0, 1, 2, 3, 0, 3, 1, 2],
            aw: vec![1e-3, 1.2e-3, 0.9e-3, 1e-3, 2e-3, 1e-3, 4e-4, 3e-3],
            n: vec![400.0, 30.0, 7.0],
            parent: vec![0, 1, 2, 3],
            cls: vec![0, 1, 2],
        };
        let mut checked = 0;
        for _ in 0..400 {
            let map: Vec<Sp> = (0..4)
                .map(|i| {
                    let sh = b.shape[i];
                    let delta = 2.0 / sh.min(1.0).sqrt();
                    Sp::compressed(
                        10f64.powf(-2.0 + 4.0 * unif()),
                        10f64.powf(1.0 + 1.5 * unif()),
                        sh,
                        (-0.5 * delta).exp(),
                        delta,
                    )
                })
                .collect();
            let mut tg = Target::new(
                &b,
                map,
                Metric::Diag(vec![0.7, 1.3, 0.4, 1.0]),
                vec![0.02, 0.0, 0.5],
            );
            let z0: Vec<f64> = (0..4).map(|_| 60.0 * unif() - 45.0).collect();
            let mut g = vec![0.0; 4];
            let lp = tg.eval(&z0, &mut g);
            if !lp.is_finite() {
                continue;
            }
            checked += 1;
            for i in 0..4 {
                let h = 1e-5;
                let (mut zp, mut zm) = (z0.clone(), z0.clone());
                zp[i] += h;
                zm[i] -= h;
                let mut scratch = vec![0.0; 4];
                let fd = (tg.eval(&zp, &mut scratch) - tg.eval(&zm, &mut scratch)) / (2.0 * h);
                assert!(
                    (fd - g[i]).abs() < 2e-4 * (1.0 + g[i].abs()),
                    "z {z0:?} coordinate {i}: gradient {} vs finite difference {fd}",
                    g[i]
                );
            }
        }
        assert!(checked > 300, "{checked}");
    }
}
