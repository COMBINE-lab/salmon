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
    pub v0: f64,
    pub c: f64,
    pub tau: f64,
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
        Self { ts, v0, c, tau }
    }
    #[inline]
    pub fn theta(&self, w: f64) -> f64 {
        self.ts * self.tau * softplus((self.v0 + self.c * w) / self.tau)
    }
    #[inline]
    pub fn w_of(&self, theta: f64) -> f64 {
        let x = theta.max(1e-300) / (self.ts * self.tau);
        let v = self.tau * if x > 30.0 { x } else { x.exp_m1().ln() };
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
}

impl<'a> Target<'a> {
    pub fn new(b: &'a Block, map: Vec<Sp>, metric: Metric, off: Vec<f64>) -> Self {
        let k = b.k();
        Self {
            b,
            map,
            metric,
            w: vec![0.0; k],
            theta: vec![0.0; k],
            gw: vec![0.0; k],
            evals: 0,
            off,
            sg: vec![1.0; k],
            lsg: vec![0.0; k],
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

    /// `ν` from `w`, with the sigmoid and log-sigmoid of each map argument (for
    /// the gradient and the Jacobian): one `exp` and one `ln_1p` per
    /// coordinate, none in the linear regime (`v > 36`, where `softplus(v) ==
    /// v` in f64).
    fn theta_and_aux(&mut self, w: &[f64], theta: &mut [f64]) {
        for i in 0..w.len() {
            let Sp { ts, v0, c, tau } = self.map[i];
            let v = (v0 + c * w[i]) / tau;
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
