//! The No-U-Turn sampler (multinomial NUTS with the generalised U-turn
//! criterion, Betancourt 2017, as in Stan) over a block's whitened
//! coordinates, plus Nesterov dual averaging of the step size.

use rand_distr::{Distribution, Open01, StandardNormal};
use rand_pcg::Pcg64Mcg;

use super::target::Target;

pub(crate) type Rng = Pcg64Mcg;

#[inline]
fn unif(rng: &mut Rng) -> f64 {
    Open01.sample(rng)
}

#[inline]
pub(crate) fn norm(rng: &mut Rng) -> f64 {
    StandardNormal.sample(rng)
}

thread_local! {
    /// Scratch vectors recycled across tree builds on this thread; the
    /// recursion would otherwise allocate a handful of vectors per node.
    static POOL: std::cell::RefCell<Vec<Vec<f64>>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// A length-`k` vector from the pool. Its contents are unspecified: callers
/// overwrite or zero it before reading.
fn pool_take(k: usize) -> Vec<f64> {
    let mut v = POOL.with(|p| p.borrow_mut().pop()).unwrap_or_default();
    v.resize(k, 0.0);
    v
}

fn pool_put(v: Vec<f64>) {
    if v.capacity() > 0 {
        POOL.with(|p| {
            let mut p = p.borrow_mut();
            if p.len() < 256 {
                p.push(v)
            }
        });
    }
}

/// A pooled scratch vector, returned to the pool on drop.
struct Pv(Vec<f64>);

impl Pv {
    fn zeros(k: usize) -> Pv {
        let mut v = pool_take(k);
        v.iter_mut().for_each(|x| *x = 0.0);
        Pv(v)
    }
    /// unspecified contents; must be fully written before it is read
    fn scratch(k: usize) -> Pv {
        Pv(pool_take(k))
    }
    fn of(src: &[f64]) -> Pv {
        let mut v = pool_take(src.len());
        v.copy_from_slice(src);
        Pv(v)
    }
}

impl std::ops::Deref for Pv {
    type Target = Vec<f64>;
    fn deref(&self) -> &Vec<f64> {
        &self.0
    }
}

impl std::ops::DerefMut for Pv {
    fn deref_mut(&mut self) -> &mut Vec<f64> {
        &mut self.0
    }
}

impl Drop for Pv {
    fn drop(&mut self) {
        pool_put(std::mem::take(&mut self.0));
    }
}

/// A phase-space point: position, momentum, gradient, log density.
pub(crate) struct Pt {
    pub z: Vec<f64>,
    pub r: Vec<f64>,
    pub g: Vec<f64>,
    pub lp: f64,
}

impl Drop for Pt {
    fn drop(&mut self) {
        pool_put(std::mem::take(&mut self.z));
        pool_put(std::mem::take(&mut self.r));
        pool_put(std::mem::take(&mut self.g));
    }
}

impl Pt {
    pub fn new(z: Vec<f64>) -> Self {
        let k = z.len();
        Self {
            z,
            r: vec![0.0; k],
            g: vec![0.0; k],
            lp: 0.0,
        }
    }
    fn copy_from(&mut self, o: &Pt) {
        self.z.copy_from_slice(&o.z);
        self.r.copy_from_slice(&o.r);
        self.g.copy_from_slice(&o.g);
        self.lp = o.lp;
    }
    fn clone_pt(&self) -> Pt {
        let (mut z, mut r, mut g) = (
            pool_take(self.z.len()),
            pool_take(self.r.len()),
            pool_take(self.g.len()),
        );
        z.copy_from_slice(&self.z);
        r.copy_from_slice(&self.r);
        g.copy_from_slice(&self.g);
        Pt {
            z,
            r,
            g,
            lp: self.lp,
        }
    }
}

#[inline]
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn lse(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    if b == f64::NEG_INFINITY {
        return a;
    }
    let m = a.max(b);
    m + ((a - m).exp() + (b - m).exp()).ln()
}

/// Nesterov dual averaging of the log step size toward a target acceptance
/// statistic `delta` (Hoffman & Gelman 2014, Stan's constants).
pub(crate) struct DualAvg {
    mu: f64,
    hbar: f64,
    xbar: f64,
    t: f64,
    delta: f64,
}

impl DualAvg {
    pub fn new(eps: f64, delta: f64) -> Self {
        Self {
            mu: (10.0 * eps).ln(),
            hbar: 0.0,
            xbar: 0.0,
            t: 0.0,
            delta,
        }
    }
    /// Record one transition's acceptance statistic; returns the next step size.
    pub fn update(&mut self, accept: f64) -> f64 {
        self.t += 1.0;
        let a = if accept.is_finite() {
            accept.min(1.0)
        } else {
            0.0
        };
        let w = 1.0 / (self.t + 10.0);
        self.hbar = (1.0 - w) * self.hbar + w * (self.delta - a);
        let x = self.mu - self.hbar * self.t.sqrt() / 0.05;
        let eta = self.t.powf(-0.75);
        self.xbar = (1.0 - eta) * self.xbar + eta * x;
        x.exp()
    }
    /// The averaged step size to sample with once adaptation ends.
    pub fn final_eps(&self) -> f64 {
        self.xbar.exp()
    }
}

/// Energy error beyond which a trajectory is declared divergent (Stan's).
const DIVERGENCE_ENERGY: f64 = 1000.0;

/// One NUTS kernel: step size, depth cap, and the last transition's outcome.
pub(crate) struct Nuts {
    pub eps: f64,
    pub max_depth: usize,
    pub n_leap: u64,
    sum_metro: f64,
    pub divergent: bool,
}

impl Nuts {
    pub fn new(eps: f64, max_depth: usize) -> Self {
        Self {
            eps,
            max_depth,
            n_leap: 0,
            sum_metro: 0.0,
            divergent: false,
        }
    }

    /// One leapfrog step of size `e` (negative to integrate backward).
    fn leapfrog(&mut self, tgt: &mut Target, s: &mut Pt, e: f64) {
        let k = s.z.len();
        for i in 0..k {
            s.r[i] += 0.5 * e * s.g[i];
        }
        for i in 0..k {
            s.z[i] += e * s.r[i];
        }
        s.lp = tgt.eval(&s.z, &mut s.g);
        for i in 0..k {
            s.r[i] += 0.5 * e * s.g[i];
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn build(
        &mut self,
        tgt: &mut Target,
        depth: usize,
        s: &mut Pt,
        prop: &mut Pt,
        p_beg: &mut [f64],
        p_end: &mut [f64],
        rho: &mut [f64],
        h0: f64,
        sign: f64,
        lsw: &mut f64,
        rng: &mut Rng,
    ) -> bool {
        let k = s.z.len();
        if depth == 0 {
            self.leapfrog(tgt, s, sign * self.eps);
            self.n_leap += 1;
            let mut h = -s.lp + 0.5 * dot(&s.r, &s.r);
            if h.is_nan() {
                h = f64::INFINITY;
            }
            if h - h0 > DIVERGENCE_ENERGY {
                self.divergent = true;
            }
            *lsw = lse(*lsw, h0 - h);
            self.sum_metro += if h0 - h > 0.0 { 1.0 } else { (h0 - h).exp() };
            prop.copy_from(s);
            // ρ sums the momenta of the trajectory's points (the initial
            // point's included, see `transition`), as in Stan: a function of
            // the set of points alone, which keeps the U-turn criterion
            // symmetric under the choice of starting point
            for i in 0..k {
                rho[i] += s.r[i];
            }
            p_beg.copy_from_slice(&s.r);
            p_end.copy_from_slice(&s.r);
            return !self.divergent;
        }
        let mut lsw_init = f64::NEG_INFINITY;
        let mut rho_init = Pv::zeros(k);
        let mut p_init_end = Pv::scratch(k);
        if !self.build(
            tgt,
            depth - 1,
            s,
            prop,
            p_beg,
            &mut p_init_end,
            &mut rho_init,
            h0,
            sign,
            &mut lsw_init,
            rng,
        ) {
            return false;
        }
        let mut prop_final = s.clone_pt();
        let mut lsw_final = f64::NEG_INFINITY;
        let mut rho_final = Pv::zeros(k);
        let mut p_final_beg = Pv::scratch(k);
        if !self.build(
            tgt,
            depth - 1,
            s,
            &mut prop_final,
            &mut p_final_beg,
            p_end,
            &mut rho_final,
            h0,
            sign,
            &mut lsw_final,
            rng,
        ) {
            return false;
        }
        let lsw_sub = lse(lsw_init, lsw_final);
        *lsw = lse(*lsw, lsw_sub);
        if lsw_final > lsw_sub || unif(rng) < (lsw_final - lsw_sub).exp() {
            prop.copy_from(&prop_final);
        }
        let mut rho_sub = Pv::scratch(k);
        for i in 0..k {
            rho_sub[i] = rho_init[i] + rho_final[i];
            rho[i] += rho_sub[i];
        }
        let mut persist = dot(p_beg, &rho_sub) > 0.0 && dot(p_end, &rho_sub) > 0.0;
        let mut ext = Pv::scratch(k);
        for i in 0..k {
            ext[i] = rho_init[i] + p_final_beg[i];
        }
        persist &= dot(p_beg, &ext) > 0.0 && dot(&p_final_beg, &ext) > 0.0;
        for i in 0..k {
            ext[i] = rho_final[i] + p_init_end[i];
        }
        persist &= dot(&p_init_end, &ext) > 0.0 && dot(p_end, &ext) > 0.0;
        persist
    }

    /// One NUTS transition; `cur` (z, g, lp) is updated in place. Returns the
    /// mean acceptance statistic (for step-size adaptation) and the tree depth
    /// reached. Afterwards `self.divergent` says whether the trajectory
    /// diverged.
    pub fn transition(&mut self, tgt: &mut Target, cur: &mut Pt, rng: &mut Rng) -> (f64, usize) {
        let k = cur.z.len();
        for i in 0..k {
            cur.r[i] = norm(rng);
        }
        let h0 = -cur.lp + 0.5 * dot(&cur.r, &cur.r);
        let mut fwd = cur.clone_pt();
        let mut bck = cur.clone_pt();
        let mut sample = cur.clone_pt();
        let mut prop = cur.clone_pt();
        let mut p_fwd_fwd = Pv::of(&cur.r);
        let mut p_fwd_bck = Pv::of(&cur.r);
        let mut p_bck_fwd = Pv::of(&cur.r);
        let mut p_bck_bck = Pv::of(&cur.r);
        // momenta summed over the trajectory, starting with the initial point's
        let mut rho = Pv::of(&cur.r);
        let mut lsw = 0.0;
        self.n_leap = 0;
        self.sum_metro = 0.0;
        self.divergent = false;
        let mut depth = 0;
        while depth < self.max_depth {
            let mut rho_fwd = Pv::zeros(k);
            let mut rho_bck = Pv::zeros(k);
            let mut lsw_sub = f64::NEG_INFINITY;
            let valid = if unif(rng) > 0.5 {
                rho_bck.copy_from_slice(&rho);
                p_bck_fwd.copy_from_slice(&p_fwd_fwd);
                self.build(
                    tgt,
                    depth,
                    &mut fwd,
                    &mut prop,
                    &mut p_fwd_bck,
                    &mut p_fwd_fwd,
                    &mut rho_fwd,
                    h0,
                    1.0,
                    &mut lsw_sub,
                    rng,
                )
            } else {
                rho_fwd.copy_from_slice(&rho);
                p_fwd_bck.copy_from_slice(&p_bck_bck);
                self.build(
                    tgt,
                    depth,
                    &mut bck,
                    &mut prop,
                    &mut p_bck_fwd,
                    &mut p_bck_bck,
                    &mut rho_bck,
                    h0,
                    -1.0,
                    &mut lsw_sub,
                    rng,
                )
            };
            if !valid {
                break;
            }
            depth += 1;
            if lsw_sub > lsw || unif(rng) < (lsw_sub - lsw).exp() {
                sample.copy_from(&prop);
            }
            lsw = lse(lsw, lsw_sub);
            for i in 0..k {
                rho[i] = rho_bck[i] + rho_fwd[i];
            }
            let mut persist = dot(&p_bck_bck, &rho) > 0.0 && dot(&p_fwd_fwd, &rho) > 0.0;
            let mut ext = Pv::scratch(k);
            for i in 0..k {
                ext[i] = rho_bck[i] + p_fwd_bck[i];
            }
            persist &= dot(&p_bck_bck, &ext) > 0.0 && dot(&p_fwd_bck, &ext) > 0.0;
            for i in 0..k {
                ext[i] = rho_fwd[i] + p_bck_fwd[i];
            }
            persist &= dot(&p_bck_fwd, &ext) > 0.0 && dot(&p_fwd_fwd, &ext) > 0.0;
            if !persist {
                break;
            }
        }
        cur.copy_from(&sample);
        (self.sum_metro / self.n_leap.max(1) as f64, depth)
    }
}
