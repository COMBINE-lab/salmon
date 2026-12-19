//! Identical columns of the adjusted likelihood enter only through their
//! sum. Independent unit-rate Gamma priors factor into a Gamma on that sum
//! and independent Dirichlet shares. Unique counts are already in shape.
//! Collapse before partitioning so even a large family can move as a unit.

use super::model::Comp;
use rand_distr::{Distribution, Gamma};
use std::collections::HashMap;

pub(super) struct Groups {
    shape: Vec<f64>,
    k: usize,
    pub group: Vec<usize>,
    members: Vec<(usize, Vec<usize>)>,
}

impl Groups {
    /// Release the original sparse rows once the reduced layout is built.
    /// Only shapes and group membership are needed to restore individual draws.
    pub fn collapse(c: Comp) -> (Comp, Option<Self>) {
        // Intern column prefixes. Each row allocates fresh IDs, so absence
        // can never compare equal to presence. Layout coalesces repeats.
        // Keys compare the actual bits, irrespective of hash collisions.
        let mut prefix = vec![0usize; c.k()];
        let mut next = 1;
        // Reuse the scratch space for long rows. Linear search wins on
        // short rows and does not need to hash each incidence.
        let mut ids = HashMap::new();
        let mut small = Vec::new();
        for row in 0..c.ncls() {
            let (s, e) = c.span(row);
            if e - s <= 12 {
                small.clear();
                for j in s..e {
                    let id = &mut prefix[c.labels[j] as usize];
                    let key = (*id, c.aw[j].to_bits());
                    let index = small.iter().position(|&p| p == key).unwrap_or_else(|| {
                        small.push(key);
                        small.len() - 1
                    });
                    *id = next + index;
                }
                next += small.len();
                continue;
            }
            ids.clear();
            for j in s..e {
                let id = &mut prefix[c.labels[j] as usize];
                *id = *ids.entry((*id, c.aw[j].to_bits())).or_insert_with(|| {
                    next += 1;
                    next - 1
                });
            }
        }
        let mut compact = HashMap::with_capacity(c.k());
        for key in &mut prefix {
            let index = compact.len();
            *key = *compact.entry(*key).or_insert(index);
        }
        let k = compact.len();
        if k == c.k() {
            return (c, None);
        }
        let mut first = vec![usize::MAX; k];
        let mut members: Vec<(usize, Vec<usize>)> = Vec::new();
        let mut which = vec![usize::MAX; k];
        let mut shape = vec![0.; k];
        for (i, &g) in prefix.iter().enumerate() {
            if first[g] == usize::MAX {
                first[g] = i;
            } else {
                if which[g] == usize::MAX {
                    which[g] = members.len();
                    members.push((g, vec![first[g]]));
                }
                members[which[g]].1.push(i);
            }
            shape[g] += c.shape[i];
        }
        let mut comp = Comp {
            shape,
            starts: vec![0],
            labels: Vec::new(),
            aw: Vec::new(),
            n: Vec::new(),
        };
        for row in 0..c.ncls() {
            let (s, e) = c.span(row);
            let start = comp.nnz();
            for j in s..e {
                let i = c.labels[j] as usize;
                let g = prefix[i];
                // The label now denotes a sum. Keep exactly one coefficient.
                if i == first[g] {
                    comp.labels.push(g as u32);
                    comp.aw.push(c.aw[j]);
                }
            }
            if comp.nnz() == start + 1 && comp.aw[start] > 0. {
                comp.shape[comp.labels.pop().unwrap() as usize] += c.n[row];
                comp.aw.pop();
            } else {
                comp.starts.push(comp.nnz());
                comp.n.push(c.n[row]);
            }
        }
        (
            comp,
            Some(Self {
                shape: c.shape,
                k,
                group: prefix,
                members,
            }),
        )
    }

    pub fn expand(&self, totals: &[f64], seed: u64) -> Vec<f64> {
        let shape = &self.shape;
        // Round zero is reserved for the block RNGs, positive rounds for
        // allocation refreshes. Use a separate stream for conditional shares.
        let mut rng = super::block_rng(seed, u64::MAX, 0);
        let mut out = vec![0.; totals.len() / self.k * shape.len()];
        let splits: Vec<_> = self
            .members
            .iter()
            .map(|(g, v)| {
                (
                    *g,
                    v,
                    v.iter()
                        .map(|&i| Gamma::new(shape[i], 1.).unwrap())
                        .collect::<Vec<_>>(),
                )
            })
            .collect();
        for (x, t) in out.chunks_mut(shape.len()).zip(totals.chunks(self.k)) {
            for (v, &g) in x.iter_mut().zip(&self.group) {
                *v = t[g];
            }
            for (g, ids, distributions) in &splits {
                let mut sum = 0.;
                for (&i, d) in ids.iter().zip(distributions) {
                    x[i] = d.sample(&mut rng);
                    sum += x[i];
                }
                for &i in ids.iter() {
                    x[i] = t[*g] * (x[i] / sum);
                }
            }
        }
        out
    }
}
