use super::model::BETA;
use super::sampler::{choose_kernel, Kernel, FORCE_KERNEL};
use super::*;
use crate::uncertainty::{gibbs_sample, GibbsPriorSource, PosteriorSampler};
use crate::EmOptions;

/// The tests that run the sampler serialise on this (one of them forces a
/// process-wide kernel override).
static LOCK: Mutex<()> = Mutex::new(());

fn lock() -> std::sync::MutexGuard<'static, ()> {
    LOCK.lock().unwrap_or_else(|e| e.into_inner())
}

/// Packed classes from `(targets, raw weights, count)`.
fn packed(classes: &[(Vec<u32>, Vec<f64>, u64)], num_txps: usize) -> PackedEqClasses {
    let mut labels = Vec::new();
    let mut weights = Vec::new();
    let mut starts = vec![0u64];
    let mut counts = Vec::new();
    for (t, w, n) in classes {
        assert_eq!(t.len(), w.len());
        labels.extend_from_slice(t);
        weights.extend_from_slice(w);
        starts.push(labels.len() as u64);
        counts.push(*n);
    }
    PackedEqClasses {
        combined: weights.clone(),
        labels,
        starts,
        weights,
        total_count: counts.iter().sum(),
        counts,
        num_txps,
    }
}

#[test]
fn repeated_only_label_is_a_unique_count_in_a_direct_component() {
    let _guard = lock();
    let sample = |ids: Vec<u32>, weights: Vec<f64>| {
        let data = packed(
            &[
                (ids, weights, 100),
                (vec![0], vec![1.0], 8),
                (vec![1], vec![1.0], 100),
            ],
            2,
        );
        nuts_draws(&data, &[1000.0; 2], &[0.5; 2], 100, 1, 453).0
    };
    assert_eq!(
        sample(vec![0, 0], vec![0.25, 0.75]),
        sample(vec![0], vec![1.0])
    );
}

/// `A_ct = w / (β + effLen_t)` for the multi-transcript classes, and the
/// shapes (prior + unique), as the sampler sees them.
fn nu_model(
    classes: &[(Vec<u32>, Vec<f64>, u64)],
    eff: &[f64],
    prior: &[f64],
) -> (Vec<f64>, Vec<(Vec<f64>, f64)>) {
    let mut shape = prior.to_vec();
    let mut multi = Vec::new();
    for (t, w, n) in classes {
        if *n == 0 || t.is_empty() {
            continue;
        }
        if t.len() == 1 {
            shape[t[0] as usize] += *n as f64;
            continue;
        }
        let mut a = vec![0.0; prior.len()];
        for (&tt, &ww) in t.iter().zip(w) {
            a[tt as usize] += ww / (BETA + eff[tt as usize]);
        }
        multi.push((a, *n as f64));
    }
    (shape, multi)
}

/// Exact posterior means and variances of `ν` for a component of 2 or 3
/// transcripts: the total `S = Σν` is `Gamma(Σ shape + N)` independently of
/// the proportions `f`, whose density is integrated on a logit grid
/// (`f = softmax(λ, 0)`, Jacobian `Π f`).
fn exact_moments(shape: &[f64], multi: &[(Vec<f64>, f64)]) -> (Vec<f64>, Vec<f64>) {
    let k = shape.len();
    let alpha: f64 = shape.iter().sum::<f64>() + multi.iter().map(|m| m.1).sum::<f64>();
    let logd = |f: &[f64]| -> f64 {
        let mut v = 0.0;
        for i in 0..k {
            v += shape[i] * f[i].ln();
        }
        for (a, n) in multi {
            let d: f64 = (0..k).map(|i| f[i] * a[i]).sum();
            v += n * d.ln();
        }
        v
    };
    let mut pts: Vec<(Vec<f64>, f64)> = Vec::new();
    let lmax = 40.0 / shape.iter().cloned().fold(f64::INFINITY, f64::min).min(1.0);
    match k {
        2 => {
            let ng = 200_001;
            let h = 2.0 * lmax / (ng as f64 - 1.0);
            for g in 0..ng {
                let lam = -lmax + h * g as f64;
                // f0 = σ(λ), f1 = σ(−λ), each without cancellation
                let f = vec![1.0 / (1.0 + (-lam).exp()), 1.0 / (1.0 + lam.exp())];
                let ld = logd(&f);
                pts.push((f, ld));
            }
        }
        3 => {
            let ng = 1201;
            let h = 2.0 * lmax / (ng as f64 - 1.0);
            for g1 in 0..ng {
                for g2 in 0..ng {
                    let l1 = -lmax + h * g1 as f64;
                    let l2 = -lmax + h * g2 as f64;
                    let m = l1.max(l2).max(0.0);
                    let (e1, e2, e3) = ((l1 - m).exp(), (l2 - m).exp(), (-m).exp());
                    let z = e1 + e2 + e3;
                    let f = vec![e1 / z, e2 / z, e3 / z];
                    if f.iter().any(|&x| x <= 0.0) {
                        continue;
                    }
                    let ld = logd(&f);
                    pts.push((f, ld));
                }
            }
        }
        _ => unreachable!(),
    }
    let mx = pts.iter().map(|p| p.1).fold(f64::NEG_INFINITY, f64::max);
    let mut z = 0.0;
    let mut m1 = vec![0.0; k];
    let mut m2 = vec![0.0; k];
    for (f, ld) in &pts {
        let w = (ld - mx).exp();
        z += w;
        for i in 0..k {
            m1[i] += w * f[i];
            m2[i] += w * f[i] * f[i];
        }
    }
    let mean: Vec<f64> = (0..k).map(|i| alpha * m1[i] / z).collect();
    let var: Vec<f64> = (0..k)
        .map(|i| alpha * (alpha + 1.0) * m2[i] / z - mean[i] * mean[i])
        .collect();
    (mean, var)
}

/// NUTS estimates of the first two moments of `ν` from `runs` independent
/// seeds of `draws` samples each, with each estimate's standard error from
/// the spread across seeds.
fn nuts_moments(
    p: &PackedEqClasses,
    eff: &[f64],
    prior: &[f64],
    runs: usize,
    draws: usize,
) -> (Vec<(f64, f64)>, Vec<(f64, f64)>) {
    let k = p.num_txps;
    let mut m1 = vec![Vec::new(); k];
    let mut m2 = vec![Vec::new(); k];
    for r in 0..runs {
        let (d, st) = nuts_draws(p, eff, prior, draws, 1, 1000 + r as u64);
        assert!(st.divergences * 100 <= st.transitions.max(1), "{st:?}");
        for i in 0..k {
            let s1: f64 = d.iter().map(|row| row[i]).sum::<f64>() / draws as f64;
            let s2: f64 = d.iter().map(|row| row[i] * row[i]).sum::<f64>() / draws as f64;
            m1[i].push(s1);
            m2[i].push(s2);
        }
    }
    let summ = |v: &[f64]| {
        let n = v.len() as f64;
        let m = v.iter().sum::<f64>() / n;
        let sd = (v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (n - 1.0)).sqrt();
        (m, sd / n.sqrt())
    };
    (
        m1.iter().map(|v| summ(v)).collect(),
        m2.iter().map(|v| summ(v)).collect(),
    )
}

/// Assert NUTS reproduces the exact first and second moments within 4.5
/// standard errors.
fn check_exact(classes: &[(Vec<u32>, Vec<f64>, u64)], eff: &[f64], prior: &[f64], label: &str) {
    let k = eff.len();
    let p = packed(classes, k);
    let (shape, multi) = nu_model(classes, eff, prior);
    let (mean, var) = exact_moments(&shape, &multi);
    let (e1, e2) = nuts_moments(&p, eff, prior, 16, 300);
    for i in 0..k {
        let ex2 = var[i] + mean[i] * mean[i];
        let z1 = (e1[i].0 - mean[i]) / e1[i].1;
        let z2 = (e2[i].0 - ex2) / e2[i].1;
        assert!(
            z1.abs() < 4.5 && z2.abs() < 4.5,
            "{label}: transcript {i}: mean {} vs exact {} (z {z1:.2}); E[v^2] {} vs exact {} (z {z2:.2})",
            e1[i].0,
            mean[i],
            e2[i].0,
            ex2
        );
    }
}

fn two_txp_classes() -> Vec<(Vec<u32>, Vec<f64>, u64)> {
    vec![
        (vec![0], vec![1.0], 5),
        (vec![0, 1], vec![1.0, 1.0], 40),
        (vec![0, 1], vec![0.3, 1.0], 12),
        (vec![1, 0], vec![0.9, 0.2], 3),
    ]
}

#[test]
fn exact_two_transcripts_prior_one() {
    let _g = lock();
    check_exact(
        &two_txp_classes(),
        &[900.0, 1500.0],
        &[1.0, 1.0],
        "2 txps, prior 1",
    );
}

/// At the supported minimum, with a transcript that has no unique fragments
/// (its density rises toward zero).
#[test]
fn exact_two_transcripts_at_the_minimum_prior() {
    let _g = lock();
    let classes = vec![
        (vec![0], vec![1.0], 30),
        (vec![0, 1], vec![1.0, 0.8], 25),
        (vec![0, 1], vec![1.0, 0.1], 10),
    ];
    check_exact(
        &classes,
        &[1200.0, 400.0],
        &[NUTS_MIN_PRIOR, NUTS_MIN_PRIOR],
        "2 txps, minimum prior",
    );
}

/// Each kernel alone (dense NUTS, diagonal-metric NUTS, data-augmentation
/// Gibbs) leaves the posterior invariant.
#[test]
fn exact_with_each_kernel_forced() {
    let _g = lock();
    let classes = vec![
        (vec![1], vec![1.0], 2),
        (vec![0, 1], vec![1.0, 1.0], 30),
        (vec![0, 1], vec![0.2, 1.0], 8),
    ];
    for (code, kernel) in [(1u8, "dense"), (2, "diag"), (3, "gibbs")] {
        FORCE_KERNEL.store(code, std::sync::atomic::Ordering::SeqCst);
        let r = std::panic::catch_unwind(|| {
            check_exact(
                &classes,
                &[700.0, 700.0],
                &[0.75, 0.75],
                &format!("forced {kernel}"),
            )
        });
        FORCE_KERNEL.store(0, std::sync::atomic::Ordering::SeqCst);
        if let Err(e) = r {
            std::panic::resume_unwind(e);
        }
    }
}

#[test]
fn exact_three_transcripts() {
    let _g = lock();
    let classes = vec![
        (vec![0], vec![1.0], 4),
        (vec![2], vec![1.0], 1),
        (vec![0, 1], vec![1.0, 1.0], 20),
        (vec![1, 2], vec![1.0, 0.5], 15),
        (vec![0, 1, 2], vec![0.5, 1.0, 1.0], 18),
    ];
    check_exact(
        &classes,
        &[800.0, 650.0, 30.0],
        &[1.0, 1.0, 1.0],
        "3 txps, prior 1",
    );
}

/// The `ν` coordinates are the Gibbs sampler's posterior: on a problem where
/// Gibbs mixes well, the two engines' normalised outputs agree. Distinct and
/// short effective lengths make the rate offset `β` and the length correction
/// matter.
#[test]
fn nuts_and_gibbs_sample_the_same_posterior() {
    let _g = lock();
    let classes = vec![
        (vec![0], vec![1.0], 3),
        (vec![0, 1], vec![1.0, 0.7], 20),
        (vec![1, 2], vec![1.0, 0.4], 12),
        (vec![0, 2], vec![0.6, 1.0], 6),
    ];
    let p = packed(&classes, 3);
    let eff = [4.0, 300.0, 1800.0];
    let mk = |sampler| GibbsOptions {
        num_samples: 4000,
        thinning: if sampler == PosteriorSampler::Gibbs {
            8
        } else {
            1
        },
        prior: 1.0,
        per_transcript_prior: true,
        sampler,
        prior_source: GibbsPriorSource::VbemPerTranscript { vb_prior: 0.01 },
    };
    let g = gibbs_sample(
        &p,
        &eff,
        &[10.0, 20.0, 11.0],
        &mk(PosteriorSampler::Gibbs),
        3,
    );
    let (n, _) = nuts_sample(&p, &eff, &mk(PosteriorSampler::Nuts), 3);
    // batch means over 20 batches of 200 for each engine's standard error
    let stat = |s: &[Vec<f64>], i: usize| {
        let b: Vec<f64> = s
            .chunks(200)
            .map(|c| c.iter().map(|r| r[i]).sum::<f64>() / c.len() as f64)
            .collect();
        let m = b.iter().sum::<f64>() / b.len() as f64;
        let v = b.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (b.len() as f64 - 1.0);
        (m, v / b.len() as f64)
    };
    for i in 0..3 {
        let (mg, vg) = stat(&g, i);
        let (mn, vn) = stat(&n, i);
        let z = (mg - mn) / (vg + vn).sqrt();
        assert!(
            z.abs() < 4.5,
            "transcript {i}: gibbs {mg} vs nuts {mn} (z {z:.2})"
        );
    }
}

/// A problem with one larger component split into many blocks (so colours
/// are updated in parallel), a prior below 1 (so the global
/// data-augmentation sweep runs) and a few small components.
fn medium_problem() -> (PackedEqClasses, Vec<f64>) {
    let nt = 420;
    let mut classes = Vec::new();
    // a ladder: strongly coupled pairs (2i, 2i+1), weakly linked to the next pair
    for i in 0..180u32 {
        let (a, b) = (2 * i, 2 * i + 1);
        classes.push((vec![a, b], vec![1.0, 0.9], 150 + (i as u64 % 7) * 20));
        classes.push((vec![a], vec![1.0], (i as u64 * 7) % 5));
        if i + 1 < 180 {
            classes.push((vec![b, b + 1], vec![0.05, 1.0], 1));
        }
    }
    // isolated transcripts and small components
    for t in 360..400u32 {
        classes.push((vec![t], vec![1.0], (t as u64 % 9) + 1));
    }
    for t in (400..418u32).step_by(3) {
        classes.push((vec![t, t + 1, t + 2], vec![1.0, 0.5, 0.25], 40));
        classes.push((vec![t + 1, t + 2], vec![1.0, 1.0], 9));
    }
    // 418, 419: never named (inactive)
    let eff: Vec<f64> = (0..nt).map(|t| 200.0 + (t * 37 % 1500) as f64).collect();
    (packed(&classes, nt), eff)
}

/// Identical samples at any thread count, for a given seed.
#[test]
fn thread_count_independent() {
    let _g = lock();
    let (p, eff) = medium_problem();
    let opts = GibbsOptions {
        num_samples: 6,
        thinning: 2,
        prior: 0.6,
        per_transcript_prior: true,
        sampler: PosteriorSampler::Nuts,
        prior_source: GibbsPriorSource::VbemPerTranscript { vb_prior: 0.6 },
    };
    let run = |threads: usize| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
            .install(|| nuts_sample(&p, &eff, &opts, 0xFEED))
    };
    let (a, sa) = run(1);
    let (b, sb) = run(4);
    let (c, _) = run(3);
    assert_eq!(sa, sb);
    assert!(sa.blocks > 100, "expected many blocks: {sa:?}");
    for (x, y) in a.iter().zip(&b).chain(a.iter().zip(&c)) {
        assert!(x.iter().zip(y).all(|(u, v)| u.to_bits() == v.to_bits()));
    }
    // a different seed gives different samples
    let (d, _) = nuts_sample(&p, &eff, &opts, 0xBEEF);
    assert_ne!(a, d);
}

/// The output contract matches Gibbs: one vector per sample, inactive
/// transcripts zero, each sample summing to the class total.
#[test]
fn output_contract() {
    let _g = lock();
    let (p, eff) = medium_problem();
    let opts = GibbsOptions {
        num_samples: 5,
        thinning: 1,
        prior: 1.0,
        per_transcript_prior: true,
        sampler: PosteriorSampler::Nuts,
        prior_source: GibbsPriorSource::VbemPerTranscript { vb_prior: 0.01 },
    };
    let (s, st) = nuts_sample(&p, &eff, &opts, 11);
    assert_eq!(s.len(), 5);
    for row in &s {
        assert_eq!(row.len(), p.num_txps);
        assert_eq!(row[418], 0.0);
        assert_eq!(row[419], 0.0);
        assert!(row.iter().all(|v| v.is_finite() && *v >= 0.0));
        let tot: f64 = row.iter().sum();
        assert!((tot - p.total_count as f64).abs() < 1e-6 * tot, "{tot}");
    }
    assert_eq!(st.components, 1 + 40 + 6);
    assert_eq!(st.direct_components, 40);
    assert!(st.transitions > 0 && st.divergences <= st.transitions);
    assert!(st.max_depth_hits <= st.transitions);
    assert_eq!(st.nuts_blocks + st.gibbs_blocks, st.blocks);
}

/// Degenerate inputs: empty and zero-count classes, a class whose weights are
/// all zero, a zero effective length, a transcript named only by a zero-count
/// class, a transcript with a vanishing share of its only class, no classes
/// at all, and no samples requested.
#[test]
fn degenerate_inputs() {
    let _g = lock();
    let mut p = packed(
        &[
            (vec![0, 1], vec![1.0, 1.0], 10),
            (vec![2, 3], vec![0.0, 0.0], 7),
            (vec![4, 5], vec![1.0, 1.0], 0),
            (vec![6], vec![1.0], 0),
            (vec![7, 8], vec![1.0, 1e-12], 50),
            (vec![9], vec![1.0], 3),
        ],
        11,
    );
    // an empty class carrying a count
    let at = p.starts[2];
    p.starts.insert(2, at);
    p.counts.insert(2, 5);
    p.total_count += 5;
    let eff = vec![
        100.0, 0.0, 50.0, 50.0, 10.0, 10.0, 5.0, 300.0, 300.0, 1.0, 1.0,
    ];
    let opts = GibbsOptions {
        num_samples: 4,
        thinning: 1,
        prior: 1.0,
        per_transcript_prior: true,
        sampler: PosteriorSampler::Nuts,
        prior_source: GibbsPriorSource::VbemPerTranscript { vb_prior: 0.01 },
    };
    let (s, _) = nuts_sample(&p, &eff, &opts, 5);
    assert_eq!(s.len(), 4);
    for row in &s {
        assert!(row.iter().all(|v| v.is_finite() && *v >= 0.0), "{row:?}");
        // zero effective length: zero expected fragments, like Gibbs
        assert_eq!(row[1], 0.0);
        // never named
        assert_eq!(row[10], 0.0);
        let tot: f64 = row.iter().sum();
        assert!((tot - p.total_count as f64).abs() < 1e-6 * tot);
    }
    // no classes at all
    let empty = packed(&[], 3);
    let (s, st) = nuts_sample(&empty, &[1.0; 3], &opts, 5);
    assert_eq!(s, vec![vec![0.0; 3]; 4]);
    assert_eq!(st.components, 0);
    // no samples requested
    let none = GibbsOptions {
        num_samples: 0,
        ..opts.clone()
    };
    assert!(nuts_sample(&p, &eff, &none, 5).0.is_empty());
}

/// Single-transcript components are drawn directly, without NUTS.
#[test]
fn singletons_are_drawn_directly() {
    let _g = lock();
    let p = packed(&[(vec![0], vec![1.0], 30), (vec![1], vec![1.0], 3)], 3);
    let (d, st) = nuts_draws(&p, &[100.0; 3], &[1.0; 3], 4000, 1, 9);
    assert_eq!(st.components, 2);
    assert_eq!(st.direct_components, 2);
    assert_eq!(st.transitions, 0);
    for (i, shape) in [(0usize, 31.0f64), (1, 4.0)] {
        let m = d.iter().map(|r| r[i]).sum::<f64>() / 4000.0;
        // Gamma(shape, 1): mean shape, sd sqrt(shape)
        assert!(
            (m - shape).abs() < 4.5 * shape.sqrt() / 4000f64.sqrt(),
            "{m}"
        );
    }
    assert!(d.iter().all(|r| r[2] == 0.0));
}

#[test]
#[should_panic(expected = "internal error")]
fn sub_minimum_prior_is_an_internal_error() {
    let p = packed(&[(vec![0, 1], vec![1.0, 1.0], 10)], 2);
    let opts = GibbsOptions {
        num_samples: 2,
        thinning: 1,
        prior: 1e-3,
        per_transcript_prior: true,
        sampler: PosteriorSampler::Nuts,
        prior_source: GibbsPriorSource::PlainEm,
    };
    nuts_sample(&p, &[1.0, 1.0], &opts, 1);
}

#[test]
fn kernel_fallbacks() {
    let _g = lock();
    // a dense precision that is not positive definite: diagonal metric
    let g = vec![1.0, 2.0, 2.0, 1.0];
    let (k, _) = choose_kernel(false, g, &[1.0, 1.0]);
    assert_eq!(k, Kernel::NutsDiag);
    // ... with an unusable diagonal: the data-augmentation update
    let g = vec![f64::NAN, 0.0, 0.0, 1.0];
    let (k, _) = choose_kernel(false, g, &[f64::NAN, 1.0]);
    assert_eq!(k, Kernel::Gibbs);
    // positive definite: dense NUTS
    let g = vec![2.0, 0.5, 0.5, 1.0];
    let (k, _) = choose_kernel(false, g, &[2.0, 1.0]);
    assert_eq!(k, Kernel::Nuts);
    // an easy singleton: the data-augmentation update
    let (k, _) = choose_kernel(true, vec![3.0], &[3.0]);
    assert_eq!(k, Kernel::Gibbs);
}

fn em(use_vbem: bool, vb_prior: f64, per_nucleotide_prior: bool) -> EmOptions {
    EmOptions {
        use_vbem,
        vb_prior,
        per_nucleotide_prior,
        ..Default::default()
    }
}

/// The resolved prior decides; the message names the options that produced
/// it, the prior they give, the supported minimum, why, and what to do.
#[test]
fn sampler_prior_checks() {
    let nuts = |e: &EmOptions| {
        GibbsOptions::for_em(e, 10, 1)
            .with_sampler(PosteriorSampler::Nuts)
            .check_sampler_prior()
    };
    // VBEM, per transcript: max(1, vbPrior) is always supported
    for v in [1e-8, 0.01, 0.5, 1.0, 3.0] {
        assert!(nuts(&em(true, v, false)).is_ok(), "{v}");
    }
    // plain EM: 1e-3
    let e = nuts(&em(false, 0.01, false)).unwrap_err();
    assert_eq!(e.source, GibbsPriorSource::PlainEm);
    assert_eq!(e.min_prior, 1e-3);
    let msg = e.to_string();
    for want in [
        "--posteriorSampler nuts",
        "--useEM",
        "0.001",
        "at least 0.5",
        "piled against zero",
        "--posteriorSampler gibbs",
    ] {
        assert!(msg.contains(want), "missing {want:?} in: {msg}");
    }
    // per nucleotide: the floor is vbPrior itself (short transcripts)
    let e = nuts(&em(true, 1e-5, true)).unwrap_err();
    let msg = e.to_string();
    for want in [
        "--perNucleotidePrior",
        "--vbPrior 0.00001",
        "short transcript",
        "0.5",
        "piled against zero",
        "drop --perNucleotidePrior",
    ] {
        assert!(msg.contains(want), "missing {want:?} in: {msg}");
    }
    assert!(nuts(&em(true, 0.49, true)).is_err());
    assert!(nuts(&em(true, NUTS_MIN_PRIOR, true)).is_ok());
    // per-nucleotide is a VBEM option: under plain EM the prior is 1e-3
    assert_eq!(
        nuts(&em(false, 1.0, true)).unwrap_err().source,
        GibbsPriorSource::PlainEm
    );
    // --gibbsPrior replaces the derived prior: it is named in the error when
    // below the floor, and lets nuts run under plain EM or per-nucleotide
    let with = |e: &EmOptions, p: f64| {
        GibbsOptions::for_em(e, 10, 1)
            .with_prior(Some(p))
            .with_sampler(PosteriorSampler::Nuts)
            .check_sampler_prior()
    };
    for e in [
        em(false, 0.01, false),
        em(true, 1e-5, true),
        em(true, 0.01, false),
    ] {
        assert!(with(&e, NUTS_MIN_PRIOR).is_ok());
        let err = with(&e, 0.25).unwrap_err();
        assert_eq!(err.source, GibbsPriorSource::Explicit);
        let msg = err.to_string();
        for want in [
            "--gibbsPrior 0.25",
            "at least 0.5",
            "--gibbsPrior 0.5 or more",
        ] {
            assert!(msg.contains(want), "missing {want:?} in: {msg}");
        }
    }
    // the plain-EM and per-nucleotide messages point at --gibbsPrior too
    assert!(nuts(&em(false, 0.01, false))
        .unwrap_err()
        .to_string()
        .contains("--gibbsPrior 0.5"));
    assert!(nuts(&em(true, 1e-5, true))
        .unwrap_err()
        .to_string()
        .contains("--gibbsPrior 0.5"));
    // an explicit prior is flat per transcript, even under --perNucleotidePrior
    let g = GibbsOptions::for_em(&em(true, 1e-5, true), 10, 16).with_prior(Some(0.7));
    assert!(g.per_transcript_prior);
    assert_eq!(g.prior, 0.7);
    assert_eq!(g.min_transcript_prior(), 0.7);
    // None leaves the derived prior alone
    let g = GibbsOptions::for_em(&em(false, 0.01, false), 10, 16).with_prior(None);
    assert_eq!((g.prior, g.prior_source), (1e-3, GibbsPriorSource::PlainEm));
    // Gibbs takes any prior
    for e in [em(false, 0.01, false), em(true, 1e-5, true)] {
        assert!(GibbsOptions::for_em(&e, 10, 16)
            .check_sampler_prior()
            .is_ok());
    }
}

#[test]
fn engine_defaults() {
    assert_eq!(PosteriorSampler::default(), PosteriorSampler::Gibbs);
    assert_eq!(PosteriorSampler::Gibbs.default_thinning(), 16);
    assert_eq!(PosteriorSampler::Nuts.default_thinning(), 1);
    assert_eq!(PosteriorSampler::Nuts.as_str(), "nuts");
    assert_eq!(
        GibbsOptions::for_em(&EmOptions::default(), 1, 16).sampler,
        PosteriorSampler::Gibbs
    );
}

/// The kernels at 20 times the draws of [`exact_with_each_kernel_forced`],
/// fine enough to see a bias of a fraction of a percent in the mean of a
/// transcript whose posterior piles toward zero. Accumulating half-step
/// momenta in the U-turn criterion (instead of Stan's point momenta) biased
/// this mean by about 1%. Slow in a debug build:
/// `cargo test --release -p salmon-infer -- --ignored exact_long`.
#[test]
#[ignore]
fn exact_long_runs_each_kernel() {
    let _g = lock();
    let classes = vec![
        (vec![1], vec![1.0], 2),
        (vec![0, 1], vec![1.0, 1.0], 30),
        (vec![0, 1], vec![0.2, 1.0], 8),
    ];
    let p = packed(&classes, 2);
    let (eff, prior) = ([700.0, 700.0], [0.75, 0.75]);
    let (shape, multi) = nu_model(&classes, &eff, &prior);
    let (mean, var) = exact_moments(&shape, &multi);
    for (code, kernel) in [(1u8, "dense"), (2, "diag"), (3, "gibbs")] {
        FORCE_KERNEL.store(code, std::sync::atomic::Ordering::SeqCst);
        let (e1, e2) = nuts_moments(&p, &eff, &prior, 16, 20_000);
        FORCE_KERNEL.store(0, std::sync::atomic::Ordering::SeqCst);
        for i in 0..2 {
            let ex2 = var[i] + mean[i] * mean[i];
            let z1 = (e1[i].0 - mean[i]) / e1[i].1;
            let z2 = (e2[i].0 - ex2) / e2[i].1;
            assert!(
                z1.abs() < 4.5 && z2.abs() < 4.5,
                "{kernel} transcript {i}: mean {} vs {} (z {z1:.2}), E[v^2] z {z2:.2}",
                e1[i].0,
                mean[i]
            );
        }
    }
}

#[test]
fn checked_dispatch_rejects_invalid_inputs_and_prior_overflow() {
    let _guard = lock();
    for sampler in [PosteriorSampler::Nuts, PosteriorSampler::Gibbs] {
        let opts = GibbsOptions::for_em(&EmOptions::default(), 2, 1)
            .with_prior(Some(1.0))
            .with_sampler(sampler);
        let mut p = packed(&[(vec![0, 1], vec![0.5, 0.5], 100)], 2);
        let run = |p: &PackedEqClasses, o: &GibbsOptions| {
            crate::try_posterior_sample(p, &[100.0; 2], &[50.0; 2], o, 7)
        };
        assert_eq!(
            run(&p, &opts).unwrap(),
            crate::posterior_sample(&p, &[100.0; 2], &[50.0; 2], &opts, 7)
        );
        // the value is printed in scientific notation, not as 309 digits
        assert_eq!(
            run(&p, &opts.clone().with_prior(Some(1e308))).unwrap_err(),
            "posterior prior too large for transcript 0: 1e308"
        );
        p.weights[0] = f64::NAN;
        assert!(run(&p, &opts).unwrap_err().contains("class 0"));
        p.starts[1] += 1;
        assert!(run(&p, &opts).is_err());
    }
}

/// Compare to actual removal, including a label that appears only
/// in the discarded class. A zero count would leave that label active.
#[test]
fn checked_dispatch_drops_classes_without_usable_weight() {
    let _guard = lock();
    for sampler in [PosteriorSampler::Nuts, PosteriorSampler::Gibbs] {
        let opts = GibbsOptions::for_em(&EmOptions::default(), 200, 1)
            .with_prior(Some(1.0))
            .with_sampler(sampler);
        let with = packed(
            &[
                (vec![0, 2], vec![0.0, 0.0], 40),
                (vec![0, 1], vec![0.5, 0.5], 100),
            ],
            3,
        );
        let without = packed(&[(vec![0, 1], vec![0.5, 0.5], 100)], 3);
        let (eff, init) = ([100.0; 3], [50.0, 50.0, 0.0]);
        let (rows, report) = crate::try_posterior_sample(&with, &eff, &init, &opts, 7).unwrap();
        assert_eq!((report.dropped_classes, report.dropped_fragments), (1, 40));
        let (control, control_report) =
            crate::try_posterior_sample(&without, &eff, &init, &opts, 7).unwrap();
        assert_eq!(
            (
                control_report.dropped_classes,
                control_report.dropped_fragments
            ),
            (0, 0)
        );
        assert_eq!(rows, control);
        for row in &rows {
            assert_eq!(row[2], 0.0);
            assert!((row.iter().sum::<f64>() - 100.0).abs() < 1e-6, "{row:?}");
        }
    }
}

/// A single-transcript class is kept whatever its weight: its fragments have
/// only one place to go, in the EM and in both kernels. The checked entry
/// draws what the unchecked one draws, nothing is reported as left out, and
/// the rows sum to every fragment.
#[test]
fn checked_dispatch_keeps_single_transcript_classes_without_weight() {
    let _guard = lock();
    for sampler in [PosteriorSampler::Nuts, PosteriorSampler::Gibbs] {
        let opts = GibbsOptions::for_em(&EmOptions::default(), 50, 1)
            .with_prior(Some(1.0))
            .with_sampler(sampler);
        let p = packed(
            &[(vec![2], vec![0.0], 40), (vec![0, 1], vec![0.5, 0.5], 100)],
            3,
        );
        let (eff, init) = ([100.0; 3], [50.0, 50.0, 40.0]);
        let (rows, report) = crate::try_posterior_sample(&p, &eff, &init, &opts, 7).unwrap();
        assert_eq!((report.dropped_classes, report.dropped_fragments), (0, 0));
        assert_eq!(rows, crate::posterior_sample(&p, &eff, &init, &opts, 7).0);
        for row in &rows {
            assert!(row[2] > 0.0);
            assert!((row.iter().sum::<f64>() - 140.0).abs() < 1e-6, "{row:?}");
        }
    }
}

/// Six identical siblings sharing 100,000 fragments, one with 2,000 unique
/// ones: the posterior is a Gamma total times Dirichlet(shapes) fractions, so
/// each weak sibling's mean and SD are known. Returns the error of the mean
/// of the FIRST 30 draws from the ordinary start (averaged over seeds and the
/// five weak siblings) in posterior SD, and its Monte Carlo standard error.
fn family_first_30_error(prior: f64, seeds: u64) -> (f64, f64) {
    let (n, uniq) = (100_000u64, 2_000u64);
    let classes = vec![
        ((0..6u32).collect::<Vec<_>>(), vec![1.0; 6], n),
        (vec![2], vec![1.0], uniq),
    ];
    let eff = vec![1000.0; 6];
    let p = packed(&classes, 6);
    let pri = vec![prior; 6];
    let s_all = 6.0 * prior + uniq as f64;
    let total = s_all + n as f64;
    let mean = total * prior / s_all;
    let sd = (total * (total + 1.0) * prior * (prior + 1.0) / (s_all * (s_all + 1.0))
        - mean * mean)
        .sqrt();
    let errs: Vec<f64> = (0..seeds)
        .map(|r| {
            let (d, _) = nuts_draws(&p, &eff, &pri, 30, 1, 1200 + r);
            let m: f64 = d
                .iter()
                .map(|x| x[0] + x[1] + x[3] + x[4] + x[5])
                .sum::<f64>()
                / (30.0 * 5.0);
            (m - mean) / sd
        })
        .collect();
    let m = errs.iter().sum::<f64>() / seeds as f64;
    let se =
        (errs.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (seeds as f64 - 1.0) / seeds as f64)
            .sqrt();
    (m, se)
}

/// With 100 plain fixed-point passes the centre of the family above is far
/// from the mode (about 2,360 against 25.5 at prior 0.5), and the first 30
/// draws were off by +4.6 SD at prior 0.5 and +1.2 SD at prior 1. The refined
/// centre removes that.
#[test]
fn family_first_30_draws_start_near_the_posterior() {
    let _g = lock();
    for prior in [0.5, 1.0] {
        let (m, se) = family_first_30_error(prior, 48);
        assert!(
            m.abs() < 0.1 + 4.0 * se,
            "prior {prior}: first-30 error {m:.3} SD (SE {se:.3})"
        );
    }
}

#[test]
fn refined_centre_fixes_slow_modes_and_keeps_settled_components() {
    use super::model::{find_mode, Layout};
    for u in [0, 2000] {
        let p = packed(
            &[
                (vec![0, 1], vec![1.0, 1.0], 100_000),
                (vec![0], vec![1.0], u),
            ],
            2,
        );
        let c = Layout::new(&p).build(&p, &[1000.0; 2], &[0.5; 2], 0);
        let plain = find_mode(&c, 100, 0);
        let refined = find_mode(&c, 100, 300);
        if u == 0 {
            // symmetric: the plain centre is already the mode
            assert_eq!(refined, plain);
        } else {
            let exact = 0.5 * 102001.0 / 2001.0;
            assert!((refined.0[1] - exact).abs() < 1.0, "{refined:?}");
            assert!((plain.0[1] - exact).abs() > 100.0, "{plain:?}");
            assert!(refined.1 > plain.1);
            assert!(refined.0[0] >= c.shape[0] && refined.0[1] >= c.shape[1]);
        }
    }
}
