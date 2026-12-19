//! `--posteriorSampler`: the NUTS engine is reachable from every driver
//! (reads, `-a`, `--rad`), records itself in `meta_info.json`, writes the same
//! replicate files as Gibbs, does not depend on the thread count, and is
//! refused up front — before any input is read — with a prior it cannot
//! sample.

use std::path::{Path, PathBuf};
use std::process::Command;

const SALMON: &str = env!("CARGO_BIN_EXE_salmon");

fn os(s: &str) -> &std::ffi::OsStr {
    std::ffi::OsStr::new(s)
}

fn quant(args: &[&std::ffi::OsStr]) -> std::process::Output {
    let mut v = vec![os("quant")];
    v.extend_from_slice(args);
    Command::new(SALMON).args(v).output().unwrap()
}

fn stderr(o: &std::process::Output) -> String {
    String::from_utf8_lossy(&o.stderr).into_owned()
}

/// Paired fragments placed equally well on two transcripts, plus unique
/// anchors for each. Equal adjusted columns allow an exact Dirichlet split.
fn contested_sam(dir: &Path) -> PathBuf {
    let path = dir.join("contested.sam");
    let mut s =
        String::from("@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:txA\tLN:3000\n@SQ\tSN:txB\tLN:3000\n");
    let mut pos = 1usize;
    for i in 0..200 {
        let (l, r) = (pos % 900 + 1, pos % 900 + 201);
        for (flag_a, flag_b, tx, at, mate, tlen, score) in [
            (99, 147, "txA", l, r, 300, 200),
            (355, 403, "txB", l, r, 300, 200),
        ] {
            s.push_str(&format!(
                "m{i}\t{flag_a}\t{tx}\t{at}\t60\t100M\t=\t{mate}\t{tlen}\t*\t*\tAS:i:{score}\n"
            ));
            s.push_str(&format!(
                "m{i}\t{flag_b}\t{tx}\t{mate}\t60\t100M\t=\t{at}\t-{tlen}\t*\t*\tAS:i:{score}\n"
            ));
        }
        pos += 7;
    }
    for tx in ["txA", "txB"] {
        for i in 0..20 {
            let (l, r) = (pos % 900 + 1, pos % 900 + 201);
            s.push_str(&format!(
                "u{tx}{i}\t99\t{tx}\t{l}\t60\t100M\t=\t{r}\t300\t*\t*\tAS:i:200\n"
            ));
            s.push_str(&format!(
                "u{tx}{i}\t147\t{tx}\t{r}\t60\t100M\t=\t{l}\t-300\t*\t*\tAS:i:200\n"
            ));
            pos += 11;
        }
    }
    std::fs::write(&path, s).unwrap();
    path
}

fn meta(out: &Path) -> serde_json::Value {
    serde_json::from_str(
        &std::fs::read_to_string(out.join("aux_info").join("meta_info.json")).unwrap(),
    )
    .unwrap()
}

fn replicates(out: &Path) -> Vec<u8> {
    std::fs::read(out.join("aux_info").join("bootstrap").join("bootstraps.gz")).unwrap()
}

/// The decompressed replicate matrix (`n × rows`).
fn replicate_values(out: &Path) -> Vec<f64> {
    use std::io::Read;
    let mut raw = Vec::new();
    flate2::read::MultiGzDecoder::new(&replicates(out)[..])
        .read_to_end(&mut raw)
        .unwrap();
    raw.as_chunks::<8>()
        .0
        .iter()
        .map(|b| f64::from_le_bytes(*b))
        .collect()
}

/// Every unsupported pairing is refused with the explanation, before any
/// input is opened: the paths below do not exist, and the run must fail on
/// the prior, not on them.
#[test]
fn unsupported_priors_are_refused_before_any_work() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("q");
    let missing = dir.path().join("does-not-exist");
    let inputs: [Vec<&std::ffi::OsStr>; 3] = [
        vec![
            os("-i"),
            missing.as_os_str(),
            os("-1"),
            missing.as_os_str(),
            os("-2"),
            missing.as_os_str(),
        ],
        vec![os("-a"), missing.as_os_str()],
        vec![os("--rad"), missing.as_os_str()],
    ];
    let cases: [(&[&str], &[&str]); 4] = [
        (
            &["--useEM"],
            &["--useEM", "0.001", "at least 0.05", "piled against zero"],
        ),
        (&["--meta"], &["--meta", "0.001", "at least 0.05"]),
        (
            &["--perNucleotidePrior"],
            &[
                "--perNucleotidePrior",
                "--vbPrior 0.00001",
                "short transcript",
                "drop --perNucleotidePrior",
            ],
        ),
        (
            &["--perNucleotidePrior", "--vbPrior", "0.2"],
            &["--vbPrior 0.2", "below the 0.5"],
        ),
    ];
    for input in &inputs {
        for (flags, wants) in &cases {
            let mut v = vec![os("-l"), os("A")];
            v.extend(input.iter().copied());
            v.extend([os("-g"), missing.as_os_str()]);
            v.extend(flags.iter().map(|f| os(f)));
            v.extend([
                os("--numGibbsSamples"),
                os("5"),
                os("--posteriorSampler"),
                os("nuts"),
                os("-o"),
                out.as_os_str(),
            ]);
            let o = quant(&v);
            let err = stderr(&o);
            assert!(!o.status.success(), "{flags:?} {input:?} succeeded");
            for want in *wants {
                assert!(err.contains(want), "{flags:?}: missing {want:?} in:\n{err}");
            }
            assert!(
                err.contains("--posteriorSampler gibbs"),
                "the message must name the alternative:\n{err}"
            );
            assert!(!out.exists(), "work started before the prior was checked");
        }
    }
}

/// `-a` input: NUTS samples land in the usual files, are recorded in
/// `meta_info.json`, keep thinning 1 unless told otherwise, and do not depend
/// on the thread count; the same input through `--rad` samples the same way.
#[test]
fn nuts_runs_on_alignment_and_rad_input() {
    let dir = tempfile::tempdir().unwrap();
    let sam = contested_sam(dir.path());
    let run = |extra: &[&str], threads: &str, out: &Path| {
        let mut v = vec![
            os("-a"),
            sam.as_os_str(),
            os("-l"),
            os("IU"),
            os("-p"),
            os(threads),
        ];
        v.extend(extra.iter().map(|f| os(f)));
        v.extend([os("-o"), out.as_os_str()]);
        let o = quant(&v);
        assert!(o.status.success(), "{}", stderr(&o));
        o
    };
    let nuts = ["--numGibbsSamples", "12", "--posteriorSampler", "nuts"];
    let (o1, o4) = (dir.path().join("n1"), dir.path().join("n4"));
    let rad = dir.path().join("frags.rad");
    let mut with_rad: Vec<&str> = nuts.to_vec();
    let rad_s = rad.to_str().unwrap().to_string();
    with_rad.extend(["--writeRad", &rad_s]);
    run(&with_rad, "1", &o1);
    run(&nuts, "4", &o4);
    assert_eq!(replicates(&o1), replicates(&o4), "-p 1 vs -p 4 differ");

    let m = meta(&o1);
    assert_eq!(m["samp_type"], "gibbs");
    assert_eq!(m["num_bootstraps"], 12);
    let ps = &m["posterior_sampler"];
    assert_eq!(ps["engine"], "nuts");
    assert_eq!(ps["thinning_factor"], 1);
    assert_eq!(ps["num_samples"], 12);
    assert_eq!(ps["min_transcript_prior"], 1.0);
    let n = &ps["nuts"];
    assert_eq!(n["collapsed_columns"], 1, "{n}");
    assert_eq!(n["dirichlet_components"], 1);
    assert_eq!(n["transitions"], 0);
    assert_eq!(n["warmup_sweeps"], 0);
    assert!(n["divergences"].as_u64().unwrap() <= n["transitions"].as_u64().unwrap());
    assert!(n["max_tree_depth_hits"].is_u64());

    // replicate layout: quant.sf rows, each sample summing to the mapped total
    let rows = std::fs::read_to_string(o1.join("quant.sf"))
        .unwrap()
        .lines()
        .count()
        - 1;
    let vals = replicate_values(&o1);
    assert_eq!(vals.len(), 12 * rows);
    for s in vals.chunks(rows) {
        assert!(s.iter().all(|v| v.is_finite() && *v >= 0.0));
        let tot: f64 = s.iter().sum();
        assert!((tot - 240.0).abs() < 1e-6, "{tot}");
    }

    // Exact independent draws have no intervening transitions to thin.
    let o_thin = dir.path().join("thin");
    let mut thin: Vec<&str> = nuts.to_vec();
    thin.extend(["--thinningFactor", "3"]);
    run(&thin, "2", &o_thin);
    assert_eq!(meta(&o_thin)["posterior_sampler"]["thinning_factor"], 3);
    assert_eq!(replicate_values(&o_thin), vals);

    // --rad: the RAD written above, requantified with NUTS
    let o_rad = dir.path().join("rad");
    let mut v = vec![os("--rad"), rad.as_os_str(), os("-p"), os("2")];
    v.extend(nuts.iter().map(|f| os(f)));
    v.extend([os("-o"), o_rad.as_os_str()]);
    let o = quant(&v);
    assert!(o.status.success(), "{}", stderr(&o));
    assert_eq!(meta(&o_rad)["posterior_sampler"]["engine"], "nuts");
    assert_eq!(replicate_values(&o_rad).len(), 12 * rows);
    assert_eq!(
        meta(&o_rad)["posterior_sampler"]["nuts"]["collapsed_columns"],
        1
    );

    // A second ambiguous class linking B and C breaks the symmetry of
    // A and B. Check real transitions and thinning on this component.
    let first = std::fs::read_to_string(&sam).unwrap();
    let mut linked = first.replace(
        "@SQ\tSN:txB\tLN:3000\n",
        "@SQ\tSN:txB\tLN:3000\n@SQ\tSN:txC\tLN:3000\n",
    );
    for line in first
        .lines()
        .filter(|l| l.starts_with('m') || l.starts_with("utxB"))
    {
        linked.push('z');
        linked.push_str(&line.replace("txB", "txC").replace("txA", "txB"));
        linked.push('\n');
    }
    std::fs::write(&sam, linked).unwrap();
    let (p1, p3) = (dir.path().join("linked1"), dir.path().join("linked3"));
    run(&nuts, "2", &p1);
    run(&thin, "2", &p3);
    let (m1, m3) = (meta(&p1), meta(&p3));
    let n1 = &m1["posterior_sampler"]["nuts"];
    let n3 = &m3["posterior_sampler"]["nuts"];
    let transitions = n1["transitions"].as_u64().unwrap();
    assert!(transitions > 0, "{n1}");
    assert_eq!(n3["transitions"], 3 * transitions);
    assert_eq!(m3["posterior_sampler"]["thinning_factor"], 3);
    assert_ne!(replicate_values(&p1), replicate_values(&p3));
}

/// The default engine is Gibbs with thinning 16, and says so; `gibbs` spelled
/// out is the same run.
#[test]
fn gibbs_stays_the_default() {
    let dir = tempfile::tempdir().unwrap();
    let sam = contested_sam(dir.path());
    let run = |extra: &[&str], out: &Path| {
        let mut v = vec![
            os("-a"),
            sam.as_os_str(),
            os("-l"),
            os("IU"),
            os("-p"),
            os("2"),
        ];
        v.extend(extra.iter().map(|f| os(f)));
        v.extend([os("--numGibbsSamples"), os("8"), os("-o"), out.as_os_str()]);
        let o = quant(&v);
        assert!(o.status.success(), "{}", stderr(&o));
    };
    let (d, g) = (dir.path().join("default"), dir.path().join("gibbs"));
    run(&[], &d);
    run(&["--posteriorSampler", "gibbs"], &g);
    assert_eq!(replicates(&d), replicates(&g));
    let m = meta(&d);
    assert_eq!(m["samp_type"], "gibbs");
    assert_eq!(m["posterior_sampler"]["engine"], "gibbs");
    assert_eq!(m["posterior_sampler"]["thinning_factor"], 16);
    assert!(m["posterior_sampler"].get("nuts").is_none());
}

/// Without Gibbs samples there is no engine to select, and the flag says so;
/// without it, meta_info.json carries no engine record.
#[test]
fn engine_without_samples_warns() {
    let dir = tempfile::tempdir().unwrap();
    let sam = contested_sam(dir.path());
    let out = dir.path().join("q");
    let o = quant(&[
        os("-a"),
        sam.as_os_str(),
        os("-l"),
        os("IU"),
        os("--posteriorSampler"),
        os("nuts"),
        os("--useEM"),
        os("-o"),
        out.as_os_str(),
    ]);
    // nothing is sampled, so the unsupported prior is not an error either
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(
        stderr(&o).contains("--posteriorSampler has no effect"),
        "{}",
        stderr(&o)
    );
    assert!(meta(&out).get("posterior_sampler").is_none());
}

fn sequence(mut seed: u64, len: usize) -> String {
    (0..len)
        .map(|_| {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            "ACGT".as_bytes()[(seed >> 33) as usize & 3] as char
        })
        .collect()
}

/// Reads mode (index, mapping, then the internal RAD requantification):
/// the engine choice reaches the sampler.
#[test]
fn nuts_runs_in_reads_mode() {
    let dir = tempfile::tempdir().unwrap();
    // two transcripts sharing their first 2 kb: an ambiguous component
    let shared = sequence(5, 2000);
    let txs = [
        format!("{shared}{}", sequence(19, 1000)),
        format!("{shared}{}", sequence(23, 1000)),
    ];
    let fasta = dir.path().join("txome.fa");
    std::fs::write(&fasta, format!(">txA\n{}\n>txB\n{}\n", txs[0], txs[1])).unwrap();
    let index = dir.path().join("idx");
    let o = Command::new(SALMON)
        .args(["index", "-t"])
        .arg(&fasta)
        .arg("-i")
        .arg(&index)
        .args(["-p", "2"])
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", stderr(&o));
    let rc = |x: &str| -> String {
        x.chars()
            .rev()
            .map(|c| match c {
                'A' => 'T',
                'C' => 'G',
                'G' => 'C',
                _ => 'A',
            })
            .collect()
    };
    let (mut r1, mut r2) = (String::new(), String::new());
    let q = "I".repeat(100);
    for i in 0..300 {
        let s = &txs[i % 2];
        let st = (i * 13) % (s.len() - 350);
        r1.push_str(&format!("@f{i}\n{}\n+\n{q}\n", &s[st..st + 100]));
        r2.push_str(&format!("@f{i}\n{}\n+\n{q}\n", rc(&s[st + 200..st + 300])));
    }
    let (p1, p2) = (dir.path().join("r1.fq"), dir.path().join("r2.fq"));
    std::fs::write(&p1, r1).unwrap();
    std::fs::write(&p2, r2).unwrap();
    let out = dir.path().join("q");
    let o = quant(&[
        os("-i"),
        index.as_os_str(),
        os("-l"),
        os("A"),
        os("-1"),
        p1.as_os_str(),
        os("-2"),
        p2.as_os_str(),
        os("-p"),
        os("2"),
        os("--numGibbsSamples"),
        os("5"),
        os("--posteriorSampler"),
        os("nuts"),
        os("-o"),
        out.as_os_str(),
    ]);
    assert!(o.status.success(), "{}", stderr(&o));
    let m = meta(&out);
    assert_eq!(m["posterior_sampler"]["engine"], "nuts");
    assert_eq!(m["posterior_sampler"]["thinning_factor"], 1);
    assert_eq!(m["num_bootstraps"], 5);
    assert_eq!(replicate_values(&out).len(), 5 * 2);

    // A mapping-only run draws nothing, so its metadata (written by the
    // mapping pass's own producer) records neither a seed nor an engine.
    let skipped = dir.path().join("skipped");
    let o = quant(&[
        os("-i"),
        index.as_os_str(),
        os("-l"),
        os("A"),
        os("-1"),
        p1.as_os_str(),
        os("-2"),
        p2.as_os_str(),
        os("-p"),
        os("2"),
        os("--numGibbsSamples"),
        os("5"),
        os("--posteriorSampler"),
        os("nuts"),
        os("--seed"),
        os("9"),
        os("--skipQuant"),
        os("-o"),
        skipped.as_os_str(),
    ]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert_no_replicate_metadata(&skipped);
}

fn assert_no_replicate_metadata(out: &Path) {
    let m = meta(out);
    assert_eq!(m["num_bootstraps"], 0);
    assert!(m.get("replicate_seed").is_none(), "{m}");
    assert!(m.get("posterior_sampler").is_none(), "{m}");
    assert!(!out.join("aux_info").join("bootstrap").exists());
}

/// `--skipQuant` on alignment input goes through the quantification pass's
/// writer without drawing anything: no replicate metadata there either, with
/// either kind of replicate requested. A run with no replicates requested
/// omits the keys too.
#[test]
fn runs_without_replicates_omit_replicate_metadata() {
    let dir = tempfile::tempdir().unwrap();
    let sam = contested_sam(dir.path());
    let cases: [(&str, &[&str]); 3] = [
        (
            "skip_gibbs",
            &["--skipQuant", "--numGibbsSamples", "3", "--seed", "9"],
        ),
        (
            "skip_boot",
            &["--skipQuant", "--numBootstraps", "3", "--seed", "9"],
        ),
        ("plain", &[]),
    ];
    for (tag, flags) in cases {
        let out = dir.path().join(tag);
        let mut v = vec![os("-a"), sam.as_os_str(), os("-p"), os("1"), os("-o")];
        v.push(out.as_os_str());
        v.extend(flags.iter().map(|f| os(f)));
        let o = quant(&v);
        assert!(o.status.success(), "{}", stderr(&o));
        assert_no_replicate_metadata(&out);
    }
}

/// An explicit `--gibbsPrior` no engine can represent is refused with the
/// other argument checks: before the input is opened (it does not exist here)
/// and before the output directory is created.
#[test]
fn unrepresentable_explicit_prior_is_rejected_before_any_work() {
    let dir = tempfile::tempdir().unwrap();
    let missing = dir.path().join("does_not_exist");
    let inputs: [Vec<&std::ffi::OsStr>; 3] = [
        vec![os("-i"), missing.as_os_str(), os("-r"), missing.as_os_str()],
        vec![os("-a"), missing.as_os_str()],
        vec![os("--rad"), missing.as_os_str()],
    ];
    for input in &inputs {
        for engine in ["gibbs", "nuts"] {
            let out = dir.path().join("out");
            let mut v = vec![os("-l"), os("A")];
            v.extend(input.iter().copied());
            v.extend([
                os("-o"),
                out.as_os_str(),
                os("--posteriorSampler"),
                os(engine),
                os("--numGibbsSamples"),
                os("2"),
                os("--gibbsPrior"),
                os("1e308"),
            ]);
            let o = quant(&v);
            assert_eq!(o.status.code(), Some(1), "{}", stderr(&o));
            assert!(
                stderr(&o).contains("--gibbsPrior 1e308 is too large"),
                "{}",
                stderr(&o)
            );
            assert!(!out.exists(), "work started before the prior was checked");
        }
    }
}

/// A per-nucleotide prior reaches the same limit through the effective
/// lengths, which only the quantification pass knows: the checked dispatch
/// refuses it there, and no replicate file is published.
#[test]
fn unrepresentable_posterior_prior_is_rejected_before_publication() {
    let dir = tempfile::tempdir().unwrap();
    let sam = contested_sam(dir.path());
    for engine in ["gibbs", "nuts"] {
        let out = dir.path().join(engine);
        let o = quant(&[
            os("-a"),
            sam.as_os_str(),
            os("-p"),
            os("1"),
            os("-o"),
            out.as_os_str(),
            os("--posteriorSampler"),
            os(engine),
            os("--numGibbsSamples"),
            os("2"),
            os("--perNucleotidePrior"),
            os("--vbPrior"),
            os("1e13"),
        ]);
        assert!(!o.status.success());
        // 1e13 per nucleotide over an effective length in the thousands,
        // printed in scientific notation
        let err = stderr(&o);
        let at = err
            .find("posterior prior too large for transcript 0: ")
            .unwrap_or_else(|| panic!("{err}"));
        let value = err[at..].rsplit(' ').next().unwrap().trim();
        assert!(value.contains("e16") && value.len() < 30, "{err}");
        assert!(!out.join("aux_info/bootstrap/bootstraps.gz").exists());
    }
}

#[test]
fn replicate_provenance_includes_seed_and_chain_boundaries() {
    let dir = tempfile::tempdir().unwrap();
    let sam = contested_sam(dir.path());
    for (tag, reps, n) in [
        ("bootstrap", "--numBootstraps", "2"),
        ("posterior", "--numGibbsSamples", "51"),
    ] {
        let out = dir.path().join(tag);
        let o = quant(&[
            os("-a"),
            sam.as_os_str(),
            os("-p"),
            os("1"),
            os("-o"),
            out.as_os_str(),
            os("--seed"),
            os("42"),
            os(reps),
            os(n),
        ]);
        assert!(o.status.success(), "{}", stderr(&o));
        let m = meta(&out);
        assert_eq!(m["replicate_seed"], 42);
        if tag == "posterior" {
            assert_eq!(
                m["posterior_sampler"]["chain_lengths"],
                serde_json::json!([25, 26])
            );
            assert_eq!(m["posterior_sampler"]["prior_unit"], "transcript");
        } else {
            assert!(m.get("posterior_sampler").is_none());
        }
    }
}
