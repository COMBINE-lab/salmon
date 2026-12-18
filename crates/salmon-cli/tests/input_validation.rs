//! Group 1 of the pre-2.6.0 readiness sweep: inputs and flag combinations that
//! produced a *wrong answer presented as a right one* — a clean `quant.sf` and
//! exit 0 over data salmon had silently discarded or a request it had silently
//! dropped. Each is now refused at invocation.

use std::path::{Path, PathBuf};
use std::process::Command;

const SALMON: &str = env!("CARGO_BIN_EXE_salmon");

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

struct Fx {
    index: PathBuf,
    r1: PathBuf,
    r2: PathBuf,
    se: PathBuf,
}

fn fixture(dir: &Path) -> Fx {
    let txs = [sequence(5, 3000), sequence(19, 3000)];
    let fasta = dir.join("txome.fa");
    std::fs::write(&fasta, format!(">txA\n{}\n>txB\n{}\n", txs[0], txs[1])).unwrap();
    let index = dir.join("idx");
    assert!(Command::new(SALMON)
        .args(["index", "-t"])
        .arg(&fasta)
        .arg("-i")
        .arg(&index)
        .args(["-p", "2"])
        .status()
        .unwrap()
        .success());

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
    let (mut r1, mut r2, mut se) = (String::new(), String::new(), String::new());
    let q = "I".repeat(100);
    for i in 0..200 {
        let s = &txs[i % 2];
        let st = (i * 11) % (s.len() - 350);
        r1.push_str(&format!("@f{i}\n{}\n+\n{q}\n", &s[st..st + 100]));
        r2.push_str(&format!("@f{i}\n{}\n+\n{q}\n", rc(&s[st + 200..st + 300])));
        se.push_str(&format!("@s{i}\n{}\n+\n{q}\n", &s[st..st + 100]));
    }
    let (p1, p2, ps) = (dir.join("r1.fq"), dir.join("r2.fq"), dir.join("se.fq"));
    std::fs::write(&p1, r1).unwrap();
    std::fs::write(&p2, r2).unwrap();
    std::fs::write(&ps, se).unwrap();
    Fx {
        index,
        r1: p1,
        r2: p2,
        se: ps,
    }
}

fn run(args: &[&std::ffi::OsStr]) -> std::process::Output {
    Command::new(SALMON).args(args).output().unwrap()
}
fn os(s: &str) -> &std::ffi::OsStr {
    std::ffi::OsStr::new(s)
}

/// An invalid `-l` was a hard error in reads mode but silently accepted in
/// `-a` and `--rad`, where every call site discarded the parse error with
/// `.ok()` and quantified as though the library were unstranded. Same input,
/// same typo, two different answers — one of them wrong and exit 0.
#[test]
fn an_invalid_library_type_is_refused_in_every_mode() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());

    // Produce a RAD and a SAM so all three input modes can be exercised.
    let rad = dir.path().join("m.rad");
    assert!(Command::new(SALMON)
        .args(["quant", "-i"])
        .arg(&fx.index)
        .args(["-l", "IU", "-1"])
        .arg(&fx.r1)
        .arg("-2")
        .arg(&fx.r2)
        .args(["-p", "2", "--writeRad"])
        .arg(&rad)
        .arg("-o")
        .arg(dir.path().join("seed"))
        .status()
        .unwrap()
        .success());

    let out = dir.path().join("bad");
    let modes: Vec<Vec<&std::ffi::OsStr>> = vec![
        vec![
            os("-i"),
            fx.index.as_os_str(),
            os("-1"),
            fx.r1.as_os_str(),
            os("-2"),
            fx.r2.as_os_str(),
        ],
        vec![os("--rad"), rad.as_os_str()],
    ];
    for m in modes {
        let mut v: Vec<&std::ffi::OsStr> = vec![os("quant")];
        v.extend(m.iter().copied());
        v.extend([
            os("-l"),
            os("XYZ"),
            os("-p"),
            os("2"),
            os("-o"),
            out.as_os_str(),
        ]);
        let o = run(&v);
        assert!(
            !o.status.success(),
            "an invalid -l must be refused, not quantified as unstranded"
        );
        let err = String::from_utf8_lossy(&o.stderr);
        assert!(
            err.contains("invalid library type 'XYZ'"),
            "the error must name the offending value:\n{err}"
        );
    }

    // Control: a valid type still runs, and `A` (auto) is not mistaken for one.
    for lib in ["IU", "A", "ISF"] {
        let o = run(&[
            os("quant"),
            os("-i"),
            fx.index.as_os_str(),
            os("-1"),
            fx.r1.as_os_str(),
            os("-2"),
            fx.r2.as_os_str(),
            os("-l"),
            os(lib),
            os("-p"),
            os("2"),
            os("-o"),
            out.as_os_str(),
        ]);
        assert!(o.status.success(), "-l {lib} must still be accepted");
    }
}

/// `-r` alongside `-1/-2` silently discarded the single-end reads while
/// `cmd_info.json` went on recording them — the "wrong mode chosen silently"
/// failure `-a`'s conflict exists to prevent.
#[test]
fn single_end_and_paired_inputs_cannot_be_mixed() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let out = dir.path().join("q");
    let o = run(&[
        os("quant"),
        os("-i"),
        fx.index.as_os_str(),
        os("-l"),
        os("IU"),
        os("-1"),
        fx.r1.as_os_str(),
        os("-2"),
        fx.r2.as_os_str(),
        os("-r"),
        fx.se.as_os_str(),
        os("-p"),
        os("2"),
        os("-o"),
        out.as_os_str(),
    ]);
    assert!(!o.status.success(), "-r with -1/-2 must be refused");
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        err.contains("--unmatedReads") || err.contains("-r"),
        "clap must name the conflicting flag:\n{err}"
    );
}

/// Bias correction adjusts effective lengths; `--noLengthCorrection` and
/// `--noEffectiveLengthCorrection` turn that off. Every driver resolved the
/// contradiction by silently dropping the bias request — and then reported
/// `gc_bias_correct: true` for a run that did no bias correction at all.
#[test]
fn no_length_correction_conflicts_with_bias_correction() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let out = dir.path().join("q");
    for flag in ["--noLengthCorrection", "--noEffectiveLengthCorrection"] {
        for bias in ["--seqBias", "--gcBias", "--posBias"] {
            let o = run(&[
                os("quant"),
                os("-i"),
                fx.index.as_os_str(),
                os("-l"),
                os("IU"),
                os("-1"),
                fx.r1.as_os_str(),
                os("-2"),
                fx.r2.as_os_str(),
                os(flag),
                os(bias),
                os("-p"),
                os("2"),
                os("-o"),
                out.as_os_str(),
            ]);
            assert!(
                !o.status.success(),
                "{flag} {bias} must be refused, not silently resolved"
            );
            let err = String::from_utf8_lossy(&o.stderr);
            assert!(
                err.contains(&format!("{flag} cannot be combined with")) && err.contains(bias),
                "the error must name both sides:\n{err}"
            );
        }
    }

    // Control: --noLengthCorrection alone is a legitimate request.
    let o = run(&[
        os("quant"),
        os("-i"),
        fx.index.as_os_str(),
        os("-l"),
        os("IU"),
        os("-1"),
        fx.r1.as_os_str(),
        os("-2"),
        fx.r2.as_os_str(),
        os("--noLengthCorrection"),
        os("-p"),
        os("2"),
        os("-o"),
        out.as_os_str(),
    ]);
    assert!(
        o.status.success(),
        "--noLengthCorrection alone must still work"
    );
}

/// Run paired `salmon quant` over two FIFOs fed by `feed`, a shell command given
/// the source file as `$1` and writing FASTQ (of any compression) to stdout.
///
/// A regression here is as likely to hang as to fail (an input opened and
/// closed before mapping leaves the mapper's open waiting for a writer that has
/// gone), so the run is bounded rather than left to hang the suite.
#[cfg(unix)]
fn quant_over_fifos(fx: &Fx, dir: &Path, feed: &str, out: &Path) -> (bool, String) {
    use std::time::{Duration, Instant};

    let mut writers = Vec::new();
    let mut fifos = Vec::new();
    for (name, source) in [("f1", &fx.r1), ("f2", &fx.r2)] {
        let fifo = dir.join(format!("{name}-{}", out.file_name().unwrap().display()));
        assert!(Command::new("mkfifo")
            .arg(&fifo)
            .status()
            .unwrap()
            .success());
        writers.push(
            Command::new("sh")
                .arg("-c")
                .arg(format!("{feed} > \"$2\""))
                .args([os("sh"), source.as_os_str(), fifo.as_os_str()])
                .spawn()
                .unwrap(),
        );
        fifos.push(fifo);
    }
    let log = std::fs::File::create(dir.join("fifo.log")).unwrap();
    let mut child = Command::new(SALMON)
        .args(["quant", "-l", "A", "-p", "2", "-i"])
        .arg(&fx.index)
        .arg("-1")
        .arg(&fifos[0])
        .arg("-2")
        .arg(&fifos[1])
        .arg("-o")
        .arg(out)
        .stderr(log)
        .spawn()
        .unwrap();
    let start = Instant::now();
    let status = loop {
        if let Some(status) = child.try_wait().unwrap() {
            break Some(status);
        }
        if start.elapsed() > Duration::from_secs(120) {
            child.kill().unwrap();
            child.wait().unwrap();
            break None;
        }
        std::thread::sleep(Duration::from_millis(50));
    };
    for writer in &mut writers {
        writer.kill().ok();
        writer.wait().ok();
    }
    let status = status.expect("salmon hung on a FIFO input");
    let stderr = std::fs::read_to_string(dir.join("fifo.log")).unwrap();
    (status.success(), stderr)
}

/// The FASTQ preflight opened every input to sniff its magic. On a pipe that
/// took the first bytes and then either failed the rewind ("Illegal seek", for
/// plain FASTQ) or left the mapper a gzip stream with no header ("Invalid start
/// character"), so process substitution could not work at all. A stream read
/// must see the same reads as the file it carries.
#[cfg(unix)]
#[test]
fn a_fifo_input_quantifies_like_the_file_it_carries() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let baseline = dir.path().join("baseline");
    let o = run(&[
        os("quant"),
        os("-l"),
        os("A"),
        os("-p"),
        os("2"),
        os("-i"),
        fx.index.as_os_str(),
        os("-1"),
        fx.r1.as_os_str(),
        os("-2"),
        fx.r2.as_os_str(),
        os("-o"),
        baseline.as_os_str(),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let expected = std::fs::read_to_string(baseline.join("quant.sf")).unwrap();

    for (name, feed) in [("plain", "cat \"$1\""), ("gzip", "gzip -c \"$1\"")] {
        let out = dir.path().join(name);
        let (ok, stderr) = quant_over_fifos(&fx, dir.path(), feed, &out);
        assert!(ok, "{name} over a FIFO must succeed: {stderr}");
        assert_eq!(
            std::fs::read_to_string(out.join("quant.sf")).unwrap(),
            expected,
            "{name} over a FIFO must see every read of the file"
        );
        let meta = std::fs::read_to_string(out.join("aux_info/meta_info.json")).unwrap();
        assert!(meta.contains("\"num_processed\": 200"), "{name}: {meta}");
    }
}

/// The preflight cannot vouch for a stream, so a transfer cut short has to fail
/// in the decompressor: exit 0 here would be a partial quantification presented
/// as a complete one.
#[cfg(unix)]
#[test]
fn a_gzip_stream_cut_short_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let out = dir.path().join("cut");
    let (ok, stderr) = quant_over_fifos(&fx, dir.path(), "gzip -c \"$1\" | head -c 2000", &out);
    assert!(!ok, "a truncated gzip stream must fail: {stderr}");
}

/// A plain stream cut inside a record must fail like a file does, and with two
/// inputs the error must say which one was cut.
#[cfg(unix)]
#[test]
fn a_plain_stream_cut_mid_record_is_refused_and_named() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let out = dir.path().join("cut");
    // `head -c` lands inside a record of either mate's file.
    let (ok, stderr) = quant_over_fifos(&fx, dir.path(), "head -c 3001 \"$1\"", &out);
    assert!(!ok, "a plain stream cut mid-record must fail: {stderr}");
    assert!(
        stderr.contains("probably truncated") || stderr.contains("do not match"),
        "{stderr}"
    );
    assert!(
        stderr.contains("f1-cut") || stderr.contains("f2-cut"),
        "the error must name the input:\n{stderr}"
    );
}

/// `salmon index` sniffed each reference's compression through a second open,
/// and hashed it in a second pass, so a pipe lost its first bytes. Each input is
/// now read once, so a stream must build the same index as the file it carries.
#[cfg(unix)]
#[test]
fn index_reads_references_from_a_stream() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let fasta = dir.path().join("txome.fa");
    let info = |idx: &Path| -> serde_json::Value {
        serde_json::from_str(&std::fs::read_to_string(idx.join("info.json")).unwrap()).unwrap()
    };
    let index_over_fifo = |feed: &str, name: &str| {
        let fifo = dir.path().join(format!("{name}.fifo"));
        assert!(Command::new("mkfifo")
            .arg(&fifo)
            .status()
            .unwrap()
            .success());
        let mut writer = Command::new("sh")
            .arg("-c")
            .arg(format!("{feed} > \"$2\""))
            .args([os("sh"), fasta.as_os_str(), fifo.as_os_str()])
            .spawn()
            .unwrap();
        let idx = dir.path().join(name);
        let o = run(&[
            os("index"),
            os("-t"),
            fifo.as_os_str(),
            os("-i"),
            idx.as_os_str(),
            os("-p"),
            os("2"),
        ]);
        writer.wait().ok();
        (o, idx)
    };

    let expected = info(&fx.index);
    for (name, feed) in [("plain", "cat \"$1\""), ("gzip", "gzip -c \"$1\"")] {
        let (o, idx) = index_over_fifo(feed, name);
        assert!(
            o.status.success(),
            "{name}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        for key in ["seq_hash", "name_hash", "seq_hash512", "name_hash512"] {
            assert_eq!(
                info(&idx)[key],
                expected[key],
                "{name}: a stream must index the same references as the file"
            );
        }
        assert_eq!(
            std::fs::read(idx.join("refseq.bin")).unwrap(),
            std::fs::read(fx.index.join("refseq.bin")).unwrap(),
            "{name}: a stream must store the same sequences as the file"
        );
    }

    let (o, _) = index_over_fifo("gzip -c \"$1\" | head -c 200", "cut");
    assert!(!o.status.success(), "a truncated gzip stream must fail");
}

/// A truncated FASTQ was quantified up to its last complete record and reported
/// as a normal run. The trailing-line cases were also inconsistent with each
/// other: 1 or 2 orphaned lines were dropped in silence while 3 errored. The
/// reader now refuses any partial final record, so this holds for a file and a
/// stream alike, without reading the input twice.
#[test]
fn a_truncated_fastq_is_refused_rather_than_partially_quantified() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let full = std::fs::read_to_string(&fx.se).unwrap();
    let out = dir.path().join("q");

    let quant = |reads: &Path, out: &Path| {
        run(&[
            os("quant"),
            os("-i"),
            fx.index.as_os_str(),
            os("-l"),
            os("U"),
            os("-r"),
            reads.as_os_str(),
            os("-p"),
            os("2"),
            os("-o"),
            out.as_os_str(),
        ])
    };

    // Byte-level truncation (the interrupted-transfer shape).
    let mid = dir.path().join("mid.fq");
    std::fs::write(&mid, &full[..full.len() / 3]).unwrap();
    let o = quant(&mid, &out);
    assert!(
        !o.status.success(),
        "a byte-truncated FASTQ must be refused"
    );
    // Which wording fires depends on where the cut landed: a partial record
    // is reported as truncation, and a final quality line cut short as a
    // malformed record (a truncated transfer and a corrupted file look the
    // same there).
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        err.contains("probably truncated") || err.contains("do not match"),
        "{err}"
    );
    assert!(
        err.contains("mid.fq"),
        "the error must name the file:\n{err}"
    );

    // Line-boundary truncation: 1, 2 and 3 orphaned lines must all be refused,
    // where 1 and 2 used to pass silently, and the error must name the file.
    let lines: Vec<&str> = full.lines().collect();
    for extra in 1..=3 {
        let cut = dir.path().join(format!("cut{extra}.fq"));
        let keep = lines.len() - 4 + extra;
        std::fs::write(&cut, format!("{}\n", lines[..keep].join("\n"))).unwrap();
        let o = quant(&cut, &out);
        assert!(
            !o.status.success(),
            "a FASTQ ending {extra} line(s) into a record must be refused"
        );
        let err = String::from_utf8_lossy(&o.stderr);
        assert!(
            err.contains(&format!("cut{extra}.fq")),
            "the error must name the file:\n{err}"
        );
    }

    // Control: the intact file still runs, and so does one ending in a blank
    // line, which is not a partial record.
    assert!(
        quant(&fx.se, &out).status.success(),
        "intact FASTQ must run"
    );
    let blank = dir.path().join("blank.fq");
    std::fs::write(&blank, format!("{full}\n")).unwrap();
    let o = quant(&blank, &out);
    assert!(
        o.status.success(),
        "a FASTQ ending in a blank line must run:\n{}",
        String::from_utf8_lossy(&o.stderr)
    );

    // FASTA reads have no 4-line records, so the check must not apply to them:
    // the same reads as FASTA, wrapped onto several lines so the line count is
    // not a multiple of 4, must run.
    let fasta = dir.path().join("reads.fa");
    let mut fa = String::new();
    for rec in lines.chunks(4) {
        let (name, seq) = (&rec[0][1..], rec[1]);
        let mid = seq.len() / 2;
        fa.push_str(&format!(">{name}\n{}\n{}\n", &seq[..mid], &seq[mid..]));
    }
    fa.push_str(">odd\nACGTACGTACGTACGTACGTACGTACGTACGTACGT\n");
    std::fs::write(&fasta, fa).unwrap();
    let o = quant(&fasta, &out);
    assert!(
        o.status.success(),
        "FASTA reads must run:\n{}",
        String::from_utf8_lossy(&o.stderr)
    );
}

/// `debug-map` read its FASTQ with a hand-rolled line loop that stopped at the
/// first I/O error or missing line and exited 0, so a truncated or corrupt
/// file printed a partial table indistinguishable from a complete one. `quant`
/// refuses the same inputs; `debug-map` must too (COMBINE-lab/salmon#1314).
#[test]
fn debug_map_refuses_a_truncated_or_corrupt_fastq() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let full = std::fs::read_to_string(&fx.se).unwrap();
    let lines: Vec<&str> = full.lines().collect();
    let debug_map = |reads: &Path| {
        run(&[
            os("debug-map"),
            os("-i"),
            fx.index.as_os_str(),
            os("-r"),
            reads.as_os_str(),
        ])
    };

    assert!(debug_map(&fx.se).status.success(), "intact FASTQ must run");

    let mut bad: Vec<(String, Vec<u8>)> = (1..=3)
        .map(|extra| {
            let keep = lines.len() - 4 + extra;
            (
                format!("ending {extra} line(s) into a record"),
                format!("{}\n", lines[..keep].join("\n")).into_bytes(),
            )
        })
        .collect();
    // Last quality line cut short: every line is present, the record is not.
    bad.push(("cut mid-quality".into(), full[..full.len() - 10].into()));
    // Not UTF-8 (e.g. a gzip file passed by mistake) is a read error.
    let mut binary = full.clone().into_bytes();
    binary.extend_from_slice(b"@x\n\xff\xfe\n+\nII\n");
    bad.push(("with a non-UTF-8 record".into(), binary));

    for (what, bytes) in bad {
        let path = dir.path().join("bad.fq");
        std::fs::write(&path, bytes).unwrap();
        let o = debug_map(&path);
        assert!(!o.status.success(), "debug-map must refuse a FASTQ {what}");
        let err = String::from_utf8_lossy(&o.stderr);
        assert!(
            err.contains("bad.fq"),
            "the error must name the file:\n{err}"
        );
    }
}

// ---- Group 3: incompatibilities detectable at invocation ------------------

/// Genome projection lives inside the `-a` branch, so `--annotation` with any
/// other input silently discarded the whole request — annotation, genome and
/// junction discount — without even checking the paths exist.
///
/// clap's `requires` is necessary but not sufficient here, and the test covers
/// why: clap skips a `requires` when the required argument conflicts with one
/// already present, and `-1/-2`, `-r` and `--rad` all conflict with `-a`. Those
/// are exactly the ways a user gets here, so all three are exercised.
#[test]
fn annotation_requires_alignment_input() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let rad = dir.path().join("m.rad");
    assert!(Command::new(SALMON)
        .args(["quant", "-i"])
        .arg(&fx.index)
        .args(["-l", "IU", "-1"])
        .arg(&fx.r1)
        .arg("-2")
        .arg(&fx.r2)
        .args(["-p", "2", "--writeRad"])
        .arg(&rad)
        .arg("-o")
        .arg(dir.path().join("seed"))
        .status()
        .unwrap()
        .success());

    let out = dir.path().join("q");
    let gtf = dir.path().join("a.gtf");
    std::fs::write(&gtf, "").unwrap();
    let inputs: Vec<Vec<&std::ffi::OsStr>> = vec![
        vec![
            os("-i"),
            fx.index.as_os_str(),
            os("-1"),
            fx.r1.as_os_str(),
            os("-2"),
            fx.r2.as_os_str(),
        ],
        vec![os("-i"), fx.index.as_os_str(), os("-r"), fx.se.as_os_str()],
        vec![os("--rad"), rad.as_os_str()],
    ];
    for inp in inputs {
        let mut v: Vec<&std::ffi::OsStr> = vec![os("quant")];
        v.extend(inp.iter().copied());
        v.extend([
            os("-l"),
            os("IU"),
            os("--annotation"),
            gtf.as_os_str(),
            os("-p"),
            os("2"),
            os("-o"),
            out.as_os_str(),
        ]);
        let o = run(&v);
        assert!(
            !o.status.success(),
            "--annotation without -a must be refused, not silently dropped"
        );
        let err = String::from_utf8_lossy(&o.stderr);
        assert!(
            err.contains("--annotation") && (err.contains("-a") || err.contains("alignments")),
            "the error must name both flags:\n{err}"
        );
    }
}

/// `--errorModel` and `--noErrorModel` are direct opposites; passing both was
/// resolved by silent precedence, after which salmon advised passing
/// `--errorModel` — already on the command line.
#[test]
fn error_model_flags_conflict() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let sam = dir.path().join("a.sam");
    std::fs::write(
        &sam,
        "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:txA\tLN:3000\n\
         r0\t99\ttxA\t1\t60\t100M\t=\t201\t300\t*\t*\tAS:i:200\n\
         r0\t147\ttxA\t201\t60\t100M\t=\t1\t-300\t*\t*\tAS:i:200\n",
    )
    .unwrap();
    let _ = &fx;
    let o = run(&[
        os("quant"),
        os("-a"),
        sam.as_os_str(),
        os("-l"),
        os("IU"),
        os("--errorModel"),
        os("--noErrorModel"),
        os("-o"),
        dir.path().join("q").as_os_str(),
    ]);
    assert!(!o.status.success(), "opposite flags must conflict");
    assert!(
        String::from_utf8_lossy(&o.stderr).contains("cannot be used with"),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
}

/// Posterior sampling happens inside the pass `--skipQuant` skips, and
/// `--thinningFactor` thins a Gibbs chain that may not exist. Both were
/// discarded in silence while their siblings explained themselves.
#[test]
fn requests_that_cannot_be_honoured_say_so() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let out = dir.path().join("q");
    let base: Vec<&std::ffi::OsStr> = vec![
        os("quant"),
        os("-i"),
        fx.index.as_os_str(),
        os("-l"),
        os("IU"),
        os("-1"),
        fx.r1.as_os_str(),
        os("-2"),
        fx.r2.as_os_str(),
        os("-p"),
        os("2"),
    ];

    let mut v = base.clone();
    v.extend([
        os("--skipQuant"),
        os("--numBootstraps"),
        os("4"),
        os("-o"),
        out.as_os_str(),
    ]);
    let o = run(&v);
    assert!(o.status.success());
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        err.contains("--numBootstraps") && err.contains("--skipQuant run"),
        "--skipQuant must say it is discarding the posterior request:\n{err}"
    );

    let mut v = base.clone();
    v.extend([os("--thinningFactor"), os("8"), os("-o"), out.as_os_str()]);
    let o = run(&v);
    assert!(o.status.success());
    assert!(
        String::from_utf8_lossy(&o.stderr).contains("--thinningFactor has no effect"),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );

    // Control: with Gibbs actually running, --thinningFactor is silent.
    let mut v = base.clone();
    v.extend([
        os("--numGibbsSamples"),
        os("20"),
        os("--thinningFactor"),
        os("8"),
        os("-o"),
        out.as_os_str(),
    ]);
    let o = run(&v);
    assert!(o.status.success());
    assert!(
        !String::from_utf8_lossy(&o.stderr).contains("--thinningFactor has no effect"),
        "--thinningFactor must not warn when Gibbs sampling runs"
    );
}

/// `--rad` with an unwritable `-o` must fail at invocation, naming the path.
///
/// It used to read the whole RAD and run the entire EM first, then fail with a
/// message carrying no path at all: on the 26M-fragment benchmark the failure
/// arrived at 12.74 s against a 12.81 s successful run. The reads, alignment and
/// genome-projection drivers all checked up front; only the RAD driver did not
/// (#1162).
///
/// The RAD here is deliberately not a real one. The check must precede reading
/// it, so an invalid RAD proves the ordering: if the directory check ever moved
/// after the read, this would fail with a RAD parse error instead.
#[test]
fn rad_input_refuses_an_unwritable_output_directory_before_reading_the_rad() {
    let tmp = tempfile::tempdir().unwrap();
    let rad = tmp.path().join("not-really.rad");
    std::fs::write(&rad, b"this is not a RAD").unwrap();

    let readonly = tmp.path().join("readonly");
    std::fs::create_dir(&readonly).unwrap();
    let mut perms = std::fs::metadata(&readonly).unwrap().permissions();
    perms.set_readonly(true);
    std::fs::set_permissions(&readonly, perms).unwrap();

    let out = readonly.join("out");
    let o = run(&[
        os("quant"),
        os("--rad"),
        rad.as_os_str(),
        os("-l"),
        os("A"),
        os("-o"),
        out.as_os_str(),
    ]);
    assert!(!o.status.success(), "an unwritable -o must fail");
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        err.contains("creating output directory") && err.contains(&*out.to_string_lossy()),
        "the failure must name the directory it could not create: {err}"
    );
    assert!(
        !err.contains("RAD-input quantification failed"),
        "the check must run before the RAD is read, not after: {err}"
    );

    // Leave the directory removable by the tempdir guard.
    let mut perms = std::fs::metadata(&readonly).unwrap().permissions();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        perms.set_mode(0o755);
    }
    #[cfg(not(unix))]
    #[allow(clippy::permissions_set_readonly_false)]
    perms.set_readonly(false);
    std::fs::set_permissions(&readonly, perms).unwrap();
}

/// `--deterministic` is the default since 2.6.0, so passing it explicitly must
/// be an accepted no-op that says so at INFO — the flag lives in opt-in-era
/// scripts and CI, and users should learn they can drop it without any hint that
/// something is wrong. A default run must not print the note.
#[test]
fn explicit_deterministic_is_a_no_op_with_an_info_note() {
    let tmp = tempfile::tempdir().unwrap();
    let fx = fixture(tmp.path());
    let out = tmp.path().join("out");

    let o = run(&[
        os("quant"),
        os("-i"),
        fx.index.as_os_str(),
        os("-l"),
        os("A"),
        os("-r"),
        fx.se.as_os_str(),
        os("--deterministic"),
        os("-o"),
        out.as_os_str(),
    ]);
    assert!(o.status.success(), "explicit --deterministic must succeed");
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        err.contains("--deterministic is the default since 2.6.0")
            && err.contains("no longer needs to be passed"),
        "explicit --deterministic must note it is the default: {err}"
    );

    // A default run (no flag) must be silent about it.
    let out2 = tmp.path().join("out2");
    let o2 = run(&[
        os("quant"),
        os("-i"),
        fx.index.as_os_str(),
        os("-l"),
        os("A"),
        os("-r"),
        fx.se.as_os_str(),
        os("-o"),
        out2.as_os_str(),
    ]);
    assert!(o2.status.success());
    assert!(
        !String::from_utf8_lossy(&o2.stderr).contains("--deterministic is the default"),
        "a default run must not print the deterministic note"
    );
}

/// The online-only knobs (`--forgettingFactor`, `--numAuxModelSamples`,
/// `--numPreAuxModelSamples`) warn-and-ignore, noting the removal, and the message agrees in number: one flag
/// "configures … to use it", several "configure … to use them".
#[test]
fn online_only_knobs_warn_without_online_and_agree_in_number() {
    let tmp = tempfile::tempdir().unwrap();
    let fx = fixture(tmp.path());

    // One knob → singular.
    let one = run(&[
        os("quant"),
        os("-i"),
        fx.index.as_os_str(),
        os("-l"),
        os("A"),
        os("-r"),
        fx.se.as_os_str(),
        os("-f"),
        os("0.7"),
        os("-o"),
        tmp.path().join("o1").as_os_str(),
    ]);
    assert!(one.status.success());
    let e1 = String::from_utf8_lossy(&one.stderr);
    assert!(
        e1.contains("--forgettingFactor configures the online inference path")
            && e1.contains("which was removed in 2.12.0"),
        "single online knob must warn in the singular, noting the removal: {e1}"
    );

    // Two knobs → plural.
    let two = run(&[
        os("quant"),
        os("-i"),
        fx.index.as_os_str(),
        os("-l"),
        os("A"),
        os("-r"),
        fx.se.as_os_str(),
        os("-f"),
        os("0.7"),
        os("--numAuxModelSamples"),
        os("1000"),
        os("-o"),
        tmp.path().join("o2").as_os_str(),
    ]);
    assert!(two.status.success());
    let e2 = String::from_utf8_lossy(&two.stderr);
    assert!(
        e2.contains("--forgettingFactor, --numAuxModelSamples configure the online inference path"),
        "two online knobs must warn in the plural: {e2}"
    );
}

/// `-p` above the machine's threads is capped with a warning. The cap must reach
/// mapping too, not only the EM's pool, or the bad scheduler variable it warns
/// about still oversubscribes the node.
#[test]
fn an_oversized_thread_count_is_capped_for_mapping_too() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let out = dir.path().join("q");
    let o = run(&[
        os("quant"),
        os("-l"),
        os("A"),
        os("-p"),
        os("100000"),
        os("-i"),
        fx.index.as_os_str(),
        os("-1"),
        fx.r1.as_os_str(),
        os("-2"),
        fx.r2.as_os_str(),
        os("-o"),
        out.as_os_str(),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let info = std::fs::read_to_string(out.join("cmd_info.json")).unwrap();
    let info: serde_json::Value = serde_json::from_str(&info).unwrap();
    let available = std::thread::available_parallelism().unwrap().get() as u64;
    assert_eq!(info["threads"], available);
}

/// A number out of range used to run anyway: `--vbPrior NaN` kept 6931 of 10000
/// reads with exit 0, and `--fldMax 0` moved TPMs with no warning.
#[test]
fn numeric_flags_out_of_range_are_refused() {
    for (flag, value) in [
        ("--vbPrior", "NaN"),
        ("--vbPrior", "0"),
        ("--vbPrior", "-1"),
        ("--fldMax", "0"),
        ("--incompatPrior", "NaN"),
        ("--incompatPrior", "2"),
        ("--scoreExp", "inf"),
        ("--scoreExp", "-1"),
        ("--minScoreFraction", "1.5"),
        ("--orphanChainSubThresh", "NaN"),
        ("--consensusSlack", "-0.1"),
        ("--preMergeChainSubThresh", "2"),
        ("--postMergeChainSubThresh", "2"),
        ("--minAlnProb", "NaN"),
        ("--decoyThreshold", "NaN"),
        ("--forgettingFactor", "0.5"),
        ("--forgettingFactor", "1.5"),
    ] {
        // `=`, so clap hands a negative value to the parser rather than reading
        // it as another flag.
        let arg = format!("{flag}={value}");
        let o = run(&[
            os("quant"),
            os("-i"),
            os("no-index"),
            os("-l"),
            os("A"),
            os("-r"),
            os("no-reads"),
            os("-o"),
            os("no-output"),
            os(&arg),
        ]);
        let err = String::from_utf8_lossy(&o.stderr);
        assert_eq!(o.status.code(), Some(2), "{flag} {value}: {err}");
        assert!(err.contains(flag), "{flag} {value}: {err}");
    }
}

/// Above k = 31 the build panicked after writing files; `m >= k` failed after
/// writing them too. Both are known before any work starts.
#[test]
fn an_impossible_k_or_m_is_refused_before_writing_anything() {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("t.fa");
    std::fs::write(&fasta, format!(">t1\n{}\n", sequence(1, 2000))).unwrap();
    for args in [["-k", "33", "-m", "0"], ["-k", "21", "-m", "21"]] {
        let index = dir.path().join("i");
        let o = run(&[
            os("index"),
            os("-t"),
            fasta.as_os_str(),
            os("-i"),
            index.as_os_str(),
            os(args[0]),
            os(args[1]),
            os(args[2]),
            os(args[3]),
        ]);
        let err = String::from_utf8_lossy(&o.stderr);
        assert_eq!(o.status.code(), Some(1), "{args:?}: {err}");
        assert!(!index.exists(), "{args:?} wrote {}", index.display());
    }
}

/// A run where nothing maps must not exit 0: pipelines read the exit code, and
/// an all-zero `quant.sf` would otherwise reach their next step as a result. The
/// output files stay, because they say what happened.
#[test]
fn a_run_that_maps_nothing_fails_but_keeps_its_output() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let q = "I".repeat(100);
    let junk: String = (0..50)
        .map(|i| format!("@j{i}\n{}\n+\n{q}\n", sequence(1000 + i, 100)))
        .collect();
    let reads = dir.path().join("junk.fq");
    std::fs::write(&reads, junk).unwrap();

    let out = dir.path().join("q");
    let run = Command::new(SALMON)
        .args(["quant", "-i"])
        .arg(&fx.index)
        .args(["-l", "U", "-r"])
        .arg(&reads)
        .args(["-p", "2", "-o"])
        .arg(&out)
        .output()
        .unwrap();
    assert!(!run.status.success(), "must fail when nothing maps");
    assert!(
        String::from_utf8_lossy(&run.stderr).contains("0 fragments mapped"),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    assert!(out.join("quant.sf").exists());
    assert!(out.join("aux_info/meta_info.json").exists());
}

/// A rerun that dies partway must not leave the old `quant.sf` beside the new
/// metadata, where a later step would read them as one result.
#[test]
fn a_failed_rerun_does_not_leave_the_previous_quant_sf() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let out = dir.path().join("q");
    let quant = |reads: &Path| {
        run(&[
            os("quant"),
            os("-i"),
            fx.index.as_os_str(),
            os("-l"),
            os("U"),
            os("-r"),
            reads.as_os_str(),
            os("-p"),
            os("2"),
            os("-o"),
            out.as_os_str(),
        ])
    };

    let o = quant(&fx.se);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(out.join("quant.sf").exists());
    // The write goes through a temporary name, which must not outlive it.
    assert!(!out.join("quant.sf.tmp").exists());

    let full = std::fs::read_to_string(&fx.se).unwrap();
    let cut = dir.path().join("cut.fq");
    std::fs::write(&cut, &full[..full.len() / 3]).unwrap();
    assert!(!quant(&cut).status.success());
    assert!(!out.join("quant.sf").exists());
}

/// `parallel=N` is in the flag's help and the docs, but the parser refused it.
#[test]
fn the_documented_decoder_forms_are_accepted() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let quant = |decoder: &str, tag: &str| {
        let out = dir.path().join(tag);
        let arg = format!("--decoder={decoder}");
        run(&[
            os("quant"),
            os("-i"),
            fx.index.as_os_str(),
            os("-l"),
            os("U"),
            os("-r"),
            fx.se.as_os_str(),
            os("-p"),
            os("2"),
            os("-o"),
            out.as_os_str(),
            os(&arg),
        ])
    };
    for (i, d) in ["auto", "serial", "parallel", "parallel=2"]
        .iter()
        .enumerate()
    {
        let o = quant(d, &format!("ok{i}"));
        assert!(
            o.status.success(),
            "{d}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
    }
    for d in ["bogus", "parallel=x", "serial=2"] {
        assert_eq!(quant(d, "bad").status.code(), Some(2), "{d}");
    }
}

/// The default mode promises one answer for one input, so a single-end `-l A`
/// run decides on every fragment. A forward prefix longer than the detector's
/// budget, then as many reverse reads, is an unstranded library: deciding on
/// the prefix calls it `SF` and throws the reverse half away.
#[test]
fn single_end_auto_detection_reads_the_whole_input() {
    let dir = tempfile::tempdir().unwrap();
    let tx = sequence(23, 3000);
    let rc: String = tx
        .chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            _ => 'A',
        })
        .collect();
    let fasta = dir.path().join("txome.fa");
    std::fs::write(&fasta, format!(">txA\n{tx}\n")).unwrap();
    let index = dir.path().join("idx");
    assert!(Command::new(SALMON)
        .args(["index", "-t"])
        .arg(&fasta)
        .arg("-i")
        .arg(&index)
        .args(["-p", "2"])
        .status()
        .unwrap()
        .success());

    let q = "I".repeat(60);
    let mut reads = String::new();
    for (strand, s) in [&tx, &rc].into_iter().enumerate() {
        for i in 0..60_000 {
            let st = i % (s.len() - 60);
            reads.push_str(&format!("@s{strand}_{i}\n{}\n+\n{q}\n", &s[st..st + 60]));
        }
    }
    let se = dir.path().join("se.fq");
    std::fs::write(&se, reads).unwrap();

    let out = dir.path().join("out");
    let o = run(&[
        os("quant"),
        os("-i"),
        index.as_os_str(),
        os("-l"),
        os("A"),
        os("-r"),
        se.as_os_str(),
        os("-p"),
        os("2"),
        os("-o"),
        out.as_os_str(),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let meta: serde_json::Value =
        serde_json::from_slice(&std::fs::read(out.join("aux_info/meta_info.json")).unwrap())
            .unwrap();
    assert_eq!(meta["library_types"][0], "U", "{meta}");
    let quant = std::fs::read_to_string(out.join("quant.sf")).unwrap();
    let reads: f64 = quant
        .lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .nth(4)
        .unwrap()
        .parse()
        .unwrap();
    assert!(reads > 119_000.0, "reverse reads were filtered: {quant}");
}

/// `ambig_info.tsv` is read row for row against `quant.sf`, on every path: a
/// decoy row would shift every transcript after it.
#[test]
fn ambig_info_has_one_row_per_quant_row_with_decoys() {
    let dir = tempfile::tempdir().unwrap();
    let txs = [sequence(5, 3000), sequence(19, 3000)];
    let fasta = dir.path().join("gentrome.fa");
    std::fs::write(
        &fasta,
        format!(
            ">txA\n{}\n>txB\n{}\n>dec\n{}\n",
            txs[0],
            txs[1],
            sequence(31, 3000)
        ),
    )
    .unwrap();
    let decoys = dir.path().join("decoys.txt");
    std::fs::write(&decoys, "dec\n").unwrap();
    let index = dir.path().join("idx");
    assert!(Command::new(SALMON)
        .args(["index", "-t"])
        .arg(&fasta)
        .arg("-d")
        .arg(&decoys)
        .arg("-i")
        .arg(&index)
        .args(["-p", "2"])
        .status()
        .unwrap()
        .success());

    let q = "I".repeat(100);
    let reads: String = (0..200)
        .map(|i| {
            let s = &txs[i % 2];
            let st = (i * 11) % (s.len() - 100);
            format!("@s{i}\n{}\n+\n{q}\n", &s[st..st + 100])
        })
        .collect();
    let se = dir.path().join("se.fq");
    std::fs::write(&se, reads).unwrap();

    let out = dir.path().join("out");
    let o = run(&[
        os("quant"),
        os("-i"),
        index.as_os_str(),
        os("-l"),
        os("U"),
        os("-r"),
        se.as_os_str(),
        os("-p"),
        os("2"),
        os("-o"),
        out.as_os_str(),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let lines = |p: PathBuf| std::fs::read_to_string(p).unwrap().lines().count();
    assert_eq!(lines(out.join("quant.sf")), 1 + 2);
    assert_eq!(lines(out.join("aux_info/ambig_info.tsv")), 1 + 2);
}

/// The EM that seeds the bias models is cut short on purpose, so stopping early
/// says nothing about convergence. Only the run's real EM may warn about it.
#[test]
fn the_bias_seed_em_is_not_reported_as_unconverged() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let out = dir.path().join("out");
    let o = run(&[
        os("quant"),
        os("-i"),
        fx.index.as_os_str(),
        os("-l"),
        os("IU"),
        os("-1"),
        fx.r1.as_os_str(),
        os("-2"),
        fx.r2.as_os_str(),
        os("--seqBias"),
        os("--biasSeedEMIters"),
        os("1"),
        os("-p"),
        os("2"),
        os("-o"),
        out.as_os_str(),
    ]);
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(o.status.success(), "{err}");
    assert!(err.contains("to seed the bias models"), "{err}");
    assert!(
        !err.contains("never met the convergence criterion"),
        "{err}"
    );
}

/// `-t idx/cleaned_refs.fa -i idx` would truncate its own input, and a build
/// that fails must not leave a cleaned copy behind.
#[test]
fn index_refuses_its_own_cleaned_fasta_and_cleans_up_on_failure() {
    let dir = tempfile::tempdir().unwrap();
    let idx = dir.path().join("idx");
    std::fs::create_dir_all(&idx).unwrap();
    let cleaned = idx.join("cleaned_refs.fa");
    std::fs::write(&cleaned, format!(">t\n{}\n", sequence(7, 300))).unwrap();
    let o = run(&[
        os("index"),
        os("-t"),
        cleaned.as_os_str(),
        os("-i"),
        idx.as_os_str(),
    ]);
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("cleaned_refs.fa"));
    assert!(
        std::fs::read_to_string(&cleaned).unwrap().len() > 300,
        "input was truncated"
    );

    // An empty reference fails in preprocessing.
    let empty = dir.path().join("empty.fa");
    std::fs::write(&empty, "").unwrap();
    let out = dir.path().join("idx2");
    let o = run(&[
        os("index"),
        os("-t"),
        empty.as_os_str(),
        os("-i"),
        out.as_os_str(),
    ]);
    assert!(!o.status.success());
    assert!(!out.join("cleaned_refs.fa").exists());
}

#[test]
fn a_table_collision_fails_before_either_table_is_removed() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path();
    let first = out.join("quant.sf");
    let second = out.join("quant.genes.sf");
    std::fs::write(&first, "previous").unwrap();
    std::fs::write(&second, "input").unwrap();
    let check = |input: &Path| {
        let o = run(&[
            os("quant"),
            os("--rad"),
            input.as_os_str(),
            os("-o"),
            out.as_os_str(),
        ]);
        assert!(!o.status.success());
        assert!(String::from_utf8_lossy(&o.stderr).contains("conflicts with the output table"));
        assert_eq!(std::fs::read(&first).unwrap(), b"previous");
        assert_eq!(std::fs::read(&second).unwrap(), b"input");
    };
    check(&second);
    #[cfg(unix)]
    {
        let link = out.join("alias.rad");
        std::os::unix::fs::symlink(&second, &link).unwrap();
        check(&link);
    }
}

#[test]
fn failed_supporting_outputs_do_not_publish_new_metadata() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    for (name, blocked) in [("cmd", "cmd_info.json"), ("boot", "aux_info/bootstrap")] {
        let out = dir.path().join(name);
        std::fs::create_dir_all(out.join("aux_info")).unwrap();
        if name == "cmd" {
            std::fs::create_dir(out.join(blocked)).unwrap();
        } else {
            std::fs::write(out.join(blocked), "occupied").unwrap();
        }
        let o = run(&[
            os("quant"),
            os("-i"),
            fx.index.as_os_str(),
            os("-l"),
            os("U"),
            os("-r"),
            fx.se.as_os_str(),
            os("-p"),
            os("1"),
            os("-o"),
            out.as_os_str(),
            os("--numBootstraps"),
            os("2"),
        ]);
        assert!(!o.status.success());
        assert!(!out.join("aux_info/meta_info.json").exists());
        assert_eq!(out.join("quant.sf").is_file(), name == "boot");
    }
}

#[test]
fn output_collisions_are_detected_before_creating_missing_parents() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let out = root.join("new").join("..");
    for file in [
        "quant.sf",
        "quant.genes.sf",
        "cmd_info.json",
        "lib_format_counts.json",
        "aux_info/meta_info.json",
    ] {
        let input = root.join(file);
        std::fs::create_dir_all(input.parent().unwrap()).unwrap();
        std::fs::write(&input, b"preserve").unwrap();
        for (rad, dest) in [(&input, &out), (&out.join(file), &root.to_path_buf())] {
            let o = run(&[
                os("quant"),
                os("--rad"),
                rad.as_os_str(),
                os("-o"),
                dest.as_os_str(),
            ]);
            assert!(!o.status.success());
            assert!(String::from_utf8_lossy(&o.stderr).contains("conflicts with the output"));
            assert_eq!(std::fs::read(&input).unwrap(), b"preserve");
        }
    }
    assert!(!root.join("new").exists());
}

/// An input inside a subdirectory salmon owns would be replaced by that run's
/// own output after it was read (`aux_info/fld.gz`, the log, …): rejected up
/// front, directly and through a symlinked directory, with the file intact.
/// A file at the top of the output directory is still a valid input.
#[test]
fn inputs_inside_owned_output_subdirectories_are_rejected() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("out");
    for file in [
        "aux_info/fld.gz",
        "aux_info/bootstrap/bootstraps.gz",
        "logs/salmon_quant.log",
        "libParams/flenDist.txt",
    ] {
        let input = out.join(file);
        std::fs::create_dir_all(input.parent().unwrap()).unwrap();
        std::fs::write(&input, b"preserve").unwrap();
        let mut spellings = vec![input.clone()];
        #[cfg(unix)]
        {
            let link = dir.path().join("alias");
            let _ = std::fs::remove_file(&link);
            std::os::unix::fs::symlink(&out, &link).unwrap();
            spellings.push(link.join(file));
        }
        for rad in spellings {
            let o = run(&[
                os("quant"),
                os("--rad"),
                rad.as_os_str(),
                os("-o"),
                out.as_os_str(),
            ]);
            assert!(!o.status.success());
            assert!(
                String::from_utf8_lossy(&o.stderr).contains("fills with its own output files"),
                "{}",
                String::from_utf8_lossy(&o.stderr)
            );
            assert_eq!(std::fs::read(&input).unwrap(), b"preserve");
        }
    }
    // Not a collision: the same check lets a top-level file through (the run
    // then fails on its content, which is not a RAD).
    let top = out.join("kept.rad");
    std::fs::write(&top, b"not a rad").unwrap();
    let o = run(&[
        os("quant"),
        os("--rad"),
        top.as_os_str(),
        os("-o"),
        out.as_os_str(),
    ]);
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        !err.contains("conflicts with") && !err.contains("fills with its own"),
        "{err}"
    );
    assert_eq!(std::fs::read(&top).unwrap(), b"not a rad");
}

#[test]
fn named_inputs_and_outputs_must_survive_publication() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let sam = root.join("intermediate_alignments.rad");
    let bias = root.join("bias_models.txt");
    let output = root.join("separate");
    for p in [&sam, &bias] {
        std::fs::write(p, b"original").unwrap();
    }
    for options in [
        vec![os("-a"), sam.as_os_str(), os("--keepRad")],
        vec![os("-a"), sam.as_os_str(), os("--skipQuant")],
        vec![os("-a"), sam.as_os_str(), os("--writeRad"), sam.as_os_str()],
        vec![os("--rad"), bias.as_os_str(), os("--dumpBiasModels")],
        vec![
            os("-i"),
            os("missing"),
            os("-r"),
            sam.as_os_str(),
            os("--writeMappings"),
            sam.as_os_str(),
        ],
        vec![
            os("-i"),
            os("missing"),
            os("-r"),
            sam.as_os_str(),
            os("--writeBam"),
            output.as_os_str(),
            os("--writeRad"),
            output.as_os_str(),
        ],
    ] {
        let mut args = vec![os("quant"), os("-o"), root.as_os_str()];
        args.extend(options);
        let o = run(&args);
        assert!(!o.status.success());
        let msg = String::from_utf8_lossy(&o.stderr);
        assert!(msg.contains("conflicts with the output"), "{msg}");
        for p in [&sam, &bias] {
            assert_eq!(std::fs::read(p).unwrap(), b"original");
        }
    }
}

/// Every file a run publishes replaces its directory entry; none is opened
/// in place. So a link left at any output name (to an input, to another
/// result, to anything) cannot redirect a write: the target keeps its bytes
/// and the run still produces a regular file there. The file list comes from
/// a real run with the optional outputs on, so a writer added later is
/// covered without editing this test.
#[cfg(unix)]
#[test]
fn links_at_output_names_never_redirect_a_write() {
    fn files(root: &Path) -> Vec<PathBuf> {
        let mut out = Vec::new();
        let mut stack = vec![root.to_path_buf()];
        while let Some(d) = stack.pop() {
            for e in std::fs::read_dir(&d).unwrap() {
                let p = e.unwrap().path();
                if p.is_dir() {
                    stack.push(p);
                } else {
                    out.push(p.strip_prefix(root).unwrap().to_path_buf());
                }
            }
        }
        out.sort();
        out
    }
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let genes = dir.path().join("genes.tsv");
    std::fs::write(&genes, "txA\tgeneA\n").unwrap();
    let quant = |out: &Path| {
        let o = run(&[
            os("quant"),
            os("-i"),
            fx.index.as_os_str(),
            os("-l"),
            os("A"),
            os("-1"),
            fx.r1.as_os_str(),
            os("-2"),
            fx.r2.as_os_str(),
            os("-p"),
            os("2"),
            os("--seqBias"),
            os("--gcBias"),
            os("--posBias"),
            os("--dumpBiasModels"),
            os("--dumpEq"),
            os("--writeUnmappedNames"),
            os("--keepRad"),
            os("--numBootstraps"),
            os("2"),
            os("-g"),
            genes.as_os_str(),
            os("-o"),
            out.as_os_str(),
        ]);
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    };
    let reference = dir.path().join("reference");
    quant(&reference);
    let names = files(&reference);
    for expected in [
        "quant.sf",
        "quant.genes.sf",
        "cmd_info.json",
        "lib_format_counts.json",
        "bias_models.txt",
        "intermediate_mappings.rad",
        "logs/salmon_quant.log",
        "libParams/flenDist.txt",
        "aux_info/meta_info.json",
        "aux_info/fld.gz",
        "aux_info/ambig_info.tsv",
        "aux_info/eq_classes.txt.gz",
        "aux_info/unmapped_names.txt",
        "aux_info/genemap_unmatched_txps.json",
        "aux_info/bootstrap/bootstraps.gz",
        "aux_info/bootstrap/names.tsv.gz",
        "aux_info/obs_gc.gz",
        "aux_info/exp5_pos.gz",
        "aux_info/obs5_seq.gz",
    ] {
        assert!(
            names.iter().any(|n| n == Path::new(expected)),
            "the reference run did not write {expected}: {names:?}"
        );
    }
    for hard in [false, true] {
        // One run per link kind, with a link at every output name at once.
        let out = dir.path().join(if hard { "hard" } else { "soft" });
        let keep = dir
            .path()
            .join(if hard { "keep-hard" } else { "keep-soft" });
        std::fs::create_dir(&keep).unwrap();
        for (i, name) in names.iter().enumerate() {
            let target = keep.join(i.to_string());
            std::fs::write(&target, b"keep").unwrap();
            let link = out.join(name);
            std::fs::create_dir_all(link.parent().unwrap()).unwrap();
            if hard {
                std::fs::hard_link(&target, &link).unwrap();
            } else {
                std::os::unix::fs::symlink(&target, &link).unwrap();
            }
        }
        quant(&out);
        for (i, name) in names.iter().enumerate() {
            assert_eq!(
                std::fs::read(keep.join(i.to_string())).unwrap(),
                b"keep",
                "the write to {} went through a {} link",
                name.display(),
                if hard { "hard" } else { "symbolic" }
            );
            let meta = out.join(name).symlink_metadata().unwrap();
            assert!(meta.is_file(), "{} is not a regular file", name.display());
            use std::os::unix::fs::MetadataExt;
            assert_eq!(meta.nlink(), 1, "{} is still a hard link", name.display());
        }
        assert_eq!(files(&out), names);
    }
    // A log link to this run's own future table must not corrupt the table.
    let out = dir.path().join("cross");
    std::fs::create_dir_all(out.join("logs")).unwrap();
    std::os::unix::fs::symlink(out.join("quant.sf"), out.join("logs/salmon_quant.log")).unwrap();
    quant(&out);
    let table = std::fs::read_to_string(out.join("quant.sf")).unwrap();
    assert!(table.starts_with("Name\tLength"), "{table}");
    assert_eq!(
        std::fs::read(out.join("quant.sf")).unwrap(),
        std::fs::read(reference.join("quant.sf")).unwrap()
    );
}

#[test]
fn a_side_output_cannot_replace_an_index_component() {
    let tmp = tempfile::tempdir().unwrap();
    let fx = fixture(tmp.path());
    let out = tmp.path().join("result");
    for name in ["info.json", "refseq.bin", "index.ssi", "index.ssi.mphf"] {
        let input = fx.index.join(name);
        let original = std::fs::read(&input).unwrap();
        let result = run(&[
            os("quant"),
            os("-i"),
            fx.index.as_os_str(),
            os("-r"),
            fx.se.as_os_str(),
            os("-o"),
            out.as_os_str(),
            os("--writeRad"),
            input.as_os_str(),
        ]);
        let msg = String::from_utf8_lossy(&result.stderr);
        assert!(
            !result.status.success() && msg.contains("conflicts with the output"),
            "{msg}"
        );
        assert_eq!(std::fs::read(input).unwrap(), original);
        assert!(!out.exists());
    }
}

#[cfg(unix)]
#[test]
fn an_input_cannot_depend_on_a_link_that_will_be_replaced() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let out = dir.join("out");
    std::fs::create_dir_all(out.join("aux_info")).unwrap();
    let external = dir.join("saved");
    std::fs::write(&external, b"unchanged").unwrap();
    std::os::unix::fs::symlink("../../saved", out.join("aux_info/fld.gz")).unwrap();
    let alias = dir.join("input.rad");
    std::os::unix::fs::symlink("out/aux_info/fld.gz", &alias).unwrap();
    let result = run(&[
        os("quant"),
        os("--rad"),
        alias.as_os_str(),
        os("-o"),
        out.as_os_str(),
    ]);
    let msg = String::from_utf8_lossy(&result.stderr);
    assert!(
        !result.status.success() && msg.contains("is inside"),
        "{msg}"
    );
    assert_eq!(std::fs::read(alias).unwrap(), b"unchanged");
}

#[cfg(unix)]
#[test]
fn mapping_output_cannot_take_a_rad_staging_name() {
    let tmp = tempfile::tempdir().unwrap();
    for suffix in ["", ".1", ".64"] {
        let result=Command::new("sh").current_dir(tmp.path())
            .args(["-c",r#"exec "$1" quant -i absent -r reads -o out --skipQuant --writeRad result --writeMappings "result.partial-$$$2""#,
                "test",SALMON,suffix]).output().unwrap();
        let msg = String::from_utf8_lossy(&result.stderr);
        assert!(
            !result.status.success() && msg.contains("RAD staging path"),
            "{msg}"
        );
        assert!(!tmp.path().join("out").exists());
    }
}

/// `index_artifacts` is a list of names, so it can fall behind the index
/// builder. Every file a fresh index holds must be on it.
#[test]
fn every_index_file_is_a_protected_input() {
    let tmp = tempfile::tempdir().unwrap();
    let fx = fixture(tmp.path());
    let listed = salmon_index::index_artifacts(&fx.index);
    let mut seen = 0;
    for e in std::fs::read_dir(&fx.index).unwrap() {
        let p = e.unwrap().path();
        assert!(p.is_file(), "{} is not a file", p.display());
        assert!(listed.contains(&p), "{} is not protected", p.display());
        seen += 1;
    }
    assert!(seen >= 8, "the index holds only {seen} files");
}

#[cfg(unix)]
#[test]
fn rad_output_cannot_take_a_mapping_staging_name() {
    let tmp = tempfile::tempdir().unwrap();
    for suffix in ["", ".1", ".64"] {
        let rad = format!("m.sam.partial{suffix}");
        let result = Command::new(SALMON)
            .current_dir(tmp.path())
            .args(["quant", "-i", "absent", "-r", "reads", "-o", "out"])
            .args(["--writeMappings", "m.sam", "--writeRad", &rad])
            .output()
            .unwrap();
        let msg = String::from_utf8_lossy(&result.stderr);
        assert!(
            !result.status.success() && msg.contains("mapping staging path"),
            "{msg}"
        );
        assert!(!tmp.path().join("out").exists());
    }
}

#[cfg(unix)]
#[test]
fn reject_a_dangling_output_directory_before_cleanup() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path();
    let table = out.join("quant.sf");
    std::fs::write(&table, "previous").unwrap();
    std::os::unix::fs::symlink("aux_info", out.join("logs")).unwrap();
    let result = run(&[
        os("quant"),
        os("--rad"),
        os("absent.rad"),
        os("-o"),
        out.as_os_str(),
    ]);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("cannot resolve output directory"));
    assert!(!out.join("aux_info").exists());
    assert_eq!(std::fs::read(table).unwrap(), b"previous");
}
