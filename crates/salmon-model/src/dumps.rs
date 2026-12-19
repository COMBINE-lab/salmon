//! Aux-output dump helpers shared by reads-mode and alignment-mode quant.
//!
//! These files are diagnostics: they let a user (or a parity test against C++
//! salmon) inspect what the bias models actually learned from a run, rather than
//! only seeing the corrected abundances that came out the far end.
//!
//! salmon writes several `aux_info` files in raw little-endian binary, gzipped:
//! `fld.gz` (fragment-length sample histogram), the legacy simple-count seq-bias
//! model (`observed_bias`/`observed_bias_3p`/`expected_bias`), and — under bias
//! correction — the per-model observed/expected tables. The Rust port computes
//! the `SBModel`/GC/positional models (dumped here as a documented Rust format:
//! gzip of raw LE arrays; positional files carry a small header) but not salmon's
//! legacy simple-count model, which is written as a documented stub for
//! file-presence parity. `libParams/flenDist.txt` is the text PMF.
//!
//! The stubs exist because downstream tooling checks for these filenames; an
//! absent file is an error to handle, a present placeholder is not.

use std::io::Write;
use std::path::Path;

/// Flattened observed/expected bias-model tables captured for the dump files.
/// Each group is empty when its correction was not enabled. Seq tables are the
/// [`SBModel`](crate::seqbias::SBModel) transition tables; GC the `cond×gc`
/// matrices; pos the per-length-class bin masses.
///
/// Everything is pre-flattened into plain `Vec<f64>` so this struct can be
/// carried across the codebase without dragging the model types along with it.
#[derive(Debug, Clone, Default)]
pub struct BiasDump {
    pub obs5_seq: Vec<f64>,
    pub obs3_seq: Vec<f64>,
    pub exp5_seq: Vec<f64>,
    pub exp3_seq: Vec<f64>,
    pub obs_gc: Vec<f64>,
    pub exp_gc: Vec<f64>,
    /// Positional models are per length class, hence the extra nesting.
    pub obs5_pos: Vec<Vec<f64>>,
    pub obs3_pos: Vec<Vec<f64>>,
    pub exp5_pos: Vec<Vec<f64>>,
    pub exp3_pos: Vec<Vec<f64>>,
}

/// Write the observed/expected bias-model tables to a human-readable text file
/// (`--dumpBiasModels`). One line per row: `<name> [<lc>] v0 v1 ...`. Empty
/// groups (corrections not enabled) are skipped. Intended for debugging and
/// C++↔Rust parity comparison, not as a stable machine format.
pub fn dump_bias_models_to_file(path: &Path, d: &BiasDump) -> std::io::Result<()> {
    // Two small local writers, one per table shape, so the twelve call sites
    // below stay one line each.
    let flat = |f: &mut std::io::BufWriter<std::fs::File>, name: &str, v: &[f64]| {
        if v.is_empty() {
            return Ok(());
        }
        write!(f, "{name}")?;
        for x in v {
            write!(f, " {x:.6}")?;
        }
        writeln!(f)
    };
    let per_lc = |f: &mut std::io::BufWriter<std::fs::File>, name: &str, v: &[Vec<f64>]| {
        // The length-class index is written as a second field so rows stay
        // identifiable when the file is grepped.
        for (lc, row) in v.iter().enumerate() {
            write!(f, "{name} {lc}")?;
            for x in row {
                write!(f, " {x:.6}")?;
            }
            writeln!(f)?;
        }
        // The closure's error type is otherwise ambiguous to the compiler.
        Ok::<(), std::io::Error>(())
    };
    salmon_core::write_via_rename(path, |f| {
        flat(f, "obs5_seq", &d.obs5_seq)?;
        flat(f, "obs3_seq", &d.obs3_seq)?;
        flat(f, "exp5_seq", &d.exp5_seq)?;
        flat(f, "exp3_seq", &d.exp3_seq)?;
        flat(f, "obs_gc", &d.obs_gc)?;
        flat(f, "exp_gc", &d.exp_gc)?;
        per_lc(f, "obs5_pos", &d.obs5_pos)?;
        per_lc(f, "obs3_pos", &d.obs3_pos)?;
        per_lc(f, "exp5_pos", &d.exp5_pos)?;
        per_lc(f, "exp3_pos", &d.exp3_pos)?;
        Ok(())
    })
}

/// gzip a raw byte buffer to `path` (level 6, matching salmon's aux dumps).
pub fn gz_write(path: &Path, bytes: &[u8]) -> std::io::Result<()> {
    salmon_core::write_via_rename(path, |f| {
        let mut enc = flate2::write::GzEncoder::new(f, flate2::Compression::new(6));
        enc.write_all(bytes)?;
        // `finish` writes the gzip trailer; dropping the encoder without it
        // would leave a truncated file.
        enc.finish()?;
        Ok(())
    })
}

/// gzip `n` byte segments to `path` as one gzip stream that decompresses to
/// `segment(0) ++ … ++ segment(n - 1)`, compressing segments in parallel (level
/// 6). Each segment is raw deflate ended by a sync flush, so their
/// concatenation is one valid deflate stream (pigz's layout); a single-threaded
/// encoder made this most of the output phase for `--numBootstraps`.
pub fn write_gz_segments(
    path: &Path,
    n: usize,
    segment: impl Fn(usize, &mut Vec<u8>) + Sync,
) -> std::io::Result<()> {
    use flate2::{Compress, Compression, Crc, FlushCompress};
    use rayon::prelude::*;
    // Compressed segments held at once; bounds memory, not the result.
    const BATCH: usize = 64;
    salmon_core::write_via_rename(path, |w| {
        // gzip header: deflate, no flags, no mtime, unknown OS
        w.write_all(&[0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0xff])?;
        let mut crc = Crc::new();
        for start in (0..n).step_by(BATCH) {
            let parts: Vec<std::io::Result<(Vec<u8>, Crc)>> = (start..(start + BATCH).min(n))
                .into_par_iter()
                .map(|i| {
                    let mut raw = Vec::new();
                    segment(i, &mut raw);
                    let mut c = Crc::new();
                    c.update(&raw);
                    let mut z = Compress::new(Compression::new(6), false);
                    let mut out = Vec::with_capacity(raw.len() / 2 + 64);
                    // The flush is complete once all input is in and output room is left.
                    loop {
                        let done = z.total_in() as usize;
                        z.compress_vec(&raw[done..], &mut out, FlushCompress::Sync)
                            .map_err(std::io::Error::other)?;
                        if z.total_in() as usize == raw.len() && out.len() < out.capacity() {
                            break;
                        }
                        out.reserve(out.capacity().max(4096));
                    }
                    Ok((out, c))
                })
                .collect();
            for part in parts {
                let (bytes, c) = part?;
                w.write_all(&bytes)?;
                crc.combine(&c);
            }
        }
        // An empty final fixed-Huffman block, then the trailer (CRC-32, length mod 2^32).
        w.write_all(&[0x03, 0x00])?;
        w.write_all(&crc.sum().to_le_bytes())?;
        w.write_all(&crc.amount().to_le_bytes())?;
        Ok(())
    })
}

/// gzip of a raw little-endian `f64` array.
///
/// "Little-endian" is stated explicitly rather than using the host's byte order,
/// so a dump written on one machine reads correctly on another.
pub fn write_f64_gz(path: &Path, vals: &[f64]) -> std::io::Result<()> {
    let mut b = Vec::with_capacity(vals.len() * 8);
    for v in vals {
        b.extend_from_slice(&v.to_le_bytes());
    }
    gz_write(path, &b)
}

/// gzip of a raw little-endian `i32` array.
pub fn write_i32_gz(path: &Path, vals: &[i32]) -> std::io::Result<()> {
    let mut b = Vec::with_capacity(vals.len() * 4);
    for v in vals {
        b.extend_from_slice(&v.to_le_bytes());
    }
    gz_write(path, &b)
}

/// gzip of a per-length-class positional model: header `[u32 num_models][u32
/// bins_per_model]` then the models' bin masses as `f64` LE, row-major.
///
/// The header is needed because, unlike the flat dumps, this file holds a matrix
/// whose shape a reader cannot infer from the byte count alone.
pub fn write_pos_gz(path: &Path, models: &[Vec<f64>]) -> std::io::Result<()> {
    // Every model has the same bin count; take it from the first (0 if empty).
    let bins = models.first().map(|m| m.len()).unwrap_or(0) as u32;
    let mut b = Vec::new();
    b.extend_from_slice(&(models.len() as u32).to_le_bytes());
    b.extend_from_slice(&bins.to_le_bytes());
    for m in models {
        for v in m {
            b.extend_from_slice(&v.to_le_bytes());
        }
    }
    gz_write(path, &b)
}

/// `aux_info/fld.gz`: per-length sample histogram. salmon draws 10,000 samples
/// from the log-PMF and writes the per-length `i32` counts; we write the
/// deterministic expected histogram `round(10000 * pmf[len])` (same type/layout).
///
/// Writing the *expectation* rather than an actual random draw gives a file with
/// the same meaning and layout but no run-to-run variation — sampling here would
/// add nondeterminism to a purely diagnostic output.
pub fn write_fld_dump(path: &Path, pmf: &[f64]) -> std::io::Result<()> {
    const N_SAMPLES: f64 = 10000.0;
    let hist: Vec<i32> = pmf
        .iter()
        .map(|&p| (p * N_SAMPLES).round() as i32)
        .collect();
    write_i32_gz(path, &hist)
}

/// `libParams/flenDist.txt`: the normalized fragment-length PMF as a single line
/// of tab-separated scientific-notation values (salmon's format).
pub fn write_flen_dist(path: &Path, pmf: &[f64]) -> std::io::Result<()> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    let mut s = String::with_capacity(pmf.len() * 14);
    for (i, p) in pmf.iter().enumerate() {
        // Separator before every value except the first, so the line has no
        // trailing tab.
        if i > 0 {
            s.push('\t');
        }
        // `{:e}` is scientific notation, which keeps precision for the very small
        // probabilities in the tails.
        s.push_str(&format!("{p:e}"));
    }
    s.push('\n');
    salmon_core::write_via_rename(path, |w| w.write_all(s.as_bytes()))
}

/// Write the `aux_info` bias dumps into `aux_dir`: documented stubs for salmon's
/// legacy simple-count model (not implemented in the port), plus the computed
/// seq/GC/pos observed+expected tables present in `dump`.
///
/// Each group is written only when it was populated, so the presence of a file
/// tells you the corresponding correction was enabled.
pub fn write_aux_bias_dumps(aux_dir: &Path, dump: &BiasDump) -> std::io::Result<()> {
    // Legacy simple-count seq-bias model (the port uses SBModel instead): stubs.
    // Single-element arrays with neutral values (0 observed, 1.0 expected), so a
    // reader that computes obs/exp gets a no-op correction rather than garbage.
    write_i32_gz(&aux_dir.join("observed_bias.gz"), &[0])?;
    write_i32_gz(&aux_dir.join("observed_bias_3p.gz"), &[0])?;
    write_f64_gz(&aux_dir.join("expected_bias.gz"), &[1.0])?;

    // The 5'/3' and observed/expected members of a group are always populated
    // together, so one emptiness check gates all four files.
    if !dump.obs5_seq.is_empty() {
        write_f64_gz(&aux_dir.join("obs5_seq.gz"), &dump.obs5_seq)?;
        write_f64_gz(&aux_dir.join("obs3_seq.gz"), &dump.obs3_seq)?;
        write_f64_gz(&aux_dir.join("exp5_seq.gz"), &dump.exp5_seq)?;
        write_f64_gz(&aux_dir.join("exp3_seq.gz"), &dump.exp3_seq)?;
    }
    if !dump.obs_gc.is_empty() {
        write_f64_gz(&aux_dir.join("obs_gc.gz"), &dump.obs_gc)?;
        write_f64_gz(&aux_dir.join("exp_gc.gz"), &dump.exp_gc)?;
    }
    if !dump.obs5_pos.is_empty() {
        write_pos_gz(&aux_dir.join("obs5_pos.gz"), &dump.obs5_pos)?;
        write_pos_gz(&aux_dir.join("obs3_pos.gz"), &dump.obs3_pos)?;
        write_pos_gz(&aux_dir.join("exp5_pos.gz"), &dump.exp5_pos)?;
        write_pos_gz(&aux_dir.join("exp3_pos.gz"), &dump.exp3_pos)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read;

    /// The parallel segments must decompress, as one ordinary gzip stream, to
    /// their plain concatenation: empty input, empty segments, and more
    /// segments than one batch included.
    #[test]
    fn gz_segments_round_trip() {
        for n in [0usize, 1, 3, 130] {
            let seg = |i: usize, b: &mut Vec<u8>| {
                b.extend((0..(i * 977) % 5000).map(|k| ((k * 31 + i) % 251) as u8));
            };
            let path =
                std::env::temp_dir().join(format!("salmon_gzseg_{}_{n}.gz", std::process::id()));
            write_gz_segments(&path, n, seg).unwrap();
            let mut want = Vec::new();
            for i in 0..n {
                seg(i, &mut want);
            }
            let mut got = Vec::new();
            flate2::read::GzDecoder::new(std::fs::File::open(&path).unwrap())
                .read_to_end(&mut got)
                .unwrap();
            std::fs::remove_file(&path).unwrap();
            assert_eq!(got, want, "n={n}");
        }
    }
}
